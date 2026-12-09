#include <algorithm>
#include <cmath>
#include <complex>
#include <exception>
#include <memory>
#include <mutex>
#include <numeric>
#include <stdexcept>
#include <thread>
#include <tuple>

#include <Eigen/Core>
#include <Eigen/Sparse>
#include <Eigen/SparseLU>

#include "nis/cram.hpp"
#include "nis/nuclides.hpp"
#include "nis/physics.hpp"
#include "nis/solver.hpp"
#include "nis/zai.hpp"
#include "nis/io/helpers.hpp"

#include "nis/uncertainty/setup.hpp"

// First order uncertainty propagation with the exact derivatives of the CRAM48 solution.
//
// CRAM48 in the incomplete partial fraction form (as core::cram48::solve) is
//     n_0 = alpha_0*n,   n_i = n_{i-1} + 2 Re(alpha_i (A - theta_i I)^-1 n_{i-1}),   i = 1..24
// with A = M^T dt. Its derivative for a change dA of the matrix is
//     dn_0 = alpha_0*dn, dn_i = dn_{i-1} + 2 Re(alpha_i (A - theta_i I)^-1 (dn_{i-1} - dA x_i))
// where x_i = (A - theta_i I)^-1 n_{i-1} is a vector of the nominal solve. So each parameter needs one solve
// for each pole with the LU factorisation of the nominal solve: no new factorisation. This is the derivative of
// the rational approximation that NIS uses, so it is the derivative of the NIS result, to the accuracy of CRAM48.
// The steps are done one after the other, with the derivative of the result of each step as the start of the next.

namespace nis {
    namespace uncertainty {

        namespace {

            using Complex = std::complex<double>;
            using ComplexSparse = Eigen::SparseMatrix<Complex>;
            using LU = Eigen::SparseLU<ComplexSparse, Eigen::COLAMDOrdering<int>>;

            // an entry of the derivative of A = M^T*dt: (row = daughter, column = parent) in the reduced indices
            struct Entry {
                int daughter;
                int parent;
                double value;
            };

            struct ReducedParameter {
                std::vector<Entry> decay;
                std::vector<Entry> reaction;
                int shared = -1;
                double shared_coefficient = 0.0;
                // the reduced index of the nuclide of the decay energy change, -1 for none
                int index = -1;
            };

            struct ReducedShared {
                bool reaction = false;
                std::vector<Entry> entries;
            };

            std::vector<Entry> _reduce(const detail::Triplets& triplets, const std::vector<int>& position){
                std::vector<Entry> entries;
                for(const auto& t: triplets){
                    // parent = row, daughter = col in the (parent, daughter) layout
                    const int parent = position[t.row()];
                    const int daughter = position[t.col()];
                    // atoms can only get to a daughter of a nuclide they get to, so it is in the reduced indices
                    if((parent >= 0) && (daughter >= 0)){
                        entries.push_back({daughter, parent, t.value()});
                    }
                }
                return entries;
            }

            // the variance of each block, for the sensitivities s (one for each parameter)
            std::vector<double> _block_variances(const Eigen::RowVectorXd& s, const detail::Setup& setup,
                                                 const std::vector<Eigen::MatrixXd>& factors){
                std::vector<double> variances(setup.blocks.size(), 0.0);
                for(std::size_t b = 0; b < setup.blocks.size(); ++b){
                    const auto& params = setup.blocks[b].parameters;
                    Eigen::RowVectorXd sb(params.size());
                    for(std::size_t k = 0; k < params.size(); ++k){
                        sb(static_cast<Eigen::Index>(k)) = s(params[k]);
                    }
                    variances[b] = (sb*factors[b]).squaredNorm();
                }
                return variances;
            }

            std::vector<Contribution> _budget(const std::vector<double>& variances, const detail::Setup& setup, int size){
                double total = 0.0;
                for(const double v: variances){
                    total += v;
                }
                std::vector<int> order(variances.size());
                std::iota(order.begin(), order.end(), 0);
                std::sort(order.begin(), order.end(), [&](int a, int b){ return variances[a] > variances[b]; });
                std::vector<Contribution> budget;
                for(const int b: order){
                    if((static_cast<int>(budget.size()) >= size) || (variances[b] <= 0.0)){
                        break;
                    }
                    budget.push_back({setup.blocks[b].name, variances[b], total > 0.0 ? variances[b]/total : 0.0});
                }
                return budget;
            }

            Estimate _estimate(double value, double variance){
                Estimate estimate;
                estimate.value = value;
                estimate.mean = value;
                estimate.std = std::sqrt(std::max(variance, 0.0));
                return estimate;
            }

            double _sum(const std::vector<double>& values){
                double total = 0.0;
                for(const double v: values){
                    total += v;
                }
                return total;
            }

            // runs work(first, last) on parts of [0, size) on the threads, and gives the first error again
            template<typename F>
            void _parallel(int size, int threads, int chunk, const F& work){
                std::vector<std::pair<int, int>> parts;
                for(int first = 0; first < size; first += chunk){
                    parts.emplace_back(first, std::min(size, first + chunk));
                }
                std::mutex mutex;
                std::size_t next = 0;
                std::exception_ptr error;
                const auto worker = [&](){
                    while(true){
                        std::pair<int, int> part;
                        {
                            std::lock_guard<std::mutex> lock(mutex);
                            if((next >= parts.size()) || error){
                                return;
                            }
                            part = parts[next++];
                        }
                        try{
                            work(part.first, part.second);
                        }
                        catch(...){
                            std::lock_guard<std::mutex> lock(mutex);
                            if(!error){
                                error = std::current_exception();
                            }
                        }
                    }
                };
                const int count = std::max(1, std::min(threads, static_cast<int>(parts.size())));
                if(count == 1){
                    worker();
                }
                else{
                    std::vector<std::thread> pool;
                    for(int t = 0; t < count; ++t){
                        pool.emplace_back(worker);
                    }
                    for(auto& thread: pool){
                        thread.join();
                    }
                }
                if(error){
                    std::rethrow_exception(error);
                }
            }
        }

        UncertaintyResult propagate_linear(const core::BasicModel<double>& model,
                                           const NuclearData& nuclear_data,
                                           const Options& options){
            const detail::Setup setup = detail::make_setup(model, nuclear_data, options);
            const int m = static_cast<int>(setup.relevant.size());
            const int n_params = static_cast<int>(setup.parameters.size());
            const int threads = detail::number_of_threads(options.threads);

            // the reduced indices: only the nuclides that atoms can get to
            std::vector<int> position(data::ZAI_SIZE, -1);
            for(int j = 0; j < m; ++j){
                position[setup.relevant[j]] = j;
            }
            const Eigen::SparseMatrix<double> decay_mat = solver::submatrix<double>(setup.decay_mat, setup.relevant);
            const Eigen::SparseMatrix<double> reaction_mat = setup.has_reactions
                ? solver::submatrix<double>(setup.reaction_mat, setup.relevant) : Eigen::SparseMatrix<double>(m, m);

            std::vector<ReducedParameter> params(n_params);
            for(int p = 0; p < n_params; ++p){
                const auto& effect = setup.parameters[p].effect;
                params[p].decay = _reduce(effect.decay, position);
                params[p].reaction = _reduce(effect.reaction, position);
                params[p].shared = effect.shared;
                params[p].shared_coefficient = effect.shared_coefficient;
                params[p].index = effect.index >= 0 ? position[effect.index] : -1;
            }
            std::vector<ReducedShared> shared(setup.shared.size());
            for(std::size_t s = 0; s < setup.shared.size(); ++s){
                shared[s].reaction = setup.shared[s].reaction;
                shared[s].entries = _reduce(setup.shared[s].entries, position);
            }

            // the decay energy data in the reduced indices
            Eigen::VectorXd lambda(m), energy_lp(m), energy_em(m), energy_hp(m);
            for(int j = 0; j < m; ++j){
                const int i = setup.relevant[j];
                lambda(j) = setup.energy_data.decay_constants(i);
                energy_lp(j) = setup.energy_data.light_particle(i);
                energy_em(j) = setup.energy_data.electromagnetic(i);
                energy_hp(j) = setup.energy_data.heavy_particle(i);
            }

            std::vector<Eigen::MatrixXd> factors;
            for(const auto& block: setup.blocks){
                factors.push_back(detail::covariance_factor(block.relative_covariance));
            }

            UncertaintyResult result;
            result.method = "linear";
            result.parameters = detail::parameter_infos(setup);

            const Eigen::VectorXd n0_full = io::helpers::vector_from_inventory<double>(model.nuclides);
            Eigen::VectorXd n(m);
            for(int j = 0; j < m; ++j){
                n(j) = n0_full(setup.relevant[j]);
            }
            // the derivative of the inventory for each parameter (one column each)
            Eigen::MatrixXd dn_all = Eigen::MatrixXd::Zero(m, n_params);

            using namespace core::cram48;
            for(const auto& step: solver::time_steps(model)){
                const double scale = setup.has_reactions ? solver::flux_scale(step, setup.spectrum_total) : 0.0;
                const double dt = step.dt;
                const Eigen::SparseMatrix<double> mat = (scale > 0.0) ? Eigen::SparseMatrix<double>(decay_mat + reaction_mat*scale)
                                                                      : decay_mat;

                // the nominal solve, as core::cram48::solve, keeping the factorisations and the x_i
                const ComplexSparse a_complex = (mat.transpose()*dt).cast<Complex>();
                ComplexSparse identity(m, m);
                identity.setIdentity();
                std::vector<std::unique_ptr<LU>> lus;
                std::vector<Eigen::VectorXcd> xs;
                Eigen::VectorXd nt = n*ALPHA_0;
                if(m > 0){
                    for(int i = 0; i < N_COEFF; ++i){
                        ComplexSparse a_prime = a_complex - identity*THETA[i];
                        a_prime.makeCompressed();
                        auto lu = std::make_unique<LU>();
                        lu->setPivotThreshold(DIAGONAL_PIVOT_THRESHOLD);
                        lu->analyzePattern(a_prime);
                        lu->factorize(a_prime);
                        if(lu->info() != Eigen::ComputationInfo::Success){
                            throw std::runtime_error("CRAM48: the sparse LU decomposition failed: " + lu->lastErrorMessage());
                        }
                        const Eigen::VectorXcd x = lu->solve(nt.cast<Complex>().eval());
                        nt += 2.0*(ALPHA[i]*x).real();
                        xs.push_back(x);
                        lus.push_back(std::move(lu));
                    }
                }

                // the shared matrices times x_i, for each pole: (dA_shared x_i)
                std::vector<std::vector<Eigen::VectorXcd>> shared_x(shared.size());
                for(std::size_t s = 0; s < shared.size(); ++s){
                    const double factor = dt*(shared[s].reaction ? scale : 1.0);
                    for(int i = 0; i < static_cast<int>(xs.size()); ++i){
                        Eigen::VectorXcd u = Eigen::VectorXcd::Zero(m);
                        if(factor != 0.0){
                            for(const auto& e: shared[s].entries){
                                u(e.daughter) += e.value*factor*xs[i](e.parent);
                            }
                        }
                        shared_x[s].push_back(std::move(u));
                    }
                }

                // the derivatives, a part of the parameters on each thread
                if((m > 0) && (n_params > 0)){
                    const int chunk = std::max(1, std::min(32, (n_params + threads - 1)/threads));
                    _parallel(n_params, threads, chunk, [&](int first, int last){
                        const int cols = last - first;
                        Eigen::MatrixXd dn = dn_all.middleCols(first, cols)*ALPHA_0;
                        Eigen::MatrixXcd rhs(m, cols);
                        for(int i = 0; i < N_COEFF; ++i){
                            rhs = dn.cast<Complex>();
                            const Eigen::VectorXcd& x = xs[i];
                            for(int c = 0; c < cols; ++c){
                                const ReducedParameter& p = params[first + c];
                                for(const auto& e: p.decay){
                                    rhs(e.daughter, c) -= e.value*dt*x(e.parent);
                                }
                                if(scale > 0.0){
                                    for(const auto& e: p.reaction){
                                        rhs(e.daughter, c) -= e.value*scale*dt*x(e.parent);
                                    }
                                }
                                if(p.shared >= 0){
                                    rhs.col(c) -= p.shared_coefficient*shared_x[p.shared][i];
                                }
                            }
                            const Eigen::MatrixXcd solution = lus[i]->solve(rhs);
                            dn += 2.0*(ALPHA[i]*solution).real();
                        }
                        dn_all.middleCols(first, cols) = dn;
                    });
                }

                // as clean_between_steps: only positive values, and no sink
                n = nt;
                for(int j = 0; j < m; ++j){
                    if((setup.relevant[j] >= data::MAX_SIZE) || !(n(j) > 0.0)){
                        n(j) = 0.0;
                        dn_all.row(j).setZero();
                    }
                }

                // the sensitivities of the activity and the decay heat: they change with the inventory, and with the
                // decay constants and the energies
                Eigen::RowVectorXd s_activity = lambda.transpose()*dn_all;
                Eigen::RowVectorXd s_lp = lambda.cwiseProduct(energy_lp).transpose()*dn_all*physics::EV_TO_J;
                Eigen::RowVectorXd s_em = lambda.cwiseProduct(energy_em).transpose()*dn_all*physics::EV_TO_J;
                Eigen::RowVectorXd s_hp = lambda.cwiseProduct(energy_hp).transpose()*dn_all*physics::EV_TO_J;
                for(int p = 0; p < n_params; ++p){
                    const int j = params[p].index;
                    if(j < 0){
                        continue;
                    }
                    const auto& effect = setup.parameters[p].effect;
                    s_activity(p) += effect.decay_constant*n(j);
                    s_lp(p) += (effect.decay_constant*energy_lp(j) + lambda(j)*effect.light_particle)*n(j)*physics::EV_TO_J;
                    s_em(p) += (effect.decay_constant*energy_em(j) + lambda(j)*effect.electromagnetic)*n(j)*physics::EV_TO_J;
                    s_hp(p) += (effect.decay_constant*energy_hp(j) + lambda(j)*effect.heavy_particle)*n(j)*physics::EV_TO_J;
                }
                const Eigen::RowVectorXd s_heat = s_lp + s_em + s_hp;

                StepUncertainty step_result;
                const double heat_lp = lambda.cwiseProduct(energy_lp).dot(n)*physics::EV_TO_J;
                const double heat_em = lambda.cwiseProduct(energy_em).dot(n)*physics::EV_TO_J;
                const double heat_hp = lambda.cwiseProduct(energy_hp).dot(n)*physics::EV_TO_J;
                const std::vector<double> var_activity = _block_variances(s_activity, setup, factors);
                const std::vector<double> var_heat = _block_variances(s_heat, setup, factors);
                step_result.activity = _estimate(lambda.dot(n), _sum(var_activity));
                step_result.heat = _estimate(heat_lp + heat_em + heat_hp, _sum(var_heat));
                step_result.heat_light_particle = _estimate(heat_lp, _sum(_block_variances(s_lp, setup, factors)));
                step_result.heat_electromagnetic = _estimate(heat_em, _sum(_block_variances(s_em, setup, factors)));
                step_result.heat_heavy_particle = _estimate(heat_hp, _sum(_block_variances(s_hp, setup, factors)));
                step_result.activity_budget = _budget(var_activity, setup, options.budget_size);
                step_result.heat_budget = _budget(var_heat, setup, options.budget_size);

                // the variance of each nuclide, block by block
                Eigen::VectorXd var_nuclides = Eigen::VectorXd::Zero(m);
                for(std::size_t b = 0; b < setup.blocks.size(); ++b){
                    const auto& block_params = setup.blocks[b].parameters;
                    Eigen::MatrixXd t = Eigen::MatrixXd::Zero(m, factors[b].cols());
                    for(std::size_t k = 0; k < block_params.size(); ++k){
                        t += dn_all.col(block_params[k])*factors[b].row(static_cast<Eigen::Index>(k));
                    }
                    var_nuclides += t.rowwise().squaredNorm();
                }
                for(int j = 0; j < m; ++j){
                    if(!(n(j) > options.threshold)){
                        continue;
                    }
                    step_result.nuclides[zai::get_name_from(data::ALL_ZAIS[setup.relevant[j]])] = _estimate(n(j), var_nuclides(j));
                }
                for(const auto& name: options.budget_nuclides){
                    const auto found = data::ZAI_MAP.find(zai::get_from_name(name));
                    if((found == data::ZAI_MAP.end()) || (position[found->second] < 0)){
                        step_result.nuclide_budgets[name] = {};
                        continue;
                    }
                    const Eigen::RowVectorXd s = dn_all.row(position[found->second]);
                    step_result.nuclide_budgets[name] = _budget(_block_variances(s, setup, factors), setup, options.budget_size);
                }
                result.steps.push_back(std::move(step_result));
            }
            return result;
        }

    }
}
