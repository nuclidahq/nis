#include <algorithm>
#include <cmath>
#include <numeric>

#include <Eigen/Core>
#include <Eigen/Sparse>

#include "nis/cram.hpp"
#include "nis/nuclides.hpp"
#include "nis/physics.hpp"
#include "nis/solver.hpp"
#include "nis/zai.hpp"
#include "nis/io/helpers.hpp"

#include "nis/uncertainty/parallel.hpp"
#include "nis/uncertainty/setup.hpp"

// First order uncertainty propagation with the exact derivatives of the CRAM48 solution.
//
// CRAM48 in the incomplete partial fraction form (as core::cram48::solve) is
//     n_0 = alpha_0*n,   n_i = n_{i-1} + 2 Re(alpha_i (A - theta_i I)^-1 n_{i-1}),   i = 1..24
// with A = M^T dt. Its derivative for a change dA of the matrix is
//     dn_0 = alpha_0*dn, dn_i = dn_{i-1} + 2 Re(alpha_i (A - theta_i I)^-1 (dn_{i-1} - dA x_i))
// where x_i = (A - theta_i I)^-1 n_{i-1} is a vector of the nominal solve. So each parameter needs one
// back-substitution for each pole with the LU factorisation of the nominal solve (core::cram48::solve_visiting):
// no new factorisation. This is the derivative of the rational approximation that NIS uses, so it is the derivative
// of the NIS result, to the accuracy of CRAM48. The steps are done one after the other, with the derivative of the
// result of each step as the start of the next.

namespace nis {
    namespace uncertainty {

        namespace {

            using Complex = core::cram48::Coeff_t;

            // an entry of the derivative of A = M^T*dt: (row = daughter, column = parent) in the reduced indices
            struct Entry {
                int daughter;
                int parent;
                double value;
            };

            std::vector<Entry> _reduce(const detail::Triplets& triplets, const std::vector<int>& position){
                std::vector<Entry> entries;
                entries.reserve(triplets.size());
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

            // rhs(daughter) -= factor * sum(value * x(parent))
            template<typename Rhs>
            void _subtract(Rhs&& rhs, const std::vector<Entry>& entries, double factor, const Eigen::VectorXcd& x){
                for(const auto& e: entries){
                    rhs(e.daughter) -= e.value*factor*x(e.parent);
                }
            }

            struct ReducedParameter {
                std::vector<Entry> decay;
                std::vector<Entry> reaction;
                int yield_set = -1;
                double yield_coefficient = 0.0;
                // the reduced index of the nuclide of the decay energy change, -1 for none
                int index = -1;
            };

            struct ReducedYieldSet {
                bool reaction = false;
                std::vector<Entry> production;
            };

            // The problem in the reduced indices: only the nuclides that atoms can get to.
            struct ReducedProblem {
                int size = 0;
                std::vector<int> position;
                Eigen::SparseMatrix<double> decay_mat;
                Eigen::SparseMatrix<double> reaction_mat;
                std::vector<ReducedParameter> parameters;
                std::vector<ReducedYieldSet> yield_sets;
                // the decay energy data
                Eigen::VectorXd lambda, light_particle, electromagnetic, heavy_particle;
                // the start inventory
                Eigen::VectorXd n0;
            };

            ReducedProblem _reduced_problem(const detail::Setup& setup, const core::BasicModel<double>& model){
                ReducedProblem problem;
                const int m = static_cast<int>(setup.relevant.size());
                problem.size = m;
                problem.position.assign(data::ZAI_SIZE, -1);
                for(int j = 0; j < m; ++j){
                    problem.position[setup.relevant[j]] = j;
                }
                problem.decay_mat = solver::submatrix<double>(setup.decay_mat, setup.relevant);
                problem.reaction_mat = setup.has_reactions ? solver::submatrix<double>(setup.reaction_mat, setup.relevant)
                                                           : Eigen::SparseMatrix<double>(m, m);
                for(const auto& parameter: setup.parameters){
                    const auto& effect = parameter.effect;
                    problem.parameters.push_back({_reduce(effect.decay, problem.position),
                                                  _reduce(effect.reaction, problem.position),
                                                  effect.yield_set, effect.yield_coefficient,
                                                  effect.index >= 0 ? problem.position[effect.index] : -1});
                }
                for(const auto& set: setup.yield_sets){
                    problem.yield_sets.push_back({set.reaction, _reduce(set.production, problem.position)});
                }
                const auto& energy = setup.energy_data;
                problem.lambda = energy.decay_constants(setup.relevant);
                problem.light_particle = energy.light_particle(setup.relevant);
                problem.electromagnetic = energy.electromagnetic(setup.relevant);
                problem.heavy_particle = energy.heavy_particle(setup.relevant);
                problem.n0 = io::helpers::vector_from_inventory<double>(model.nuclides)(setup.relevant);
                return problem;
            }

            // The buffers of one worker of the thread pool, used again for each part, so that the large matrices
            // are not made again for each part of each pole.
            struct WorkerBuffers{
                Eigen::MatrixXcd rhs;
                Eigen::MatrixXcd solution;
            };

            // One step: gives the nominal inventory at the end of the step, and changes dn (the derivative of the
            // inventory for each parameter, one column each) from the start to the end of the step.
            Eigen::VectorXd _solve_step(const ReducedProblem& problem, const Eigen::VectorXd& n, Eigen::MatrixXd& dn,
                                        double dt, double scale, detail::ThreadPool& pool,
                                        std::vector<WorkerBuffers>& buffers){
                const int m = problem.size;
                const int n_params = static_cast<int>(dn.cols());
                if(m == 0){
                    return n;
                }
                const Eigen::SparseMatrix<double> mat = (scale > 0.0)
                    ? Eigen::SparseMatrix<double>(problem.decay_mat + problem.reaction_mat*scale) : problem.decay_mat;
                const double reaction_dt = scale*dt;

                dn *= core::cram48::ALPHA_0;
                std::vector<Eigen::VectorXcd> yield_x(problem.yield_sets.size());
                const int threads = pool.size();
                const int chunk = std::max(1, std::min(32, (n_params + threads - 1)/threads));

                const auto derivatives = [&](int i, const core::cram48::LU& lu, const Eigen::VectorXcd& x){
                    const Complex alpha = core::cram48::ALPHA[i];
                    // the production of each yield set times x_i, the same for all the parameters of the set
                    for(std::size_t s = 0; s < problem.yield_sets.size(); ++s){
                        const auto& set = problem.yield_sets[s];
                        yield_x[s] = Eigen::VectorXcd::Zero(m);
                        _subtract(yield_x[s], set.production, -(set.reaction ? reaction_dt : dt), x);
                    }
                    pool.run(n_params, chunk, [&](int worker, int first, int last){
                        const int cols = last - first;
                        Eigen::MatrixXcd& rhs = buffers[worker].rhs;
                        Eigen::MatrixXcd& solution = buffers[worker].solution;
                        rhs = dn.middleCols(first, cols).cast<Complex>();
                        for(int c = 0; c < cols; ++c){
                            const ReducedParameter& p = problem.parameters[first + c];
                            auto column = rhs.col(c);
                            _subtract(column, p.decay, dt, x);
                            if(reaction_dt > 0.0){
                                _subtract(column, p.reaction, reaction_dt, x);
                            }
                            if(p.yield_set >= 0){
                                column -= p.yield_coefficient*yield_x[p.yield_set];
                            }
                        }
                        solution = lu.solve(rhs);
                        dn.middleCols(first, cols) += 2.0*(alpha*solution).real();
                    });
                };
                return core::cram48::solve_visiting<double>(mat, n, dt, derivatives);
            }

            // as io::helpers::clean_between_steps: only positive values, and no sink
            void _clean(const detail::Setup& setup, Eigen::VectorXd& n, Eigen::MatrixXd& dn){
                for(int j = 0; j < static_cast<int>(n.size()); ++j){
                    if((setup.relevant[j] >= data::MAX_SIZE) || !(n(j) > 0.0)){
                        n(j) = 0.0;
                        dn.row(j).setZero();
                    }
                }
            }

            // the variance of each block, for the sensitivities s (one for each parameter)
            std::vector<double> _block_variances(const Eigen::RowVectorXd& s, const detail::Setup& setup){
                std::vector<double> variances(setup.blocks.size(), 0.0);
                for(std::size_t b = 0; b < setup.blocks.size(); ++b){
                    const auto& block = setup.blocks[b];
                    variances[b] = (s(block.parameters)*block.factor).squaredNorm();
                }
                return variances;
            }

            double _total(const std::vector<double>& values){
                return std::accumulate(values.begin(), values.end(), 0.0);
            }

            std::vector<Contribution> _budget(const std::vector<double>& variances, const detail::Setup& setup, int size){
                const double total = _total(variances);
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

            // The results of a step from the inventory n and its derivatives dn (the sandwich rule s C s^T, block by
            // block, with C = L L^T).
            StepUncertainty _step_result(const detail::Setup& setup, const ReducedProblem& problem,
                                         const Eigen::VectorXd& n, const Eigen::MatrixXd& dn, const Options& options){
                const int m = problem.size;
                const double to_watt = physics::EV_TO_J;
                const Eigen::VectorXd& lambda = problem.lambda;
                const Eigen::VectorXd heat_lp = lambda.cwiseProduct(problem.light_particle)*to_watt;
                const Eigen::VectorXd heat_em = lambda.cwiseProduct(problem.electromagnetic)*to_watt;
                const Eigen::VectorXd heat_hp = lambda.cwiseProduct(problem.heavy_particle)*to_watt;

                // the sensitivities of the activity and the decay heat: they change with the inventory, and with the
                // decay constants and the energies
                Eigen::RowVectorXd s_activity = lambda.transpose()*dn;
                Eigen::RowVectorXd s_lp = heat_lp.transpose()*dn;
                Eigen::RowVectorXd s_em = heat_em.transpose()*dn;
                Eigen::RowVectorXd s_hp = heat_hp.transpose()*dn;
                for(int p = 0; p < static_cast<int>(problem.parameters.size()); ++p){
                    const int j = problem.parameters[p].index;
                    if(j < 0){
                        continue;
                    }
                    const auto& effect = setup.parameters[p].effect;
                    const double d_lambda = effect.decay_constant*n(j);
                    s_activity(p) += d_lambda;
                    s_lp(p) += (d_lambda*problem.light_particle(j) + lambda(j)*effect.light_particle*n(j))*to_watt;
                    s_em(p) += (d_lambda*problem.electromagnetic(j) + lambda(j)*effect.electromagnetic*n(j))*to_watt;
                    s_hp(p) += (d_lambda*problem.heavy_particle(j) + lambda(j)*effect.heavy_particle*n(j))*to_watt;
                }
                const Eigen::RowVectorXd s_heat = s_lp + s_em + s_hp;

                StepUncertainty step;
                const std::vector<double> var_activity = _block_variances(s_activity, setup);
                const std::vector<double> var_heat = _block_variances(s_heat, setup);
                step.activity = _estimate(lambda.dot(n), _total(var_activity));
                step.heat = _estimate((heat_lp + heat_em + heat_hp).dot(n), _total(var_heat));
                step.heat_light_particle = _estimate(heat_lp.dot(n), _total(_block_variances(s_lp, setup)));
                step.heat_electromagnetic = _estimate(heat_em.dot(n), _total(_block_variances(s_em, setup)));
                step.heat_heavy_particle = _estimate(heat_hp.dot(n), _total(_block_variances(s_hp, setup)));
                step.activity_budget = _budget(var_activity, setup, options.budget_size);
                step.heat_budget = _budget(var_heat, setup, options.budget_size);

                // the variance of each nuclide, block by block
                Eigen::VectorXd var_nuclides = Eigen::VectorXd::Zero(m);
                for(const auto& block: setup.blocks){
                    var_nuclides += (dn(Eigen::placeholders::all, block.parameters)*block.factor).rowwise().squaredNorm();
                }
                for(int j = 0; j < m; ++j){
                    // as core::filter_nuclides: the nuclides of the inventory (above zero) at or above the threshold
                    if((n(j) > 0.0) && (n(j) >= options.threshold)){
                        step.nuclides[zai::get_name_from(data::ALL_ZAIS[setup.relevant[j]])] = _estimate(n(j), var_nuclides(j));
                    }
                }
                for(const auto& name: options.budget_nuclides){
                    const auto found = data::ZAI_MAP.find(zai::get_from_name(name));
                    const int j = (found == data::ZAI_MAP.end()) ? -1 : problem.position[found->second];
                    step.nuclide_budgets[name] = (j < 0) ? std::vector<Contribution>{}
                        : _budget(_block_variances(dn.row(j), setup), setup, options.budget_size);
                }
                return step;
            }
        }

        UncertaintyResult propagate_linear(const core::BasicModel<double>& model,
                                           const NuclearData& nuclear_data,
                                           const Options& options){
            const detail::Setup setup = detail::make_setup(model, nuclear_data, options);
            const ReducedProblem problem = _reduced_problem(setup, model);
            // the threads are made one time for all the steps and poles
            const int n_params = static_cast<int>(setup.parameters.size());
            detail::ThreadPool pool(std::max(1, std::min(detail::number_of_threads(options.threads), n_params)));
            std::vector<WorkerBuffers> buffers(pool.size());

            UncertaintyResult result;
            result.method = "linear";
            result.parameters = detail::parameter_infos(setup);
            result.warnings = setup.warnings;

            Eigen::VectorXd n = problem.n0;
            Eigen::MatrixXd dn = Eigen::MatrixXd::Zero(problem.size, static_cast<Eigen::Index>(setup.parameters.size()));
            for(const auto& step: solver::time_steps(model)){
                const double scale = setup.has_reactions ? solver::flux_scale(step, setup.spectrum_total) : 0.0;
                n = _solve_step(problem, n, dn, step.dt, scale, pool, buffers);
                _clean(setup, n, dn);
                result.steps.push_back(_step_result(setup, problem, n, dn, options));
            }
            return result;
        }

    }
}
