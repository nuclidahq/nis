// The forward derivatives of the linear method (see linear_detail.hpp and linear.cpp).

#include "nis/uncertainty/linear_detail.hpp"

#include <algorithm>

#include "nis/solver.hpp"

namespace nis {
    namespace uncertainty {
        namespace detail {
            namespace linear {

                Sensitivities forward_sensitivities(const Weights& w, const Eigen::MatrixXd& dn,
                                                    const std::map<std::string, int>& positions){
                    Sensitivities s{w.activity.transpose()*dn, w.light_particle.transpose()*dn,
                                    w.electromagnetic.transpose()*dn, w.heavy_particle.transpose()*dn, {}};
                    for(const auto& [name, j]: positions){
                        if(j >= 0){
                            s.nuclides[j] = dn.row(j);
                        }
                    }
                    return s;
                }

                Eigen::VectorXd nuclide_variances(const Eigen::MatrixXd& dn, const std::vector<Block>& blocks){
                    Eigen::VectorXd variances = Eigen::VectorXd::Zero(dn.rows());
                    for(const auto& block: blocks){
                        variances += (dn(Eigen::placeholders::all, block.parameters)*block.factor).rowwise().squaredNorm();
                    }
                    return variances;
                }

                std::vector<Eigen::VectorXcd> yield_changes(const ReducedProblem& problem, const Eigen::VectorXcd& x,
                                                            double dt, double reaction_dt){
                    std::vector<Eigen::VectorXcd> changes;
                    changes.reserve(problem.yield_sets.size());
                    for(const auto& set: problem.yield_sets){
                        Eigen::VectorXcd change = Eigen::VectorXcd::Zero(problem.size);
                        const double factor = set.reaction ? reaction_dt : dt;
                        // a set of a reaction has no change in a cooling step
                        if(factor != 0.0){
                            subtract_entries(change, set.production, -factor, x);
                        }
                        changes.push_back(std::move(change));
                    }
                    return changes;
                }

                void subtract_parameter_change(Eigen::Ref<Eigen::VectorXcd> rhs, const ReducedParameter& parameter,
                                               double dt, double reaction_dt, const Eigen::VectorXcd& x,
                                               const std::vector<Eigen::VectorXcd>& yield_x){
                    subtract_entries(rhs, parameter.decay, dt, x);
                    if(reaction_dt > 0.0){
                        subtract_entries(rhs, parameter.reaction, reaction_dt, x);
                    }
                    if(parameter.yield_set >= 0){
                        rhs -= parameter.yield_coefficient*yield_x[parameter.yield_set];
                    }
                }

                Eigen::VectorXd forward_step(const ReducedProblem& problem, const Eigen::VectorXd& n, Eigen::MatrixXd& dn,
                                             double dt, double scale, ThreadPool& pool,
                                             std::vector<WorkerBuffers>& buffers){
                    if(problem.size == 0){
                        return n;
                    }
                    const int n_params = static_cast<int>(dn.cols());
                    const double reaction_dt = scale*dt;
                    const int threads = pool.size();
                    const int chunk = std::max(1, std::min(32, (n_params + threads - 1)/threads));

                    dn *= core::cram48::ALPHA_0;
                    // dn_i = dn_{i-1} + 2 Re(alpha_i (A - theta_i I)^-1 (dn_{i-1} - dA x_i)) for each pole i
                    const auto pole = [&](int i, const core::cram48::LU& lu, const Eigen::VectorXcd& x){
                        const Complex alpha = core::cram48::ALPHA[i];
                        const std::vector<Eigen::VectorXcd> yield_x = yield_changes(problem, x, dt, reaction_dt);
                        pool.run(n_params, chunk, [&](int worker, int first, int last){
                            const int cols = last - first;
                            Eigen::MatrixXcd& rhs = buffers[worker].rhs;
                            Eigen::MatrixXcd& solution = buffers[worker].solution;
                            rhs = dn.middleCols(first, cols).cast<Complex>();
                            for(int c = 0; c < cols; ++c){
                                subtract_parameter_change(rhs.col(c), problem.parameters[first + c], dt, reaction_dt,
                                                          x, yield_x);
                            }
                            solution = lu.solve(rhs);
                            dn.middleCols(first, cols) += 2.0*(alpha*solution).real();
                        });
                    };
                    return core::cram48::solve_visiting<double>(step_matrix(problem, scale), n, dt, pole);
                }

                UncertaintyResult forward(const Setup& setup, const ReducedProblem& problem,
                                          const core::BasicModel<double>& model, const Options& options){
                    // the threads are made one time for all the steps and poles
                    const int n_params = static_cast<int>(setup.parameters.size());
                    ThreadPool pool(std::max(1, std::min(number_of_threads(options.threads), n_params)));
                    std::vector<WorkerBuffers> buffers(pool.size());
                    const Weights w = weights(problem);
                    const auto positions = budget_positions(problem.position, options.budget_nuclides);
                    UncertaintyResult result;
                    Eigen::VectorXd n = problem.n0;
                    Eigen::MatrixXd dn = Eigen::MatrixXd::Zero(problem.size, n_params);
                    for(const auto& step: solver::time_steps(model)){
                        const double scale = setup.has_reactions ? solver::flux_scale(step, setup.spectrum_total) : 0.0;
                        n = forward_step(problem, n, dn, step.dt, scale, pool, buffers);
                        clear_indices(cleaned_indices(setup.relevant, n), n, &dn);
                        result.steps.push_back(step_result(setup, problem, n, forward_sensitivities(w, dn, positions),
                                                           nuclide_variances(dn, setup.blocks), options, w, positions));
                    }
                    return result;
                }
            }
        }
    }
}
