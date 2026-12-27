// The adjoint derivatives of the linear method (see linear_detail.hpp and linear.cpp).

#include "nis/uncertainty/linear_detail.hpp"

#include <algorithm>

#include "nis/solver.hpp"

namespace nis {
    namespace uncertainty {
        namespace detail {
            namespace linear {

                AdjointHistory adjoint_history(const Setup& setup, const ReducedProblem& problem,
                                               const core::BasicModel<double>& model){
                    AdjointHistory history;
                    Eigen::VectorXd n = problem.n0;
                    for(const auto& time_step: solver::time_steps(model)){
                        const double scale = setup.has_reactions ? solver::flux_scale(time_step, setup.spectrum_total) : 0.0;
                        AdjointStep step;
                        step.dt = time_step.dt;
                        step.reaction_dt = scale*time_step.dt;
                        if(problem.size > 0){
                            step.factors = std::make_unique<const core::cram48::detail::PoleFactors>(
                                step_matrix(problem, scale), time_step.dt);
                            n = core::cram48::detail::forward<double>(*step.factors, n, step.y);
                        }
                        step.cleaned = cleaned_indices(setup.relevant, n);
                        clear_indices(step.cleaned, n);
                        history.steps.push_back(std::move(step));
                        history.inventories.push_back(n);
                    }
                    return history;
                }

                double entry_gradient(const std::vector<Entry>& entries, double factor, const PoleVectors& alpha_z,
                                      const PoleVectors& y){
                    Complex sum(0.0, 0.0);
                    for(const auto& e: entries){
                        sum += e.value*alpha_z.row(e.daughter).cwiseProduct(y.row(e.parent)).sum();
                    }
                    return -2.0*factor*sum.real();
                }

                void add_step_gradient(Eigen::RowVectorXd& s, const ReducedProblem& problem, const AdjointStep& step,
                                       const PoleVectors& alpha_z){
                    // the change of A for a parameter: value*dt for each entry (forward_step subtracts dA x from the
                    // right side), and yield_coefficient times the production of its yield set
                    std::vector<double> yield_gradient(problem.yield_sets.size());
                    for(std::size_t set = 0; set < problem.yield_sets.size(); ++set){
                        const auto& yield_set = problem.yield_sets[set];
                        const double factor = yield_set.reaction ? step.reaction_dt : step.dt;
                        // a set of a reaction has no gradient in a cooling step
                        yield_gradient[set] = (factor != 0.0) ? entry_gradient(yield_set.production, factor, alpha_z, step.y)
                                                              : 0.0;
                    }
                    for(int p = 0; p < static_cast<int>(problem.parameters.size()); ++p){
                        const ReducedParameter& parameter = problem.parameters[p];
                        double g = entry_gradient(parameter.decay, step.dt, alpha_z, step.y);
                        if(step.reaction_dt > 0.0){
                            g += entry_gradient(parameter.reaction, step.reaction_dt, alpha_z, step.y);
                        }
                        if(parameter.yield_set >= 0){
                            g += parameter.yield_coefficient*yield_gradient[parameter.yield_set];
                        }
                        s(p) += g;
                    }
                }

                Eigen::RowVectorXd adjoint_sensitivity(const ReducedProblem& problem, const std::vector<AdjointStep>& steps,
                                                       int last, Eigen::VectorXd w){
                    Eigen::RowVectorXd s = Eigen::RowVectorXd::Zero(static_cast<int>(problem.parameters.size()));
                    if((problem.size == 0) || problem.parameters.empty()){
                        return s;
                    }
                    PoleVectors alpha_z;
                    for(int k = last; k >= 0; --k){
                        const AdjointStep& step = steps[k];
                        for(const int j: step.cleaned){
                            w(j) = 0.0;
                        }
                        if(w.isZero(0.0)){
                            break;
                        }
                        w = core::cram48::detail::backward<double>(*step.factors, w, alpha_z);
                        add_step_gradient(s, problem, step, alpha_z);
                    }
                    return s;
                }

                Sensitivities adjoint_sensitivities(const ReducedProblem& problem, const std::vector<AdjointStep>& steps,
                                                    int last, const Weights& w, const std::map<std::string, int>& positions){
                    Sensitivities s{adjoint_sensitivity(problem, steps, last, w.activity),
                                    adjoint_sensitivity(problem, steps, last, w.light_particle),
                                    adjoint_sensitivity(problem, steps, last, w.electromagnetic),
                                    adjoint_sensitivity(problem, steps, last, w.heavy_particle), {}};
                    for(const auto& [name, j]: positions){
                        // two names of one nuclide (i.e. Co58 and Co58g) have one position: one solve
                        if((j >= 0) && (s.nuclides.count(j) == 0)){
                            s.nuclides[j] = adjoint_sensitivity(problem, steps, last, Eigen::VectorXd::Unit(problem.size, j));
                        }
                    }
                    return s;
                }

                UncertaintyResult adjoint(const Setup& setup, const ReducedProblem& problem,
                                          const core::BasicModel<double>& model, const Options& options){
                    const AdjointHistory history = adjoint_history(setup, problem, model);
                    const Weights w = weights(problem);
                    const auto positions = budget_positions(problem.position, options.budget_nuclides);
                    // the results of the steps are independent, so the threads share them. Step k solves back
                    // through k + 1 steps, so the last step starts first: the threads then end at about the same time.
                    const int n_steps = static_cast<int>(history.steps.size());
                    UncertaintyResult result;
                    result.steps.resize(n_steps);
                    ThreadPool pool(std::max(1, std::min(number_of_threads(options.threads), n_steps)));
                    pool.run(n_steps, 1, [&](int, int first, int last){
                        for(int i = first; i < last; ++i){
                            const int k = n_steps - 1 - i;
                            result.steps[k] = step_result(setup, problem, history.inventories[k],
                                                          adjoint_sensitivities(problem, history.steps, k, w, positions),
                                                          std::nullopt, options, w, positions);
                        }
                    });
                    return result;
                }
            }
        }
    }
}
