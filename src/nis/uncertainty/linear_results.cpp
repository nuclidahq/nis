// The results of a step of the linear method from the sensitivities (see linear_detail.hpp).

#include "nis/uncertainty/linear_detail.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

#include "nis/nuclides.hpp"
#include "nis/physics.hpp"
#include "nis/zai.hpp"

namespace nis {
    namespace uncertainty {
        namespace detail {
            namespace linear {

                std::vector<double> block_variances(const Eigen::RowVectorXd& s, const std::vector<Block>& blocks){
                    std::vector<double> variances(blocks.size(), 0.0);
                    for(std::size_t b = 0; b < blocks.size(); ++b){
                        variances[b] = (s(blocks[b].parameters)*blocks[b].factor).squaredNorm();
                    }
                    return variances;
                }

                double total(const std::vector<double>& values){
                    return std::accumulate(values.begin(), values.end(), 0.0);
                }

                std::vector<Contribution> budget(const std::vector<double>& variances, const std::vector<Block>& blocks,
                                                 int size){
                    const double sum = total(variances);
                    std::vector<int> order(variances.size());
                    std::iota(order.begin(), order.end(), 0);
                    // stable, so that blocks with the same variance keep their order; NaNs sort last
                    std::stable_sort(order.begin(), order.end(), [&](int a, int b){
                        const double va = variances[a];
                        const double vb = variances[b];
                        if(std::isnan(va)){
                            return false;
                        }
                        if(std::isnan(vb)){
                            return true;
                        }
                        return va > vb;
                    });
                    std::vector<Contribution> contributions;
                    for(const int b: order){
                        if((static_cast<int>(contributions.size()) >= size) || !(variances[b] > 0.0)){
                            break;
                        }
                        const double fraction = (std::isfinite(sum) && (sum > 0.0)) ? variances[b]/sum : 0.0;
                        contributions.push_back({blocks[b].name, variances[b], fraction});
                    }
                    return contributions;
                }

                Estimate estimate(double value, double variance){
                    Estimate e;
                    e.value = value;
                    e.mean = value;
                    e.std = std::sqrt(std::max(variance, 0.0));
                    return e;
                }

                Weights weights(const ReducedProblem& problem){
                    const double to_watt = physics::EV_TO_J;
                    const Eigen::VectorXd& lambda = problem.lambda;
                    return {lambda, lambda.cwiseProduct(problem.light_particle)*to_watt,
                            lambda.cwiseProduct(problem.electromagnetic)*to_watt,
                            lambda.cwiseProduct(problem.heavy_particle)*to_watt};
                }

                std::map<std::string, int> budget_positions(const std::vector<int>& position,
                                                            const std::vector<std::string>& names){
                    std::map<std::string, int> positions;
                    for(const auto& name: names){
                        const auto found = data::ZAI_MAP.find(zai::get_from_name(name));
                        positions[name] = (found == data::ZAI_MAP.end()) ? -1 : position[found->second];
                    }
                    return positions;
                }

                void add_direct_effects(Sensitivities& s, const std::vector<Parameter>& parameters,
                                        const ReducedProblem& problem, const Eigen::VectorXd& n){
                    const double to_watt = physics::EV_TO_J;
                    for(int p = 0; p < static_cast<int>(problem.parameters.size()); ++p){
                        const int j = problem.parameters[p].index;
                        if(j < 0){
                            continue;
                        }
                        const auto& effect = parameters[p].effect;
                        const double lambda = problem.lambda(j);
                        const double d_lambda = effect.decay_constant*n(j);
                        s.activity(p) += d_lambda;
                        s.light_particle(p) += (d_lambda*problem.light_particle(j) + lambda*effect.light_particle*n(j))*to_watt;
                        s.electromagnetic(p) += (d_lambda*problem.electromagnetic(j) + lambda*effect.electromagnetic*n(j))*to_watt;
                        s.heavy_particle(p) += (d_lambda*problem.heavy_particle(j) + lambda*effect.heavy_particle*n(j))*to_watt;
                    }
                }

                void set_totals(StepUncertainty& step, const Sensitivities& s, const Weights& w, const Eigen::VectorXd& n,
                                const std::vector<Block>& blocks, int budget_size){
                    const Eigen::RowVectorXd s_heat = s.light_particle + s.electromagnetic + s.heavy_particle;
                    const std::vector<double> var_activity = block_variances(s.activity, blocks);
                    const std::vector<double> var_heat = block_variances(s_heat, blocks);
                    step.activity = estimate(w.activity.dot(n), total(var_activity));
                    step.heat = estimate((w.light_particle + w.electromagnetic + w.heavy_particle).dot(n), total(var_heat));
                    step.heat_light_particle = estimate(w.light_particle.dot(n), total(block_variances(s.light_particle, blocks)));
                    step.heat_electromagnetic = estimate(w.electromagnetic.dot(n), total(block_variances(s.electromagnetic, blocks)));
                    step.heat_heavy_particle = estimate(w.heavy_particle.dot(n), total(block_variances(s.heavy_particle, blocks)));
                    step.activity_budget = budget(var_activity, blocks, budget_size);
                    step.heat_budget = budget(var_heat, blocks, budget_size);
                }

                std::map<std::string, Estimate> nuclide_estimates(const Eigen::VectorXd& n,
                                                                  const std::optional<Eigen::VectorXd>& var_nuclides,
                                                                  const std::vector<int>& relevant, double threshold){
                    std::map<std::string, Estimate> nuclides;
                    for(int j = 0; j < static_cast<int>(n.size()); ++j){
                        // as core::filter_nuclides: the nuclides of the inventory (above zero) at or above the threshold
                        if((n(j) > 0.0) && (n(j) >= threshold)){
                            Estimate e = estimate(n(j), var_nuclides.has_value() ? (*var_nuclides)(j) : 0.0);
                            if(!var_nuclides.has_value()){
                                e.std = std::numeric_limits<double>::quiet_NaN();
                            }
                            nuclides[zai::get_name_from(data::ALL_ZAIS[relevant[j]])] = e;
                        }
                    }
                    return nuclides;
                }

                std::map<std::string, std::vector<Contribution>> nuclide_budgets(
                    const Sensitivities& s, const std::map<std::string, int>& positions, const std::vector<Block>& blocks,
                    int budget_size){
                    std::map<std::string, std::vector<Contribution>> budgets;
                    for(const auto& [name, j]: positions){
                        budgets[name] = (j < 0) ? std::vector<Contribution>()
                                                : budget(block_variances(s.nuclides.at(j), blocks), blocks, budget_size);
                    }
                    return budgets;
                }

                void set_budget_nuclide_std(std::map<std::string, Estimate>& nuclides, const Sensitivities& s,
                                            const std::map<std::string, int>& positions, const std::vector<int>& relevant,
                                            const std::vector<Block>& blocks){
                    for(const auto& [name, j]: positions){
                        if(j < 0){
                            continue;
                        }
                        const auto found = nuclides.find(zai::get_name_from(data::ALL_ZAIS[relevant[j]]));
                        if(found != nuclides.end()){
                            found->second.std = std::sqrt(std::max(total(block_variances(s.nuclides.at(j), blocks)), 0.0));
                        }
                    }
                }

                StepUncertainty step_result(const Setup& setup, const ReducedProblem& problem, const Eigen::VectorXd& n,
                                            Sensitivities s, const std::optional<Eigen::VectorXd>& var_nuclides,
                                            const Weights& w, const std::map<std::string, int>& positions,
                                            const Options& options){
                    add_direct_effects(s, setup.parameters, problem, n);
                    StepUncertainty step;
                    set_totals(step, s, w, n, setup.blocks, options.budget_size);
                    step.nuclides = nuclide_estimates(n, var_nuclides, setup.relevant, options.threshold);
                    step.nuclide_budgets = nuclide_budgets(s, positions, setup.blocks, options.budget_size);
                    if(!var_nuclides.has_value()){
                        set_budget_nuclide_std(step.nuclides, s, positions, setup.relevant, setup.blocks);
                    }
                    return step;
                }

                StepUncertainty step_result(const Setup& setup, const ReducedProblem& problem, const Eigen::VectorXd& n,
                                            Sensitivities s, const std::optional<Eigen::VectorXd>& var_nuclides,
                                            const Options& options){
                    return step_result(setup, problem, n, std::move(s), var_nuclides, weights(problem),
                                       budget_positions(problem.position, options.budget_nuclides), options);
                }
            }
        }
    }
}
