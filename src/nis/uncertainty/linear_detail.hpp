#ifndef NIS_UNCERTAINTY_LINEAR_DETAIL_HPP
#define NIS_UNCERTAINTY_LINEAR_DETAIL_HPP

// The parts of the linear method (propagate_linear), each with one job, so that each can be tested. Not part of
// the public API. See linear.cpp for the method.
//
// linear_problem.cpp: the problem in the reduced indices (only the nuclides that atoms can get to)
// linear_results.cpp: the sandwich rule, the budgets and the results of a step from the sensitivities
// linear_forward.cpp: the forward derivatives (one solve for each parameter)
// linear_adjoint.cpp: the adjoint derivatives (one solve for each result)
// linear.cpp:         propagate_linear

#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Sparse>

#include "nis/cram.hpp"
#include "nis/cram_adjoint.hpp"
#include "nis/model.hpp"
#include "nis/uncertainty/parallel.hpp"
#include "nis/uncertainty/setup.hpp"
#include "nis/uncertainty/uncertainty.hpp"

namespace nis {
    namespace uncertainty {
        namespace detail {
            namespace linear {

                using Complex = core::cram48::Coeff_t;
                using PoleVectors = core::cram48::detail::PoleVectors;

                // ---- the problem in the reduced indices (linear_problem.cpp) ----

                // an entry of the derivative of A = M^T*dt: (row = daughter, column = parent) in the reduced indices
                struct Entry {
                    int daughter;
                    int parent;
                    double value;
                };

                // the reduced index of each of the `size` nuclide indices: j for relevant[j], -1 for the others
                std::vector<int> reduced_positions(const std::vector<int>& relevant, int size);

                // the (parent, daughter) triplets as entries in the reduced indices; the triplets of a nuclide that
                // is not in the reduced indices are left out
                std::vector<Entry> reduce_entries(const Triplets& triplets, const std::vector<int>& position);

                // rhs(daughter) -= factor*value*x(parent) for each entry
                void subtract_entries(Eigen::Ref<Eigen::VectorXcd> rhs, const std::vector<Entry>& entries, double factor,
                                      const Eigen::VectorXcd& x);

                struct ReducedParameter {
                    std::vector<Entry> decay;
                    std::vector<Entry> reaction;
                    int yield_set = -1;
                    double yield_coefficient = 0.0;
                    // the reduced index of the nuclide of the decay energy change, -1 for none
                    int index = -1;
                };

                // the Effect of a parameter in the reduced indices
                ReducedParameter reduce_parameter(const Effect& effect, const std::vector<int>& position);

                struct ReducedYieldSet {
                    bool reaction = false;
                    std::vector<Entry> production;
                };

                // a yield set in the reduced indices
                ReducedYieldSet reduce_yield_set(const YieldSet& set, const std::vector<int>& position);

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

                // the setup and the start inventory of the model in the reduced indices
                ReducedProblem reduced_problem(const Setup& setup, const core::BasicModel<double>& model);

                // the matrix of a step: decay_mat + scale*reaction_mat (decay_mat for scale 0, a cooling step)
                Eigen::SparseMatrix<double> step_matrix(const ReducedProblem& problem, double scale);

                // the reduced indices that the clean between the steps sets to 0 (as io::helpers::clean_between_steps):
                // the atoms are not positive, or it is the sink
                std::vector<int> cleaned_indices(const std::vector<int>& relevant, const Eigen::VectorXd& n);

                // sets n(j) to 0 for each index, and the row j of dn if dn is given
                void clear_indices(const std::vector<int>& indices, Eigen::VectorXd& n, Eigen::MatrixXd* dn = nullptr);

                // ---- the results of a step (linear_results.cpp) ----

                // the variance s C s^T of each block, C = L L^T with L = block.factor, for the sensitivities s (one
                // for each parameter)
                std::vector<double> block_variances(const Eigen::RowVectorXd& s, const std::vector<Block>& blocks);

                double total(const std::vector<double>& values);

                // the blocks with a variance above 0, the largest first, at most size
                std::vector<Contribution> budget(const std::vector<double>& variances, const std::vector<Block>& blocks,
                                                 int size);

                // value, mean = value, std = sqrt(variance) (0 for a negative variance from rounding)
                Estimate estimate(double value, double variance);

                // the weights of the totals: w . n is the activity, or a part of the decay heat
                struct Weights {
                    Eigen::VectorXd activity, light_particle, electromagnetic, heavy_particle;
                };

                Weights weights(const ReducedProblem& problem);

                // the reduced index of each nuclide name, -1 if atoms can not get to it (or it is not a nuclide)
                std::map<std::string, int> budget_positions(const std::vector<int>& position,
                                                            const std::vector<std::string>& names);

                // The sensitivities of the results of a step to the parameters (one value for each parameter)
                struct Sensitivities {
                    Eigen::RowVectorXd activity, light_particle, electromagnetic, heavy_particle;
                    // the budget nuclides, by the reduced index
                    std::map<int, Eigen::RowVectorXd> nuclides;
                };

                // adds the direct change of the decay constants and of the decay energies at the inventory n to the
                // sensitivities of the totals (the change through the inventory is already in s)
                void add_direct_effects(Sensitivities& s, const std::vector<Parameter>& parameters,
                                        const ReducedProblem& problem, const Eigen::VectorXd& n);

                // the activity, the decay heat and its parts with their std, and the budgets of the activity and
                // of the decay heat
                void set_totals(StepUncertainty& step, const Sensitivities& s, const Weights& w, const Eigen::VectorXd& n,
                                const std::vector<Block>& blocks, int budget_size);

                // the nuclides (atoms above zero, at or above the threshold) by name, with the std from var_nuclides,
                // or not a number with no var_nuclides
                std::map<std::string, Estimate> nuclide_estimates(const Eigen::VectorXd& n,
                                                                  const std::optional<Eigen::VectorXd>& var_nuclides,
                                                                  const std::vector<int>& relevant, double threshold);

                // the budget of each budget nuclide (empty if atoms can not get to it)
                std::map<std::string, std::vector<Contribution>> nuclide_budgets(
                    const Sensitivities& s, const std::map<std::string, int>& positions, const std::vector<Block>& blocks,
                    int budget_size);

                // the std of each budget nuclide that is in nuclides, from its sensitivities (the adjoint has no
                // var_nuclides)
                void set_budget_nuclide_std(std::map<std::string, Estimate>& nuclides, const Sensitivities& s,
                                            const std::map<std::string, int>& positions, const std::vector<int>& relevant,
                                            const std::vector<Block>& blocks);

                // The results of a step from the inventory n and the sensitivities through the inventory. var_nuclides
                // is the variance of each nuclide, none for the adjoint. w and positions are weights(problem) and the
                // budget_positions of the budget nuclides, which are the same for all the steps.
                StepUncertainty step_result(const Setup& setup, const ReducedProblem& problem, const Eigen::VectorXd& n,
                                            Sensitivities s, const std::optional<Eigen::VectorXd>& var_nuclides,
                                            const Options& options, const Weights& w,
                                            const std::map<std::string, int>& positions);

                // the same, with w and positions from problem and options
                StepUncertainty step_result(const Setup& setup, const ReducedProblem& problem, const Eigen::VectorXd& n,
                                            Sensitivities s, const std::optional<Eigen::VectorXd>& var_nuclides,
                                            const Options& options);

                // ---- the forward derivatives (linear_forward.cpp) ----

                // the sensitivities of the totals and of the budget nuclides from the derivatives dn of the inventory
                Sensitivities forward_sensitivities(const Weights& w, const Eigen::MatrixXd& dn,
                                                    const std::map<std::string, int>& positions);

                // the variance of each nuclide from dn, block by block
                Eigen::VectorXd nuclide_variances(const Eigen::MatrixXd& dn, const std::vector<Block>& blocks);

                // +dt*production*x for each yield set (dt is reaction_dt for a set of the reactions): the change of
                // the right side for a yield coefficient of 1, the same for all the parameters of the set
                std::vector<Eigen::VectorXcd> yield_changes(const ReducedProblem& problem, const Eigen::VectorXcd& x,
                                                            double dt, double reaction_dt);

                // rhs -= dA x for the parameter, with yield_x from yield_changes
                void subtract_parameter_change(Eigen::Ref<Eigen::VectorXcd> rhs, const ReducedParameter& parameter,
                                               double dt, double reaction_dt, const Eigen::VectorXcd& x,
                                               const std::vector<Eigen::VectorXcd>& yield_x);

                // The buffers of one worker of the thread pool, used again for each part, so that the large matrices
                // are not made again for each part of each pole.
                struct WorkerBuffers {
                    Eigen::MatrixXcd rhs;
                    Eigen::MatrixXcd solution;
                };

                // One step: gives the inventory at the end of the step from n, and changes dn (the derivative of the
                // inventory for each parameter, one column each) from the start to the end of the step. scale is the
                // flux scale of the reactions. buffers has one item for each worker of the pool.
                Eigen::VectorXd forward_step(const ReducedProblem& problem, const Eigen::VectorXd& n, Eigen::MatrixXd& dn,
                                             double dt, double scale, ThreadPool& pool,
                                             std::vector<WorkerBuffers>& buffers);

                // all the steps of the model with the forward derivatives
                UncertaintyResult forward(const Setup& setup, const ReducedProblem& problem,
                                          const core::BasicModel<double>& model, const Options& options);

                // ---- the adjoint derivatives (linear_adjoint.cpp) ----

                // one step of the adjoint method: the forward solve keeps the LU factors and the y_k of each pole
                struct AdjointStep {
                    std::unique_ptr<const core::cram48::detail::PoleFactors> factors;
                    PoleVectors y;
                    double dt = 0.0;
                    double reaction_dt = 0.0;
                    // the nuclides that the clean after the step sets to 0
                    std::vector<int> cleaned;
                };

                // the forward pass of all the steps: the steps to go back through, and the inventory after each
                struct AdjointHistory {
                    std::vector<AdjointStep> steps;
                    std::vector<Eigen::VectorXd> inventories;
                };

                AdjointHistory adjoint_history(const Setup& setup, const ReducedProblem& problem,
                                               const core::BasicModel<double>& model);

                // -2 Re(sum_k alpha_k z_k(daughter) y_k(parent)) times value times factor, summed over the entries
                double entry_gradient(const std::vector<Entry>& entries, double factor, const PoleVectors& alpha_z,
                                      const PoleVectors& y);

                // adds the gradient of the result to each parameter for one step, from the adjoint alpha_z of the step
                void add_step_gradient(Eigen::RowVectorXd& s, const ReducedProblem& problem, const AdjointStep& step,
                                       const PoleVectors& alpha_z);

                // The sensitivity of w . n(t_last) to each parameter, back through the steps 0..last
                Eigen::RowVectorXd adjoint_sensitivity(const ReducedProblem& problem, const std::vector<AdjointStep>& steps,
                                                       int last, Eigen::VectorXd w);

                // the sensitivities of the totals and of the budget nuclides at the end of the step last
                Sensitivities adjoint_sensitivities(const ReducedProblem& problem, const std::vector<AdjointStep>& steps,
                                                    int last, const Weights& w, const std::map<std::string, int>& positions);

                // all the steps of the model with the adjoint derivatives
                UncertaintyResult adjoint(const Setup& setup, const ReducedProblem& problem,
                                          const core::BasicModel<double>& model, const Options& options);

                // ---- propagate_linear (linear.cpp) ----

                // throws std::invalid_argument if derivatives is not forward or adjoint
                void check_derivatives(const std::string& derivatives);
            }
        }
    }
}

#endif // NIS_UNCERTAINTY_LINEAR_DETAIL_HPP
