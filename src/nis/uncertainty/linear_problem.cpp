// The problem of the linear method in the reduced indices (see linear_detail.hpp).

#include "nis/uncertainty/linear_detail.hpp"

#include "nis/nuclides.hpp"
#include "nis/solver.hpp"
#include "nis/io/helpers.hpp"

namespace nis {
    namespace uncertainty {
        namespace detail {
            namespace linear {

                std::vector<int> reduced_positions(const std::vector<int>& relevant, int size){
                    std::vector<int> position(size, -1);
                    for(int j = 0; j < static_cast<int>(relevant.size()); ++j){
                        position.at(relevant[j]) = j;
                    }
                    return position;
                }

                std::vector<Entry> reduce_entries(const Triplets& triplets, const std::vector<int>& position){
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

                void subtract_entries(Eigen::Ref<Eigen::VectorXcd> rhs, const std::vector<Entry>& entries, double factor,
                                      const Eigen::VectorXcd& x){
                    for(const auto& e: entries){
                        rhs(e.daughter) -= e.value*factor*x(e.parent);
                    }
                }

                ReducedParameter reduce_parameter(const Effect& effect, const std::vector<int>& position){
                    return {reduce_entries(effect.decay, position), reduce_entries(effect.reaction, position),
                            effect.yield_set, effect.yield_coefficient,
                            effect.index >= 0 ? position[effect.index] : -1};
                }

                ReducedYieldSet reduce_yield_set(const YieldSet& set, const std::vector<int>& position){
                    return {set.reaction, reduce_entries(set.production, position)};
                }

                ReducedProblem reduced_problem(const Setup& setup, const core::BasicModel<double>& model){
                    ReducedProblem problem;
                    const int m = static_cast<int>(setup.relevant.size());
                    problem.size = m;
                    problem.position = reduced_positions(setup.relevant, data::ZAI_SIZE);
                    problem.decay_mat = solver::submatrix<double>(setup.decay_mat, setup.relevant);
                    problem.reaction_mat = setup.has_reactions ? solver::submatrix<double>(setup.reaction_mat, setup.relevant)
                                                               : Eigen::SparseMatrix<double>(m, m);
                    for(const auto& parameter: setup.parameters){
                        problem.parameters.push_back(reduce_parameter(parameter.effect, problem.position));
                    }
                    for(const auto& set: setup.yield_sets){
                        problem.yield_sets.push_back(reduce_yield_set(set, problem.position));
                    }
                    const auto& energy = setup.energy_data;
                    problem.lambda = energy.decay_constants(setup.relevant);
                    problem.light_particle = energy.light_particle(setup.relevant);
                    problem.electromagnetic = energy.electromagnetic(setup.relevant);
                    problem.heavy_particle = energy.heavy_particle(setup.relevant);
                    problem.n0 = io::helpers::vector_from_inventory<double>(model.nuclides)(setup.relevant);
                    return problem;
                }

                Eigen::SparseMatrix<double> step_matrix(const ReducedProblem& problem, double scale){
                    if(scale > 0.0){
                        return Eigen::SparseMatrix<double>(problem.decay_mat + problem.reaction_mat*scale);
                    }
                    return problem.decay_mat;
                }

                std::vector<int> cleaned_indices(const std::vector<int>& relevant, const Eigen::VectorXd& n){
                    std::vector<int> indices;
                    for(int j = 0; j < static_cast<int>(n.size()); ++j){
                        if((relevant[j] >= data::MAX_SIZE) || !(n(j) > 0.0)){
                            indices.push_back(j);
                        }
                    }
                    return indices;
                }

                void clear_indices(const std::vector<int>& indices, Eigen::VectorXd& n, Eigen::MatrixXd* dn){
                    for(const int j: indices){
                        n(j) = 0.0;
                        if(dn != nullptr){
                            dn->row(j).setZero();
                        }
                    }
                }
            }
        }
    }
}
