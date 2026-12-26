#ifndef NIS_SOLVER_HPP
#define NIS_SOLVER_HPP

#include <cmath>
#include <functional>
#include <numeric>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Dense>
#include <Eigen/Sparse>

#include "nis/cram.hpp"
#include "nis/model.hpp"
#include "nis/io/output.hpp"
#include "nis/io/helpers.hpp"

namespace nis {
    namespace solver {

        // an error in one step of a run: the message says which step, and why
        class StepError : public std::runtime_error {
            public:
                StepError(std::size_t step, const std::string& message)
                    : std::runtime_error(message), _step(step) {}
                // the number of the step, from 1
                std::size_t step() const { return _step; }
            private:
                std::size_t _step;
        };

        // What the caller of compute_steps wants when a step fails
        enum class FailureAction {
            // stop the run with a StepError (the default)
            Throw,
            // stop the run and return the results of the steps before the failed step
            Stop,
            // set the atoms that are not finite to 0, and go on. Only for NotFinite:
            // a step where the solver throws has no result, so Continue is the same as Throw.
            Continue,
            // use the result as the solver gave it, and go on (as with no callback). Only for NotFinite:
            // a step where the solver throws has no result, so Keep is the same as Throw.
            Keep
        };

        // a step that failed, given to the failure callback of compute_steps
        template<typename T>
        struct StepFailure {
            enum class Kind {
                // the solver threw an exception
                SolverError,
                // the solver gave atoms that are nan or inf
                NotFinite
            };
            Kind kind;
            // the number of the step, from 1, and the number of steps
            std::size_t step;
            std::size_t steps;
            core::TimeStep<T> time_step;
            // the number of nuclides that are not finite (NotFinite only)
            int not_finite = 0;
            // the description of the failure, for the user
            std::string message;
        };

        template<typename T>
        using failure_callback = std::function<FailureAction(const StepFailure<T>&)>;

        template<typename T>
        using solver_func = std::function<Eigen::VectorX<T>(const Eigen::SparseMatrix<T>&, const Eigen::VectorX<T>&, double)>;

        // The indices that can get atoms from the non-zero entries of n0.
        // Atoms only move from a parent to a daughter where mat(parent, daughter) != 0,
        // so every other nuclide stays exactly zero, and we can leave it out of the solve.
        template<typename T>
        std::vector<int> reachable_indices(const Eigen::SparseMatrix<T>& mat, const Eigen::VectorX<T>& n0){
            if((mat.rows() != mat.cols()) || (mat.rows() != n0.size())){
                throw std::invalid_argument("The matrix must be square, with the same size as the inventory.\n");
            }
            // the daughters of a parent are in its row, so use row major storage
            const Eigen::SparseMatrix<T, Eigen::RowMajor> by_parent = mat;
            std::vector<char> reached(n0.size(), 0);
            std::vector<int> to_visit;
            for(int i=0; i<n0.size(); ++i){
                if(n0(i) != T(0)){
                    reached[i] = 1;
                    to_visit.push_back(i);
                }
            }
            while(!to_visit.empty()){
                const int parent = to_visit.back();
                to_visit.pop_back();
                for(typename Eigen::SparseMatrix<T, Eigen::RowMajor>::InnerIterator it(by_parent, parent); it; ++it){
                    if((it.value() != T(0)) && !reached[it.col()]){
                        reached[it.col()] = 1;
                        to_visit.push_back(it.col());
                    }
                }
            }
            std::vector<int> indices;
            for(int i=0; i<n0.size(); ++i){
                if(reached[i]){
                    indices.push_back(i);
                }
            }
            return indices;
        }

        // the rows and columns of mat at the indices, in the same order
        template<typename T>
        Eigen::SparseMatrix<T> submatrix(const Eigen::SparseMatrix<T>& mat, const std::vector<int>& indices){
            std::vector<int> position(mat.rows(), -1);
            for(int i=0; i<static_cast<int>(indices.size()); ++i){
                position[indices[i]] = i;
            }
            std::vector<Eigen::Triplet<T>> triplets;
            for(int col=0; col<mat.outerSize(); ++col){
                if(position[col] < 0){
                    continue;
                }
                for(typename Eigen::SparseMatrix<T>::InnerIterator it(mat, col); it; ++it){
                    if(position[it.row()] >= 0){
                        triplets.emplace_back(position[it.row()], position[col], it.value());
                    }
                }
            }
            Eigen::SparseMatrix<T> sub(indices.size(), indices.size());
            sub.setFromTriplets(triplets.begin(), triplets.end());
            return sub;
        }

        // solves only for the nuclides that can be reached from n0, the rest stay zero
        template<typename T>
        Eigen::VectorX<T> solve_reachable(const Eigen::SparseMatrix<T>& mat, const Eigen::VectorX<T>& n0,
                                          double dt, const solver_func<T>& solver){
            const std::vector<int> indices = reachable_indices<T>(mat, n0);
            if(indices.empty()){
                return n0;
            }
            if(static_cast<int>(indices.size()) == n0.size()){
                return solver(mat, n0, dt);
            }
            Eigen::VectorX<T> n0_reduced(indices.size());
            for(int i=0; i<static_cast<int>(indices.size()); ++i){
                n0_reduced(i) = n0(indices[i]);
            }
            const Eigen::VectorX<T> nt_reduced = solver(submatrix<T>(mat, indices), n0_reduced, dt);
            Eigen::VectorX<T> nt = Eigen::VectorX<T>::Zero(n0.size());
            for(int i=0; i<static_cast<int>(indices.size()); ++i){
                nt(indices[i]) = nt_reduced(i);
            }
            return nt;
        }

        template<typename T>
        inline core::ModelResult<T> compute_inventory(const core::BasicModel<T>& model,
                                                      const Eigen::SparseMatrix<T>& mat,
                                                      const solver_func<T>& solver){
            const Eigen::VectorX<T> n0 = io::helpers::vector_from_inventory<T>(model.nuclides);
            const Eigen::VectorX<T> nt = solve_reachable<T>(mat, n0, model.dt, solver);
            // we should make sure that atoms are conserved
            // assert(n0.sum() == nt.sum());
            const auto final_inv = io::helpers::inventory_from_vector<T>(nt);
            core::ModelResult<T> result;
            result.nuclides = final_inv;
            return result;
        }

        // the steps of the model, an input with no dt line is one step of dt
        template<typename T>
        std::vector<core::TimeStep<T>> time_steps(const core::BasicModel<T>& model){
            if(model.steps.empty()){
                return {core::TimeStep<T>{model.dt, std::nullopt}};
            }
            return model.steps;
        }

        // the total of the spectrum of the model (n/cm^2/s), 0 if it has none
        template<typename T>
        T spectrum_total(const core::BasicModel<T>& model){
            T total = T(0);
            if(model.spectrum != nullptr){
                for(const auto v: model.spectrum->y()){
                    total += v;
                }
            }
            return total;
        }

        // the factor to scale the reaction matrix by for a step. The reaction matrix is made from
        // the spectrum as it is given (n/cm^2/s, with a total of spectrum_total), the step flux is in n/m^2/s.
        // No flux uses the spectrum as it is given (1), a flux of 0 is a cooling step (0).
        template<typename T>
        T flux_scale(const core::TimeStep<T>& step, T spectrum_total){
            if(!step.flux.has_value()){
                return T(1);
            }
            if(step.flux.value() <= T(0)){
                return T(0);
            }
            if(spectrum_total <= T(0)){
                throw std::invalid_argument("A step has a flux, so the input needs a spectrum with a total above 0.\n");
            }
            return step.flux.value() * T(1e-4) / spectrum_total;
        }

        // the spectrum total of a model: the given value, else the total of model.spectrum (0 with no spectrum)
        template<typename T>
        T spectrum_total_of(const core::BasicModel<T>& model, std::optional<T> spectrum_total = std::nullopt){
            if(spectrum_total.has_value()){
                return spectrum_total.value();
            }
            if(model.spectrum == nullptr){
                return T(0);
            }
            const auto& values = model.spectrum->y();
            return std::accumulate(values.begin(), values.end(), T(0));
        }

        // Solves each step of the model, each from the result of the step before.
        // The matrix of a step is decay_mat + reaction_mat * flux_scale(step, spectrum_total).
        // An empty reaction_mat (0 x 0) is no reactions, then all the steps are decay only.
        // If a step fails (the solver throws, or gives nan or inf), on_failure decides what to do
        // (see FailureAction). With no on_failure, nothing changes from before the callback: the exception
        // of the solver goes to the caller as it is, and a result with nan or inf is used as it is.
        template<typename T>
        std::vector<core::ModelResult<T>> compute_steps(const core::BasicModel<T>& model,
                                                        const Eigen::SparseMatrix<T>& decay_mat,
                                                        const Eigen::SparseMatrix<T>& reaction_mat,
                                                        T spectrum_total,
                                                        const solver_func<T>& solver,
                                                        const failure_callback<T>& on_failure = nullptr){
            const bool has_reactions = reaction_mat.size() > 0;
            if(has_reactions && ((reaction_mat.rows() != decay_mat.rows()) || (reaction_mat.cols() != decay_mat.cols()))){
                throw std::invalid_argument("The reaction and decay matrices must have the same size.\n");
            }

            std::vector<core::ModelResult<T>> results;
            // the inventory stays a vector between the steps, it is only made a map for the results
            Eigen::VectorX<T> n = io::helpers::vector_from_inventory<T>(model.nuclides);
            const auto steps = time_steps(model);
            for(std::size_t i = 0; i < steps.size(); ++i){
                const auto& step = steps[i];
                StepFailure<T> failure{StepFailure<T>::Kind::SolverError, i + 1, steps.size(), step, 0, ""};
                const auto describe = [&](){
                    std::ostringstream ss;
                    ss << "Step " << (i + 1) << " of " << steps.size() << " (dt " << step.dt << " s, flux ";
                    if(step.flux.has_value()){
                        ss << step.flux.value() << " n/m^2/s";
                    }
                    else{
                        ss << "of the spectrum";
                    }
                    ss << ")";
                    return ss.str();
                };

                const T scale = flux_scale(step, spectrum_total);
                Eigen::VectorX<T> nt;
                try{
                    if(has_reactions && (scale > T(0))){
                        const Eigen::SparseMatrix<T> mat = decay_mat + reaction_mat * scale;
                        nt = solve_reachable<T>(mat, n, step.dt, solver);
                    }
                    else{
                        nt = solve_reachable<T>(decay_mat, n, step.dt, solver);
                    }
                }
                catch(const std::exception& ex){
                    if(!on_failure){
                        throw;
                    }
                    failure.message = describe() + ": the solver failed: " + ex.what();
                    if(on_failure(failure) == FailureAction::Stop){
                        return results;
                    }
                    throw StepError(i + 1, failure.message);
                }
                // the solver can give nan or inf (e.g. an overflow), then the results are not correct
                if(on_failure && !nt.allFinite()){
                    failure.kind = StepFailure<T>::Kind::NotFinite;
                    for(int k = 0; k < nt.size(); ++k){
                        if(!std::isfinite(nt(k))){
                            ++failure.not_finite;
                        }
                    }
                    failure.message = describe() + ": the solver gave atoms that are not a number (nan or inf) for " +
                                      std::to_string(failure.not_finite) + " nuclides. The flux or the time of the step may be too large.\n";
                    const FailureAction a = on_failure(failure);
                    if(a == FailureAction::Stop){
                        return results;
                    }
                    if(a == FailureAction::Throw){
                        throw StepError(i + 1, failure.message);
                    }
                    if(a == FailureAction::Continue){
                        for(int k = 0; k < nt.size(); ++k){
                            if(!std::isfinite(nt(k))){
                                nt(k) = T(0);
                            }
                        }
                    }
                }
                core::ModelResult<T> result;
                result.nuclides = io::helpers::inventory_from_vector<T>(nt);
                results.push_back(std::move(result));
                n = io::helpers::clean_between_steps<T>(nt);
            }
            return results;
        }

    }
}

#endif