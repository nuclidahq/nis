#ifndef NIS_STEP_ADJOINT_HPP
#define NIS_STEP_ADJOINT_HPP

// The interface between a solver and the adjoint of the steps (nis/steps_gradient.hpp).
//
// The steps, the matrices, the flux, the cleaning between the steps and the chain rule to the nuclear data do not
// depend on the solver. They need only one thing from the solver: one step n(t) = solve(mat, n0, dt), and its
// gradient for J = w . n(t). A solver gives these with a "step adjoint" type S, a template argument of
// compute_steps_gradient (chosen at compile time, so there is no virtual call):
//
//     struct S {
//         // what the forward solve keeps for the adjoint of the same step, e.g. LU factors. It must be default
//         // constructible (nothing kept) and movable.
//         struct Kept {
//             std::size_t bytes() const;      // its memory, so that the steps can keep a limited amount
//         };
//
//         // the forward solve: n(t), and in kept what the adjoint needs
//         template<typename T>
//         static Eigen::VectorX<T> forward(const Eigen::SparseMatrix<T>& mat, const Eigen::VectorX<T>& n0,
//                                          double dt, Kept& kept);
//
//         // the gradient of J = w . n(t) of the step from n0 (d_n0, d_mat in the pattern of mat, d_dt; nt and
//         // value are not needed). kept is that of forward, or empty if it was not kept: then solve again.
//         template<typename T>
//         static StepGradient<T> gradient(const Eigen::SparseMatrix<T>& mat, const Eigen::VectorX<T>& n0,
//                                         double dt, const Eigen::VectorX<T>& w, Kept kept);
//     };
//
// mat is (parent, daughter), as for the forward solvers. CRAM48 is core::cram48::StepAdjoint (nis/cram_adjoint.hpp).
// A gradient must be of the solver's own result (discretise, then differentiate), so that it agrees with a finite
// difference of that solver.

#include <cstddef>
#include <type_traits>
#include <utility>

#include <Eigen/Core>
#include <Eigen/Sparse>

namespace nis {
    namespace core {

        // the result of one step and its gradient
        template<typename T=double>
        struct StepGradient {
            // the result n(t)
            Eigen::VectorX<T> nt;
            // J = w . n(t)
            T value = T(0);
            // dJ/dn0
            Eigen::VectorX<T> d_n0;
            // dJ/dmat(parent, daughter), only for the entries in the pattern of mat
            Eigen::SparseMatrix<T> d_mat;
            // dJ/ddt
            T d_dt = T(0);
        };

        namespace detail {
            template<typename S, typename = void>
            struct is_step_adjoint : std::false_type {};

            // a type that has no Kept or no Kept::bytes() is false here, not an error in this check
            template<typename S>
            struct is_step_adjoint<S, std::void_t<typename S::Kept,
                                                  decltype(std::declval<const typename S::Kept&>().bytes())>>
                : std::bool_constant<std::is_default_constructible_v<typename S::Kept>
                                     && std::is_move_assignable_v<typename S::Kept>
                                     && std::is_same_v<decltype(std::declval<const typename S::Kept&>().bytes()),
                                                       std::size_t>> {};
        }

        // A compile-time check of the parts of the interface that a type can show (the static functions are
        // templates, so they are checked where they are used).
        template<typename S>
        constexpr bool is_step_adjoint_v = detail::is_step_adjoint<S>::value;
    }
}

#endif
