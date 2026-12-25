#ifndef NIS_CRAM_ADJOINT_HPP
#define NIS_CRAM_ADJOINT_HPP

// The gradient of one CRAM48 solve, by the adjoint (reverse) method.
//
// The result is J = w . n(t), with weights w that you choose (for example w = e_i gives the atoms of
// nuclide i, w = the decay energies times lambda gives the decay heat). One forward solve and one
// adjoint solve give dJ/dn0 for all the nuclides, and dJ/dmat for all the entries of the matrix
// (all the decay constants, branching ratios and reaction rates), and dJ/ddt.
//
// The gradient is of the CRAM48 result itself (discretise, then differentiate), so it agrees with a
// finite difference of cram48::solve to the rounding error. The forward solve is the incomplete partial
// fraction (IPF) form of cram48::solve:
//
//     x_0 = alpha_0 n0
//     y_k = (A - theta_k I)^-1 x_{k-1},     x_k = x_{k-1} + 2 Re(alpha_k y_k),     k = 1..24
//     n(t) = x_24,                          A = dt mat^T
//
// The adjoint goes back from xbar_24 = w:
//
//     z_k = (A - theta_k I)^-T xbar_k
//     xbar_{k-1} = xbar_k + 2 Re(alpha_k z_k)
//     Abar -= 2 Re(alpha_k z_k y_k^T)
//
// and dJ/dn0 = alpha_0 xbar_0. The transpose solves use the LU factors of the forward solve.
//
// dJ/dmat is given only for the entries in the pattern of the matrix (the reactions and decays that
// are in the data). The gradient for an entry that is not in the matrix is not 0, but it is a new
// path, not a change of the data.
//
// cram48::StepAdjoint gives these to the steps of a model (nis/steps_gradient.hpp, interface in nis/step_adjoint.hpp).

#include <array>
#include <complex>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <utility>

#include <Eigen/Core>
#include <Eigen/Sparse>

#include "nis/cram.hpp"
#include "nis/step_adjoint.hpp"

namespace nis {
    namespace core {
        namespace cram48 {

            // nt is the CRAM48 result, the same as cram48::solve to the rounding
            template<typename T=double>
            using Gradient = StepGradient<T>;

            namespace detail {

                // A vector for each pole: one row for each nuclide, one column for each pole. The number of columns
                // is fixed at compile time and a row is contiguous, so a sum over the poles is unrolled and vectorised.
                using PoleVectors = Eigen::Matrix<Coeff_t, Eigen::Dynamic, N_COEFF, Eigen::RowMajor>;

                // mat with all the values in its pattern set to value, compressed
                template<typename T>
                Eigen::SparseMatrix<T> with_values(Eigen::SparseMatrix<T> mat, T value){
                    mat.makeCompressed();
                    Eigen::Map<Eigen::VectorX<T>>(mat.valuePtr(), mat.nonZeros()).setConstant(value);
                    return mat;
                }

                // the pattern of mat with all the values 1, compressed
                template<typename T>
                Eigen::SparseMatrix<T> pattern_of(const Eigen::SparseMatrix<T>& mat){
                    return with_values<T>(mat, T(1));
                }

                // The LU factors of (A - theta_k I), A = dt mat^T, for the 24 poles. The forward and the adjoint
                // solves use the same factors. The factors stay in place: the class cannot be copied.
                //
                // The 24 matrices have the same pattern, so the fill-reducing order (COLAMD, as cram48::solve) is found
                // once, for all of them. It is put on the rows and the columns, Q^T A Q, so that the diagonal stays on the
                // diagonal for the diagonal pivoting. A x = b is then x = Q (Q^T A Q - theta_k I)^-1 Q^T b.
                class PoleFactors {
                public:
                    template<typename T>
                    PoleFactors(const Eigen::SparseMatrix<T>& mat, double dt){
                        if(mat.rows() != mat.cols()){
                            throw std::invalid_argument("CRAM48 gradient: the matrix must be square.\n");
                        }
                        // the matrix is (parent, daughter), the solve needs (daughter, parent)
                        Eigen::SparseMatrix<Coeff_t> A = (mat.transpose()*dt).template cast<Coeff_t>();
                        A.makeCompressed();
                        // COLAMD gives the new place of each column; Q takes the columns from these places
                        Order colamd;
                        Eigen::COLAMDOrdering<int>()(A, colamd);
                        order_ = colamd.inverse();
                        const Eigen::SparseMatrix<Coeff_t> A_ordered = order_.transpose()*A*order_;
                        Eigen::SparseMatrix<Coeff_t> identity(A.rows(), A.cols());
                        identity.setIdentity();
                        for(int k=0; k<N_COEFF; ++k){
                            factorise(lu_[k], A_ordered - identity*THETA[k]);
                        }
                    }
                    PoleFactors(const PoleFactors&) = delete;
                    PoleFactors& operator=(const PoleFactors&) = delete;

                    // (A - theta_k I)^-1 rhs
                    template<typename Rhs>
                    Eigen::VectorX<Coeff_t> solve(int k, const Rhs& rhs) const {
                        const Eigen::VectorX<Coeff_t> y = lu_[k].solve(order_.transpose()*rhs);
                        return order_*y;
                    }

                    // (A - theta_k I)^-T rhs, the plain transpose (not the conjugate transpose)
                    template<typename Rhs>
                    Eigen::VectorX<Coeff_t> solve_transpose(int k, const Rhs& rhs) const {
                        const Eigen::VectorX<Coeff_t> y = lu_[k].transpose().solve(order_.transpose()*rhs);
                        return order_*y;
                    }

                    // about the memory of the factors, in bytes: a value and an index for each entry of L and U
                    std::size_t bytes() const {
                        std::size_t entries = 0;
                        for(const auto& lu: lu_){
                            entries += static_cast<std::size_t>(lu.nnzL() + lu.nnzU());
                        }
                        return entries*(sizeof(Coeff_t) + sizeof(int));
                    }

                private:
                    // the matrices are already in the order, so the LU keeps it
                    using LU = Eigen::SparseLU<Eigen::SparseMatrix<Coeff_t>, Eigen::NaturalOrdering<int>>;
                    using Order = Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic, int>;

                    static void factorise(LU& lu, Eigen::SparseMatrix<Coeff_t> A_prime){
                        A_prime.makeCompressed();
                        // the same pivoting as cram48::solve, see there
                        lu.setPivotThreshold(DIAGONAL_PIVOT_THRESHOLD);
                        lu.analyzePattern(A_prime);
                        lu.factorize(A_prime);
                        if(lu.info() != Eigen::ComputationInfo::Success){
                            throw std::runtime_error("CRAM48 gradient: the sparse LU decomposition failed: " + lu.lastErrorMessage());
                        }
                    }

                    // Q: the fill-reducing order
                    Order order_;
                    // mutable only because Eigen's SparseLU::transpose() is not const: no solve changes the factors
                    mutable std::array<LU, N_COEFF> lu_;
                };

                // The forward solve, the same steps as cram48::solve: gives n(t), and y_k of each pole in y.
                template<typename T>
                Eigen::VectorX<T> forward(const PoleFactors& factors, const Eigen::VectorX<T>& n0, PoleVectors& y){
                    y.resize(n0.size(), N_COEFF);
                    Eigen::VectorX<T> x = n0*ALPHA_0;
                    for(int k=0; k<N_COEFF; ++k){
                        y.col(k) = factors.solve(k, x.template cast<Coeff_t>());
                        x += 2.0*(ALPHA[k]*y.col(k)).real();
                    }
                    return x;
                }

                // The adjoint solve, back from xbar = w = dJ/dn(t): gives dJ/dn0, and alpha_k z_k of each pole in alpha_z.
                template<typename T>
                Eigen::VectorX<T> backward(const PoleFactors& factors, const Eigen::VectorX<T>& w, PoleVectors& alpha_z){
                    alpha_z.resize(w.size(), N_COEFF);
                    Eigen::VectorX<T> xbar = w;
                    for(int k=N_COEFF-1; k>=0; --k){
                        alpha_z.col(k) = ALPHA[k]*factors.solve_transpose(k, xbar.template cast<Coeff_t>());
                        xbar += 2.0*alpha_z.col(k).real();
                    }
                    return xbar*ALPHA_0;
                }

                // dJ/dmat for each entry of pattern. A = dt mat^T, so
                // dJ/dmat(p, d) = dt Abar(d, p) = -2 dt Re(sum_k alpha_k z_k(d) y_k(p)): one dot product of two rows.
                template<typename T>
                Eigen::SparseMatrix<T> matrix_gradient(Eigen::SparseMatrix<T> pattern, const PoleVectors& y,
                                                       const PoleVectors& alpha_z, double dt){
                    for(Eigen::Index daughter=0; daughter<pattern.outerSize(); ++daughter){
                        const auto z_of_daughter = alpha_z.row(daughter);
                        for(typename Eigen::SparseMatrix<T>::InnerIterator it(pattern, daughter); it; ++it){
                            const Coeff_t sum = z_of_daughter.cwiseProduct(y.row(it.row())).sum();
                            it.valueRef() = static_cast<T>(-2.0*dt*sum.real());
                        }
                    }
                    return pattern;
                }

                // dJ/ddt = sum mat(p, d) dJ/dmat(p, d) / dt, because the matrix only enters as dt mat.
                // At dt = 0 that is 0/0: then dJ/ddt = w . dn/dt = w . (mat^T n0), with w = dJ/dn(t) and
                // n0 the inventory at the start of the solve.
                template<typename T>
                T d_dt_from_d_mat(const Eigen::SparseMatrix<T>& mat, const Eigen::SparseMatrix<T>& d_mat, double dt,
                                  const Eigen::VectorX<T>& n0, const Eigen::VectorX<T>& w){
                    if(dt == 0.0){
                        return w.dot(mat.transpose()*n0);
                    }
                    return mat.cwiseProduct(d_mat).sum() / static_cast<T>(dt);
                }

                // The adjoint part of solve_with_gradient, from the factors and the y_k of the forward solve of mat from
                // n0: dJ/dn0, dJ/dmat and dJ/ddt (not nt and value).
                template<typename T>
                Gradient<T> adjoint(const PoleFactors& factors, const PoleVectors& y, const Eigen::SparseMatrix<T>& mat,
                                    const Eigen::VectorX<T>& n0, double dt, const Eigen::VectorX<T>& w){
                    PoleVectors alpha_z;
                    Gradient<T> g;
                    g.d_n0 = backward<T>(factors, w, alpha_z);
                    g.d_mat = matrix_gradient<T>(pattern_of(mat), y, alpha_z, dt);
                    g.d_dt = d_dt_from_d_mat<T>(mat, g.d_mat, dt, n0, w);
                    return g;
                }
            }

            // n(t) = CRAM48(mat, n0, dt), and the gradient of J = w . n(t).
            // mat is (parent, daughter), the same as cram48::solve. All the nuclides are in the solve
            // (no reduction to the nuclides that n0 can reach), because dJ/dn0 is not 0 for a nuclide
            // with no atoms at the start.
            template<typename T=double>
            Gradient<T> solve_with_gradient(const Eigen::SparseMatrix<T>& mat, const Eigen::VectorX<T>& n0,
                                            double dt, const Eigen::VectorX<T>& w){
                if((mat.rows() != n0.size()) || (w.size() != n0.size())){
                    throw std::invalid_argument("CRAM48 gradient: the matrix and the weights must have the size of n0.\n");
                }
                const detail::PoleFactors factors(mat, dt);
                detail::PoleVectors y;
                Eigen::VectorX<T> nt = detail::forward<T>(factors, n0, y);
                Gradient<T> g = detail::adjoint<T>(factors, y, mat, n0, dt, w);
                g.value = w.dot(nt);
                g.nt = std::move(nt);
                return g;
            }

            // CRAM48 for the adjoint of the steps (the interface is in nis/step_adjoint.hpp). The forward solve keeps
            // its LU factors and its y_k, so the adjoint needs no new factorisation.
            struct StepAdjoint {
                struct Kept {
                    std::unique_ptr<const detail::PoleFactors> factors;
                    detail::PoleVectors y;

                    std::size_t bytes() const {
                        if(factors == nullptr){
                            return 0;
                        }
                        return factors->bytes() + static_cast<std::size_t>(y.size())*sizeof(Coeff_t);
                    }
                };

                template<typename T>
                static Eigen::VectorX<T> forward(const Eigen::SparseMatrix<T>& mat, const Eigen::VectorX<T>& n0,
                                                 double dt, Kept& kept){
                    kept.factors = std::make_unique<const detail::PoleFactors>(mat, dt);
                    return detail::forward<T>(*kept.factors, n0, kept.y);
                }

                template<typename T>
                static StepGradient<T> gradient(const Eigen::SparseMatrix<T>& mat, const Eigen::VectorX<T>& n0,
                                                double dt, const Eigen::VectorX<T>& w, Kept kept){
                    if(kept.factors == nullptr){
                        return solve_with_gradient<T>(mat, n0, dt, w);
                    }
                    return detail::adjoint<T>(*kept.factors, kept.y, mat, n0, dt, w);
                }
            };
            static_assert(is_step_adjoint_v<StepAdjoint>);

        }
    }
}

#endif
