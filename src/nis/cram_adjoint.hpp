#ifndef NIS_CRAM_ADJOINT_HPP
#define NIS_CRAM_ADJOINT_HPP

// The gradient of a CRAM48 result, by the adjoint (reverse) method.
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

#include <complex>
#include <functional>
#include <memory>
#include <stdexcept>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Sparse>

#include "nis/cram.hpp"
#include "nis/model.hpp"
#include "nis/solver.hpp"
#include "nis/io/helpers.hpp"

namespace nis {
    namespace core {
        namespace cram48 {

            template<typename T=double>
            struct Gradient {
                // the CRAM48 result n(t), the same as cram48::solve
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

                using LU = Eigen::SparseLU<Eigen::SparseMatrix<Coeff_t>, Eigen::COLAMDOrdering<int>>;

                // what the forward solve keeps for the adjoint: the LU factors and y_k of each pole
                struct Tape {
                    std::vector<std::unique_ptr<LU>> lu;
                    std::vector<Eigen::VectorX<Coeff_t>> y;
                };

                // the same steps as cram48::solve, and keeps the tape
                template<typename T>
                Eigen::VectorX<T> forward(const Eigen::SparseMatrix<T>& mat, const Eigen::VectorX<T>& n0, double dt, Tape& tape){
                    if((mat.rows() != mat.cols()) || (mat.rows() != n0.size())){
                        throw std::invalid_argument("CRAM48 gradient: the matrix must be square, with the size of n0.\n");
                    }
                    const Eigen::SparseMatrix<Coeff_t> A_complex = (mat.transpose()*dt).template cast<Coeff_t>();
                    Eigen::SparseMatrix<Coeff_t> I(mat.rows(), mat.cols());
                    I.setIdentity();

                    tape.lu.clear();
                    tape.y.clear();
                    Eigen::VectorX<T> x = n0*ALPHA_0;
                    for(int i=0; i<N_COEFF; ++i){
                        Eigen::SparseMatrix<Coeff_t> A_prime = A_complex - I*THETA[i];
                        A_prime.makeCompressed();
                        auto lu = std::make_unique<LU>();
                        // the same pivoting as cram48::solve, see there
                        lu->setPivotThreshold(DIAGONAL_PIVOT_THRESHOLD);
                        lu->analyzePattern(A_prime);
                        lu->factorize(A_prime);
                        if(lu->info() != Eigen::ComputationInfo::Success){
                            throw std::runtime_error("CRAM48 gradient: the sparse LU decomposition failed: " + lu->lastErrorMessage());
                        }
                        const Eigen::VectorX<Coeff_t> x_c = x.template cast<Coeff_t>();
                        Eigen::VectorX<Coeff_t> y = lu->solve(x_c);
                        x += 2.0*(ALPHA[i]*y).real();
                        tape.lu.push_back(std::move(lu));
                        tape.y.push_back(std::move(y));
                    }
                    return x;
                }

                // Goes back through the tape from xbar = dJ/dn(t). Gives dJ/dn0, and dJ/dmat for the
                // entries in the pattern of mat (the same order of entries as pattern).
                template<typename T>
                Eigen::VectorX<T> reverse(Tape& tape, const Eigen::VectorX<T>& w, double dt,
                                          const Eigen::SparseMatrix<T>& pattern, Eigen::SparseMatrix<T>& d_mat){
                    Eigen::VectorX<T> xbar = w;
                    std::vector<Eigen::VectorX<Coeff_t>> z(N_COEFF);
                    for(int i=N_COEFF-1; i>=0; --i){
                        const Eigen::VectorX<Coeff_t> xbar_c = xbar.template cast<Coeff_t>();
                        // the plain transpose (not the conjugate transpose)
                        z[i] = tape.lu[i]->transpose().solve(xbar_c);
                        xbar += 2.0*(ALPHA[i]*z[i]).real();
                    }

                    // A = dt mat^T, so dJ/dmat(p, d) = dt Abar(d, p) = -dt sum_k 2 Re(alpha_k z_k(d) y_k(p))
                    d_mat = pattern;
                    for(int col=0; col<d_mat.outerSize(); ++col){
                        for(typename Eigen::SparseMatrix<T>::InnerIterator it(d_mat, col); it; ++it){
                            const int parent = static_cast<int>(it.row());
                            const int daughter = static_cast<int>(it.col());
                            Coeff_t sum(0.0, 0.0);
                            for(int i=0; i<N_COEFF; ++i){
                                sum += ALPHA[i]*z[i](daughter)*tape.y[i](parent);
                            }
                            it.valueRef() = static_cast<T>(-2.0*dt*sum.real());
                        }
                    }
                    return xbar*ALPHA_0;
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

                // the pattern of mat with all the values 1, compressed
                template<typename T>
                Eigen::SparseMatrix<T> pattern_of(const Eigen::SparseMatrix<T>& mat){
                    Eigen::SparseMatrix<T> pattern = mat;
                    pattern.makeCompressed();
                    for(int k=0; k<pattern.nonZeros(); ++k){
                        pattern.valuePtr()[k] = T(1);
                    }
                    return pattern;
                }
            }

            // n(t) = CRAM48(mat, n0, dt), and the gradient of J = w . n(t).
            // mat is (parent, daughter), the same as cram48::solve. All the nuclides are in the solve
            // (no reduction to the nuclides that n0 can reach), because dJ/dn0 is not 0 for a nuclide
            // with no atoms at the start.
            template<typename T=double>
            Gradient<T> solve_with_gradient(const Eigen::SparseMatrix<T>& mat, const Eigen::VectorX<T>& n0,
                                            double dt, const Eigen::VectorX<T>& w){
                if(w.size() != n0.size()){
                    throw std::invalid_argument("CRAM48 gradient: the weights must have the size of n0.\n");
                }
                detail::Tape tape;
                Gradient<T> g;
                g.nt = detail::forward<T>(mat, n0, dt, tape);
                g.value = w.dot(g.nt);
                g.d_n0 = detail::reverse<T>(tape, w, dt, detail::pattern_of(mat), g.d_mat);
                g.d_dt = detail::d_dt_from_d_mat<T>(mat, g.d_mat, dt, n0, w);
                return g;
            }

        }
    }

    namespace solver {

        // The gradient of J = w . n(end of the last step) for the steps of compute_steps.
        template<typename T=double>
        struct StepsGradient {
            // the inventory after each step
            std::vector<Eigen::VectorX<T>> nt;
            T value = T(0);
            // dJ/dn0, the inventory at the start
            Eigen::VectorX<T> d_n0;
            // dJ/d(entries of decay_mat) and dJ/d(entries of reaction_mat), in their patterns
            Eigen::SparseMatrix<T> d_decay_mat;
            Eigen::SparseMatrix<T> d_reaction_mat;
            // for each step: dJ/ddt (s), dJ/dscale (the factor of reaction_mat) and dJ/dflux (n/m^2/s)
            std::vector<T> d_dt;
            std::vector<T> d_scale;
            std::vector<T> d_flux;
        };

        namespace detail {

            // The steps of compute_steps_gradient, for the inventory n0 at the start and the matrices of the
            // nuclides in the solve. clean is the cleaning of the inventory between two steps, and clean_adjoint
            // its adjoint: the sink to 0 (the negative rounding values to 0 are taken as the identity).
            template<typename T>
            using Clean = std::function<Eigen::VectorX<T>(const Eigen::VectorX<T>&)>;

            // the adjoint of clean_between_steps: it sets the sink to 0, so the sink has no importance before
            template<typename T>
            Eigen::VectorX<T> clean_adjoint(const Eigen::VectorX<T>& nbar){
                Eigen::VectorX<T> next = nbar;
                for(Eigen::Index i=data::MAX_SIZE; i<next.size(); ++i){
                    next(i) = T(0);
                }
                return next;
            }

            template<typename T>
            StepsGradient<T> steps_gradient(const std::vector<core::TimeStep<T>>& steps,
                                            const Eigen::SparseMatrix<T>& decay_mat,
                                            const Eigen::SparseMatrix<T>& reaction_mat,
                                            T spectrum_total,
                                            const Eigen::VectorX<T>& n0,
                                            const Eigen::VectorX<T>& w,
                                            const Clean<T>& clean,
                                            const Clean<T>& adjoint_of_clean){
                const bool has_reactions = reaction_mat.size() > 0;
                const int n_steps = static_cast<int>(steps.size());

                // the matrix of a step, its pattern is the union of the patterns of the two matrices
                std::vector<T> scales(n_steps);
                for(int s=0; s<n_steps; ++s){
                    const auto& step = steps[s];
                    // a cooling step has scale 0, but the matrix keeps the pattern of reaction_mat
                    scales[s] = (step.flux.has_value() && step.flux.value() <= T(0)) ? T(0) : flux_scale(step, spectrum_total);
                }
                auto step_matrix = [&](int s){
                    if(!has_reactions){
                        return Eigen::SparseMatrix<T>(decay_mat);
                    }
                    return Eigen::SparseMatrix<T>(decay_mat + reaction_mat*scales[s]);
                };
                // the pattern of all the steps, with the explicit zeros of a cooling step
                const Eigen::SparseMatrix<T> pattern = has_reactions
                    ? core::cram48::detail::pattern_of<T>(core::cram48::detail::pattern_of<T>(decay_mat)
                                                      + core::cram48::detail::pattern_of<T>(reaction_mat))
                    : core::cram48::detail::pattern_of<T>(decay_mat);

                StepsGradient<T> g;
                // forward: keep the inventory at the start of each step
                std::vector<Eigen::VectorX<T>> starts;
                Eigen::VectorX<T> n = n0;
                for(int s=0; s<n_steps; ++s){
                    starts.push_back(n);
                    core::cram48::detail::Tape tape;
                    const Eigen::VectorX<T> nt = core::cram48::detail::forward<T>(step_matrix(s), n, steps[s].dt, tape);
                    g.nt.push_back(nt);
                    n = clean(nt);
                }
                g.value = w.dot(g.nt.back());

                // reverse
                g.d_dt.assign(n_steps, T(0));
                g.d_scale.assign(n_steps, T(0));
                g.d_flux.assign(n_steps, T(0));
                g.d_decay_mat = core::cram48::detail::pattern_of<T>(decay_mat) * T(0);
                g.d_reaction_mat = has_reactions ? Eigen::SparseMatrix<T>(core::cram48::detail::pattern_of<T>(reaction_mat) * T(0))
                                             : Eigen::SparseMatrix<T>(reaction_mat);
                const Eigen::SparseMatrix<T> decay_pattern = core::cram48::detail::pattern_of<T>(decay_mat);
                const Eigen::SparseMatrix<T> reaction_pattern = has_reactions ? core::cram48::detail::pattern_of<T>(reaction_mat)
                                                                          : Eigen::SparseMatrix<T>();
                Eigen::VectorX<T> nbar = w;
                for(int s=n_steps-1; s>=0; --s){
                    const Eigen::SparseMatrix<T> mat_s = step_matrix(s);
                    core::cram48::detail::Tape tape;
                    core::cram48::detail::forward<T>(mat_s, starts[s], steps[s].dt, tape);
                    Eigen::SparseMatrix<T> d_mat_s;
                    const Eigen::VectorX<T> nbar_end = nbar;
                    nbar = core::cram48::detail::reverse<T>(tape, nbar, steps[s].dt, pattern, d_mat_s);

                    g.d_dt[s] = core::cram48::detail::d_dt_from_d_mat<T>(mat_s, d_mat_s, steps[s].dt, starts[s], nbar_end);
                    // mat_s = decay_mat + scale reaction_mat, in the union pattern. The cwiseProduct
                    // with a pattern of 1 takes the entries of d_mat_s in the pattern of that matrix.
                    g.d_decay_mat += d_mat_s.cwiseProduct(decay_pattern);
                    if(has_reactions){
                        const Eigen::SparseMatrix<T> d_reaction_s = d_mat_s.cwiseProduct(reaction_pattern);
                        g.d_reaction_mat += d_reaction_s * scales[s];
                        g.d_scale[s] = reaction_mat.cwiseProduct(d_reaction_s).sum();
                        // a step with a flux above 0 and no spectrum total throws in flux_scale (forward). A cooling
                        // step with no spectrum total has no flux scale, so its dJ/dflux is left 0 (use d_scale).
                        if(steps[s].flux.has_value() && (spectrum_total > T(0))){
                            g.d_flux[s] = g.d_scale[s] * T(1e-4) / spectrum_total;
                        }
                    }
                    // the start of this step is the cleaned end of the step before
                    if(s > 0){
                        nbar = adjoint_of_clean(nbar);
                    }
                }
                g.d_n0 = nbar;
                return g;
            }

            // the matrix (size x indices.size()) that takes the nuclides of indices out of all the nuclides
            template<typename T>
            Eigen::SparseMatrix<T> selection(Eigen::Index size, const std::vector<int>& indices){
                std::vector<Eigen::Triplet<T>> ones;
                ones.reserve(indices.size());
                for(std::size_t k=0; k<indices.size(); ++k){
                    ones.emplace_back(indices[k], static_cast<int>(k), T(1));
                }
                Eigen::SparseMatrix<T> s(size, static_cast<Eigen::Index>(indices.size()));
                s.setFromTriplets(ones.begin(), ones.end());
                return s;
            }

            // a matrix of the nuclides in the solve, back to all the nuclides, in the pattern of full
            template<typename T>
            Eigen::SparseMatrix<T> expand(const Eigen::SparseMatrix<T>& reduced, const Eigen::SparseMatrix<T>& select,
                                          const Eigen::SparseMatrix<T>& full){
                return Eigen::SparseMatrix<T>(core::cram48::detail::pattern_of<T>(full)*T(0)
                                              + select*reduced*Eigen::SparseMatrix<T>(select.transpose()));
            }
        }

        // The same steps as compute_steps, with the gradient of J = w . n(end).
        //
        // Differences to compute_steps, which change the result only by the rounding error:
        //  - all the nuclides are in each solve, unless reachable_only (see below);
        //  - a cooling step uses decay_mat + 0 * reaction_mat, so that dJ/dflux is given for it too
        //    (it tells if a flux in that step would make more or less of J);
        //  - the cleaning between the steps sets the sink to 0, and the adjoint does the same; it also sets the
        //    negative rounding values to 0, and that part is taken as the identity in the adjoint.
        //
        // dJ/dflux is 0 for a step with no flux (the spectrum as it is given), and for a cooling step when
        // spectrum_total is 0; use d_scale for them. A step of length 0 is allowed (dJ/ddt is then w . mat^T n).
        // Each step is solved again in the adjoint, so the memory is that of one step.
        //
        // reachable_only solves only the nuclides that are needed: those that get atoms from the start, their
        // daughters in all the entries of the matrices (a reaction with no rate too), and the nuclides that these
        // reach. This is much faster for a full library. All the results are the same (a parent with no atoms has a
        // gradient of exactly 0 for all its entries), except dJ/dn0 of a nuclide that is left out: it is then 0, not
        // the effect of atoms of it at the start.
        template<typename T=double>
        StepsGradient<T> compute_steps_gradient(const core::BasicModel<T>& model,
                                                const Eigen::SparseMatrix<T>& decay_mat,
                                                const Eigen::SparseMatrix<T>& reaction_mat,
                                                T spectrum_total,
                                                const Eigen::VectorX<T>& w,
                                                bool reachable_only = false){
            const bool has_reactions = reaction_mat.size() > 0;
            if(has_reactions && ((reaction_mat.rows() != decay_mat.rows()) || (reaction_mat.cols() != decay_mat.cols()))){
                throw std::invalid_argument("The reaction and decay matrices must have the same size.\n");
            }
            const std::vector<core::TimeStep<T>> steps = time_steps(model);
            const Eigen::VectorX<T> n0 = io::helpers::vector_from_inventory<T>(model.nuclides);
            if(w.size() != n0.size()){
                throw std::invalid_argument("CRAM48 gradient: the weights must have the size of the inventory.\n");
            }
            const detail::Clean<T> clean = [](const Eigen::VectorX<T>& n){ return io::helpers::clean_between_steps<T>(n); };
            const detail::Clean<T> adjoint_of_clean = [](const Eigen::VectorX<T>& nbar){
                return detail::clean_adjoint<T>(nbar);
            };
            if(!reachable_only){
                return detail::steps_gradient<T>(steps, decay_mat, reaction_mat, spectrum_total, n0, w, clean,
                                                 adjoint_of_clean);
            }

            // 1. The nuclides that get atoms: those that the start reaches through the entries that are not 0, in any
            //    step (a cooling step has fewer). A reaction with no rate moves no atoms.
            const Eigen::SparseMatrix<T> rates = has_reactions
                ? Eigen::SparseMatrix<T>(decay_mat.cwiseAbs() + reaction_mat.cwiseAbs())
                : Eigen::SparseMatrix<T>(decay_mat.cwiseAbs());
            const std::vector<int> with_atoms = reachable_indices<T>(rates, n0);
            // 2. dJ/d(entry parent -> daughter) is the atoms of the parent times the adjoint of the daughter, also for an
            //    entry of 0 (a reaction with no rate). So the solve also needs the daughters of these parents in all the
            //    entries, and the nuclides that they reach (their adjoint comes from these).
            const Eigen::SparseMatrix<T, Eigen::RowMajor> by_parent = has_reactions
                ? Eigen::SparseMatrix<T>(core::cram48::detail::pattern_of<T>(decay_mat)
                                         + core::cram48::detail::pattern_of<T>(reaction_mat))
                : core::cram48::detail::pattern_of<T>(decay_mat);
            Eigen::VectorX<T> needed = Eigen::VectorX<T>::Zero(n0.size());
            for(const int parent: with_atoms){
                needed(parent) = T(1);
                for(typename Eigen::SparseMatrix<T, Eigen::RowMajor>::InnerIterator it(by_parent, parent); it; ++it){
                    needed(it.col()) = T(1);
                }
            }
            const Eigen::SparseMatrix<T> select = detail::selection<T>(n0.size(), reachable_indices<T>(rates, needed));
            const Eigen::SparseMatrix<T> select_t = select.transpose();
            // the reduced matrices keep the explicit zeros of the patterns (the reactions with no rate get a gradient)
            const auto reduce = [&](const Eigen::SparseMatrix<T>& mat){
                return Eigen::SparseMatrix<T>(select_t*mat*select
                                              + select_t*core::cram48::detail::pattern_of<T>(mat)*select*T(0));
            };
            const detail::Clean<T> reduced_clean = [&](const Eigen::VectorX<T>& n){
                return Eigen::VectorX<T>(select_t*io::helpers::clean_between_steps<T>(select*n));
            };
            const detail::Clean<T> reduced_adjoint_of_clean = [&](const Eigen::VectorX<T>& nbar){
                return Eigen::VectorX<T>(select_t*detail::clean_adjoint<T>(select*nbar));
            };
            StepsGradient<T> g = detail::steps_gradient<T>(steps, reduce(decay_mat),
                                                           has_reactions ? reduce(reaction_mat) : Eigen::SparseMatrix<T>(),
                                                           spectrum_total, select_t*n0, select_t*w, reduced_clean,
                                                           reduced_adjoint_of_clean);
            for(auto& nt: g.nt){
                nt = select*nt;
            }
            g.d_n0 = select*g.d_n0;
            g.d_decay_mat = detail::expand<T>(g.d_decay_mat, select, decay_mat);
            if(has_reactions){
                g.d_reaction_mat = detail::expand<T>(g.d_reaction_mat, select, reaction_mat);
            }
            return g;
        }

    }
}

#endif
