#ifndef NIS_STEPS_GRADIENT_HPP
#define NIS_STEPS_GRADIENT_HPP

// The gradient of J = w . n(end of the last step) for the steps of compute_steps, by the adjoint method.
// Each step is one CRAM48 solve (nis/cram_adjoint.hpp). The adjoint goes back through the steps: the dJ/dn0 of
// one step is the weights of the step before it.

#include <cstddef>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Sparse>

#include "nis/cram.hpp"
#include "nis/cram_adjoint.hpp"
#include "nis/model.hpp"
#include "nis/solver.hpp"
#include "nis/io/helpers.hpp"

namespace nis {
    namespace solver {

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

            using core::cram48::detail::pattern_of;
            using core::cram48::detail::with_values;

            // The matrix of each step, decay_mat + scale reaction_mat, and the split of its gradient back to the two
            // matrices. An empty reaction_mat (0 x 0) is no reactions. Keeps references to the two matrices, so a
            // temporary matrix is refused at compile time.
            template<typename T>
            class StepMatrices {
            public:
                StepMatrices(const Eigen::SparseMatrix<T>& decay_mat, const Eigen::SparseMatrix<T>& reaction_mat,
                             const std::vector<core::TimeStep<T>>& steps, T spectrum_total)
                    : decay_mat_(decay_mat), reaction_mat_(reaction_mat), has_reactions_(reaction_mat.size() > 0),
                      decay_pattern_(pattern_of(decay_mat)),
                      reaction_pattern_(has_reactions_ ? pattern_of(reaction_mat) : Eigen::SparseMatrix<T>()){
                    scales_.reserve(steps.size());
                    for(const auto& step: steps){
                        scales_.push_back(flux_scale(step, spectrum_total));
                    }
                }
                StepMatrices(const Eigen::SparseMatrix<T>&&, const Eigen::SparseMatrix<T>&,
                             const std::vector<core::TimeStep<T>>&, T) = delete;
                StepMatrices(const Eigen::SparseMatrix<T>&, const Eigen::SparseMatrix<T>&&,
                             const std::vector<core::TimeStep<T>>&, T) = delete;

                // use(the matrix of the step). With no reactions that is decay_mat itself (no copy). A cooling step
                // (scale 0) keeps the entries of reaction_mat with the value 0, so it gets a gradient too: all the
                // steps have the same pattern.
                template<typename Use>
                auto with_matrix(std::size_t step, const Use& use) const {
                    if(!has_reactions_){
                        return use(decay_mat_);
                    }
                    const Eigen::SparseMatrix<T> mat = decay_mat_ + reaction_mat_*scales_[step];
                    return use(mat);
                }

                // the gradients with the value 0, in the patterns of the matrices
                Eigen::SparseMatrix<T> zero_decay_gradient() const {
                    return with_values<T>(decay_pattern_, T(0));
                }
                Eigen::SparseMatrix<T> zero_reaction_gradient() const {
                    return with_values<T>(reaction_pattern_, T(0));
                }

                // Adds dJ/d(matrix of the step) to dJ/d(decay_mat) and dJ/d(reaction_mat), and gives dJ/dscale of the
                // step. The cwiseProduct with a pattern of 1 takes the entries in the pattern of that matrix.
                T add_gradient(std::size_t step, const Eigen::SparseMatrix<T>& d_mat,
                               Eigen::SparseMatrix<T>& d_decay_mat, Eigen::SparseMatrix<T>& d_reaction_mat) const {
                    d_decay_mat += d_mat.cwiseProduct(decay_pattern_);
                    if(!has_reactions_){
                        return T(0);
                    }
                    d_reaction_mat += d_mat.cwiseProduct(reaction_pattern_)*scales_[step];
                    // the product with reaction_mat also takes only the entries of its pattern
                    return reaction_mat_.cwiseProduct(d_mat).sum();
                }

            private:
                const Eigen::SparseMatrix<T>& decay_mat_;
                const Eigen::SparseMatrix<T>& reaction_mat_;
                const bool has_reactions_;
                const Eigen::SparseMatrix<T> decay_pattern_;
                const Eigen::SparseMatrix<T> reaction_pattern_;
                std::vector<T> scales_;
            };

            // dJ/dflux (n/m^2/s) of a step from its dJ/dscale, as scale = flux 1e-4 / spectrum_total (see flux_scale).
            // 0 for a step with no flux (the spectrum as it is given) and when spectrum_total is 0 (use d_scale).
            template<typename T>
            T flux_gradient(const core::TimeStep<T>& step, T d_scale, T spectrum_total){
                if(!step.flux.has_value() || (spectrum_total <= T(0))){
                    return T(0);
                }
                return d_scale*T(1e-4)/spectrum_total;
            }

            // the adjoint of clean_between_steps: it sets the sink to 0, so the sink has no importance before.
            // The negative rounding values to 0 are taken as the identity.
            template<typename T>
            Eigen::VectorX<T> clean_adjoint(Eigen::VectorX<T> nbar){
                if(nbar.size() > data::MAX_SIZE){
                    nbar.tail(nbar.size() - data::MAX_SIZE).setZero();
                }
                return nbar;
            }

            // The forward solves keep their LU factors for the adjoint, as long as all that is kept is below this
            // memory. A step that is not kept is factorised again in the adjoint.
            constexpr std::size_t MAX_KEPT_BYTES = std::size_t(512) << 20;

            // the factors and the y_k of the forward solve of one step, for its adjoint
            struct KeptSolve {
                std::unique_ptr<const core::cram48::detail::PoleFactors> factors;
                core::cram48::detail::PoleVectors y;
            };

            // the inventory at the start and at the end of each step, and the kept solves (empty if not kept)
            template<typename T>
            struct ForwardSteps {
                std::vector<Eigen::VectorX<T>> starts;
                std::vector<Eigen::VectorX<T>> ends;
                std::vector<KeptSolve> kept;
            };

            // the forward steps: each from the cleaned end of the step before
            template<typename T, typename Clean>
            ForwardSteps<T> forward_steps(const std::vector<core::TimeStep<T>>& steps, const StepMatrices<T>& matrices,
                                          Eigen::VectorX<T> n0, const Clean& clean, std::size_t max_kept_bytes){
                ForwardSteps<T> forward;
                forward.starts.reserve(steps.size());
                forward.ends.reserve(steps.size());
                forward.kept.resize(steps.size());
                forward.starts.push_back(std::move(n0));
                std::size_t kept_bytes = 0;
                for(std::size_t s=0; s<steps.size(); ++s){
                    matrices.with_matrix(s, [&](const Eigen::SparseMatrix<T>& mat){
                        auto factors = std::make_unique<const core::cram48::detail::PoleFactors>(mat, steps[s].dt);
                        core::cram48::detail::PoleVectors y;
                        forward.ends.push_back(core::cram48::detail::forward<T>(*factors, forward.starts.back(), y));
                        const std::size_t bytes = factors->bytes() + static_cast<std::size_t>(y.size())*sizeof(core::cram48::Coeff_t);
                        if(kept_bytes + bytes <= max_kept_bytes){
                            kept_bytes += bytes;
                            forward.kept[s] = KeptSolve{std::move(factors), std::move(y)};
                        }
                    });
                    if(s + 1 < steps.size()){
                        forward.starts.push_back(clean(forward.ends.back()));
                    }
                }
                return forward;
            }

            // The gradient of one step, with its kept forward solve if there is one. The kept solve is freed.
            template<typename T>
            core::cram48::Gradient<T> step_gradient(const Eigen::SparseMatrix<T>& mat, const Eigen::VectorX<T>& start,
                                                    double dt, const Eigen::VectorX<T>& w, KeptSolve& kept){
                if(kept.factors == nullptr){
                    return core::cram48::solve_with_gradient<T>(mat, start, dt, w);
                }
                core::cram48::Gradient<T> g = core::cram48::detail::adjoint<T>(*kept.factors, kept.y, mat, start, dt, w);
                kept = KeptSolve{};
                return g;
            }

            // The forward steps, then the adjoint back through them. clean is the cleaning of the inventory between two
            // steps, and clean_adjoint its adjoint. The forward solves are kept up to max_kept_bytes.
            template<typename T, typename Clean, typename CleanAdjoint>
            StepsGradient<T> steps_gradient(const std::vector<core::TimeStep<T>>& steps, const StepMatrices<T>& matrices,
                                            T spectrum_total, Eigen::VectorX<T> n0, const Eigen::VectorX<T>& w,
                                            const Clean& clean, const CleanAdjoint& clean_adjoint,
                                            std::size_t max_kept_bytes = MAX_KEPT_BYTES){
                ForwardSteps<T> forward = forward_steps<T>(steps, matrices, std::move(n0), clean, max_kept_bytes);

                StepsGradient<T> g;
                g.value = w.dot(forward.ends.back());
                g.d_dt.assign(steps.size(), T(0));
                g.d_scale.assign(steps.size(), T(0));
                g.d_flux.assign(steps.size(), T(0));
                g.d_decay_mat = matrices.zero_decay_gradient();
                g.d_reaction_mat = matrices.zero_reaction_gradient();

                Eigen::VectorX<T> nbar = w;
                for(std::size_t s=steps.size(); s-- > 0;){
                    core::cram48::Gradient<T> step = matrices.with_matrix(s, [&](const Eigen::SparseMatrix<T>& mat){
                        return step_gradient<T>(mat, forward.starts[s], steps[s].dt, nbar, forward.kept[s]);
                    });
                    g.d_dt[s] = step.d_dt;
                    g.d_scale[s] = matrices.add_gradient(s, step.d_mat, g.d_decay_mat, g.d_reaction_mat);
                    g.d_flux[s] = flux_gradient(steps[s], g.d_scale[s], spectrum_total);
                    // the start of this step is the cleaned end of the step before
                    nbar = (s > 0) ? clean_adjoint(std::move(step.d_n0)) : std::move(step.d_n0);
                }
                g.d_n0 = std::move(nbar);
                g.nt = std::move(forward.ends);
                return g;
            }

            // The nuclides that reachable_only solves: those that get atoms from n0 through the entries that are not
            // 0, the daughters of these in all the entries (a reaction with no rate too), and the nuclides that these
            // reach. dJ/d(entry parent -> daughter) is the atoms of the parent times the adjoint of the daughter, also
            // for an entry of 0, and the adjoint of the daughter comes from the nuclides that it reaches.
            template<typename T>
            std::vector<int> needed_nuclides(const Eigen::SparseMatrix<T>& decay_mat, const Eigen::SparseMatrix<T>& reaction_mat,
                                             const Eigen::VectorX<T>& n0){
                const bool has_reactions = reaction_mat.size() > 0;
                // a reaction with no rate moves no atoms
                const Eigen::SparseMatrix<T> rates = has_reactions
                    ? Eigen::SparseMatrix<T>(decay_mat.cwiseAbs() + reaction_mat.cwiseAbs())
                    : Eigen::SparseMatrix<T>(decay_mat.cwiseAbs());
                const Eigen::SparseMatrix<T, Eigen::RowMajor> by_parent = has_reactions
                    ? Eigen::SparseMatrix<T>(pattern_of(decay_mat) + pattern_of(reaction_mat))
                    : pattern_of(decay_mat);
                Eigen::VectorX<T> needed = Eigen::VectorX<T>::Zero(n0.size());
                for(const int parent: reachable_indices<T>(rates, n0)){
                    needed(parent) = T(1);
                    for(typename Eigen::SparseMatrix<T, Eigen::RowMajor>::InnerIterator it(by_parent, parent); it; ++it){
                        needed(it.col()) = T(1);
                    }
                }
                return reachable_indices<T>(rates, needed);
            }

            // A part of the nuclides, by their indices: takes vectors and matrices to the part and back.
            template<typename T>
            class NuclideSubset {
            public:
                NuclideSubset(Eigen::Index size, std::vector<int> indices)
                    : size_(size), indices_(std::move(indices)), position_(static_cast<std::size_t>(size), -1){
                    for(std::size_t k=0; k<indices_.size(); ++k){
                        position_[static_cast<std::size_t>(indices_[k])] = static_cast<int>(k);
                    }
                }

                Eigen::VectorX<T> reduce(const Eigen::VectorX<T>& full) const {
                    return full(indices_);
                }

                Eigen::VectorX<T> expand(const Eigen::VectorX<T>& part) const {
                    Eigen::VectorX<T> full = Eigen::VectorX<T>::Zero(size_);
                    full(indices_) = part;
                    return full;
                }

                // the entries of mat between the nuclides of the part, with the explicit zeros
                Eigen::SparseMatrix<T> reduce(const Eigen::SparseMatrix<T>& mat) const {
                    if(mat.size() == 0){
                        return mat;
                    }
                    std::vector<Eigen::Triplet<T>> entries;
                    entries.reserve(static_cast<std::size_t>(mat.nonZeros()));
                    for(Eigen::Index col=0; col<mat.outerSize(); ++col){
                        for(typename Eigen::SparseMatrix<T>::InnerIterator it(mat, col); it; ++it){
                            const int row_in_part = position(it.row());
                            const int col_in_part = position(it.col());
                            if((row_in_part >= 0) && (col_in_part >= 0)){
                                entries.emplace_back(row_in_part, col_in_part, it.value());
                            }
                        }
                    }
                    const auto n = static_cast<Eigen::Index>(indices_.size());
                    Eigen::SparseMatrix<T> part(n, n);
                    part.setFromTriplets(entries.begin(), entries.end());
                    return part;
                }

                // the entries of part, back in the pattern of full (0 for the entries outside the part)
                Eigen::SparseMatrix<T> expand(const Eigen::SparseMatrix<T>& part, const Eigen::SparseMatrix<T>& full) const {
                    Eigen::SparseMatrix<T> result = with_values<T>(full, T(0));
                    if(part.size() == 0){
                        return result;
                    }
                    for(Eigen::Index col=0; col<result.outerSize(); ++col){
                        const int col_in_part = position(col);
                        if(col_in_part < 0){
                            continue;
                        }
                        for(typename Eigen::SparseMatrix<T>::InnerIterator it(result, col); it; ++it){
                            const int row_in_part = position(it.row());
                            if(row_in_part >= 0){
                                it.valueRef() = part.coeff(row_in_part, col_in_part);
                            }
                        }
                    }
                    return result;
                }

                // a gradient of the part, back to all the nuclides
                StepsGradient<T> expand(StepsGradient<T> g, const Eigen::SparseMatrix<T>& decay_mat,
                                        const Eigen::SparseMatrix<T>& reaction_mat) const {
                    for(auto& nt: g.nt){
                        nt = expand(nt);
                    }
                    g.d_n0 = expand(g.d_n0);
                    g.d_decay_mat = expand(g.d_decay_mat, decay_mat);
                    if(reaction_mat.size() > 0){
                        g.d_reaction_mat = expand(g.d_reaction_mat, reaction_mat);
                    }
                    return g;
                }

            private:
                int position(Eigen::Index full_index) const {
                    return position_[static_cast<std::size_t>(full_index)];
                }

                Eigen::Index size_;
                std::vector<int> indices_;
                // the index in the part of each nuclide, -1 if it is not in the part
                std::vector<int> position_;
            };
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
        // The LU factors of each step are kept for the adjoint up to detail::MAX_KEPT_BYTES; a step after that is
        // factorised again in the adjoint.
        //
        // reachable_only solves only the nuclides that are needed (see detail::needed_nuclides). This is much faster
        // for a full library. All the results are the same (a parent with no atoms has a gradient of exactly 0 for all
        // its entries), except dJ/dn0 of a nuclide that is left out: it is then 0, not the effect of atoms of it at
        // the start.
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
            Eigen::VectorX<T> n0 = io::helpers::vector_from_inventory<T>(model.nuclides);
            if(w.size() != n0.size()){
                throw std::invalid_argument("CRAM48 gradient: the weights must have the size of the inventory.\n");
            }
            const auto clean = [](const Eigen::VectorX<T>& n){ return io::helpers::clean_between_steps<T>(n); };
            const auto clean_adjoint = [](Eigen::VectorX<T> nbar){ return detail::clean_adjoint<T>(std::move(nbar)); };
            if(!reachable_only){
                const detail::StepMatrices<T> matrices(decay_mat, reaction_mat, steps, spectrum_total);
                return detail::steps_gradient<T>(steps, matrices, spectrum_total, std::move(n0), w, clean, clean_adjoint);
            }

            const detail::NuclideSubset<T> part(n0.size(), detail::needed_nuclides<T>(decay_mat, reaction_mat, n0));
            const Eigen::SparseMatrix<T> part_decay_mat = part.reduce(decay_mat);
            const Eigen::SparseMatrix<T> part_reaction_mat = part.reduce(reaction_mat);
            const detail::StepMatrices<T> matrices(part_decay_mat, part_reaction_mat, steps, spectrum_total);
            // the cleaning is of all the nuclides (the sink is at a fixed index)
            const auto part_clean = [&](const Eigen::VectorX<T>& n){ return part.reduce(clean(part.expand(n))); };
            const auto part_clean_adjoint = [&](const Eigen::VectorX<T>& nbar){
                return part.reduce(clean_adjoint(part.expand(nbar)));
            };
            return part.expand(detail::steps_gradient<T>(steps, matrices, spectrum_total, part.reduce(n0), part.reduce(w),
                                                         part_clean, part_clean_adjoint),
                               decay_mat, reaction_mat);
        }

    }
}

#endif
