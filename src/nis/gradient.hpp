#ifndef NIS_GRADIENT_HPP
#define NIS_GRADIENT_HPP

// The gradient of a result of a model with respect to its inputs: the inventory at the start, the
// length and the flux of each step, the flux of each group of the spectrum, each cross section value,
// and the entries of the decay matrix.
//
// The result is J = w . n(end of the last step), for weights w that you choose. For example w = e_i is the
// atoms of nuclide i, and w = the decay heat of one atom of each nuclide (decay constant times energy) is the
// decay heat. One forward and one adjoint solve for each step give all the gradients (nis/steps_gradient.hpp),
// then the chain rule through the reaction matrix gives the spectrum and cross section gradients
// (data::reaction_matrix_gradient).

#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Sparse>

#include "nis/model.hpp"
#include "nis/solver.hpp"
#include "nis/steps_gradient.hpp"
#include "nis/data/fission_yields.hpp"
#include "nis/data/reaction.hpp"

namespace nis {
    namespace solver {

        struct ModelGradient {
            // the inventories, J, dJ/dn0, dJ/d(decay and reaction matrix entries), and dJ/d(dt, flux) of each step
            StepsGradient<double> steps;
            // dJ/d(model.spectrum->y()[g]). When the steps give a flux, the spectrum is normalised to it, so only its
            // shape matters: then the gradient includes the change of the total of the spectrum (if spectrum_total is
            // not given), and the gradient along the spectrum itself is 0.
            std::vector<double> d_spectrum;
            // for each cross section of reaction_data, dJ/d(values[h]) in 1/barn
            std::vector<std::vector<double>> d_xs_values;
            // for each cross section: dJ/d(scale), for all its values times the same scale
            std::vector<double> d_xs_scale;
        };

        namespace detail {

            // The reaction matrix with all the entries that the data can have, so that a reaction with no rate in
            // this spectrum still gets a gradient. The pattern depends only on the data: give it (reaction_pattern) to
            // make it once for more than one gradient.
            inline Eigen::SparseMatrix<double> reaction_matrix_with_all_entries(const data::ReactionData& reaction_data,
                                                                                const core::Spectrum<double>& spectrum,
                                                                                const data::FissionYieldData* fission_yields,
                                                                                const Eigen::SparseMatrix<double>* reaction_pattern){
                const Eigen::SparseMatrix<double> reaction_mat = data::construct_reaction_matrix(reaction_data, spectrum,
                                                                                                 fission_yields);
                if(reaction_pattern == nullptr){
                    return reaction_mat + data::reaction_matrix_pattern(reaction_data, fission_yields);
                }
                if((reaction_pattern->rows() != reaction_mat.rows()) || (reaction_pattern->cols() != reaction_mat.cols())){
                    throw std::invalid_argument("The reaction pattern must have the size of the reaction matrix.\n");
                }
                return reaction_mat + *reaction_pattern;
            }

            // dJ/d(total of the spectrum), when the spectrum of each step with a flux is normalised to the total:
            // scale = flux 1e-4 / total, so d(scale)/d(total) = -scale/total
            inline double spectrum_total_gradient(const std::vector<core::TimeStep<double>>& steps,
                                                  const std::vector<double>& d_scale, double total){
                double d_total = 0.0;
                for(std::size_t s=0; s<steps.size(); ++s){
                    if(steps[s].flux.has_value() && (steps[s].flux.value() > 0.0)){
                        d_total -= d_scale[s]*flux_scale(steps[s], total)/total;
                    }
                }
                return d_total;
            }
        }

        // The same model as compute_steps, with the reaction matrix made from reaction_data and model.spectrum.
        // No model.spectrum is decay only (the reaction gradients are then empty).
        // No spectrum_total uses the total of model.spectrum, the same as compute_steps in python.
        // reachable_only: only the nuclides that are needed are solved (see compute_steps_gradient).
        // reaction_pattern: data::reaction_matrix_pattern(reaction_data, fission_yields), to make it once for more than
        // one gradient. No pattern makes it here.
        // StepAdjoint: the solver of each step and its gradient (see nis/step_adjoint.hpp), CRAM48 by default.
        template<typename StepAdjoint = core::cram48::StepAdjoint>
        ModelGradient compute_model_gradient(const core::BasicModel<double>& model,
                                                    const Eigen::SparseMatrix<double>& decay_mat,
                                                    const data::ReactionData& reaction_data,
                                                    const Eigen::VectorX<double>& w,
                                                    const data::FissionYieldData* fission_yields = nullptr,
                                                    std::optional<double> spectrum_total = std::nullopt,
                                                    bool reachable_only = false,
                                                    const Eigen::SparseMatrix<double>* reaction_pattern = nullptr){
            ModelGradient g;
            if(model.spectrum == nullptr){
                g.steps = compute_steps_gradient<double, StepAdjoint>(model, decay_mat, Eigen::SparseMatrix<double>(), 0.0, w, reachable_only);
                return g;
            }
            const core::Spectrum<double>& spectrum = *model.spectrum;
            const double total = spectrum_total_of(model, spectrum_total);
            const Eigen::SparseMatrix<double> reaction_mat =
                detail::reaction_matrix_with_all_entries(reaction_data, spectrum, fission_yields, reaction_pattern);
            g.steps = compute_steps_gradient<double, StepAdjoint>(model, decay_mat, reaction_mat, total, w, reachable_only);

            data::ReactionGradient chain = data::reaction_matrix_gradient(reaction_data, spectrum,
                                                                          g.steps.d_reaction_mat, fission_yields);
            g.d_spectrum = std::move(chain.d_spectrum);
            g.d_xs_values = std::move(chain.d_xs_values);
            g.d_xs_scale = std::move(chain.d_xs_scale);
            if(!spectrum_total.has_value()){
                const double d_total = detail::spectrum_total_gradient(time_steps(model), g.steps.d_scale, total);
                Eigen::Map<Eigen::VectorXd>(g.d_spectrum.data(), static_cast<Eigen::Index>(g.d_spectrum.size())).array() += d_total;
            }
            return g;
        }

    }
}

#endif
