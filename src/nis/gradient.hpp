#ifndef NIS_GRADIENT_HPP
#define NIS_GRADIENT_HPP

// The gradient of a result of a model with respect to its inputs: the inventory at the start, the
// length and the flux of each step, the flux of each group of the spectrum, each cross section value,
// and the entries of the decay matrix.
//
// The result is J = w . n(end of the last step), for weights w that you choose. For example w = e_i is the
// atoms of nuclide i, and w = the decay heat of one atom of each nuclide (decay constant times energy) is the
// decay heat. One forward and one adjoint solve for each step give all the gradients (nis/cram_adjoint.hpp),
// then the chain rule through the reaction matrix gives the spectrum and cross section gradients
// (data::reaction_matrix_gradient).

#include <optional>
#include <stdexcept>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Sparse>

#include "nis/cram_adjoint.hpp"
#include "nis/model.hpp"
#include "nis/solver.hpp"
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
        };

        // The same model as compute_steps, with the reaction matrix made from reaction_data and model.spectrum.
        // No model.spectrum is decay only (the reaction gradients are then empty).
        // No spectrum_total uses the total of model.spectrum, the same as compute_steps in python.
        // reachable_only: only the nuclides that the start can reach are solved (see compute_steps_gradient).
        inline ModelGradient compute_model_gradient(const core::BasicModel<double>& model,
                                                    const Eigen::SparseMatrix<double>& decay_mat,
                                                    const data::ReactionData& reaction_data,
                                                    const Eigen::VectorX<double>& w,
                                                    const data::FissionYieldData* fission_yields = nullptr,
                                                    std::optional<double> spectrum_total = std::nullopt,
                                                    bool reachable_only = false){
            ModelGradient g;
            if(model.spectrum == nullptr){
                g.steps = compute_steps_gradient<double>(model, decay_mat, Eigen::SparseMatrix<double>(), 0.0, w, reachable_only);
                return g;
            }
            const core::Spectrum<double>& spectrum = *model.spectrum;
            double total = 0.0;
            for(const auto v: spectrum.y()){
                total += v;
            }
            const bool normalise = !spectrum_total.has_value();
            if(spectrum_total.has_value()){
                total = spectrum_total.value();
            }

            // the reaction matrix with all the entries that the data can have, so that a reaction with no rate
            // in this spectrum still gets a gradient
            const Eigen::SparseMatrix<double> reaction_mat =
                data::construct_reaction_matrix(reaction_data, spectrum, fission_yields)
                + data::reaction_matrix_pattern(reaction_data, fission_yields);
            g.steps = compute_steps_gradient<double>(model, decay_mat, reaction_mat, total, w, reachable_only);

            const data::ReactionGradient rg = data::reaction_matrix_gradient(reaction_data, spectrum,
                                                                             g.steps.d_reaction_mat, fission_yields);
            g.d_spectrum = rg.d_spectrum;
            g.d_xs_values = rg.d_xs_values;

            // scale = flux 1e-4 / total for a step with a flux, and total = sum of the spectrum,
            // so d(scale)/d(y_g) = -scale/total
            if(normalise){
                const auto steps = time_steps(model);
                double d_total = 0.0;
                for(std::size_t s=0; s<steps.size(); ++s){
                    if(steps[s].flux.has_value() && (steps[s].flux.value() > 0.0)){
                        d_total -= g.steps.d_scale[s]*flux_scale(steps[s], total)/total;
                    }
                }
                for(auto& d: g.d_spectrum){
                    d += d_total;
                }
            }
            return g;
        }

    }
}

#endif
