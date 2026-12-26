#include <stdexcept>
#include <string>

#include "nis/uncertainty/linear_detail.hpp"

// First order uncertainty propagation with the exact derivatives of the CRAM48 solution.
//
// CRAM48 in the incomplete partial fraction form (as core::cram48::solve) is
//     n_0 = alpha_0*n,   n_i = n_{i-1} + 2 Re(alpha_i (A - theta_i I)^-1 n_{i-1}),   i = 1..24
// with A = M^T dt. Its derivative for a change dA of the matrix is
//     dn_0 = alpha_0*dn, dn_i = dn_{i-1} + 2 Re(alpha_i (A - theta_i I)^-1 (dn_{i-1} - dA x_i))
// where x_i = (A - theta_i I)^-1 n_{i-1} is a vector of the nominal solve. So each parameter needs one
// back-substitution for each pole with the LU factorisation of the nominal solve (core::cram48::solve_visiting):
// no new factorisation. This is the derivative of the rational approximation that NIS uses, so it is the derivative
// of the NIS result, to the accuracy of CRAM48. The steps are done one after the other, with the derivative of the
// result of each step as the start of the next.
//
// The adjoint (Options::derivatives "adjoint") gives the same first order uncertainties of the totals (the activity
// and the decay heat) and of the budget nuclides, but not of each nuclide. It goes back from each result w . n(t_k):
// one transpose solve for each pole of each step back to the start, for each result, and not one solve for each
// parameter. So it is quicker when there are many parameters (i.e. fission yields) and not many steps. The transpose
// solves need the LU factors of all the steps, so they are kept (nis/cram_adjoint.hpp). With the adjoint z_k of a pole
// and y_k = (A - theta_k I)^-1 x_{k-1} of the forward solve, the derivative for a change dA of the matrix is
//     dJ = -2 Re(sum_k alpha_k z_k^T dA y_k)
// and the clean between the steps (no negative atoms, no sink) sets the adjoint of those nuclides to 0.

// The parts of the method are in linear_detail.hpp, each with one job.

namespace nis {
    namespace uncertainty {

        namespace detail {
            namespace linear {
                void check_derivatives(const std::string& derivatives){
                    if((derivatives != "forward") && (derivatives != "adjoint")){
                        throw std::invalid_argument("derivatives must be forward or adjoint, not " + derivatives);
                    }
                }
            }
        }

        UncertaintyResult propagate_linear(const core::BasicModel<double>& model,
                                           const NuclearData& nuclear_data,
                                           const Options& options){
            namespace linear = detail::linear;
            linear::check_derivatives(options.derivatives);
            const detail::Setup setup = detail::make_setup(model, nuclear_data, options);
            const linear::ReducedProblem problem = linear::reduced_problem(setup, model);
            UncertaintyResult result = (options.derivatives == "adjoint") ? linear::adjoint(setup, problem, model, options)
                                                                          : linear::forward(setup, problem, model, options);
            result.method = "linear";
            result.parameters = detail::parameter_infos(setup);
            result.warnings = setup.warnings;
            return result;
        }

    }
}
