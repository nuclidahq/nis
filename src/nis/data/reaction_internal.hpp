#ifndef DATA_REACTION_INTERNAL_HPP
#define DATA_REACTION_INTERNAL_HPP

// The parts that the reaction matrix (reaction.cpp) and its gradient (reaction_gradient.cpp) share.
// Not part of the public API.

#include <algorithm>
#include <cstddef>
#include <map>
#include <tuple>
#include <utility>
#include <vector>

#include "nis/nuclides.hpp"
#include "nis/spectrum.hpp"
#include "nis/zai.hpp"
#include "nis/data/fission_yields.hpp"
#include "nis/data/reaction.hpp"

namespace nis {
    namespace data {
        namespace internal {

            void check_cross_section(const std::vector<double>& xs_energies, const std::vector<double>& xs_values);

            // the flux of each group of the cross section, dotted with its values, in cm^2
            double collapse_on_groups(const std::vector<double>& group_flux, const std::vector<double>& xs_values);

            // One term of the conversion by lethargy from the groups of a spectrum to the groups of an energy grid:
            // out[h] = sum of weight in[g], with the same weights as core::convert_by_lethargy.
            struct ConversionTerm {
                std::size_t out;
                std::size_t in;
                double weight;
            };

            // all the terms, for ascending bounds. One pass over both bounds, so the cost is that of one conversion.
            std::vector<ConversionTerm> lethargy_conversion(const std::vector<double>& in_bounds,
                                                            const std::vector<double>& out_bounds);

            inline bool is_tracked(int zai){
                return ZAI_MAP.count(zai) == 1;
            }

            // the index of a nuclide in the reaction matrix, the sink if it is not tracked
            inline int index_or_sink(int zai){
                const auto it = ZAI_MAP.find(zai);
                return (it == ZAI_MAP.end()) ? SINK_INDEX : it->second;
            }

            // an isomer that is not tracked goes to the ground state
            inline int tracked_or_ground(int zai){
                return is_tracked(zai) ? zai : (zai/10)*10;
            }

            // the final state of a path: a residual isomer that is not tracked goes to the ground state
            inline int tracked_final_state(int parent_zai, int mt_number, int state){
                const int residual = std::get<0>(compute_reaction_products(parent_zai, mt_number, state));
                return ((residual >= 0) && !is_tracked(residual)) ? 0 : state;
            }

            // fission (all the states) of a parent that has yields: it makes the fission products
            inline bool uses_yields(const CrossSection& xs, const FissionYieldData* fission_yields){
                return (xs.mt_number == FISSION_MT) && (fission_yields != nullptr)
                       && (fission_yields->count(xs.parent_zai) == 1) && (xs.final_state == ALL_STATES);
            }

            // a reaction that is split by residual state (split_rate_by_state): not MT=4 or 5, and not fission with yields
            inline bool is_split_by_state(const CrossSection& xs, const FissionYieldData* fission_yields){
                return (xs.mt_number != INELASTIC_MT) && (xs.mt_number != ANYTHING_MT) && is_reaction_mt(xs.mt_number)
                       && !uses_yields(xs, fission_yields);
            }

            // the product of MT=4 (an isomer of the parent) and of MT=5 (product_za and the state)
            inline int inelastic_product(const CrossSection& xs){
                return zai::make(zai::get_z(xs.parent_zai), zai::get_a(xs.parent_zai), xs.final_state);
            }
            inline int anything_product(const CrossSection& xs){
                return xs.product_za*10 + std::max(xs.final_state, 0);
            }

            // (parent ZAI, MT) of a reaction
            using ReactionKey = std::pair<int, int>;

            // the rates of one reaction, before the split by residual state
            struct ReactionRates {
                // the MF=3 total
                double total = 0.;
                // the MF=10 rate to each state
                std::map<int, double> states;

                double states_sum() const {
                    double sum = 0.;
                    for(const auto& [state, rate]: states){
                        sum += rate;
                    }
                    return sum;
                }
            };

            // The flux of each group on each energy grid of the data. The data has only a few grids, so the spectrum
            // is converted once for each.
            class GridFlux {
            public:
                explicit GridFlux(const core::Spectrum<double>& spectrum) : spectrum_(spectrum) {}

                const std::vector<double>& on(const std::vector<double>& energies){
                    auto it = flux_.find(energies);
                    if(it == flux_.end()){
                        it = flux_.emplace(energies, core::convert_by_lethargy<double>(spectrum_, energies).ycopy()).first;
                    }
                    return it->second;
                }

                // the rate of one cross section in cm^2 (times the flux)
                double collapse(const CrossSection& xs){
                    check_cross_section(xs.energies, xs.values);
                    return collapse_on_groups(on(xs.energies), xs.values);
                }

            private:
                const core::Spectrum<double>& spectrum_;
                std::map<std::vector<double>, std::vector<double>> flux_;
            };
        }
    }
}

#endif
