#ifndef DATA_REACTION_INTERNAL_HPP
#define DATA_REACTION_INTERNAL_HPP

// The parts that the reaction matrix (reaction.cpp) and its gradient (reaction_gradient.cpp) share.
// Not part of the public API.

#include <algorithm>
#include <cstddef>
#include <map>
#include <optional>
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

            // MT=4 and MT=5 move the parent to one product (no split by state): the product, and if the parent is lost
            struct Transfer {
                int product;
                bool parent_loss;
            };

            inline bool is_transfer_mt(int mt_number){
                return (mt_number == INELASTIC_MT) || (mt_number == ANYTHING_MT);
            }

            // the transfer of an MT=4 or MT=5 cross section, none if it makes no change
            inline std::optional<Transfer> transfer_of(const CrossSection& xs){
                if(xs.mt_number == INELASTIC_MT){
                    // (n,n') to an isomer we don't track gives the target again, so there is no change
                    const int product = inelastic_product(xs);
                    if((xs.final_state <= 0) || !is_tracked(product)){
                        return std::nullopt;
                    }
                    return Transfer{product, true};
                }
                if(xs.mt_number == ANYTHING_MT){
                    const int product = anything_product(xs);
                    // the free neutron is not tracked
                    if((xs.product_za <= 0) || (product/10 == 1)){
                        return std::nullopt;
                    }
                    // the emitted light particles are added, but are not a loss. If we don't track this isomer, the
                    // atoms go to the ground state.
                    return Transfer{tracked_or_ground(product), !is_light_particle(product/10)};
                }
                return std::nullopt;
            }

            // the cross sections that construct_reaction_matrix uses (the data can be made by hand, so check again)
            inline bool is_used(const CrossSection& xs){
                return is_transfer_mt(xs.mt_number) ? transfer_of(xs).has_value() : is_reaction_mt(xs.mt_number);
            }

            // (parent ZAI, MT) of a reaction
            using ReactionKey = std::pair<int, int>;

            // the rates of one reaction, before the split by residual state
            struct ReactionRates {
                // the MF=3 total
                double total = 0.;
                // the MF=10 rate to each state
                std::map<int, double> states;

                // adds the rate of one cross section: MF=3 (all the states) or MF=10 (one state)
                void add(int final_state, double rate){
                    if(final_state == ALL_STATES){
                        total += rate;
                    }
                    else{
                        states[final_state] += rate;
                    }
                }

                double states_sum() const {
                    double sum = 0.;
                    for(const auto& [state, rate]: states){
                        sum += rate;
                    }
                    return sum;
                }
            };

            // The energy grids of the data, by number. The data has only a few grids, so each cross section gets the
            // number of its grid once (one lookup), and then all that is made for a grid is found by its number.
            class EnergyGrids {
            public:
                explicit EnergyGrids(const ReactionData& reaction_data){
                    std::map<std::vector<double>, std::size_t> number_of;
                    grid_of_.reserve(reaction_data.size());
                    for(const auto& xs: reaction_data){
                        const auto [it, is_new] = number_of.try_emplace(xs.energies, energies_.size());
                        if(is_new){
                            energies_.push_back(&xs.energies);
                        }
                        grid_of_.push_back(it->second);
                    }
                }

                std::size_t size() const {
                    return energies_.size();
                }

                // the number of the grid of cross section xs_index of the data
                std::size_t of(std::size_t xs_index) const {
                    return grid_of_[xs_index];
                }

                const std::vector<double>& energies(std::size_t grid) const {
                    return *energies_[grid];
                }

            private:
                // points into the data, which must stay in place
                std::vector<const std::vector<double>*> energies_;
                std::vector<std::size_t> grid_of_;
            };

            // The flux of each group on each energy grid of the data. The spectrum is converted once for each grid,
            // when the grid is first used.
            class GridFlux {
            public:
                GridFlux(const ReactionData& reaction_data, const core::Spectrum<double>& spectrum)
                    : spectrum_(spectrum), grids_(reaction_data), flux_(grids_.size()) {}

                const EnergyGrids& grids() const {
                    return grids_;
                }

                const std::vector<double>& on(std::size_t grid){
                    std::optional<std::vector<double>>& flux = flux_[grid];
                    if(!flux.has_value()){
                        flux = core::convert_by_lethargy<double>(spectrum_, grids_.energies(grid)).ycopy();
                    }
                    return flux.value();
                }

                // the flux on the grid of cross section xs_index
                const std::vector<double>& of_cross_section(std::size_t xs_index){
                    return on(grids_.of(xs_index));
                }

                // the rate of cross section xs_index in cm^2 (times the flux)
                double collapse(std::size_t xs_index, const CrossSection& xs){
                    check_cross_section(xs.energies, xs.values);
                    return collapse_on_groups(of_cross_section(xs_index), xs.values);
                }

            private:
                const core::Spectrum<double>& spectrum_;
                const EnergyGrids grids_;
                std::vector<std::optional<std::vector<double>>> flux_;
            };
        }
    }
}

#endif
