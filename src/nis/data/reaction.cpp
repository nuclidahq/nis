#include <algorithm>
#include <cmath>
#include <cassert>
#include <map>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include "nis/maths.hpp"
#include "nis/nuclides.hpp"
#include "nis/spectrum.hpp"
#include "nis/zai.hpp"

#include "nis/data/reaction.hpp"
#include "nis/data/reaction_internal.hpp"

namespace nis {
    namespace data {

        bool is_reaction_mt(int mt_number){
            return (mt_number == FISSION_MT) || (REACTION_MAP.count(mt_number) == 1);
        }

        int breakup_reaction_mt(int lr){
            return (REACTION_MAP.count(lr) == 1) ? lr : 0;
        }

        bool is_light_particle(int za){
            return (za == 1) || (za == 1001) || (za == 1002) || (za == 1003) || (za == 2003) || (za == 2004);
        }

        ReactionProductT compute_reaction_products(int parent_zai, int mt_number, int final_state){
            if(mt_number == FISSION_MT){
                // the fission products come from the yields (construct_reaction_matrix), not from here
                return ReactionProductT(-1, {});
            }

            if(REACTION_MAP.count(mt_number) == 0){
                throw std::invalid_argument("MT=" + std::to_string(mt_number) + " is not a supported reaction");
            }

            const ReactionChange& change = REACTION_MAP.at(mt_number);
            const zai::triple parent_triple = zai::decompose(parent_zai);
            const int z = std::get<0>(parent_triple) + change.dz;
            const int a = std::get<1>(parent_triple) + change.da;

            // no heavy residual, e.g. C12 (n,n3a): the last secondary is the residual
            if((z == 0) && (a == 0) && !change.secondaries.empty()){
                std::vector<int> secondaries = change.secondaries;
                const int residual = secondaries.back();
                secondaries.pop_back();
                return ReactionProductT(residual, secondaries);
            }

            // unphysical residual, i.e. (n,a) on a very light target
            if((z < 0) || (a < z) || (a <= 0)){
                return ReactionProductT(-1, change.secondaries);
            }

            return ReactionProductT(zai::make(z, a, final_state), change.secondaries);
        }

        std::map<int, double> split_rate_by_state(double total_rate, const std::map<int, double>& state_rates){
            double states_sum = 0.;
            for(const auto& state_rate: state_rates){
                states_sum += state_rate.second;
            }

            // no split, all to the ground state
            if(states_sum <= 0.){
                return {{0, total_rate}};
            }

            std::map<int, double> split;
            const bool has_ground = state_rates.count(0) == 1;
            if(!has_ground && (states_sum <= total_rate)){
                // the isomers as given, the rest to the ground state
                split = state_rates;
                split[0] = total_rate - states_sum;
                return split;
            }

            // use MF=10 for the fractions only, so the total stays the same
            for(const auto& state_rate: state_rates){
                split[state_rate.first] = total_rate*state_rate.second/states_sum;
            }
            return split;
        }

        void internal::check_cross_section(const std::vector<double>& xs_energies, const std::vector<double>& xs_values){
            if((xs_energies.size() < 2) || (xs_energies.size() != xs_values.size())){
                throw std::invalid_argument("Cross section must have at least 2 points and the same number of energies and values");
            }
        }

        double internal::collapse_on_groups(const std::vector<double>& group_flux, const std::vector<double>& xs_values){
            // because it is INT=1 (constant) the last value has no bin, so we leave it out
            assert(group_flux.size() + 1 == xs_values.size());
            double d_product = 0;
            for(std::size_t i = 0; i < group_flux.size(); ++i){
                d_product += group_flux[i]*xs_values[i];
            }
            return d_product*BARN_TO_CM2;
        }

        double collapse_cross_section(const core::Spectrum<double>& in_spectrum,
                                      const std::vector<double>& xs_energies,
                                      const std::vector<double>& xs_values){
            internal::check_cross_section(xs_energies, xs_values);
            const core::Spectrum<double> data_spectrum = core::convert_by_lethargy<double>(in_spectrum, xs_energies);
            return internal::collapse_on_groups(data_spectrum.y(), xs_values);
        }

        void add_reaction_rate(Eigen::SparseMatrix<double>& reaction_mat, const std::map<int, int>& zai_map,
                               int parent_zai, int mt_number, double rate, int final_state){
            if((zai_map.count(parent_zai) == 0) || (rate <= 0.)){
                return;
            }
            const int za_index = zai_map.at(parent_zai);

            // the diagonal is the rate lost from the parent
            reaction_mat.coeffRef(za_index, za_index) -= rate;

            const ReactionProductT products = compute_reaction_products(parent_zai, mt_number, final_state);
            std::vector<int> daughters = std::get<1>(products);
            daughters.emplace_back(std::get<0>(products));
            for(auto daughter_zai: daughters){
                // the sink is the last row
                const int dza_index = zai_map.count(daughter_zai) == 1 ? zai_map.at(daughter_zai) : SINK_INDEX;
                reaction_mat.coeffRef(za_index, dza_index) += rate;
            }
        }

        // adds the rate from the parent to the product (or the sink), and the loss of the parent if asked
        void _add_transfer(Eigen::SparseMatrix<double>& reaction_mat, int parent_zai, int product_zai,
                           double rate, bool parent_loss){
            if((ZAI_MAP.count(parent_zai) == 0) || (rate <= 0.)){
                return;
            }
            const int za_index = ZAI_MAP.at(parent_zai);
            if(parent_loss){
                reaction_mat.coeffRef(za_index, za_index) -= rate;
            }
            const int dza_index = ZAI_MAP.count(product_zai) == 1 ? ZAI_MAP.at(product_zai) : SINK_INDEX;
            reaction_mat.coeffRef(za_index, dza_index) += rate;
        }

        namespace {

            // the fission rate in each group of the cross section, of a parent with yields
            struct FissionGroupRates {
                std::vector<double> bounds;
                std::vector<double> rates;
            };

            // (parent ZAI, product ZAI, parent loss) of MT=4 and MT=5
            using TransferKey = std::tuple<int, int, bool>;

            // the rates of all the reactions, before they go into the matrix
            struct CollapsedRates {
                // the reactions that are split by residual state
                std::map<internal::ReactionKey, internal::ReactionRates> split;
                // fission of a parent with yields, by parent
                std::map<int, FissionGroupRates> fission;
                // MT=4 and MT=5. MF=3 MT=5 is not used, as it does not always agree with the sum in MF=10.
                std::map<TransferKey, double> transfers;
            };

            CollapsedRates collapse_reactions(const ReactionData& reaction_data, const core::Spectrum<double>& spectrum,
                                              const FissionYieldData* fission_yields){
                CollapsedRates rates;
                internal::GridFlux grid_flux(reaction_data, spectrum);
                for(std::size_t i = 0; i < reaction_data.size(); ++i){
                    const CrossSection& xs = reaction_data[i];
                    if(!internal::is_used(xs)){
                        continue;
                    }
                    if(internal::is_transfer_mt(xs.mt_number)){
                        const internal::Transfer transfer = internal::transfer_of(xs).value();
                        rates.transfers[{xs.parent_zai, transfer.product, transfer.parent_loss}] += grid_flux.collapse(i, xs);
                    }
                    else if(internal::uses_yields(xs, fission_yields)){
                        internal::check_cross_section(xs.energies, xs.values);
                        const std::vector<double>& flux = grid_flux.of_cross_section(i);
                        FissionGroupRates& f = rates.fission[xs.parent_zai];
                        f.bounds = xs.energies;
                        f.rates.assign(flux.size(), 0.0);
                        for(std::size_t g = 0; g < flux.size(); ++g){
                            f.rates[g] = flux[g]*xs.values[g]*BARN_TO_CM2;
                        }
                    }
                    else{
                        rates.split[{xs.parent_zai, xs.mt_number}].add(xs.final_state, grid_flux.collapse(i, xs));
                    }
                }
                return rates;
            }

            void add_split_reactions(Eigen::SparseMatrix<double>& reaction_mat,
                                     const std::map<internal::ReactionKey, internal::ReactionRates>& split){
                for(const auto& [key, r]: split){
                    const auto [parent_zai, mt_number] = key;
                    for(const auto& [state, rate]: split_rate_by_state(r.total, r.states)){
                        add_reaction_rate(reaction_mat, ZAI_MAP, parent_zai, mt_number, rate,
                                          internal::tracked_final_state(parent_zai, mt_number, state));
                    }
                }
            }

            // fission: the parent is lost at the fission rate, each product is made at the rate times its yield
            void add_fission(Eigen::SparseMatrix<double>& reaction_mat, const std::map<int, FissionGroupRates>& fission,
                             const FissionYieldData& fission_yields){
                for(const auto& [parent_zai, f]: fission){
                    double total = 0.;
                    for(const auto r: f.rates){
                        total += r;
                    }
                    if((total <= 0.) || !internal::is_tracked(parent_zai)){
                        continue;
                    }
                    const int parent_index = ZAI_MAP.at(parent_zai);
                    reaction_mat.coeffRef(parent_index, parent_index) -= total;
                    for(const auto& [product, y]: weighted_yields(fission_yields.at(parent_zai), f.bounds, f.rates)){
                        // if we don't track this isomer, the atoms go to the ground state
                        _add_transfer(reaction_mat, parent_zai, internal::tracked_or_ground(product), total*y, false);
                    }
                }
            }

            void add_transfers(Eigen::SparseMatrix<double>& reaction_mat, const std::map<TransferKey, double>& transfers){
                for(const auto& [key, rate]: transfers){
                    const auto [parent_zai, product_zai, parent_loss] = key;
                    _add_transfer(reaction_mat, parent_zai, product_zai, rate, parent_loss);
                }
            }

            // the entries of one path of a split reaction (see add_reaction_rate)
            void add_path_entries(std::vector<Eigen::Triplet<double>>& entries, int parent_index, int parent_zai,
                                  int mt_number, int final_state){
                const auto [residual, secondaries] = compute_reaction_products(parent_zai, mt_number, final_state);
                entries.emplace_back(parent_index, parent_index, 0.0);
                for(const int daughter_zai: secondaries){
                    entries.emplace_back(parent_index, internal::index_or_sink(daughter_zai), 0.0);
                }
                entries.emplace_back(parent_index, internal::index_or_sink(residual), 0.0);
            }

            // the entries that one cross section can add, for any spectrum and any values
            void add_entries_of(std::vector<Eigen::Triplet<double>>& entries, const CrossSection& xs,
                                const FissionYieldData* fission_yields){
                const int p = ZAI_MAP.at(xs.parent_zai);
                if(internal::is_transfer_mt(xs.mt_number)){
                    const internal::Transfer transfer = internal::transfer_of(xs).value();
                    if(transfer.parent_loss){
                        entries.emplace_back(p, p, 0.0);
                    }
                    entries.emplace_back(p, internal::index_or_sink(transfer.product), 0.0);
                    return;
                }
                if(internal::uses_yields(xs, fission_yields)){
                    entries.emplace_back(p, p, 0.0);
                    for(const auto& set: fission_yields->at(xs.parent_zai).yields){
                        for(const auto& [product, y]: set){
                            entries.emplace_back(p, internal::index_or_sink(internal::tracked_or_ground(product)), 0.0);
                        }
                    }
                    return;
                }
                // split_rate_by_state can give a rate to the ground state for all the data, and to the state of xs
                add_path_entries(entries, p, xs.parent_zai, xs.mt_number,
                                 internal::tracked_final_state(xs.parent_zai, xs.mt_number, 0));
                if(xs.final_state != ALL_STATES){
                    add_path_entries(entries, p, xs.parent_zai, xs.mt_number,
                                     internal::tracked_final_state(xs.parent_zai, xs.mt_number, xs.final_state));
                }
            }
        }

        Eigen::SparseMatrix<double> construct_reaction_matrix(const ReactionData& reaction_data,
                                                  const core::Spectrum<double>& in_spectrum,
                                                  const FissionYieldData* fission_yields){
            // collapse all first, then split each reaction by residual state
            const CollapsedRates rates = collapse_reactions(reaction_data, in_spectrum, fission_yields);
            Eigen::SparseMatrix<double> reaction_mat(ZAI_SIZE, ZAI_SIZE);
            add_split_reactions(reaction_mat, rates.split);
            if(!rates.fission.empty()){
                add_fission(reaction_mat, rates.fission, *fission_yields);
            }
            add_transfers(reaction_mat, rates.transfers);
            reaction_mat.makeCompressed();
            return reaction_mat;
        }

        Eigen::SparseMatrix<double> reaction_matrix_pattern(const ReactionData& reaction_data,
                                                            const FissionYieldData* fission_yields){
            // from the paths of the data, not from the rates: a cross section with all its values 0 has entries too
            std::vector<Eigen::Triplet<double>> entries;
            for(const auto& xs: reaction_data){
                if(internal::is_used(xs) && internal::is_tracked(xs.parent_zai)){
                    add_entries_of(entries, xs, fission_yields);
                }
            }
            Eigen::SparseMatrix<double> pattern(ZAI_SIZE, ZAI_SIZE);
            pattern.setFromTriplets(entries.begin(), entries.end());
            return pattern;
        }

    }
}
