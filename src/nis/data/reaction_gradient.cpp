// The chain rule through the reaction matrix: from dJ/dR, the gradient of a result J with respect to the entries of
// R = construct_reaction_matrix(...), to dJ/d(spectrum values) and dJ/d(cross section values).
//
// Each part of construct_reaction_matrix has its gradient here:
//  - the rate of a cross section is sum_g flux_g values_g (linear in both);
//  - the split of a reaction into its residual states (split_rate_by_state), which is not linear;
//  - each rate goes into R by add_reaction_rate or _add_transfer (linear);
//  - the flux on the energy grid of a cross section is linear in the spectrum (the conversion by lethargy).

#include <algorithm>
#include <cstddef>
#include <map>
#include <optional>
#include <stdexcept>
#include <tuple>
#include <vector>

#include "nis/nuclides.hpp"
#include "nis/spectrum.hpp"

#include "nis/data/fission_yields.hpp"
#include "nis/data/reaction.hpp"
#include "nis/data/reaction_internal.hpp"

namespace nis {
    namespace data {

        std::vector<internal::ConversionTerm> internal::lethargy_conversion(const std::vector<double>& in_bounds,
                                                                            const std::vector<double>& out_bounds){
            std::vector<ConversionTerm> terms;
            if((in_bounds.size() < 2) || (out_bounds.size() < 2)){
                return terms;
            }
            const std::size_t n_in = in_bounds.size() - 1;
            const std::size_t n_out = out_bounds.size() - 1;
            std::size_t g = 0;
            std::size_t h = 0;
            while((g < n_in) && (h < n_out)){
                const core::Edge<double> in_edge(in_bounds[g], in_bounds[g+1]);
                const core::Edge<double> out_edge(out_bounds[h], out_bounds[h+1]);
                const auto [overlaps, overlap] = core::get_overlap(in_edge, out_edge);
                if(overlaps){
                    // the same as the cfunc of convert_by_lethargy, for an input value of 1
                    const double weight = (in_edge.lower() <= 0) ? overlap.width()/in_edge.width()
                                                                 : overlap.log_ratio()/in_edge.log_ratio();
                    terms.push_back({h, g, weight});
                }
                if(in_bounds[g+1] < out_bounds[h+1]){
                    ++g;
                }
                else if(in_bounds[g+1] > out_bounds[h+1]){
                    ++h;
                }
                else{
                    ++g;
                    ++h;
                }
            }
            return terms;
        }

        namespace {

            using internal::ReactionKey;
            using internal::ReactionRates;

            // dJ/d(rate) of the path of each residual state of one reaction: to the ground state, and to each state
            // in the MF=10 data
            struct StatePaths {
                double ground = 0.;
                std::map<int, double> states;
            };

            // A kink: the reaction has MF=10 data, but all its state rates are 0 (no flux where the MF=10 data is).
            // There split_rate_by_state is not linear in the rates: a change of the total alone gives all to the
            // ground state, but a flux there gives the split of the MF=10 data. The gradient of the rates is then
            // for one cross section value alone, and the spectrum gradient is done for each group.
            struct Kink {
                bool has_ground = false;
                double total_rate = 0.;
                StatePaths paths;
            };

            // dJ/d(total rate) and dJ/d(rate of each state) of one reaction, through split_rate_by_state
            struct RateGradient {
                double total = 0.;
                std::map<int, double> states;
                std::optional<Kink> kink;
            };

            using RateGradients = std::map<ReactionKey, RateGradient>;

            // the rate of each group of the spectrum: in total (MF=3) and to each state (MF=10), of one reaction
            struct GroupRates {
                std::vector<double> total;
                std::map<int, std::vector<double>> states;
            };

            // dJ/d(rate of each group) of one cross section: the same value for all the groups, or (fission with
            // yields) a value for each group
            struct GroupRateGradient {
                double same = 0.;
                std::vector<double> by_group;

                bool is_zero() const {
                    return by_group.empty() ? (same == 0.0)
                                            : std::all_of(by_group.begin(), by_group.end(), [](double d){ return d == 0.0; });
                }
            };

            // add(g, dJ/d(rate of group g)) for each of the n_groups groups. The test of the kind is out of the loop.
            template<typename Add>
            void for_each_group(const GroupRateGradient& d_rate, std::size_t n_groups, const Add& add){
                if(d_rate.by_group.empty()){
                    for(std::size_t g=0; g<n_groups; ++g){
                        add(g, d_rate.same);
                    }
                    return;
                }
                for(std::size_t g=0; g<n_groups; ++g){
                    add(g, d_rate.by_group[g]);
                }
            }

            // The gradient of split_rate_by_state, for the rates r of one reaction and the paths of its states. These
            // functions are the cases of split_rate_by_state, in the same order.

            // no MF=10 data: all to the ground state
            RateGradient all_to_ground_gradient(const StatePaths& paths){
                RateGradient rg;
                rg.total = paths.ground;
                return rg;
            }

            // the isomers as given, the ground state gets total - sum
            RateGradient ground_gets_rest_gradient(const ReactionRates& r, const StatePaths& paths){
                RateGradient rg;
                rg.total = paths.ground;
                for(const auto& [state, rate]: r.states){
                    rg.states[state] = paths.states.at(state) - paths.ground;
                }
                return rg;
            }

            // rate of a state = total * s / S
            RateGradient fraction_gradient(const ReactionRates& r, const StatePaths& paths, double states_sum){
                double mean = 0.;
                for(const auto& [state, rate]: r.states){
                    mean += paths.states.at(state)*rate/states_sum;
                }
                RateGradient rg;
                rg.total = mean;
                for(const auto& [state, path]: paths.states){
                    rg.states[state] = r.total/states_sum*(path - mean);
                }
                return rg;
            }

            // MF=10 data with all the state rates 0 (see Kink)
            RateGradient kink_gradient(const ReactionRates& r, const StatePaths& paths){
                Kink kink;
                kink.has_ground = r.states.count(0) == 1;
                kink.total_rate = r.total;
                kink.paths = paths;
                RateGradient rg;
                // the total alone keeps the state rates at 0, so all goes to the ground state
                rg.total = paths.ground;
                // One state alone: with no ground state in the MF=10 data and a total above 0, the state is as
                // given and the ground state gets the rest. Else it is a fraction of a total of 0 (no change), or,
                // with the ground state in the data and a total above 0, a jump (no gradient), left 0.
                const bool as_given = !kink.has_ground && (r.total > 0.);
                for(const auto& [state, path]: paths.states){
                    rg.states[state] = as_given ? path - paths.ground : 0.;
                }
                rg.kink = std::move(kink);
                return rg;
            }

            RateGradient split_gradient(const ReactionRates& r, const StatePaths& paths){
                const double states_sum = r.states_sum();
                if(states_sum <= 0.){
                    return r.states.empty() ? all_to_ground_gradient(paths) : kink_gradient(r, paths);
                }
                if((r.states.count(0) == 0) && (states_sum <= r.total)){
                    return ground_gets_rest_gradient(r, paths);
                }
                return fraction_gradient(r, paths, states_sum);
            }

            // dJ/d(flux of group g of the spectrum) of a reaction at a kink, with the rates of the reaction for a
            // unit flux in each group of the spectrum
            double kink_group_gradient(const Kink& kink, const GroupRates& rates, std::size_t g){
                const double total = rates.total[g];
                double states_sum = 0.;
                for(const auto& [state, rate]: rates.states){
                    states_sum += rate[g];
                }
                if(states_sum <= 0.){
                    // no MF=10 data in this group: all to the ground state
                    return kink.paths.ground*total;
                }
                if(!kink.has_ground && ((kink.total_rate > 0.) || (states_sum <= total))){
                    // the isomers as given, the ground state gets the rest
                    double d = kink.paths.ground*total;
                    for(const auto& [state, rate]: rates.states){
                        d += rate[g]*(kink.paths.states.at(state) - kink.paths.ground);
                    }
                    return d;
                }
                // the fractions of the MF=10 data of this group. With the ground state in the data and a total
                // above 0, the split jumps to these fractions: this is the part of the gradient after the jump.
                double d = 0.;
                for(const auto& [state, rate]: rates.states){
                    d += total*rate[g]/states_sum*kink.paths.states.at(state);
                }
                return d;
            }

            // the cross sections that construct_reaction_matrix uses
            bool is_used(const CrossSection& xs){
                if(xs.mt_number == INELASTIC_MT){
                    return xs.final_state > 0;
                }
                if(xs.mt_number == ANYTHING_MT){
                    return xs.product_za > 0;
                }
                // the data can be made by hand, so check again
                return is_reaction_mt(xs.mt_number);
            }

            // The paths through dJ/dR: dJ/d(rate) of each way that construct_reaction_matrix adds a rate to R.
            class ReactionPaths {
            public:
                ReactionPaths(const Eigen::SparseMatrix<double>& d_reaction_mat, const FissionYieldData* fission_yields)
                    : d_mat_(d_reaction_mat), fission_yields_(fission_yields),
                      row_has_gradient_(rows_with_gradient(d_reaction_mat)) {}

                // Each path of a cross section is in the row of its parent in dJ/dR. So a parent with a row of 0 (for
                // example a nuclide that the start does not reach) has a gradient of exactly 0, and its cross sections
                // are skipped: for a material with no actinides, that skips the fission yields.
                bool has_gradient(int parent_zai) const {
                    const auto it = ZAI_MAP.find(parent_zai);
                    return (it != ZAI_MAP.end()) && row_has_gradient_[static_cast<std::size_t>(it->second)];
                }

                // the paths of the states of one reaction, with the states in r
                StatePaths state_paths(const ReactionKey& key, const ReactionRates& r) const {
                    StatePaths paths;
                    paths.ground = state_path(key, 0);
                    for(const auto& [state, rate]: r.states){
                        paths.states[state] = state_path(key, state);
                    }
                    return paths;
                }

                // dJ/d(rate) of a cross section that is not fission with yields: the same for all its groups
                double same_for_all_groups(const CrossSection& xs, const RateGradients& rate_gradients) const {
                    if(xs.mt_number == INELASTIC_MT){
                        // (n,n') to an isomer we don't track is no change
                        const int product = internal::inelastic_product(xs);
                        return internal::is_tracked(product) ? transfer_path(xs.parent_zai, product, true) : 0.0;
                    }
                    if(xs.mt_number == ANYTHING_MT){
                        const int product = internal::anything_product(xs);
                        // the free neutron is not tracked
                        if(product/10 == 1){
                            return 0.0;
                        }
                        const bool residual = !is_light_particle(product/10);
                        return transfer_path(xs.parent_zai, internal::tracked_or_ground(product), residual);
                    }
                    const auto it = rate_gradients.find({xs.parent_zai, xs.mt_number});
                    if(it == rate_gradients.end()){
                        return 0.0;
                    }
                    if(xs.final_state == ALL_STATES){
                        return it->second.total;
                    }
                    const auto state = it->second.states.find(xs.final_state);
                    return (state == it->second.states.end()) ? 0.0 : state->second;
                }

                // Fission with yields: the parent is lost at the fission rate, and product p is made at
                // sum_g rate_g Y_p(mid_g), which is linear in the rate of each group (see weighted_yields). The yields
                // at an energy are a mix of the yield sets, Y(E) = sum_k w_k(E) Y_k, so the path of each set is found
                // once, and the path of a group is the mix of these.
                std::vector<double> fission_by_group(const CrossSection& xs) const {
                    const std::size_t n_groups = xs.energies.size() - 1;
                    std::vector<double> d_rate(n_groups, 0.0);
                    if(!internal::is_tracked(xs.parent_zai)){
                        return d_rate;
                    }
                    const int p = ZAI_MAP.at(xs.parent_zai);
                    const FissionYields& yields = fission_yields_->at(xs.parent_zai);
                    const std::vector<double> set_paths = yield_set_paths(p, yields);
                    const double loss = -d_entry(p, p);
                    for(std::size_t g=0; g<n_groups; ++g){
                        const std::vector<double> weights = energy_weights(yields.energies,
                                                                           group_mid_energy(xs.energies[g], xs.energies[g+1]));
                        double grad = loss;
                        for(std::size_t k=0; k<weights.size(); ++k){
                            grad += weights[k]*set_paths[k];
                        }
                        d_rate[g] = grad;
                    }
                    return d_rate;
                }

            private:
                static std::vector<char> rows_with_gradient(const Eigen::SparseMatrix<double>& d_mat){
                    if((d_mat.rows() != ZAI_SIZE) || (d_mat.cols() != ZAI_SIZE)){
                        throw std::invalid_argument("The gradient of the reaction matrix must have the size of the reaction matrix.\n");
                    }
                    std::vector<char> has_gradient(static_cast<std::size_t>(d_mat.rows()), 0);
                    for(Eigen::Index col=0; col<d_mat.outerSize(); ++col){
                        for(Eigen::SparseMatrix<double>::InnerIterator it(d_mat, col); it; ++it){
                            if(it.value() != 0.0){
                                has_gradient[static_cast<std::size_t>(it.row())] = 1;
                            }
                        }
                    }
                    return has_gradient;
                }

                // dJ/dR(parent, daughter)
                double d_entry(int parent, int daughter) const {
                    return d_mat_.coeff(parent, daughter);
                }

                // dJ/d(rate) of add_reaction_rate: the parent loses the rate, each product (and secondary) gets it
                double reaction_path(int parent_zai, int mt_number, int final_state) const {
                    if(!internal::is_tracked(parent_zai)){
                        return 0.0;
                    }
                    const int p = ZAI_MAP.at(parent_zai);
                    const auto [residual, secondaries] = compute_reaction_products(parent_zai, mt_number, final_state);
                    double g = -d_entry(p, p);
                    for(const int daughter_zai: secondaries){
                        g += d_entry(p, internal::index_or_sink(daughter_zai));
                    }
                    return g + d_entry(p, internal::index_or_sink(residual));
                }

                // the path of one state of a reaction, a residual isomer that is not tracked goes to the ground state
                double state_path(const ReactionKey& key, int state) const {
                    const auto [parent_zai, mt_number] = key;
                    return reaction_path(parent_zai, mt_number, internal::tracked_final_state(parent_zai, mt_number, state));
                }

                // dJ/d(rate) of _add_transfer
                double transfer_path(int parent_zai, int product_zai, bool parent_loss) const {
                    if(!internal::is_tracked(parent_zai)){
                        return 0.0;
                    }
                    const int p = ZAI_MAP.at(parent_zai);
                    const double loss = parent_loss ? -d_entry(p, p) : 0.0;
                    return loss + d_entry(p, internal::index_or_sink(product_zai));
                }

                // the path of each yield set k without the loss of the parent: sum_p Y_kp dJ/dR(parent, p)
                std::vector<double> yield_set_paths(int p, const FissionYields& yields) const {
                    std::vector<double> paths(yields.yields.size(), 0.0);
                    for(std::size_t k=0; k<paths.size(); ++k){
                        for(const auto& [product, y]: yields.yields[k]){
                            paths[k] += y*d_entry(p, internal::index_or_sink(internal::tracked_or_ground(product)));
                        }
                    }
                    return paths;
                }

                const Eigen::SparseMatrix<double>& d_mat_;
                const FissionYieldData* fission_yields_;
                const std::vector<char> row_has_gradient_;
            };

            // The chain rule from dJ/dR back to the spectrum and the cross sections, in 4 parts (see compute).
            class ReactionMatrixChainRule {
            public:
                ReactionMatrixChainRule(const ReactionData& reaction_data, const core::Spectrum<double>& spectrum,
                                        const Eigen::SparseMatrix<double>& d_reaction_mat,
                                        const FissionYieldData* fission_yields)
                    : reaction_data_(reaction_data), spectrum_(spectrum), fission_yields_(fission_yields),
                      paths_(d_reaction_mat, fission_yields), flux_(reaction_data, spectrum),
                      terms_(flux_.grids().size()) {
                    for(const auto& xs: reaction_data_){
                        if(is_used(xs)){
                            internal::check_cross_section(xs.energies, xs.values);
                        }
                    }
                }

                ReactionGradient compute(){
                    const RateGradients rate_gradients = rate_gradients_of(collapse_split_reactions());
                    ReactionGradient result;
                    result.d_xs_values.resize(reaction_data_.size());
                    // dJ/d(flux of each group) on each energy grid, for the parts that are linear in the flux
                    std::vector<std::vector<double>> d_grid_flux(flux_.grids().size());
                    for(std::size_t i=0; i<reaction_data_.size(); ++i){
                        const CrossSection& xs = reaction_data_[i];
                        result.d_xs_values[i].assign(xs.values.size(), 0.0);
                        const std::optional<GroupRateGradient> d_rate = group_rate_gradient(xs, rate_gradients);
                        if(!d_rate.has_value()){
                            continue;
                        }
                        add_values_gradient(i, d_rate.value(), result.d_xs_values[i]);
                        if(!is_at_kink(xs, rate_gradients)){
                            add_flux_gradient(xs, d_rate.value(), d_grid_flux[flux_.grids().of(i)]);
                        }
                    }
                    result.d_spectrum = spectrum_gradient(d_grid_flux);
                    add_kinks_spectrum_gradient(rate_gradients, result.d_spectrum);
                    return result;
                }

            private:
                // 1. the rates of the reactions that are split by residual state, the same as construct_reaction_matrix
                std::map<ReactionKey, ReactionRates> collapse_split_reactions(){
                    std::map<ReactionKey, ReactionRates> rates;
                    for(std::size_t i=0; i<reaction_data_.size(); ++i){
                        const CrossSection& xs = reaction_data_[i];
                        if(!internal::is_split_by_state(xs, fission_yields_) || !paths_.has_gradient(xs.parent_zai)){
                            continue;
                        }
                        const double rate = internal::collapse_on_groups(flux_.of_cross_section(i), xs.values);
                        ReactionRates& r = rates[{xs.parent_zai, xs.mt_number}];
                        if(xs.final_state == ALL_STATES){
                            r.total += rate;
                        }
                        else{
                            r.states[xs.final_state] += rate;
                        }
                    }
                    return rates;
                }

                // 2. dJ/d(total) and dJ/d(state rate) of each reaction, through split_rate_by_state
                RateGradients rate_gradients_of(const std::map<ReactionKey, ReactionRates>& rates) const {
                    RateGradients gradients;
                    for(const auto& [key, r]: rates){
                        gradients.emplace(key, split_gradient(r, paths_.state_paths(key, r)));
                    }
                    return gradients;
                }

                // 3. dJ/d(the rate in each group) of one cross section, for the part of construct_reaction_matrix that
                // uses it. No value if it is not used, or if its gradient is 0.
                std::optional<GroupRateGradient> group_rate_gradient(const CrossSection& xs,
                                                                     const RateGradients& rate_gradients) const {
                    if(!is_used(xs) || !paths_.has_gradient(xs.parent_zai)){
                        return std::nullopt;
                    }
                    GroupRateGradient d_rate;
                    if(internal::uses_yields(xs, fission_yields_)){
                        d_rate.by_group = paths_.fission_by_group(xs);
                    }
                    else{
                        d_rate.same = paths_.same_for_all_groups(xs, rate_gradients);
                    }
                    if(d_rate.is_zero()){
                        return std::nullopt;
                    }
                    return d_rate;
                }

                // a reaction at a kink is not linear in the flux: its spectrum gradient is in add_kinks_spectrum_gradient
                bool is_at_kink(const CrossSection& xs, const RateGradients& rate_gradients) const {
                    if(!internal::is_split_by_state(xs, fission_yields_)){
                        return false;
                    }
                    const auto it = rate_gradients.find({xs.parent_zai, xs.mt_number});
                    return (it != rate_gradients.end()) && it->second.kink.has_value();
                }

                // rate_g = flux_g values_g, so dJ/d(values_g) = dJ/d(rate_g) flux_g
                void add_values_gradient(std::size_t xs_index, const GroupRateGradient& d_rate, std::vector<double>& d_values){
                    const std::vector<double>& flux = flux_.of_cross_section(xs_index);
                    for_each_group(d_rate, flux.size(), [&](std::size_t g, double d){
                        d_values[g] = d*flux[g]*BARN_TO_CM2;
                    });
                }

                // and dJ/d(flux_g) = dJ/d(rate_g) values_g
                static void add_flux_gradient(const CrossSection& xs, const GroupRateGradient& d_rate,
                                              std::vector<double>& d_flux){
                    const std::size_t n_groups = xs.energies.size() - 1;
                    d_flux.resize(n_groups, 0.0);
                    for_each_group(d_rate, n_groups, [&](std::size_t g, double d){
                        d_flux[g] += d*xs.values[g]*BARN_TO_CM2;
                    });
                }

                // 4. the flux on a grid is linear in the spectrum: flux = C y, so dJ/dy = C^T dJ/dflux
                std::vector<double> spectrum_gradient(const std::vector<std::vector<double>>& d_grid_flux){
                    std::vector<double> d_spectrum(spectrum_.y().size(), 0.0);
                    for(std::size_t grid=0; grid<d_grid_flux.size(); ++grid){
                        const std::vector<double>& d_flux = d_grid_flux[grid];
                        if(d_flux.empty()){
                            continue;
                        }
                        for(const auto& term: terms_on(grid)){
                            d_spectrum[term.in] += term.weight*d_flux[term.out];
                        }
                    }
                    return d_spectrum;
                }

                // The kinks: more flux in group g of the spectrum adds t_g to the total rate and s_jg to the rate of
                // state j. The gradient is that of split_rate_by_state for those changes (a one-sided gradient, for
                // more flux).
                void add_kinks_spectrum_gradient(const RateGradients& rate_gradients, std::vector<double>& d_spectrum){
                    const bool has_kinks = std::any_of(rate_gradients.begin(), rate_gradients.end(),
                                                       [](const auto& entry){ return entry.second.kink.has_value(); });
                    if(!has_kinks){
                        return;
                    }
                    const std::map<ReactionKey, std::vector<std::size_t>> by_reaction = cross_sections_by_reaction();
                    for(const auto& [key, rg]: rate_gradients){
                        if(!rg.kink.has_value()){
                            continue;
                        }
                        const GroupRates rates = group_rates(by_reaction.at(key));
                        for(std::size_t g=0; g<d_spectrum.size(); ++g){
                            d_spectrum[g] += kink_group_gradient(rg.kink.value(), rates, g);
                        }
                    }
                }

                // the indices of the cross sections of each reaction
                std::map<ReactionKey, std::vector<std::size_t>> cross_sections_by_reaction() const {
                    std::map<ReactionKey, std::vector<std::size_t>> by_reaction;
                    for(std::size_t i=0; i<reaction_data_.size(); ++i){
                        by_reaction[{reaction_data_[i].parent_zai, reaction_data_[i].mt_number}].push_back(i);
                    }
                    return by_reaction;
                }

                // the rates of one reaction (its cross sections) for a unit flux in each group of the spectrum
                GroupRates group_rates(const std::vector<std::size_t>& cross_sections){
                    const std::size_t n_groups = spectrum_.y().size();
                    GroupRates rates;
                    rates.total.assign(n_groups, 0.0);
                    for(const std::size_t i: cross_sections){
                        const CrossSection& xs = reaction_data_[i];
                        if(internal::uses_yields(xs, fission_yields_)){
                            continue;
                        }
                        std::vector<double>& rate_of_group = (xs.final_state == ALL_STATES)
                            ? rates.total : rates.states.try_emplace(xs.final_state, n_groups, 0.0).first->second;
                        for(const auto& term: terms_on(flux_.grids().of(i))){
                            rate_of_group[term.in] += term.weight*xs.values[term.out]*BARN_TO_CM2;
                        }
                    }
                    return rates;
                }

                // the conversion from the spectrum to an energy grid, made when the grid is first used
                const std::vector<internal::ConversionTerm>& terms_on(std::size_t grid){
                    std::optional<std::vector<internal::ConversionTerm>>& terms = terms_[grid];
                    if(!terms.has_value()){
                        terms = internal::lethargy_conversion(spectrum_.x(), flux_.grids().energies(grid));
                    }
                    return terms.value();
                }

                const ReactionData& reaction_data_;
                const core::Spectrum<double>& spectrum_;
                const FissionYieldData* fission_yields_;
                const ReactionPaths paths_;
                internal::GridFlux flux_;
                std::vector<std::optional<std::vector<internal::ConversionTerm>>> terms_;
            };
        }

        ReactionGradient reaction_matrix_gradient(const ReactionData& reaction_data,
                                                  const core::Spectrum<double>& in_spectrum,
                                                  const Eigen::SparseMatrix<double>& d_reaction_mat,
                                                  const FissionYieldData* fission_yields){
            return ReactionMatrixChainRule(reaction_data, in_spectrum, d_reaction_mat, fission_yields).compute();
        }

    }
}
