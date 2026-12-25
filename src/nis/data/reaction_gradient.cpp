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

            // A kink: the reaction has MF=10 data, but all its state rates are 0 (no flux where the MF=10 data is).
            // There split_rate_by_state is not linear in the rates: a change of the total alone gives all to the
            // ground state, but a flux there gives the split of the MF=10 data. The gradient of the rates is then
            // for one cross section value alone, and the spectrum gradient is done for each group.
            struct Kink {
                bool has_ground = false;
                double total_rate = 0.;
                // dJ/d(rate) of the path to the ground state and to each state
                double ground_path = 0.;
                std::map<int, double> state_paths;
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

            // The energy grids of the data. The data has only a few, so each cross section gets the number of its grid
            // once (one lookup), and then the flux and the conversion terms of a grid are found by its number.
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

                // the number of the grid of cross section xs_index
                std::size_t of(std::size_t xs_index) const {
                    return grid_of_[xs_index];
                }

                const std::vector<double>& energies(std::size_t grid) const {
                    return *energies_[grid];
                }

            private:
                std::vector<const std::vector<double>*> energies_;
                std::vector<std::size_t> grid_of_;
            };

            // The chain rule from dJ/dR back to the spectrum and the cross sections. Each method is the gradient of
            // one part of construct_reaction_matrix.
            class ReactionMatrixChainRule {
            public:
                ReactionMatrixChainRule(const ReactionData& reaction_data, const core::Spectrum<double>& spectrum,
                                        const Eigen::SparseMatrix<double>& d_reaction_mat,
                                        const FissionYieldData* fission_yields)
                    : reaction_data_(reaction_data), spectrum_(spectrum), d_mat_(d_reaction_mat),
                      fission_yields_(fission_yields), grids_(reaction_data), flux_(grids_.size()), terms_(grids_.size()),
                      row_has_gradient_(rows_with_gradient(d_reaction_mat)) {}

                ReactionGradient compute(){
                    const RateGradients rate_gradients = rate_gradients_of(collapse_split_reactions());
                    ReactionGradient result;
                    result.d_xs_values.resize(reaction_data_.size());
                    // dJ/d(flux of each group) on each energy grid, for the parts that are linear in the flux
                    std::vector<std::vector<double>> d_grid_flux(grids_.size());
                    for(std::size_t i=0; i<reaction_data_.size(); ++i){
                        const CrossSection& xs = reaction_data_[i];
                        result.d_xs_values[i].assign(xs.values.size(), 0.0);
                        const std::optional<std::vector<double>> d_rate = group_rate_gradient(xs, rate_gradients);
                        if(!d_rate.has_value()){
                            continue;
                        }
                        add_values_gradient(grids_.of(i), d_rate.value(), result.d_xs_values[i]);
                        if(!is_at_kink(xs, rate_gradients)){
                            add_flux_gradient(xs, d_rate.value(), d_grid_flux[grids_.of(i)]);
                        }
                    }
                    result.d_spectrum = spectrum_gradient(d_grid_flux);
                    for(const auto& [key, rg]: rate_gradients){
                        if(rg.kink.has_value()){
                            add_kink_spectrum_gradient(key, rg.kink.value(), result.d_spectrum);
                        }
                    }
                    return result;
                }

            private:
                // Each term of the gradient of a cross section is in the row of its parent in dJ/dR. So a parent with a
                // row of 0 (for example a nuclide that the start does not reach) has a gradient of exactly 0, and its
                // cross sections are skipped: for a material with no actinides, that skips the fission yields.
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

                bool has_gradient(int parent_zai) const {
                    const auto it = ZAI_MAP.find(parent_zai);
                    return (it != ZAI_MAP.end()) && row_has_gradient_[static_cast<std::size_t>(it->second)];
                }

                // dJ/dR(parent, daughter)
                double d_entry(int parent, int daughter) const {
                    return d_mat_.coeff(parent, daughter);
                }

                // dJ/d(rate) of add_reaction_rate: the parent loses the rate, each product (and secondary) gets it
                double path_gradient(int parent_zai, int mt_number, int final_state) const {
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
                double state_gradient(const ReactionKey& key, int state) const {
                    const auto [parent_zai, mt_number] = key;
                    return path_gradient(parent_zai, mt_number, internal::tracked_final_state(parent_zai, mt_number, state));
                }

                // dJ/d(rate) of _add_transfer
                double transfer_gradient(int parent_zai, int product_zai, bool parent_loss) const {
                    if(!internal::is_tracked(parent_zai)){
                        return 0.0;
                    }
                    const int p = ZAI_MAP.at(parent_zai);
                    const double loss = parent_loss ? -d_entry(p, p) : 0.0;
                    return loss + d_entry(p, internal::index_or_sink(product_zai));
                }

                // 1. the rates of the reactions that are split by residual state, the same as construct_reaction_matrix
                std::map<ReactionKey, ReactionRates> collapse_split_reactions(){
                    std::map<ReactionKey, ReactionRates> rates;
                    for(std::size_t i=0; i<reaction_data_.size(); ++i){
                        const CrossSection& xs = reaction_data_[i];
                        if(!internal::is_split_by_state(xs, fission_yields_) || !has_gradient(xs.parent_zai)){
                            continue;
                        }
                        internal::check_cross_section(xs.energies, xs.values);
                        const double rate = internal::collapse_on_groups(flux_on(grids_.of(i)), xs.values);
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
                        gradients.emplace(key, rate_gradient(key, r));
                    }
                    return gradients;
                }

                RateGradient rate_gradient(const ReactionKey& key, const ReactionRates& r) const {
                    const double states_sum = r.states_sum();
                    if(states_sum <= 0.){
                        return r.states.empty() ? all_to_ground_gradient(key) : kink_gradient(key, r);
                    }
                    if((r.states.count(0) == 0) && (states_sum <= r.total)){
                        return ground_gets_rest_gradient(key, r);
                    }
                    return fraction_gradient(key, r, states_sum);
                }

                // no MF=10 data: all to the ground state
                RateGradient all_to_ground_gradient(const ReactionKey& key) const {
                    RateGradient rg;
                    rg.total = state_gradient(key, 0);
                    return rg;
                }

                // the isomers as given, the ground state gets total - sum
                RateGradient ground_gets_rest_gradient(const ReactionKey& key, const ReactionRates& r) const {
                    RateGradient rg;
                    rg.total = state_gradient(key, 0);
                    for(const auto& [state, rate]: r.states){
                        rg.states[state] = state_gradient(key, state) - rg.total;
                    }
                    return rg;
                }

                // rate of a state = total * s / S
                RateGradient fraction_gradient(const ReactionKey& key, const ReactionRates& r, double states_sum) const {
                    std::map<int, double> paths;
                    double mean = 0.;
                    for(const auto& [state, rate]: r.states){
                        paths[state] = state_gradient(key, state);
                        mean += paths[state]*rate/states_sum;
                    }
                    RateGradient rg;
                    rg.total = mean;
                    for(const auto& [state, path]: paths){
                        rg.states[state] = r.total/states_sum*(path - mean);
                    }
                    return rg;
                }

                // MF=10 data with all the state rates 0 (see Kink)
                RateGradient kink_gradient(const ReactionKey& key, const ReactionRates& r) const {
                    Kink kink;
                    kink.has_ground = r.states.count(0) == 1;
                    kink.total_rate = r.total;
                    kink.ground_path = state_gradient(key, 0);
                    for(const auto& [state, rate]: r.states){
                        kink.state_paths[state] = state_gradient(key, state);
                    }
                    RateGradient rg;
                    // the total alone keeps the state rates at 0, so all goes to the ground state
                    rg.total = kink.ground_path;
                    // One state alone: with no ground state in the MF=10 data and a total above 0, the state is as
                    // given and the ground state gets the rest. Else it is a fraction of a total of 0 (no change), or,
                    // with the ground state in the data and a total above 0, a jump (no gradient), left 0.
                    const bool as_given = !kink.has_ground && (r.total > 0.);
                    for(const auto& [state, path]: kink.state_paths){
                        rg.states[state] = as_given ? path - kink.ground_path : 0.;
                    }
                    rg.kink = std::move(kink);
                    return rg;
                }

                // 3. dJ/d(the rate in each group) of one cross section, for the part of construct_reaction_matrix that
                // uses it. No value if it is not used, or if its gradient is 0.
                std::optional<std::vector<double>> group_rate_gradient(const CrossSection& xs,
                                                                       const RateGradients& rate_gradients) const {
                    if(!is_used(xs) || !has_gradient(xs.parent_zai)){
                        return std::nullopt;
                    }
                    internal::check_cross_section(xs.energies, xs.values);
                    std::vector<double> d_rate = internal::uses_yields(xs, fission_yields_)
                        ? fission_group_gradient(xs)
                        : std::vector<double>(xs.energies.size() - 1, rate_gradient_of(xs, rate_gradients));
                    if(std::all_of(d_rate.begin(), d_rate.end(), [](double d){ return d == 0.0; })){
                        return std::nullopt;
                    }
                    return d_rate;
                }

                // the cross sections that construct_reaction_matrix uses
                static bool is_used(const CrossSection& xs){
                    if(xs.mt_number == INELASTIC_MT){
                        return xs.final_state > 0;
                    }
                    if(xs.mt_number == ANYTHING_MT){
                        return xs.product_za > 0;
                    }
                    // the data can be made by hand, so check again
                    return is_reaction_mt(xs.mt_number);
                }

                // dJ/d(rate) of a cross section that is not fission with yields: the same for all its groups
                double rate_gradient_of(const CrossSection& xs, const RateGradients& rate_gradients) const {
                    if(xs.mt_number == INELASTIC_MT){
                        // (n,n') to an isomer we don't track is no change
                        const int product = internal::inelastic_product(xs);
                        return internal::is_tracked(product) ? transfer_gradient(xs.parent_zai, product, true) : 0.0;
                    }
                    if(xs.mt_number == ANYTHING_MT){
                        const int product = internal::anything_product(xs);
                        // the free neutron is not tracked
                        if(product/10 == 1){
                            return 0.0;
                        }
                        const bool residual = !is_light_particle(product/10);
                        return transfer_gradient(xs.parent_zai, internal::tracked_or_ground(product), residual);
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

                // the parent is lost at the fission rate, and product p is made at sum_g rate_g Y_p(mid_g), which is
                // linear in the rate of each group (see weighted_yields)
                std::vector<double> fission_group_gradient(const CrossSection& xs) const {
                    const std::size_t n_groups = xs.energies.size() - 1;
                    std::vector<double> d_rate(n_groups, 0.0);
                    if(!internal::is_tracked(xs.parent_zai)){
                        return d_rate;
                    }
                    const int p = ZAI_MAP.at(xs.parent_zai);
                    const FissionYields& yields = fission_yields_->at(xs.parent_zai);
                    for(std::size_t g=0; g<n_groups; ++g){
                        double grad = -d_entry(p, p);
                        for(const auto& [product, y]: yields_at_energy(yields, group_mid_energy(xs.energies[g], xs.energies[g+1]))){
                            grad += y*d_entry(p, internal::index_or_sink(internal::tracked_or_ground(product)));
                        }
                        d_rate[g] = grad;
                    }
                    return d_rate;
                }

                // a reaction at a kink is not linear in the flux: its spectrum gradient is in add_kink_spectrum_gradient
                bool is_at_kink(const CrossSection& xs, const RateGradients& rate_gradients) const {
                    if(!internal::is_split_by_state(xs, fission_yields_)){
                        return false;
                    }
                    const auto it = rate_gradients.find({xs.parent_zai, xs.mt_number});
                    return (it != rate_gradients.end()) && it->second.kink.has_value();
                }

                // rate_g = flux_g values_g, so dJ/d(values_g) = dJ/d(rate_g) flux_g
                void add_values_gradient(std::size_t grid, const std::vector<double>& d_rate, std::vector<double>& d_values){
                    const std::vector<double>& flux = flux_on(grid);
                    for(std::size_t g=0; g<d_rate.size(); ++g){
                        d_values[g] = d_rate[g]*flux[g]*BARN_TO_CM2;
                    }
                }

                // and dJ/d(flux_g) = dJ/d(rate_g) values_g
                static void add_flux_gradient(const CrossSection& xs, const std::vector<double>& d_rate,
                                              std::vector<double>& d_flux){
                    d_flux.resize(d_rate.size(), 0.0);
                    for(std::size_t g=0; g<d_rate.size(); ++g){
                        d_flux[g] += d_rate[g]*xs.values[g]*BARN_TO_CM2;
                    }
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
                void add_kink_spectrum_gradient(const ReactionKey& key, const Kink& kink, std::vector<double>& d_spectrum){
                    const GroupRates rates = group_rates(key);
                    for(std::size_t g=0; g<d_spectrum.size(); ++g){
                        d_spectrum[g] += kink_group_gradient(kink, rates, g);
                    }
                }

                // the rates of one reaction for a unit flux in each group of the spectrum
                GroupRates group_rates(const ReactionKey& key){
                    const std::size_t n_groups = spectrum_.y().size();
                    GroupRates rates;
                    rates.total.assign(n_groups, 0.0);
                    for(const std::size_t i: cross_sections_of(key)){
                        const CrossSection& xs = reaction_data_[i];
                        if(internal::uses_yields(xs, fission_yields_)){
                            continue;
                        }
                        std::vector<double>& rate_of_group = (xs.final_state == ALL_STATES)
                            ? rates.total : rates.states.try_emplace(xs.final_state, n_groups, 0.0).first->second;
                        for(const auto& term: terms_on(grids_.of(i))){
                            rate_of_group[term.in] += term.weight*xs.values[term.out]*BARN_TO_CM2;
                        }
                    }
                    return rates;
                }

                static double kink_group_gradient(const Kink& kink, const GroupRates& rates, std::size_t g){
                    const double total = rates.total[g];
                    double states_sum = 0.;
                    for(const auto& [state, rate]: rates.states){
                        states_sum += rate[g];
                    }
                    if(states_sum <= 0.){
                        // no MF=10 data in this group: all to the ground state
                        return kink.ground_path*total;
                    }
                    if(!kink.has_ground && ((kink.total_rate > 0.) || (states_sum <= total))){
                        // the isomers as given, the ground state gets the rest
                        double d = kink.ground_path*total;
                        for(const auto& [state, rate]: rates.states){
                            d += rate[g]*(kink.state_paths.at(state) - kink.ground_path);
                        }
                        return d;
                    }
                    // the fractions of the MF=10 data of this group. With the ground state in the data and a total
                    // above 0, the split jumps to these fractions: this is the part of the gradient after the jump.
                    double d = 0.;
                    for(const auto& [state, rate]: rates.states){
                        d += total*rate[g]/states_sum*kink.state_paths.at(state);
                    }
                    return d;
                }

                // the indices of the cross sections of a reaction, found in one pass over the data the first time
                const std::vector<std::size_t>& cross_sections_of(const ReactionKey& key){
                    if(cross_sections_of_reaction_.empty()){
                        for(std::size_t i=0; i<reaction_data_.size(); ++i){
                            cross_sections_of_reaction_[{reaction_data_[i].parent_zai, reaction_data_[i].mt_number}].push_back(i);
                        }
                    }
                    return cross_sections_of_reaction_.at(key);
                }

                // the flux on an energy grid, made once for each grid
                const std::vector<double>& flux_on(std::size_t grid){
                    if(!flux_[grid].has_value()){
                        flux_[grid] = core::convert_by_lethargy<double>(spectrum_, grids_.energies(grid)).ycopy();
                    }
                    return flux_[grid].value();
                }

                // the conversion from the spectrum to an energy grid, made once for each grid
                const std::vector<internal::ConversionTerm>& terms_on(std::size_t grid){
                    if(!terms_[grid].has_value()){
                        terms_[grid] = internal::lethargy_conversion(spectrum_.x(), grids_.energies(grid));
                    }
                    return terms_[grid].value();
                }

                const ReactionData& reaction_data_;
                const core::Spectrum<double>& spectrum_;
                const Eigen::SparseMatrix<double>& d_mat_;
                const FissionYieldData* fission_yields_;
                const EnergyGrids grids_;
                std::vector<std::optional<std::vector<double>>> flux_;
                std::vector<std::optional<std::vector<internal::ConversionTerm>>> terms_;
                std::map<ReactionKey, std::vector<std::size_t>> cross_sections_of_reaction_;
                const std::vector<char> row_has_gradient_;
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
