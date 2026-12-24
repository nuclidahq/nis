#include <algorithm>
#include <cmath>
#include <limits>
#include <cassert>
#include <map>
#include <stdexcept>
#include <string>

#include "nis/maths.hpp"
#include "nis/nuclides.hpp"
#include "nis/spectrum.hpp"
#include "nis/zai.hpp"

#include "nis/data/reaction.hpp"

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

        void _check_cross_section(const std::vector<double>& xs_energies, const std::vector<double>& xs_values){
            if((xs_energies.size() < 2) || (xs_energies.size() != xs_values.size())){
                throw std::invalid_argument("Cross section must have at least 2 points and the same number of energies and values");
            }
        }

        // the flux of each group of the cross section, dotted with its values
        double _collapse_on_groups(const std::vector<double>& group_flux, const std::vector<double>& xs_values){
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
            _check_cross_section(xs_energies, xs_values);
            const core::Spectrum<double> data_spectrum = core::convert_by_lethargy<double>(in_spectrum, xs_energies);
            return _collapse_on_groups(data_spectrum.y(), xs_values);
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

        Eigen::SparseMatrix<double> construct_reaction_matrix(const ReactionData& reaction_data,
                                                  const core::Spectrum<double>& in_spectrum,
                                                  const FissionYieldData* fission_yields){
            // collapse all first, then split each reaction by residual state
            struct Rates {
                double total = 0.;
                std::map<int, double> states;
            };
            std::map<std::pair<int, int>, Rates> rates;
            // (parent, product ZAI) for MT=4 and MT=5, these come from MF=10 only
            std::map<std::pair<int, int>, double> inelastic_rates;
            std::map<std::pair<int, int>, double> anything_rates;
            // fission of a parent with yields: the fission rate in each group of the cross section
            struct GroupRates {
                std::vector<double> bounds;
                std::vector<double> rates;
            };
            std::map<int, GroupRates> fission_rates;

            // the data has only a few energy grids, so we convert the spectrum once for each
            std::map<std::vector<double>, std::vector<double>> grid_flux;
            const auto collapse = [&](const CrossSection& xs){
                _check_cross_section(xs.energies, xs.values);
                auto it = grid_flux.find(xs.energies);
                if(it == grid_flux.end()){
                    it = grid_flux.emplace(xs.energies, core::convert_by_lethargy<double>(in_spectrum, xs.energies).ycopy()).first;
                }
                return _collapse_on_groups(it->second, xs.values);
            };

            for(const auto& xs: reaction_data){
                if(xs.mt_number == INELASTIC_MT){
                    if(xs.final_state > 0){
                        const int product = zai::make(zai::get_z(xs.parent_zai), zai::get_a(xs.parent_zai), xs.final_state);
                        inelastic_rates[{xs.parent_zai, product}] += collapse(xs);
                    }
                    continue;
                }
                if(xs.mt_number == ANYTHING_MT){
                    if(xs.product_za > 0){
                        const int product = xs.product_za*10 + std::max(xs.final_state, 0);
                        anything_rates[{xs.parent_zai, product}] += collapse(xs);
                    }
                    continue;
                }
                // the data can be made by hand, so check again
                if(!is_reaction_mt(xs.mt_number)){
                    continue;
                }
                if((xs.mt_number == FISSION_MT) && (fission_yields != nullptr)
                   && (fission_yields->count(xs.parent_zai) == 1) && (xs.final_state == ALL_STATES)){
                    collapse(xs);
                    const std::vector<double>& flux = grid_flux.at(xs.energies);
                    GroupRates& f = fission_rates[xs.parent_zai];
                    f.bounds = xs.energies;
                    f.rates.assign(flux.size(), 0.0);
                    for(std::size_t g = 0; g < flux.size(); ++g){
                        f.rates[g] = flux[g]*xs.values[g]*BARN_TO_CM2;
                    }
                    continue;
                }
                const double rate = collapse(xs);
                Rates& r = rates[{xs.parent_zai, xs.mt_number}];
                if(xs.final_state == ALL_STATES){
                    r.total += rate;
                }
                else{
                    r.states[xs.final_state] += rate;
                }
            }

            Eigen::SparseMatrix<double> reaction_mat(ZAI_SIZE, ZAI_SIZE);
            for(const auto& [key, r]: rates){
                const int parent_zai = key.first;
                const int mt_number = key.second;
                for(const auto& [state, rate]: split_rate_by_state(r.total, r.states)){
                    // if we don't track this isomer, the atoms go to the ground state
                    const int residual = std::get<0>(compute_reaction_products(parent_zai, mt_number, state));
                    const int final_state = (residual >= 0) && (ZAI_MAP.count(residual) == 0) ? 0 : state;
                    add_reaction_rate(reaction_mat, ZAI_MAP, parent_zai, mt_number, rate, final_state);
                }
            }

            // fission: the parent is lost at the fission rate, each product is made at the rate times its yield
            for(const auto& [parent_zai, f]: fission_rates){
                double total = 0.;
                for(const auto r: f.rates){
                    total += r;
                }
                if((total <= 0.) || (ZAI_MAP.count(parent_zai) == 0)){
                    continue;
                }
                const int parent_index = ZAI_MAP.at(parent_zai);
                reaction_mat.coeffRef(parent_index, parent_index) -= total;
                for(const auto& [product, y]: weighted_yields(fission_yields->at(parent_zai), f.bounds, f.rates)){
                    // if we don't track this isomer, the atoms go to the ground state
                    const int tracked = ZAI_MAP.count(product) == 1 ? product : (product/10)*10;
                    _add_transfer(reaction_mat, parent_zai, tracked, total*y, false);
                }
            }

            // (n,n') to an isomer we don't track gives the target again, so there is no change
            for(const auto& [key, rate]: inelastic_rates){
                if(ZAI_MAP.count(key.second) == 1){
                    _add_transfer(reaction_mat, key.first, key.second, rate, true);
                }
            }

            // MT=5: each residual is one reaction, so the loss of the parent is the sum of the residuals.
            // MF=3 MT=5 is not used, as it does not always agree with the sum in MF=10.
            // The emitted light particles are added, but are not a loss.
            for(const auto& [key, rate]: anything_rates){
                const int product = key.second;
                const bool residual = !is_light_particle(product/10);
                // the free neutron is not tracked
                if(product/10 == 1){
                    continue;
                }
                // if we don't track this isomer, the atoms go to the ground state
                const int tracked = ZAI_MAP.count(product) == 1 ? product : (product/10)*10;
                _add_transfer(reaction_mat, key.first, tracked, rate, residual);
            }
            reaction_mat.makeCompressed();
            return reaction_mat;
        }

        Eigen::SparseMatrix<double> reaction_matrix_pattern(const ReactionData& reaction_data,
                                                            const FissionYieldData* fission_yields){
            // one group over all the energies of the data, so that each group of each cross section has a flux
            double low = std::numeric_limits<double>::max();
            double high = std::numeric_limits<double>::lowest();
            for(const auto& xs: reaction_data){
                if(!xs.energies.empty()){
                    low = std::min(low, xs.energies.front());
                    high = std::max(high, xs.energies.back());
                }
            }
            if(!(low < high)){
                return Eigen::SparseMatrix<double>(ZAI_SIZE, ZAI_SIZE);
            }
            const core::Spectrum<double> flat({low, high}, {1.0});
            Eigen::SparseMatrix<double> pattern = construct_reaction_matrix(reaction_data, flat, fission_yields);
            for(int k=0; k<pattern.nonZeros(); ++k){
                pattern.valuePtr()[k] = 0.0;
            }
            return pattern;
        }

        // The terms of the conversion by lethargy from the groups of in_bounds to the groups of out_bounds:
        // out[h] = sum of weight in[g], with the same weights as core::convert_by_lethargy. Both bounds are ascending.
        // One pass over both bounds, so the cost is that of one conversion.
        struct ConversionTerm {
            std::size_t out;
            std::size_t in;
            double weight;
        };

        std::vector<ConversionTerm> _lethargy_conversion(const std::vector<double>& in_bounds, const std::vector<double>& out_bounds){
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

        ReactionGradient reaction_matrix_gradient(const ReactionData& reaction_data,
                                                  const core::Spectrum<double>& in_spectrum,
                                                  const Eigen::SparseMatrix<double>& d_reaction_mat,
                                                  const FissionYieldData* fission_yields){
            if((d_reaction_mat.rows() != ZAI_SIZE) || (d_reaction_mat.cols() != ZAI_SIZE)){
                throw std::invalid_argument("The gradient of the reaction matrix must have the size of the reaction matrix.\n");
            }
            const auto D = [&](int row, int col){
                return d_reaction_mat.coeff(row, col);
            };
            // Each term of the gradient of a cross section is in the row of its parent in d_reaction_mat. So a parent
            // with a row of 0 (for example a nuclide that the start does not reach) has a gradient of exactly 0, and its
            // cross sections are skipped: for a material with no actinides, that skips the fission yields.
            std::vector<char> row_has_gradient(static_cast<std::size_t>(d_reaction_mat.rows()), 0);
            for(int col=0; col<d_reaction_mat.outerSize(); ++col){
                for(Eigen::SparseMatrix<double>::InnerIterator it(d_reaction_mat, col); it; ++it){
                    if(it.value() != 0.0){
                        row_has_gradient[static_cast<std::size_t>(it.row())] = 1;
                    }
                }
            }
            const auto has_gradient = [&](int parent_zai){
                const auto it = ZAI_MAP.find(parent_zai);
                return (it != ZAI_MAP.end()) && row_has_gradient[static_cast<std::size_t>(it->second)];
            };
            // dJ/d(rate) of add_reaction_rate: the parent loses the rate, each product (and secondary) gets it
            const auto path_gradient = [&](int parent_zai, int mt_number, int final_state){
                if(ZAI_MAP.count(parent_zai) == 0){
                    return 0.0;
                }
                const int p = ZAI_MAP.at(parent_zai);
                double g = -D(p, p);
                const ReactionProductT products = compute_reaction_products(parent_zai, mt_number, final_state);
                std::vector<int> daughters = std::get<1>(products);
                daughters.emplace_back(std::get<0>(products));
                for(const int daughter_zai: daughters){
                    g += D(p, ZAI_MAP.count(daughter_zai) == 1 ? ZAI_MAP.at(daughter_zai) : SINK_INDEX);
                }
                return g;
            };
            // dJ/d(rate) of _add_transfer
            const auto transfer_gradient = [&](int parent_zai, int product_zai, bool parent_loss){
                if(ZAI_MAP.count(parent_zai) == 0){
                    return 0.0;
                }
                const int p = ZAI_MAP.at(parent_zai);
                const double loss = parent_loss ? -D(p, p) : 0.0;
                return loss + D(p, ZAI_MAP.count(product_zai) == 1 ? ZAI_MAP.at(product_zai) : SINK_INDEX);
            };
            const auto uses_yields = [&](const CrossSection& xs){
                return (xs.mt_number == FISSION_MT) && (fission_yields != nullptr)
                       && (fission_yields->count(xs.parent_zai) == 1) && (xs.final_state == ALL_STATES);
            };

            // the flux of each group of each energy grid, the same as construct_reaction_matrix
            std::map<std::vector<double>, std::vector<double>> grid_flux;
            const auto flux_on = [&](const CrossSection& xs) -> const std::vector<double>& {
                auto it = grid_flux.find(xs.energies);
                if(it == grid_flux.end()){
                    it = grid_flux.emplace(xs.energies, core::convert_by_lethargy<double>(in_spectrum, xs.energies).ycopy()).first;
                }
                return it->second;
            };
            // the conversion from the spectrum to each energy grid
            const std::vector<double>& bounds = in_spectrum.x();
            std::map<std::vector<double>, std::vector<ConversionTerm>> grid_terms;
            const auto terms_on = [&](const std::vector<double>& energies) -> const std::vector<ConversionTerm>& {
                auto it = grid_terms.find(energies);
                if(it == grid_terms.end()){
                    it = grid_terms.emplace(energies, _lethargy_conversion(bounds, energies)).first;
                }
                return it->second;
            };

            // 1. the rates of the reactions that are split by residual state, the same as construct_reaction_matrix
            struct Rates {
                double total = 0.;
                std::map<int, double> states;
            };
            std::map<std::pair<int, int>, Rates> rates;
            for(const auto& xs: reaction_data){
                if((xs.mt_number == INELASTIC_MT) || (xs.mt_number == ANYTHING_MT) || !is_reaction_mt(xs.mt_number) || uses_yields(xs)
                   || !has_gradient(xs.parent_zai)){
                    continue;
                }
                _check_cross_section(xs.energies, xs.values);
                const double rate = _collapse_on_groups(flux_on(xs), xs.values);
                Rates& r = rates[{xs.parent_zai, xs.mt_number}];
                if(xs.final_state == ALL_STATES){
                    r.total += rate;
                }
                else{
                    r.states[xs.final_state] += rate;
                }
            }

            // 2. dJ/d(total) and dJ/d(state rate) of each reaction, through split_rate_by_state
            struct RateGradient {
                // dJ/d(total rate) and dJ/d(rate of each state)
                double total = 0.;
                std::map<int, double> states;
                // A kink: the reaction has MF=10 data, but all its state rates are 0 (no flux where the MF=10 data is).
                // There split_rate_by_state is not linear in the rates: a change of the total alone gives all to the
                // ground state, but a flux there gives the split of the MF=10 data. total and states above are then
                // for one cross section value alone, and the spectrum gradient is done for each group (step 4).
                bool kink = false;
                bool has_ground = false;
                double total_rate = 0.;
                // the gradient of the path of the ground state and of each state
                double g0 = 0.;
                std::map<int, double> g;
            };
            std::map<std::pair<int, int>, RateGradient> rate_gradients;
            for(const auto& [key, r]: rates){
                const int parent_zai = key.first;
                const int mt_number = key.second;
                // the gradient of the path of each state, untracked isomers go to the ground state
                const auto state_gradient = [&](int state){
                    const int residual = std::get<0>(compute_reaction_products(parent_zai, mt_number, state));
                    const int final_state = (residual >= 0) && (ZAI_MAP.count(residual) == 0) ? 0 : state;
                    return path_gradient(parent_zai, mt_number, final_state);
                };
                RateGradient& rg = rate_gradients[key];
                double states_sum = 0.;
                for(const auto& [state, rate]: r.states){
                    states_sum += rate;
                }
                rg.has_ground = r.states.count(0) == 1;
                if((states_sum <= 0.) && !r.states.empty()){
                    rg.kink = true;
                    rg.total_rate = r.total;
                    rg.g0 = state_gradient(0);
                    for(const auto& [state, rate]: r.states){
                        rg.g[state] = state_gradient(state);
                    }
                    // the total alone keeps the state rates at 0, so all goes to the ground state
                    rg.total = rg.g0;
                    // One state alone: with no ground state in the MF=10 data and a total above 0, the state is as
                    // given and the ground state gets the rest. Else it is a fraction of a total of 0 (no change), or,
                    // with the ground state in the data and a total above 0, a jump (no gradient), left 0.
                    for(const auto& [state, rate]: r.states){
                        rg.states[state] = (!rg.has_ground && (r.total > 0.)) ? rg.g[state] - rg.g0 : 0.;
                    }
                }
                else if(states_sum <= 0.){
                    // no MF=10 data: all to the ground state
                    rg.total = state_gradient(0);
                }
                else if(!rg.has_ground && (states_sum <= r.total)){
                    // the isomers as given, the ground state gets total - sum
                    const double g0 = state_gradient(0);
                    rg.total = g0;
                    for(const auto& [state, rate]: r.states){
                        rg.states[state] = state_gradient(state) - g0;
                    }
                }
                else{
                    // rate of a state = total * s / S
                    double mean = 0.;
                    std::map<int, double> g;
                    for(const auto& [state, rate]: r.states){
                        g[state] = state_gradient(state);
                        mean += g[state]*rate/states_sum;
                    }
                    rg.total = mean;
                    for(const auto& [state, rate]: r.states){
                        rg.states[state] = r.total/states_sum*(g[state] - mean);
                    }
                }
            }

            // 3. dJ/d(the rate in each group) of each cross section, then the chain rule to the values and the flux.
            // Only the entries that construct_reaction_matrix uses.
            ReactionGradient result;
            result.d_xs_values.resize(reaction_data.size());
            // dJ/d(flux of each group) on each energy grid, for the parts that are linear in the flux
            std::map<std::vector<double>, std::vector<double>> grid_flux_gradient;
            for(std::size_t i=0; i<reaction_data.size(); ++i){
                const CrossSection& xs = reaction_data[i];
                result.d_xs_values[i].assign(xs.values.size(), 0.0);
                bool used = false;
                // the kinks are not linear in the flux, they are done in step 4
                bool linear = true;
                // dJ/d(rate of group g) for all the groups, or for each group (fission with yields)
                double d_rate_all = 0.0;
                bool per_group = false;
                if(xs.mt_number == INELASTIC_MT){
                    if(xs.final_state > 0){
                        used = true;
                        const int product = zai::make(zai::get_z(xs.parent_zai), zai::get_a(xs.parent_zai), xs.final_state);
                        // (n,n') to an isomer we don't track is no change
                        if(ZAI_MAP.count(product) == 1){
                            d_rate_all = transfer_gradient(xs.parent_zai, product, true);
                        }
                    }
                }
                else if(xs.mt_number == ANYTHING_MT){
                    if(xs.product_za > 0){
                        used = true;
                        const int product = xs.product_za*10 + std::max(xs.final_state, 0);
                        if(product/10 != 1){
                            const bool residual = !is_light_particle(product/10);
                            const int tracked = ZAI_MAP.count(product) == 1 ? product : (product/10)*10;
                            d_rate_all = transfer_gradient(xs.parent_zai, tracked, residual);
                        }
                    }
                }
                else if(!is_reaction_mt(xs.mt_number)){
                    used = false;
                }
                else if(uses_yields(xs)){
                    used = true;
                    per_group = true;
                }
                else{
                    used = true;
                    const auto it = rate_gradients.find({xs.parent_zai, xs.mt_number});
                    if(it != rate_gradients.end()){
                        linear = !it->second.kink;
                        if(xs.final_state == ALL_STATES){
                            d_rate_all = it->second.total;
                        }
                        else{
                            const auto st = it->second.states.find(xs.final_state);
                            d_rate_all = (st == it->second.states.end()) ? 0.0 : st->second;
                        }
                    }
                }
                if(!used || !has_gradient(xs.parent_zai)){
                    continue;
                }
                _check_cross_section(xs.energies, xs.values);
                const std::size_t n_groups_xs = xs.energies.size() - 1;
                std::vector<double> d_rate(n_groups_xs, d_rate_all);
                if(per_group){
                    // the parent is lost at the fission rate, and product p is made at sum_g rate_g Y_p(mid_g),
                    // which is linear in the rate of each group (see weighted_yields)
                    if(ZAI_MAP.count(xs.parent_zai) == 1){
                        const int p = ZAI_MAP.at(xs.parent_zai);
                        const FissionYields& yields = fission_yields->at(xs.parent_zai);
                        for(std::size_t g=0; g<n_groups_xs; ++g){
                            const double low = xs.energies[g];
                            const double high = xs.energies[g+1];
                            const double mid = (low > 0.0) ? std::sqrt(low*high) : 0.5*high;
                            double grad = -D(p, p);
                            for(const auto& [product, y]: yields_at_energy(yields, mid)){
                                const int tracked = ZAI_MAP.count(product) == 1 ? product : (product/10)*10;
                                grad += y*D(p, ZAI_MAP.count(tracked) == 1 ? ZAI_MAP.at(tracked) : SINK_INDEX);
                            }
                            d_rate[g] = grad;
                        }
                    }
                }
                if(std::all_of(d_rate.begin(), d_rate.end(), [](double d){ return d == 0.0; })){
                    continue;
                }

                const std::vector<double>& flux = flux_on(xs);
                for(std::size_t g=0; g<n_groups_xs; ++g){
                    result.d_xs_values[i][g] = d_rate[g]*flux[g]*BARN_TO_CM2;
                }
                if(linear){
                    std::vector<double>& d_flux = grid_flux_gradient[xs.energies];
                    d_flux.resize(n_groups_xs, 0.0);
                    for(std::size_t g=0; g<n_groups_xs; ++g){
                        d_flux[g] += d_rate[g]*xs.values[g]*BARN_TO_CM2;
                    }
                }
            }

            // 4. the flux on a grid is linear in the spectrum: flux = C y, so dJ/dy = C^T dJ/dflux
            const std::size_t n_groups = in_spectrum.y().size();
            result.d_spectrum.assign(n_groups, 0.0);
            for(const auto& [energies, d_flux]: grid_flux_gradient){
                for(const auto& term: terms_on(energies)){
                    result.d_spectrum[term.in] += term.weight*d_flux[term.out];
                }
            }

            // The kinks: more flux in group g of the spectrum adds t_g to the total rate and s_jg to the rate of state j.
            // The gradient is that of split_rate_by_state for those changes (a one-sided gradient, for more flux).
            for(const auto& [key, rg]: rate_gradients){
                if(!rg.kink){
                    continue;
                }
                std::vector<double> t(n_groups, 0.0);
                std::map<int, std::vector<double>> s;
                for(const auto& xs: reaction_data){
                    if((xs.parent_zai != key.first) || (xs.mt_number != key.second) || uses_yields(xs)){
                        continue;
                    }
                    std::vector<double>& rate_of_group = (xs.final_state == ALL_STATES) ? t : s.try_emplace(xs.final_state, n_groups, 0.0).first->second;
                    for(const auto& term: terms_on(xs.energies)){
                        rate_of_group[term.in] += term.weight*xs.values[term.out]*BARN_TO_CM2;
                    }
                }
                for(std::size_t g=0; g<n_groups; ++g){
                    double states_sum = 0.;
                    for(const auto& [state, rate]: s){
                        states_sum += rate[g];
                    }
                    double d = 0.;
                    if(states_sum <= 0.){
                        // no MF=10 data in this group: all to the ground state
                        d = rg.g0*t[g];
                    }
                    else if(!rg.has_ground && ((rg.total_rate > 0.) || (states_sum <= t[g]))){
                        // the isomers as given, the ground state gets the rest
                        d = rg.g0*t[g];
                        for(const auto& [state, rate]: s){
                            d += rate[g]*(rg.g.at(state) - rg.g0);
                        }
                    }
                    else{
                        // the fractions of the MF=10 data of this group. With the ground state in the data and a total
                        // above 0, the split jumps to these fractions: this is the part of the gradient after the jump.
                        for(const auto& [state, rate]: s){
                            d += t[g]*rate[g]/states_sum*rg.g.at(state);
                        }
                    }
                    result.d_spectrum[g] += d;
                }
            }
            return result;
        }

    }
}
