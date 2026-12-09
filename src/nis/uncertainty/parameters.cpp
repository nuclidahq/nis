#include <algorithm>
#include <cmath>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <thread>

#include <Eigen/Eigenvalues>

#include "nis/nuclides.hpp"
#include "nis/solver.hpp"
#include "nis/spectrum.hpp"
#include "nis/zai.hpp"
#include "nis/io/helpers.hpp"

#include "nis/uncertainty/setup.hpp"

namespace nis {
    namespace uncertainty {

        ReactionCovariance relative_uncertainty(const ReactionKey& key, double relative_std){
            ReactionCovariance covariance;
            covariance.first = key;
            covariance.second = key;
            covariance.relative_covariance = Eigen::MatrixXd::Constant(1, 1, relative_std*relative_std);
            return covariance;
        }

        namespace {

            const std::map<int, std::string> REACTION_NAMES = {
                {16, "(n,2n)"}, {17, "(n,3n)"}, {18, "(n,f)"}, {22, "(n,na)"}, {23, "(n,n3a)"}, {24, "(n,2na)"},
                {25, "(n,3na)"}, {28, "(n,np)"}, {29, "(n,n2a)"}, {32, "(n,nd)"}, {33, "(n,nt)"}, {34, "(n,nHe3)"},
                {35, "(n,nd2a)"}, {37, "(n,4n)"}, {41, "(n,2np)"}, {42, "(n,3np)"}, {44, "(n,n2p)"}, {45, "(n,npa)"},
                {102, "(n,g)"}, {103, "(n,p)"}, {104, "(n,d)"}, {105, "(n,t)"}, {106, "(n,He3)"}, {107, "(n,a)"},
                {108, "(n,2a)"}, {111, "(n,2p)"}, {112, "(n,pa)"}, {113, "(n,t2a)"}, {114, "(n,d2a)"},
                {115, "(n,pd)"}, {116, "(n,pt)"}, {117, "(n,da)"}
            };

            const std::map<int, std::string> DECAY_NAMES = {
                {0, "gamma"}, {1, "beta-"}, {2, "beta+"}, {3, "IT"}, {4, "alpha"}, {5, "n"}, {6, "SF"}, {7, "p"},
                {8, "beta-"}, {9, "gamma"}, {10, "unknown"}
            };

            std::string _name(int zai){
                const std::string name = zai::get_name_from(zai);
                return name.empty() ? std::to_string(zai) : name;
            }

            std::string _number(double value){
                std::ostringstream os;
                os << value;
                return os.str();
            }

            std::string _mode_name(int zai, const data::DecayMode& mode){
                std::string name;
                for(const int rtyp: data::expand_rtypes(mode.rtyp)){
                    name += (name.empty() ? "" : ",") + (DECAY_NAMES.count(rtyp) == 1 ? DECAY_NAMES.at(rtyp) : std::to_string(rtyp));
                }
                if(name.empty()){
                    name = _number(mode.rtyp);
                }
                const int daughter = std::get<0>(data::compute_products(zai, mode.rtyp, mode.final_state));
                if((daughter > 0) && !zai::get_name_from(daughter).empty()){
                    name += " to " + zai::get_name_from(daughter);
                }
                return name;
            }

            // the index of a product in the matrix: an isomer we don't track goes to the ground state,
            // a nuclide we don't track to the sink (as construct_decay_matrix and construct_reaction_matrix)
            int _product_index(int product){
                const int tracked = data::ZAI_MAP.count(product) == 1 ? product : (product/10)*10;
                return data::ZAI_MAP.count(tracked) == 1 ? data::ZAI_MAP.at(tracked) : data::SINK_INDEX;
            }

            detail::Triplets _triplets(const Eigen::SparseMatrix<double>& mat, double factor = 1.0){
                detail::Triplets triplets;
                for(int col = 0; col < mat.outerSize(); ++col){
                    for(Eigen::SparseMatrix<double>::InnerIterator it(mat, col); it; ++it){
                        if(it.value() != 0.0){
                            triplets.emplace_back(it.row(), it.col(), factor*it.value());
                        }
                    }
                }
                return triplets;
            }

            Eigen::SparseMatrix<double> _matrix(const detail::Triplets& triplets){
                Eigen::SparseMatrix<double> mat(data::ZAI_SIZE, data::ZAI_SIZE);
                mat.setFromTriplets(triplets.begin(), triplets.end());
                return mat;
            }

            double _sum(const std::map<int, double>& values){
                double total = 0.0;
                for(const auto& [key, value]: values){
                    total += value;
                }
                return total;
            }

            double _uncertainty(const std::vector<std::map<int, double>>& uncertainties, std::size_t set, int product){
                if(set >= uncertainties.size()){
                    return 0.0;
                }
                const auto found = uncertainties[set].find(product);
                return found == uncertainties[set].end() ? 0.0 : found->second;
            }

            // The parameter of a cross section, the same grouping as construct_reaction_matrix:
            // its part of the matrix is the matrix of only the cross sections of the key.
            std::optional<ReactionKey> _key(const data::CrossSection& xs){
                if(xs.mt_number == data::INELASTIC_MT){
                    if(xs.final_state > 0){
                        return ReactionKey{xs.parent_zai, xs.mt_number,
                                           zai::make(zai::get_z(xs.parent_zai), zai::get_a(xs.parent_zai), xs.final_state)};
                    }
                    return std::nullopt;
                }
                if(xs.mt_number == data::ANYTHING_MT){
                    if(xs.product_za > 0){
                        return ReactionKey{xs.parent_zai, xs.mt_number, xs.product_za*10 + std::max(xs.final_state, 0)};
                    }
                    return std::nullopt;
                }
                if(data::is_reaction_mt(xs.mt_number)){
                    return ReactionKey{xs.parent_zai, xs.mt_number, 0};
                }
                return std::nullopt;
            }

            // The fraction of the reaction rate of a key in each group of the covariance (the sandwich rule weights).
            // The rate of each group of the cross section is split over the covariance groups by lethargy.
            // A part of the rate outside the covariance groups has no uncertainty.
            class GroupWeights {
            public:
                explicit GroupWeights(const core::Spectrum<double>& spectrum) : spectrum_(spectrum) {}

                Eigen::VectorXd weights(const data::ReactionData& key_data, const ReactionKey& key,
                                        const std::vector<double>& energies){
                    if(energies.size() < 2){
                        return Eigen::VectorXd::Ones(1);
                    }
                    Eigen::VectorXd w = Eigen::VectorXd::Zero(energies.size() - 1);
                    double total = 0.0;
                    for(const auto& xs: key_data){
                        // a whole reaction uses the total (MF=3) cross section
                        if((key.product_zai == 0) && (xs.final_state != data::ALL_STATES)){
                            continue;
                        }
                        const std::vector<double>& flux = flux_on(xs.energies);
                        for(std::size_t g = 0; g + 1 < xs.energies.size() && g < flux.size(); ++g){
                            const double rate = flux[g]*xs.values[g];
                            if(rate <= 0.0){
                                continue;
                            }
                            total += rate;
                            _spread(rate, xs.energies[g], xs.energies[g+1], energies, w);
                        }
                    }
                    if(total > 0.0){
                        w /= total;
                    }
                    return w;
                }

            private:
                const std::vector<double>& flux_on(const std::vector<double>& bounds){
                    auto found = grid_flux_.find(bounds);
                    if(found == grid_flux_.end()){
                        found = grid_flux_.emplace(bounds, core::convert_by_lethargy<double>(spectrum_, bounds).ycopy()).first;
                    }
                    return found->second;
                }

                static double _width(double low, double high, bool by_lethargy){
                    return by_lethargy ? std::log(high/low) : (high - low);
                }

                static void _spread(double rate, double low, double high, const std::vector<double>& bounds,
                                    Eigen::VectorXd& w){
                    if(high <= low){
                        return;
                    }
                    const bool by_lethargy = low > 0.0;
                    const double width = _width(low, high, by_lethargy);
                    for(std::size_t h = 0; h + 1 < bounds.size(); ++h){
                        const double a = std::max(low, bounds[h]);
                        const double b = std::min(high, bounds[h+1]);
                        if(b > a){
                            w(h) += rate*_width(a, b, by_lethargy)/width;
                        }
                    }
                }

                const core::Spectrum<double>& spectrum_;
                std::map<std::vector<double>, std::vector<double>> grid_flux_;
            };

            // the blocks of correlated parameters, from the pairs that have a covariance
            class UnionFind {
            public:
                explicit UnionFind(int size) : parent_(size) {
                    std::iota(parent_.begin(), parent_.end(), 0);
                }
                int find(int i){
                    while(parent_[i] != i){
                        parent_[i] = parent_[parent_[i]];
                        i = parent_[i];
                    }
                    return i;
                }
                void join(int i, int j){
                    parent_[find(i)] = find(j);
                }
            private:
                std::vector<int> parent_;
            };

            class Builder {
            public:
                Builder(const core::BasicModel<double>& model, const NuclearData& nuclear_data, const Options& options)
                    : model_(model), data_(nuclear_data), options_(options) {}

                detail::Setup build(){
                    if(data_.decay == nullptr){
                        throw std::invalid_argument("The uncertainty propagation needs the decay data");
                    }
                    setup_.decay_mat = data::construct_decay_matrix(*data_.decay, data_.sf_yields);
                    setup_.energy_data = data::construct_decay_energy_data(*data_.decay);
                    setup_.spectrum_total = detail::spectrum_total(model_);
                    setup_.has_reactions = (model_.spectrum != nullptr) && (data_.reactions != nullptr);

                    bool irradiated = false;
                    for(const auto& step: solver::time_steps(model_)){
                        if(solver::flux_scale(step, setup_.spectrum_total) > 0.0){
                            irradiated = true;
                        }
                    }
                    if(setup_.has_reactions){
                        setup_.reaction_mat = data::construct_reaction_matrix(*data_.reactions, *model_.spectrum,
                                                                              data_.fission_yields);
                    }
                    irradiated = irradiated && setup_.has_reactions;

                    // only the data of the nuclides that atoms can get to can change the results
                    const Eigen::VectorXd n0 = io::helpers::vector_from_inventory<double>(model_.nuclides);
                    const Eigen::SparseMatrix<double> all = irradiated ? Eigen::SparseMatrix<double>(setup_.decay_mat + setup_.reaction_mat)
                                                                       : setup_.decay_mat;
                    setup_.relevant = solver::reachable_indices<double>(all, n0);
                    relevant_.assign(data::ZAI_SIZE, 0);
                    for(const int i: setup_.relevant){
                        relevant_[i] = 1;
                    }

                    add_decay();
                    if(irradiated){
                        add_fission_yields();
                        add_reactions();
                        add_flux();
                    }
                    make_blocks();
                    return std::move(setup_);
                }

            private:
                bool is_relevant(int zai) const {
                    return (data::ZAI_MAP.count(zai) == 1) && relevant_[data::ZAI_MAP.at(zai)];
                }

                int add(detail::Parameter parameter, double relative_std){
                    parameter.info.relative_uncertainty = relative_std;
                    setup_.parameters.push_back(std::move(parameter));
                    variances_[{static_cast<int>(setup_.parameters.size()) - 1, static_cast<int>(setup_.parameters.size()) - 1}]
                        = relative_std*relative_std;
                    return static_cast<int>(setup_.parameters.size()) - 1;
                }

                void add_decay(){
                    for(const auto& [zai, nuclide]: *data_.decay){
                        if(!is_relevant(zai) || nuclide.is_stable()){
                            continue;
                        }
                        const int index = data::ZAI_MAP.at(zai);
                        const double decay_const = nuclide.decay_constant();
                        const std::string name = _name(zai);
                        const Eigen::SparseMatrix<double> own = data::construct_decay_matrix({{zai, nuclide}}, data_.sf_yields);

                        // half-life: lambda = ln2/(T*(1+eps)), so the matrix of the nuclide changes by -eps
                        if(options_.half_lives && (nuclide.half_life_uncertainty > 0.0)){
                            detail::Parameter p;
                            p.info = {name + " half-life", "half_life", zai};
                            p.effect.decay = _triplets(own, -1.0);
                            p.effect.index = index;
                            p.effect.decay_constant = -decay_const;
                            add(std::move(p), nuclide.half_life_uncertainty/nuclide.half_life);
                        }

                        // branching ratios: br_k*(1+eps_k), then all normalised to the nominal sum S, so
                        // d(br_m)/d(eps_k) = br_m*(delta_mk - br_k/S)
                        const double br_sum = nuclide.total_branching_ratio();
                        if(options_.branching_ratios && (nuclide.modes.size() > 1) && (br_sum > 0.0)){
                            // the matrix of the nuclide without the loss, for all the modes: sum_m br_m*G_m
                            Eigen::SparseMatrix<double> all_modes = own;
                            all_modes.coeffRef(index, index) += decay_const;
                            for(std::size_t k = 0; k < nuclide.modes.size(); ++k){
                                const auto& mode = nuclide.modes[k];
                                if((mode.branching_ratio <= 0.0) || (mode.branching_ratio_uncertainty <= 0.0)){
                                    continue;
                                }
                                data::DecayNuclide one = nuclide;
                                one.modes = {mode};
                                one.modes[0].branching_ratio = 1.0;
                                Eigen::SparseMatrix<double> g_k = data::construct_decay_matrix({{zai, one}}, data_.sf_yields);
                                g_k.coeffRef(index, index) += decay_const;
                                const Eigen::SparseMatrix<double> effect = g_k*mode.branching_ratio
                                                                           - all_modes*(mode.branching_ratio/br_sum);
                                detail::Parameter p;
                                p.info = {name + " branching ratio (" + _mode_name(zai, mode) + ")", "branching_ratio", zai};
                                p.effect.decay = _triplets(effect);
                                p.mode = static_cast<int>(k);
                                add(std::move(p), mode.branching_ratio_uncertainty/mode.branching_ratio);
                            }
                        }

                        // average decay energies, only for the decay heat
                        if(options_.decay_energies){
                            const std::array<std::pair<double, double>, 3> energies = {
                                std::make_pair(nuclide.light_particle, nuclide.light_particle_uncertainty),
                                std::make_pair(nuclide.electromagnetic, nuclide.electromagnetic_uncertainty),
                                std::make_pair(nuclide.heavy_particle, nuclide.heavy_particle_uncertainty)};
                            const std::array<std::string, 3> names = {"light particle", "electromagnetic", "heavy particle"};
                            for(int c = 0; c < 3; ++c){
                                if((energies[c].first <= 0.0) || (energies[c].second <= 0.0)){
                                    continue;
                                }
                                detail::Parameter p;
                                p.info = {name + " decay energy (" + names[c] + ")", "decay_energy", zai};
                                p.effect.index = index;
                                (c == 0 ? p.effect.light_particle : (c == 1 ? p.effect.electromagnetic : p.effect.heavy_particle))
                                    = energies[c].first;
                                p.component = c;
                                add(std::move(p), energies[c].second/energies[c].first);
                            }
                        }

                        // spontaneous fission yields
                        if(options_.fission_yields && (data_.sf_yields != nullptr) && (data_.sf_yields->count(zai) == 1)){
                            double sf_ratio = 0.0;
                            for(const auto& mode: nuclide.modes){
                                const auto rtypes = data::expand_rtypes(mode.rtyp);
                                if(!rtypes.empty() && (rtypes.front() == data::SPONTANEOUS_FISSION_RTYP)){
                                    sf_ratio += mode.branching_ratio;
                                }
                            }
                            // construct_decay_matrix uses the set at the first (lowest) energy
                            add_yield_set(zai, index, data_.sf_yields->at(zai), 0, decay_const*sf_ratio, false);
                        }
                    }
                }

                // The yields of one set: y_p*(1+eps_p), normalised to the nominal sum S of the set.
                // The rate to product p is rate*y_p, so its change is rate*y_p*(e_p - sum_q y_q e_q/S)*eps_p,
                // where sum_q y_q e_q is the shared matrix of the set.
                void add_yield_set(int zai, int index, const data::FissionYields& yields, std::size_t set,
                                   double rate, bool reaction){
                    if((rate <= 0.0) || (set >= yields.yields.size())){
                        return;
                    }
                    const auto& values = yields.yields[set];
                    const double total = _sum(values);
                    if(total <= 0.0){
                        return;
                    }
                    detail::SharedMatrix shared;
                    shared.reaction = reaction;
                    for(const auto& [product, y]: values){
                        if(y != 0.0){
                            shared.entries.emplace_back(index, _product_index(product), rate*y);
                        }
                    }
                    int shared_index = -1;
                    const std::string kind = reaction ? "fission_yield" : "sf_yield";
                    const std::string label = reaction ? " fission yield " : " SF yield ";
                    const std::string energy = reaction ? " (E=" + _number(yields.energies[set]) + " eV)" : "";
                    for(const auto& [product, y]: values){
                        const double sigma = _uncertainty(yields.uncertainties, set, product);
                        if((y <= 0.0) || (sigma <= 0.0)){
                            continue;
                        }
                        if(shared_index < 0){
                            setup_.shared.push_back(shared);
                            shared_index = static_cast<int>(setup_.shared.size()) - 1;
                        }
                        detail::Parameter p;
                        p.info = {_name(zai) + label + _name(product) + energy, kind, zai};
                        (reaction ? p.effect.reaction : p.effect.decay).emplace_back(index, _product_index(product), rate*y);
                        p.effect.shared = shared_index;
                        p.effect.shared_coefficient = -y/total;
                        p.energy_set = static_cast<int>(set);
                        p.product = product;
                        add(std::move(p), sigma/y);
                    }
                }

                // neutron induced fission yields, weighted by the fission rate in each energy group
                void add_fission_yields(){
                    if(!options_.fission_yields || (data_.fission_yields == nullptr)){
                        return;
                    }
                    for(const auto& [zai, yields]: *data_.fission_yields){
                        if(!is_relevant(zai)){
                            continue;
                        }
                        // the last total fission cross section, as construct_reaction_matrix
                        const data::CrossSection* fission = nullptr;
                        for(const auto& xs: *data_.reactions){
                            if((xs.parent_zai == zai) && (xs.mt_number == data::FISSION_MT) && (xs.final_state == data::ALL_STATES)){
                                fission = &xs;
                            }
                        }
                        if(fission == nullptr){
                            continue;
                        }
                        const std::vector<double> flux = core::convert_by_lethargy<double>(*model_.spectrum, fission->energies).ycopy();
                        std::vector<double> group_rates(flux.size(), 0.0);
                        double total = 0.0;
                        for(std::size_t g = 0; g < flux.size(); ++g){
                            group_rates[g] = flux[g]*fission->values[g]*data::BARN_TO_CM2;
                            total += group_rates[g];
                        }
                        if(total <= 0.0){
                            continue;
                        }
                        const std::size_t before = setup_.parameters.size();
                        const std::vector<double> weights = data::group_energy_weights(yields, fission->energies, group_rates);
                        for(std::size_t set = 0; set < weights.size(); ++set){
                            if(weights[set] > 0.0){
                                add_yield_set(zai, data::ZAI_MAP.at(zai), yields, set, total*weights[set], true);
                            }
                        }
                        if(setup_.parameters.size() > before){
                            setup_.fission_keys.insert(ReactionKey{zai, data::FISSION_MT, 0});
                        }
                    }
                }

                void add_reactions(){
                    // the cross sections of each key, for the nuclides atoms can get to
                    std::map<ReactionKey, data::ReactionData> key_data;
                    for(const auto& xs: *data_.reactions){
                        const auto key = _key(xs);
                        if(key.has_value() && is_relevant(xs.parent_zai)){
                            key_data[key.value()].push_back(xs);
                        }
                    }

                    // the relative covariance of the reaction rates, from the group covariances
                    std::map<std::pair<ReactionKey, ReactionKey>, double> covariances;
                    if(options_.reactions && (data_.reaction_covariances != nullptr)){
                        GroupWeights group_weights(*model_.spectrum);
                        for(const auto& covariance: *data_.reaction_covariances){
                            if((key_data.count(covariance.first) == 0) || (key_data.count(covariance.second) == 0)){
                                continue;
                            }
                            const Eigen::VectorXd w1 = group_weights.weights(key_data.at(covariance.first), covariance.first, covariance.energies);
                            const Eigen::VectorXd w2 = group_weights.weights(key_data.at(covariance.second), covariance.second, covariance.energies);
                            if((covariance.relative_covariance.rows() != w1.size()) || (covariance.relative_covariance.cols() != w2.size())){
                                throw std::invalid_argument("The covariance of " + reaction_name(covariance.first) + " and "
                                                            + reaction_name(covariance.second)
                                                            + " must have one row and one column for each group");
                            }
                            const double value = w1.dot(covariance.relative_covariance*w2);
                            covariances[{covariance.first, covariance.second}] += value;
                            if(!(covariance.first == covariance.second)){
                                covariances[{covariance.second, covariance.first}] += value;
                            }
                        }
                    }

                    std::map<ReactionKey, int> parameter_of;
                    for(const auto& [key, xs_data]: key_data){
                        double variance = 0.0;
                        const auto found = covariances.find({key, key});
                        if(found != covariances.end()){
                            variance = found->second;
                        }
                        else if(options_.reactions){
                            variance = options_.default_reaction_uncertainty*options_.default_reaction_uncertainty;
                        }
                        const bool fission = setup_.fission_keys.count(key) == 1;
                        if((variance <= 0.0) && !fission){
                            continue;
                        }
                        const Eigen::SparseMatrix<double> part = data::construct_reaction_matrix(xs_data, *model_.spectrum,
                                                                                                 data_.fission_yields);
                        if(part.nonZeros() == 0){
                            continue;
                        }
                        setup_.reaction_parts[key] = part;
                        setup_.reaction_part_data[key] = xs_data;
                        if(variance <= 0.0){
                            continue;
                        }
                        detail::Parameter p;
                        p.info = {reaction_name(key), "reaction", key.parent_zai};
                        p.effect.reaction = _triplets(part);
                        p.key = key;
                        parameter_of[key] = add(std::move(p), std::sqrt(variance));
                    }
                    // the correlations between the reactions
                    for(const auto& [pair, value]: covariances){
                        if((pair.first == pair.second) || (parameter_of.count(pair.first) == 0) || (parameter_of.count(pair.second) == 0)){
                            continue;
                        }
                        variances_[{parameter_of.at(pair.first), parameter_of.at(pair.second)}] = value;
                    }
                }

                void add_flux(){
                    if(options_.flux_uncertainty <= 0.0){
                        return;
                    }
                    detail::Parameter p;
                    p.info = {"neutron flux", "flux", 0};
                    p.effect.reaction = _triplets(setup_.reaction_mat);
                    add(std::move(p), options_.flux_uncertainty);
                }

                void make_blocks(){
                    const int size = static_cast<int>(setup_.parameters.size());
                    UnionFind sets(size);
                    for(const auto& [pair, value]: variances_){
                        if((pair.first != pair.second) && (value != 0.0)){
                            sets.join(pair.first, pair.second);
                        }
                    }
                    std::map<int, int> block_of_root;
                    for(int i = 0; i < size; ++i){
                        const int root = sets.find(i);
                        if(block_of_root.count(root) == 0){
                            block_of_root[root] = static_cast<int>(setup_.blocks.size());
                            setup_.blocks.emplace_back();
                        }
                        const int b = block_of_root.at(root);
                        setup_.blocks[b].parameters.push_back(i);
                        setup_.parameters[i].info.block = b;
                    }
                    for(auto& block: setup_.blocks){
                        const int n = static_cast<int>(block.parameters.size());
                        block.relative_covariance = Eigen::MatrixXd::Zero(n, n);
                        for(int i = 0; i < n; ++i){
                            for(int j = 0; j < n; ++j){
                                const auto found = variances_.find({block.parameters[i], block.parameters[j]});
                                if(found != variances_.end()){
                                    block.relative_covariance(i, j) = found->second;
                                }
                            }
                        }
                        const auto& first = setup_.parameters[block.parameters.front()].info;
                        if(n == 1){
                            block.name = first.name;
                            continue;
                        }
                        bool same_nuclide = true;
                        for(const int i: block.parameters){
                            same_nuclide = same_nuclide && (setup_.parameters[i].info.zai == first.zai);
                        }
                        block.name = same_nuclide ? _name(first.zai) + " cross sections (correlated)" : "correlated cross sections";
                    }
                }

                const core::BasicModel<double>& model_;
                const NuclearData& data_;
                const Options& options_;
                detail::Setup setup_;
                std::vector<char> relevant_;
                // the relative covariance of the parameters, (i, j)
                std::map<std::pair<int, int>, double> variances_;
            };

            void _scale_set(std::map<int, double>& values, double nominal_total){
                const double total = _sum(values);
                if(total > 0.0){
                    for(auto& [product, y]: values){
                        y *= nominal_total/total;
                    }
                }
            }
        }

        std::string reaction_name(const ReactionKey& key){
            std::string name = _name(key.parent_zai) + " ";
            if(key.mt_number == data::INELASTIC_MT){
                return name + "(n,n') " + _name(key.product_zai);
            }
            if(key.mt_number == data::ANYTHING_MT){
                return name + "(n,x) " + _name(key.product_zai);
            }
            const auto found = REACTION_NAMES.find(key.mt_number);
            return name + (found != REACTION_NAMES.end() ? found->second : "MT=" + std::to_string(key.mt_number));
        }

        namespace detail {

            double spectrum_total(const core::BasicModel<double>& model){
                double total = 0.0;
                if(model.spectrum != nullptr){
                    for(const auto v: model.spectrum->y()){
                        total += v;
                    }
                }
                return total;
            }

            int number_of_threads(int requested){
                if(requested > 0){
                    return requested;
                }
                return std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
            }

            Setup make_setup(const core::BasicModel<double>& model, const NuclearData& nuclear_data,
                             const Options& options){
                return Builder(model, nuclear_data, options).build();
            }

            std::vector<ParameterInfo> parameter_infos(const Setup& setup){
                std::vector<ParameterInfo> infos;
                infos.reserve(setup.parameters.size());
                for(const auto& p: setup.parameters){
                    infos.push_back(p.info);
                }
                return infos;
            }

            Eigen::MatrixXd covariance_factor(const Eigen::MatrixXd& covariance){
                if(covariance.rows() == 1){
                    return Eigen::MatrixXd::Constant(1, 1, std::sqrt(std::max(covariance(0, 0), 0.0)));
                }
                const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(covariance);
                const Eigen::VectorXd values = solver.eigenvalues().cwiseMax(0.0).cwiseSqrt();
                return solver.eigenvectors()*values.asDiagonal();
            }

            SampledData sample_data(const Setup& setup, const core::BasicModel<double>& model,
                                    const NuclearData& nuclear_data, const Eigen::VectorXd& factors){
                data::DecayData decay = *nuclear_data.decay;
                std::optional<data::FissionYieldData> sf_yields;
                std::optional<data::FissionYieldData> fission_yields;
                // the nuclides and yield sets to normalise: nominal sums
                std::map<int, double> branching_sums;
                std::map<std::pair<int, int>, double> sf_sums;
                std::map<std::pair<int, int>, double> fission_sums;
                std::map<ReactionKey, double> reaction_factors;
                double flux_factor = 1.0;

                for(std::size_t i = 0; i < setup.parameters.size(); ++i){
                    const Parameter& p = setup.parameters[i];
                    const double f = factors(static_cast<Eigen::Index>(i));
                    const std::string& kind = p.info.kind;
                    if(kind == "half_life"){
                        decay.at(p.info.zai).half_life *= f;
                    }
                    else if(kind == "branching_ratio"){
                        auto& nuclide = decay.at(p.info.zai);
                        if(branching_sums.count(p.info.zai) == 0){
                            branching_sums[p.info.zai] = nuclide.total_branching_ratio();
                        }
                        nuclide.modes[p.mode].branching_ratio *= f;
                    }
                    else if(kind == "decay_energy"){
                        auto& nuclide = decay.at(p.info.zai);
                        (p.component == 0 ? nuclide.light_particle
                                          : (p.component == 1 ? nuclide.electromagnetic : nuclide.heavy_particle)) *= f;
                    }
                    else if((kind == "sf_yield") || (kind == "fission_yield")){
                        const bool sf = kind == "sf_yield";
                        auto& copy = sf ? sf_yields : fission_yields;
                        if(!copy.has_value()){
                            copy = sf ? *nuclear_data.sf_yields : *nuclear_data.fission_yields;
                        }
                        auto& values = copy->at(p.info.zai).yields[p.energy_set];
                        auto& sums = sf ? sf_sums : fission_sums;
                        if(sums.count({p.info.zai, p.energy_set}) == 0){
                            sums[{p.info.zai, p.energy_set}] = _sum(values);
                        }
                        values.at(p.product) *= f;
                    }
                    else if(kind == "reaction"){
                        reaction_factors[p.key] = f;
                    }
                    else if(kind == "flux"){
                        flux_factor = f;
                    }
                }

                for(const auto& [zai, nominal_total]: branching_sums){
                    auto& modes = decay.at(zai).modes;
                    double total = 0.0;
                    for(const auto& mode: modes){
                        total += mode.branching_ratio;
                    }
                    for(auto& mode: modes){
                        mode.branching_ratio *= nominal_total/total;
                    }
                }
                for(const auto& [key, nominal_total]: sf_sums){
                    _scale_set(sf_yields->at(key.first).yields[key.second], nominal_total);
                }
                for(const auto& [key, nominal_total]: fission_sums){
                    _scale_set(fission_yields->at(key.first).yields[key.second], nominal_total);
                }

                SampledData sampled;
                sampled.decay_mat = data::construct_decay_matrix(decay, sf_yields.has_value() ? &sf_yields.value()
                                                                                              : nuclear_data.sf_yields);
                sampled.energy_data = data::construct_decay_energy_data(decay);
                if(setup.has_reactions){
                    // the reaction matrix is the sum of the parts of the reactions, so only the changes are added
                    Triplets changes;
                    for(const auto& [key, part]: setup.reaction_parts){
                        const auto found = reaction_factors.find(key);
                        const double f = found != reaction_factors.end() ? found->second : 1.0;
                        if((setup.fission_keys.count(key) == 1) && fission_yields.has_value()){
                            const Eigen::SparseMatrix<double> sampled_part = data::construct_reaction_matrix(
                                setup.reaction_part_data.at(key), *model.spectrum, &fission_yields.value());
                            const Triplets t_new = _triplets(sampled_part, f);
                            const Triplets t_old = _triplets(part, -1.0);
                            changes.insert(changes.end(), t_new.begin(), t_new.end());
                            changes.insert(changes.end(), t_old.begin(), t_old.end());
                        }
                        else if(f != 1.0){
                            const Triplets t = _triplets(part, f - 1.0);
                            changes.insert(changes.end(), t.begin(), t.end());
                        }
                    }
                    sampled.reaction_mat = (setup.reaction_mat + _matrix(changes))*flux_factor;
                    sampled.reaction_mat.makeCompressed();
                }
                return sampled;
            }
        }

        std::vector<ParameterInfo> uncertain_parameters(const core::BasicModel<double>& model,
                                                        const NuclearData& nuclear_data,
                                                        const Options& options){
            return detail::parameter_infos(detail::make_setup(model, nuclear_data, options));
        }

    }
}
