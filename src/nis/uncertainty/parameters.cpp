#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>

#include <Eigen/Eigenvalues>

#include "nis/nuclides.hpp"
#include "nis/solver.hpp"
#include "nis/spectrum.hpp"
#include "nis/zai.hpp"
#include "nis/io/helpers.hpp"

#include "nis/uncertainty/setup.hpp"

// The uncertain parameters of a problem (make_setup): which data can change the results, how much, and how.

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

            // ENDF-6 RTYP (MF=8 MT=457)
            const std::map<int, std::string> DECAY_NAMES = {
                {0, "gamma"}, {1, "beta-"}, {2, "EC/beta+"}, {3, "IT"}, {4, "alpha"}, {5, "n"}, {6, "SF"}, {7, "p"},
                {8, "e-"}, {9, "x-ray"}, {10, "unknown"}
            };

            const std::array<std::string, 3> ENERGY_NAMES = {"light particle", "electromagnetic", "heavy particle"};

            // a relative tolerance for the checks of the covariance data
            constexpr double COVARIANCE_TOLERANCE = 1e-6;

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

            bool _is_spontaneous_fission(const data::DecayMode& mode){
                const auto rtypes = data::expand_rtypes(mode.rtyp);
                return !rtypes.empty() && (rtypes.front() == data::SPONTANEOUS_FISSION_RTYP);
            }

            // the index of a product in the matrix: an isomer we don't track goes to the ground state,
            // a nuclide we don't track to the sink (as construct_decay_matrix and construct_reaction_matrix)
            int _product_index(int product){
                const int tracked = data::ZAI_MAP.count(product) == 1 ? product : (product/10)*10;
                return data::ZAI_MAP.count(tracked) == 1 ? data::ZAI_MAP.at(tracked) : data::SINK_INDEX;
            }

            detail::Triplets _triplets(const Eigen::SparseMatrix<double>& mat, double factor = 1.0){
                detail::Triplets triplets;
                triplets.reserve(static_cast<std::size_t>(mat.nonZeros()));
                for(int col = 0; col < mat.outerSize(); ++col){
                    for(Eigen::SparseMatrix<double>::InnerIterator it(mat, col); it; ++it){
                        if(it.value() != 0.0){
                            triplets.emplace_back(it.row(), it.col(), factor*it.value());
                        }
                    }
                }
                return triplets;
            }

            // out += factor*triplets
            void _add(detail::Triplets& out, const detail::Triplets& triplets, double factor){
                for(const auto& t: triplets){
                    out.emplace_back(t.row(), t.col(), factor*t.value());
                }
            }

            double _sum(const std::map<int, double>& values){
                return std::accumulate(values.begin(), values.end(), 0.0,
                                       [](double total, const auto& value){ return total + value.second; });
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

            // the cross sections of each reaction key
            using KeyData = std::map<ReactionKey, std::vector<const data::CrossSection*>>;

            // The cross sections that give the rate of a key, as construct_reaction_matrix: a whole reaction uses its
            // total (MF=3) cross sections, and a fission with yields only the last of them.
            std::vector<const data::CrossSection*> _rate_cross_sections(const std::vector<const data::CrossSection*>& key_data,
                                                                        const ReactionKey& key, bool fission_with_yields){
                std::vector<const data::CrossSection*> selected;
                for(const auto* xs: key_data){
                    if((key.product_zai != 0) || (xs->final_state == data::ALL_STATES)){
                        selected.push_back(xs);
                    }
                }
                if(fission_with_yields && (key.mt_number == data::FISSION_MT) && !selected.empty()){
                    selected = {selected.back()};
                }
                return selected;
            }

            // The fraction of the reaction rate of a key in each group of the covariance (the sandwich rule weights).
            // The rate of each group of the cross section is split over the covariance groups by lethargy.
            // A part of the rate outside the covariance groups has no uncertainty.
            class GroupWeights {
            public:
                explicit GroupWeights(const core::Spectrum<double>& spectrum) : spectrum_(spectrum) {}

                Eigen::VectorXd weights(const std::vector<const data::CrossSection*>& cross_sections,
                                        const std::vector<double>& energies){
                    if(energies.size() < 2){
                        return Eigen::VectorXd::Ones(1);
                    }
                    Eigen::VectorXd w = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(energies.size() - 1));
                    double total = 0.0;
                    for(const auto* xs: cross_sections){
                        const std::vector<double>& flux = flux_on(xs->energies);
                        for(std::size_t g = 0; g + 1 < xs->energies.size() && g < flux.size(); ++g){
                            const double rate = flux[g]*xs->values[g];
                            if(rate <= 0.0){
                                continue;
                            }
                            total += rate;
                            _spread(rate, xs->energies[g], xs->energies[g+1], energies, w);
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
                            w(static_cast<Eigen::Index>(h)) += rate*_width(a, b, by_lethargy)/width;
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

            // checks one ReactionCovariance before it is used
            void _check(const ReactionCovariance& covariance){
                const std::string name = reaction_name(covariance.first) + " and " + reaction_name(covariance.second);
                const Eigen::MatrixXd& c = covariance.relative_covariance;
                if(c.size() == 0){
                    throw std::invalid_argument("The covariance of " + name + " has no values: it must have one row "
                                                "and one column for each group");
                }
                if(!c.allFinite()){
                    throw std::invalid_argument("The covariance of " + name + " has a value that is not finite");
                }
                for(std::size_t g = 1; g < covariance.energies.size(); ++g){
                    if(!(covariance.energies[g] > covariance.energies[g-1])){
                        throw std::invalid_argument("The energies of the covariance of " + name + " must increase");
                    }
                }
                if(!(covariance.first == covariance.second)){
                    return;
                }
                if(c.rows() != c.cols()){
                    throw std::invalid_argument("The covariance of " + name + " must be square");
                }
                const double scale = c.cwiseAbs().maxCoeff();
                if((c - c.transpose()).cwiseAbs().maxCoeff() > COVARIANCE_TOLERANCE*scale){
                    throw std::invalid_argument("The covariance of " + reaction_name(covariance.first) + " must be symmetric");
                }
                if((c.diagonal().array() < 0.0).any()){
                    throw std::invalid_argument("The covariance of " + reaction_name(covariance.first)
                                                + " has a negative variance");
                }
                // else a group combination can have a negative variance; this throws for that
                detail::covariance_factor(c, "the covariance of " + reaction_name(covariance.first));
            }

            std::string _block_name(const std::vector<int>& parameters, const std::vector<detail::Parameter>& all){
                if(parameters.size() == 1){
                    return all[parameters.front()].info.name;
                }
                std::string name = all[parameters[0]].info.name + " + " + all[parameters[1]].info.name;
                if(parameters.size() > 2){
                    name += " + " + std::to_string(parameters.size() - 2) + " more";
                }
                return name + " (correlated)";
            }

            class Builder {
            public:
                Builder(const core::BasicModel<double>& model, const NuclearData& nuclear_data, const Options& options)
                    : model_(model), data_(nuclear_data), options_(options) {}

                detail::Setup build(){
                    if(data_.decay == nullptr){
                        throw std::invalid_argument("The uncertainty propagation needs the decay data");
                    }
                    for(const auto& [name, value]: {std::pair<const char*, double>{"flux_uncertainty", options_.flux_uncertainty},
                                                    {"default_reaction_uncertainty", options_.default_reaction_uncertainty}}){
                        if(!std::isfinite(value) || (value < 0.0)){
                            throw std::invalid_argument(std::string("The ") + name + " must be a number that is not "
                                                        "negative, not " + _number(value));
                        }
                    }
                    setup_.decay_mat = data::construct_decay_matrix(*data_.decay, data_.sf_yields);
                    setup_.energy_data = data::construct_decay_energy_data(*data_.decay);
                    setup_.spectrum_total = solver::spectrum_total_of(model_);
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
                        collect_key_data();
                        add_fission_yields();
                        add_reactions();
                        add_flux();
                    }
                    else if(data_.reaction_covariances != nullptr && !data_.reaction_covariances->empty()){
                        setup_.warnings.push_back("The reaction uncertainties are not used: no step has a flux");
                    }
                    make_blocks();
                    return std::move(setup_);
                }

            private:
                bool is_relevant(int zai) const {
                    return (data::ZAI_MAP.count(zai) == 1) && relevant_[data::ZAI_MAP.at(zai)];
                }

                int add(detail::Parameter parameter, double relative_std){
                    parameter.info.kind = detail::kind_name(parameter.kind);
                    parameter.info.relative_uncertainty = relative_std;
                    setup_.parameters.push_back(std::move(parameter));
                    const int p = static_cast<int>(setup_.parameters.size()) - 1;
                    variances_[{p, p}] = relative_std*relative_std;
                    return p;
                }

                // the row of the nuclide in the decay matrix, by mode, made once
                int decay_row(int zai, const data::DecayNuclide& nuclide){
                    const auto found = row_of_.find(zai);
                    if(found != row_of_.end()){
                        return found->second;
                    }
                    detail::DecayRow row;
                    row.index = data::ZAI_MAP.at(zai);
                    row.decay_constant = nuclide.decay_constant();
                    row.loss.emplace_back(row.index, row.index, -row.decay_constant);
                    for(const auto& mode: nuclide.modes){
                        // the matrix of the nuclide with only this mode, without the loss
                        data::DecayNuclide one = nuclide;
                        one.modes = {mode};
                        Eigen::SparseMatrix<double> production = data::construct_decay_matrix({{zai, one}}, data_.sf_yields);
                        production.coeffRef(row.index, row.index) += row.decay_constant;
                        row.modes.push_back(_triplets(production));
                        row.branching_ratios.push_back(mode.branching_ratio);
                        row.spontaneous_fission.push_back(_is_spontaneous_fission(mode) ? 1 : 0);
                        row.branching_sum += mode.branching_ratio;
                        if(_is_spontaneous_fission(mode)){
                            row.sf_ratio += mode.branching_ratio;
                        }
                    }
                    setup_.rows.push_back(std::move(row));
                    row_of_[zai] = static_cast<int>(setup_.rows.size()) - 1;
                    return row_of_[zai];
                }

                void add_decay(){
                    for(const auto& [zai, nuclide]: *data_.decay){
                        if(!is_relevant(zai) || nuclide.is_stable()){
                            continue;
                        }
                        if(options_.half_lives && (nuclide.half_life_uncertainty > 0.0)){
                            add_half_life(zai, nuclide);
                        }
                        if(options_.branching_ratios && (nuclide.modes.size() > 1) && (nuclide.total_branching_ratio() > 0.0)){
                            add_branching_ratios(zai, nuclide);
                        }
                        if(options_.decay_energies){
                            add_decay_energies(zai, nuclide);
                        }
                        if(options_.fission_yields && (data_.sf_yields != nullptr) && (data_.sf_yields->count(zai) == 1)){
                            double sf_ratio = 0.0;
                            for(const auto& mode: nuclide.modes){
                                sf_ratio += _is_spontaneous_fission(mode) ? mode.branching_ratio : 0.0;
                            }
                            // construct_decay_matrix uses the set at the first (lowest) energy
                            add_yield_set(zai, data::ZAI_MAP.at(zai), data_.sf_yields->at(zai), 0,
                                          nuclide.decay_constant()*sf_ratio, &nuclide);
                        }
                    }
                }

                // half-life: lambda = ln2/(T*(1+eps)), so the row of the nuclide changes by -eps
                void add_half_life(int zai, const data::DecayNuclide& nuclide){
                    const int r = decay_row(zai, nuclide);
                    const detail::DecayRow& row = setup_.rows[r];
                    detail::Parameter p;
                    p.info = {_name(zai) + " half-life", "", zai};
                    p.kind = detail::Kind::half_life;
                    p.row = r;
                    _add(p.effect.decay, row.loss, -1.0);
                    for(const auto& mode: row.modes){
                        _add(p.effect.decay, mode, -1.0);
                    }
                    p.effect.index = row.index;
                    p.effect.decay_constant = -row.decay_constant;
                    add(std::move(p), nuclide.half_life_uncertainty/nuclide.half_life);
                }

                // branching ratios: br_k*(1+eps_k), then all normalised to the nominal sum S, so
                // d(br_m)/d(eps_k) = br_m*(delta_mk - br_k/S)
                void add_branching_ratios(int zai, const data::DecayNuclide& nuclide){
                    const int r = decay_row(zai, nuclide);
                    const detail::DecayRow& row = setup_.rows[r];
                    for(std::size_t k = 0; k < nuclide.modes.size(); ++k){
                        const auto& mode = nuclide.modes[k];
                        if((mode.branching_ratio <= 0.0) || (mode.branching_ratio_uncertainty <= 0.0)){
                            continue;
                        }
                        detail::Parameter p;
                        p.info = {_name(zai) + " branching ratio (" + _mode_name(zai, mode) + ")", "", zai};
                        p.kind = detail::Kind::branching_ratio;
                        p.row = r;
                        p.mode = static_cast<int>(k);
                        _add(p.effect.decay, row.modes[k], 1.0);
                        for(const auto& m: row.modes){
                            _add(p.effect.decay, m, -mode.branching_ratio/row.branching_sum);
                        }
                        add(std::move(p), mode.branching_ratio_uncertainty/mode.branching_ratio);
                    }
                }

                // average decay energies, only for the decay heat
                void add_decay_energies(int zai, const data::DecayNuclide& nuclide){
                    const std::array<std::pair<double, double>, 3> energies = {
                        std::make_pair(nuclide.light_particle, nuclide.light_particle_uncertainty),
                        std::make_pair(nuclide.electromagnetic, nuclide.electromagnetic_uncertainty),
                        std::make_pair(nuclide.heavy_particle, nuclide.heavy_particle_uncertainty)};
                    for(int c = 0; c < 3; ++c){
                        if((energies[c].first <= 0.0) || (energies[c].second <= 0.0)){
                            continue;
                        }
                        detail::Parameter p;
                        p.info = {_name(zai) + " decay energy (" + ENERGY_NAMES[c] + ")", "", zai};
                        p.kind = detail::Kind::decay_energy;
                        p.energy = static_cast<detail::Energy>(c);
                        p.effect.index = data::ZAI_MAP.at(zai);
                        (c == 0 ? p.effect.light_particle : (c == 1 ? p.effect.electromagnetic : p.effect.heavy_particle))
                            = energies[c].first;
                        add(std::move(p), energies[c].second/energies[c].first);
                    }
                }

                // The yields of one set: y_p*(1+eps_p), normalised to the nominal sum S of the set.
                // The rate to product p is rate*y_p, so its change is rate*y_p*(e_p - sum_q y_q e_q/S)*eps_p,
                // where rate*sum_q y_q e_q is the production of the set.
                // sf_nuclide: the nuclide for spontaneous fission, nullptr for neutron induced fission (a reaction)
                void add_yield_set(int zai, int index, const data::FissionYields& yields, std::size_t set,
                                   double rate, const data::DecayNuclide* sf_nuclide){
                    if((rate <= 0.0) || (set >= yields.yields.size())){
                        return;
                    }
                    const auto& values = yields.yields[set];
                    const double total = _sum(values);
                    if(total <= 0.0){
                        return;
                    }
                    const bool reaction = sf_nuclide == nullptr;
                    int set_index = -1;
                    const std::string label = reaction ? " fission yield " : " SF yield ";
                    const std::string energy = reaction ? " (E=" + _number(yields.energies[set]) + " eV)" : "";
                    for(const auto& [product, y]: values){
                        const double sigma = _uncertainty(yields.uncertainties, set, product);
                        if((y <= 0.0) || (sigma <= 0.0)){
                            continue;
                        }
                        if(set_index < 0){
                            detail::YieldSet yield_set;
                            yield_set.reaction = reaction;
                            yield_set.row = reaction ? -1 : decay_row(zai, *sf_nuclide);
                            for(const auto& [q, yq]: values){
                                if(yq != 0.0){
                                    yield_set.production.emplace_back(index, _product_index(q), rate*yq);
                                }
                            }
                            setup_.yield_sets.push_back(std::move(yield_set));
                            set_index = static_cast<int>(setup_.yield_sets.size()) - 1;
                            if(reaction){
                                fission_sets_[zai].push_back(set_index);
                            }
                        }
                        detail::Parameter p;
                        p.info = {_name(zai) + label + _name(product) + energy, "", zai};
                        p.kind = reaction ? detail::Kind::fission_yield : detail::Kind::sf_yield;
                        (reaction ? p.effect.reaction : p.effect.decay).emplace_back(index, _product_index(product), rate*y);
                        p.effect.yield_set = set_index;
                        p.effect.yield_coefficient = -y/total;
                        add(std::move(p), sigma/y);
                    }
                }

                // the cross sections of each key, for the nuclides atoms can get to, and all the keys of the data
                void collect_key_data(){
                    for(const auto& xs: *data_.reactions){
                        const auto key = _key(xs);
                        if(!key.has_value()){
                            continue;
                        }
                        data_keys_.insert(key.value());
                        if(is_relevant(xs.parent_zai)){
                            key_data_[key.value()].push_back(&xs);
                        }
                    }
                }

                bool fission_with_yields(int zai) const {
                    return (data_.fission_yields != nullptr) && (data_.fission_yields->count(zai) == 1);
                }

                // neutron induced fission yields, weighted by the fission rate in each energy group
                void add_fission_yields(){
                    if(!options_.fission_yields || (data_.fission_yields == nullptr)){
                        return;
                    }
                    for(const auto& [zai, yields]: *data_.fission_yields){
                        const ReactionKey key{zai, data::FISSION_MT, 0};
                        if(!is_relevant(zai) || (key_data_.count(key) == 0)){
                            continue;
                        }
                        const auto cross_sections = _rate_cross_sections(key_data_.at(key), key, true);
                        if(cross_sections.empty()){
                            continue;
                        }
                        const data::CrossSection& fission = *cross_sections.back();
                        const std::vector<double> flux = core::convert_by_lethargy<double>(*model_.spectrum, fission.energies).ycopy();
                        std::vector<double> group_rates(flux.size(), 0.0);
                        double total = 0.0;
                        for(std::size_t g = 0; g < flux.size(); ++g){
                            group_rates[g] = flux[g]*fission.values[g]*data::BARN_TO_CM2;
                            total += group_rates[g];
                        }
                        if(total <= 0.0){
                            continue;
                        }
                        const std::vector<double> weights = data::group_energy_weights(yields, fission.energies, group_rates);
                        for(std::size_t set = 0; set < weights.size(); ++set){
                            if(weights[set] > 0.0){
                                add_yield_set(zai, data::ZAI_MAP.at(zai), yields, set, total*weights[set], nullptr);
                            }
                        }
                    }
                }

                // the relative covariance of the reaction rates, from the group covariances (the sandwich rule)
                std::map<std::pair<ReactionKey, ReactionKey>, double> collapse_covariances(){
                    std::map<std::pair<ReactionKey, ReactionKey>, double> covariances;
                    if(!options_.reactions || (data_.reaction_covariances == nullptr)){
                        return covariances;
                    }
                    GroupWeights group_weights(*model_.spectrum);
                    std::set<std::pair<ReactionKey, ReactionKey>> given;
                    // the reactions that are not in the data, one warning for each
                    std::set<ReactionKey> missing;
                    for(const auto& covariance: *data_.reaction_covariances){
                        _check(covariance);
                        const auto pair = std::minmax(covariance.first, covariance.second);
                        if(!given.insert({pair.first, pair.second}).second){
                            throw std::invalid_argument("The covariance of " + reaction_name(covariance.first) + " and "
                                                        + reaction_name(covariance.second) + " is given 2 times");
                        }
                        bool in_data = true;
                        for(const auto& key: {covariance.first, covariance.second}){
                            if(data_keys_.count(key) == 0){
                                in_data = false;
                                missing.insert(key);
                            }
                        }
                        if(!in_data || (key_data_.count(covariance.first) == 0) || (key_data_.count(covariance.second) == 0)){
                            continue;
                        }
                        const Eigen::VectorXd w1 = group_weights.weights(rate_cross_sections(covariance.first), covariance.energies);
                        const Eigen::VectorXd w2 = group_weights.weights(rate_cross_sections(covariance.second), covariance.energies);
                        if((covariance.relative_covariance.rows() != w1.size()) || (covariance.relative_covariance.cols() != w2.size())){
                            throw std::invalid_argument("The covariance of " + reaction_name(covariance.first) + " and "
                                                        + reaction_name(covariance.second)
                                                        + " must have one row and one column for each group");
                        }
                        const double value = w1.dot(covariance.relative_covariance*w2);
                        covariances[{covariance.first, covariance.second}] = value;
                        covariances[{covariance.second, covariance.first}] = value;
                    }
                    for(const auto& key: missing){
                        setup_.warnings.push_back("The uncertainty of " + reaction_name(key)
                                                  + " is not used: the reaction data has no such reaction");
                    }
                    return covariances;
                }

                std::vector<const data::CrossSection*> rate_cross_sections(const ReactionKey& key) const {
                    return _rate_cross_sections(key_data_.at(key), key, fission_with_yields(key.parent_zai));
                }

                void add_reactions(){
                    const auto covariances = collapse_covariances();
                    std::map<ReactionKey, int> parameter_of;
                    for(const auto& [key, cross_sections]: key_data_){
                        double variance = 0.0;
                        const auto found = covariances.find({key, key});
                        if(found != covariances.end()){
                            variance = found->second;
                        }
                        else if(options_.reactions){
                            variance = options_.default_reaction_uncertainty*options_.default_reaction_uncertainty;
                        }
                        if(variance <= 0.0){
                            continue;
                        }
                        data::ReactionData key_reactions;
                        key_reactions.reserve(cross_sections.size());
                        for(const auto* xs: cross_sections){
                            key_reactions.push_back(*xs);
                        }
                        const Eigen::SparseMatrix<double> part = data::construct_reaction_matrix(key_reactions, *model_.spectrum,
                                                                                                 data_.fission_yields);
                        if(part.nonZeros() == 0){
                            continue;
                        }
                        detail::Parameter p;
                        p.info = {reaction_name(key), "", key.parent_zai};
                        p.kind = detail::Kind::reaction;
                        p.effect.reaction = _triplets(part);
                        p.key = key;
                        parameter_of[key] = add(std::move(p), std::sqrt(variance));
                    }
                    // the correlations between the reactions
                    for(const auto& [pair, value]: covariances){
                        if(pair.first == pair.second){
                            continue;
                        }
                        const auto first = parameter_of.find(pair.first);
                        const auto second = parameter_of.find(pair.second);
                        if((first != parameter_of.end()) && (second != parameter_of.end())){
                            variances_[{first->second, second->second}] = value;
                        }
                        else if((value != 0.0) && (pair.first < pair.second)){
                            // each pair is in the map two times, (A, B) and (B, A): one warning
                            setup_.warnings.push_back("The covariance of " + reaction_name(pair.first) + " and "
                                                      + reaction_name(pair.second)
                                                      + " is not used: one of them has no uncertainty");
                        }
                    }
                    // a fission reaction also scales the production of its yield sets
                    for(const auto& [zai, sets]: fission_sets_){
                        const auto found = parameter_of.find(ReactionKey{zai, data::FISSION_MT, 0});
                        if(found != parameter_of.end()){
                            for(const int s: sets){
                                setup_.yield_sets[s].reaction_parameter = found->second;
                            }
                        }
                    }
                }

                void add_flux(){
                    if(options_.flux_uncertainty <= 0.0){
                        return;
                    }
                    detail::Parameter p;
                    p.info = {"neutron flux", "", 0};
                    p.kind = detail::Kind::flux;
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
                        block.name = _block_name(block.parameters, setup_.parameters);
                        block.relative_covariance = Eigen::MatrixXd::Zero(n, n);
                        for(int i = 0; i < n; ++i){
                            for(int j = 0; j < n; ++j){
                                const auto found = variances_.find({block.parameters[i], block.parameters[j]});
                                if(found != variances_.end()){
                                    block.relative_covariance(i, j) = found->second;
                                }
                            }
                        }
                        check_correlations(block);
                        block.factor = detail::covariance_factor(block.relative_covariance, block.name);
                    }
                }

                // a correlation above 1 is not possible: i.e. a covariance given for a reaction that has only the
                // default uncertainty, or a wrong covariance matrix
                void check_correlations(const detail::Block& block) const {
                    const Eigen::MatrixXd& c = block.relative_covariance;
                    for(Eigen::Index i = 0; i < c.rows(); ++i){
                        for(Eigen::Index j = i + 1; j < c.cols(); ++j){
                            const double limit = std::sqrt(c(i, i)*c(j, j));
                            if(std::abs(c(i, j)) > limit*(1.0 + COVARIANCE_TOLERANCE)){
                                const double rho = limit > 0.0 ? c(i, j)/limit : std::numeric_limits<double>::infinity();
                                throw std::invalid_argument(
                                    "The correlation of " + setup_.parameters[block.parameters[i]].info.name + " and "
                                    + setup_.parameters[block.parameters[j]].info.name + " is " + _number(rho)
                                    + ", it must be from -1 to 1. Check the covariances and the standard deviations of the 2 reactions");
                            }
                        }
                    }
                }

                const core::BasicModel<double>& model_;
                const NuclearData& data_;
                const Options& options_;
                detail::Setup setup_;
                std::vector<char> relevant_;
                // the relative covariance of the parameters, (i, j)
                std::map<std::pair<int, int>, double> variances_;
                std::map<int, int> row_of_;
                KeyData key_data_;
                std::set<ReactionKey> data_keys_;
                // the fission yield sets of each nuclide
                std::map<int, std::vector<int>> fission_sets_;
            };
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

            std::string kind_name(Kind kind){
                switch(kind){
                    case Kind::half_life: return "half_life";
                    case Kind::branching_ratio: return "branching_ratio";
                    case Kind::decay_energy: return "decay_energy";
                    case Kind::fission_yield: return "fission_yield";
                    case Kind::sf_yield: return "sf_yield";
                    case Kind::reaction: return "reaction";
                    case Kind::flux: return "flux";
                }
                return "";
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

            Eigen::MatrixXd covariance_factor(const Eigen::MatrixXd& covariance, const std::string& name){
                if(covariance.rows() == 1){
                    if(covariance(0, 0) < 0.0){
                        throw std::invalid_argument("The variance of " + name + " is negative");
                    }
                    return Eigen::MatrixXd::Constant(1, 1, std::sqrt(covariance(0, 0)));
                }
                const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(covariance);
                const Eigen::VectorXd& values = solver.eigenvalues();
                const double largest = std::max(values.cwiseAbs().maxCoeff(), 0.0);
                if(values.minCoeff() < -COVARIANCE_TOLERANCE*largest){
                    throw std::invalid_argument("The covariance matrix of " + name + " is not positive semi-definite "
                                                "(eigenvalue " + _number(values.minCoeff()) + ", largest "
                                                + _number(largest) + ")");
                }
                return solver.eigenvectors()*values.cwiseMax(0.0).cwiseSqrt().asDiagonal();
            }

            Eigen::MatrixXd nearest_covariance_factor(const Eigen::MatrixXd& covariance, const std::string& name,
                                                      std::vector<std::string>& warnings){
                const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(covariance);
                const Eigen::VectorXd& values = solver.eigenvalues();
                const double largest = values.cwiseAbs().maxCoeff();
                if(values.minCoeff() < -COVARIANCE_TOLERANCE*largest){
                    warnings.push_back("The covariance matrix of " + name + " is not positive semi-definite "
                                       "(eigenvalue " + _number(values.minCoeff()) + ", largest " + _number(largest) +
                                       "): the negative eigenvalues are made 0, so the samples have a smaller "
                                       "correlation than the data");
                }
                return solver.eigenvectors()*values.cwiseMax(0.0).cwiseSqrt().asDiagonal();
            }
        }

        std::vector<ParameterInfo> uncertain_parameters(const core::BasicModel<double>& model,
                                                        const NuclearData& nuclear_data,
                                                        const Options& options){
            return detail::parameter_infos(detail::make_setup(model, nuclear_data, options));
        }

    }
}
