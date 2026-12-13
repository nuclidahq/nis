#include <string>
#include <sstream>
#include <fstream>
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <pybind11/functional.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include <pybind11/stl_bind.h>
#include <pybind11/pybind11.h>
#include <pybind11/eigen.h>

#include "nis/nis.hpp"

// The nuclear data stays in C++, so it is not copied, and a change in python changes the data:
// i.e. decay_data[zai].half_life = 10.0 or reaction_data[i].values = new_values.
// a list of CrossSection in python
PYBIND11_MAKE_OPAQUE(nis::data::ReactionData);
// a dict of FissionYields by parent ZAI in python
PYBIND11_MAKE_OPAQUE(nis::data::FissionYieldData);
// a dict of DecayNuclide by ZAI in python
PYBIND11_MAKE_OPAQUE(nis::data::DecayData);
// a list of DecayMode in python
PYBIND11_MAKE_OPAQUE(std::vector<nis::data::DecayMode>);

namespace py = pybind11;

using namespace nis;

namespace {

    // A 1-D array of float64 in python, for the big lists of numbers (e.g. the 1102 groups of a cross section).
    // A copy: one memory copy, not a python float for each item (a list of 1102 floats takes ~30x longer).
    // A copy, not a view of the C++ data: a view would be invalid after the vector changes size.
    using Array = py::array_t<double, py::array::c_style | py::array::forcecast>;

    Array _to_array(const std::vector<double>& values){
        return Array(static_cast<py::ssize_t>(values.size()), values.data());
    }

    // any sequence of numbers (a list, a tuple, a numpy array) to the vector
    std::vector<double> _from_array(const Array& values){
        if(values.ndim() != 1){
            throw py::value_error("a 1-D sequence of numbers is needed, not " + std::to_string(values.ndim()) + "-D");
        }
        return std::vector<double>(values.data(), values.data() + values.size());
    }

    std::string _repr_mode(const data::DecayMode& mode){
        std::ostringstream os;
        os << "DecayMode(rtyp=" << mode.rtyp << ", branching_ratio=" << mode.branching_ratio
           << ", final_state=" << mode.final_state << ")";
        return os.str();
    }

    // The nuclear data types, with no dependency on ENDF. Each can be read from a file, or made in python,
    // then changed, and then given to decay_mat, decay_energy_data or reaction_mat.
    void bind_nuclear_data(py::module& m_core){

        // ---- decay ----
        py::class_<data::DecayMode>(m_core, "DecayMode",
            "One decay mode of a nuclide. rtyp is the decay type with the ENDF numbers: 0 gamma, 1 beta-, "
            "2 beta+ (and EC), 3 IT, 4 alpha, 5 neutron, 6 spontaneous fission, 7 proton, 10 unknown (to the sink). "
            "A decay that is more than one of these, one after the other, has more digits: 1.5 is beta- then neutron.")
            .def(py::init<>())
            .def(py::init([](double rtyp, double branching_ratio, int final_state){
                    return data::DecayMode{rtyp, branching_ratio, final_state};
                 }), py::arg("rtyp"), py::arg("branching_ratio"), py::arg("final_state") = 0)
            .def_readwrite("rtyp", &data::DecayMode::rtyp)
            .def_readwrite("branching_ratio", &data::DecayMode::branching_ratio)
            .def_readwrite("final_state", &data::DecayMode::final_state, "the isomeric state of the daughter")
            .def_readwrite("branching_ratio_uncertainty", &data::DecayMode::branching_ratio_uncertainty,
                           "the standard deviation of the branching ratio (absolute), 0 if not known")
            .def("__repr__", &_repr_mode);

        // a change to an item of the list changes the nuclide, i.e. nuclide.modes[0].branching_ratio = 0.5
        py::bind_vector<std::vector<data::DecayMode>>(m_core, "DecayModeList");
        // so a python list of DecayMode can be given, i.e. nuclide.modes = [DecayMode(1, 1.0)]
        py::implicitly_convertible<py::list, std::vector<data::DecayMode>>();

        py::class_<data::DecayNuclide>(m_core, "DecayNuclide",
            "The decay data of one nuclide. half_life is in s, infinity is stable. "
            "The average energies per decay are in eV, they are only used for decay heat.")
            .def(py::init<>())
            .def(py::init([](double half_life, const std::vector<data::DecayMode>& modes,
                             double light_particle, double electromagnetic, double heavy_particle){
                    data::DecayNuclide nuclide;
                    nuclide.half_life = half_life;
                    nuclide.modes = modes;
                    nuclide.light_particle = light_particle;
                    nuclide.electromagnetic = electromagnetic;
                    nuclide.heavy_particle = heavy_particle;
                    return nuclide;
                 }), py::arg("half_life"), py::arg("modes") = std::vector<data::DecayMode>(),
                 py::arg("light_particle") = 0.0, py::arg("electromagnetic") = 0.0, py::arg("heavy_particle") = 0.0)
            .def_readwrite("half_life", &data::DecayNuclide::half_life)
            .def_readwrite("modes", &data::DecayNuclide::modes)
            .def_readwrite("light_particle", &data::DecayNuclide::light_particle)
            .def_readwrite("electromagnetic", &data::DecayNuclide::electromagnetic)
            .def_readwrite("heavy_particle", &data::DecayNuclide::heavy_particle)
            .def_readwrite("half_life_uncertainty", &data::DecayNuclide::half_life_uncertainty,
                           "the standard deviation of the half-life in s, 0 if not known")
            .def_readwrite("light_particle_uncertainty", &data::DecayNuclide::light_particle_uncertainty)
            .def_readwrite("electromagnetic_uncertainty", &data::DecayNuclide::electromagnetic_uncertainty)
            .def_readwrite("heavy_particle_uncertainty", &data::DecayNuclide::heavy_particle_uncertainty)
            .def_property("decay_constant", &data::DecayNuclide::decay_constant, &data::DecayNuclide::set_decay_constant,
                          "1/s, 0 is stable. Setting it sets the half-life.")
            .def_property_readonly("is_stable", &data::DecayNuclide::is_stable)
            .def_property_readonly("total_branching_ratio", &data::DecayNuclide::total_branching_ratio,
                                   "the sum of the branching ratios, 1 for good data")
            .def("__repr__", [](const data::DecayNuclide& n){
                std::ostringstream os;
                os << "DecayNuclide(half_life=" << n.half_life << ", modes=[";
                for(std::size_t i = 0; i < n.modes.size(); ++i){
                    os << (i > 0 ? ", " : "") << _repr_mode(n.modes[i]);
                }
                os << "])";
                return os.str();
            });

        // a dict of DecayNuclide by ZAI. decay_data[zai] gives the nuclide in the data, not a copy,
        // so decay_data[zai].half_life = 1.0 changes the data. Setting an item copies the nuclide in.
        py::bind_map<data::DecayData>(m_core, "DecayData");

        m_core.def("decay_data_from_file", &endf::read_decay_data_from_file, py::arg("filename"),
                   "all the nuclides of an ENDF decay file (MF=8 MT=457), as DecayData");
        // matrices are sparse, so they are scipy.sparse.csc_matrix in python
        // with sf_yields (from fission_yields_from_file of a spontaneous fission yield file),
        // spontaneous fission makes the fission products, else it goes to the sink
        m_core.def("decay_mat", &data::construct_decay_matrix,
                   py::arg("decay_data"), py::arg("sf_yields") = nullptr);
        m_core.def("decay_energy_data", &data::construct_decay_energy_data, py::arg("decay_data"));
        m_core.def("decay_mat_from_file", &endf::construct_decay_matrix_from_file,
                   py::arg("filename"), py::arg("sf_yields") = nullptr);
        m_core.def("expand_rtypes", &data::expand_rtypes, py::arg("rtyp"));
        // (primary, [secondaries]), a primary of -1 is the sink
        m_core.def("decay_products", &data::compute_products,
                   py::arg("parent_zai"), py::arg("rtyp"), py::arg("final_state") = 0);

        // ---- reactions ----
        m_core.attr("ALL_STATES") = py::int_(data::ALL_STATES);
        m_core.attr("FISSION_MT") = py::int_(data::FISSION_MT);
        m_core.attr("INELASTIC_MT") = py::int_(data::INELASTIC_MT);
        m_core.attr("ANYTHING_MT") = py::int_(data::ANYTHING_MT);

        py::class_<data::CrossSection>(m_core, "CrossSection",
            "One group-wise cross section, for one parent and one reaction (ENDF MT number). "
            "energies are the group bounds in eV, values are in barns, values[g] is the group from energies[g] to "
            "energies[g+1], so the last value is not used. final_state is ALL_STATES for the total of the reaction, "
            "else the isomeric state of the residual. "
            "Note: energies and values are numpy arrays (float64) that are copies of the data, so set them as a "
            "whole: xs.values = new_values. Each read makes a new copy: in a loop, read them once into a variable.")
            .def(py::init([](int parent_zai, int mt_number, const std::vector<double>& energies,
                             const std::vector<double>& values, int final_state, int product_za){
                    return data::CrossSection{parent_zai, mt_number, energies, values, final_state, product_za};
                 }), py::arg("parent_zai"), py::arg("mt_number"), py::arg("energies"), py::arg("values"),
                 py::arg("final_state") = data::ALL_STATES, py::arg("product_za") = 0)
            .def_readwrite("parent_zai", &data::CrossSection::parent_zai)
            .def_readwrite("mt_number", &data::CrossSection::mt_number)
            .def_property("energies",
                [](const data::CrossSection& xs){ return _to_array(xs.energies); },
                [](data::CrossSection& xs, const Array& energies){ xs.energies = _from_array(energies); },
                "the group bounds (eV), a numpy array (a copy)")
            .def_property("values",
                [](const data::CrossSection& xs){ return _to_array(xs.values); },
                [](data::CrossSection& xs, const Array& values){ xs.values = _from_array(values); },
                "the values of the groups (barns), a numpy array (a copy)")
            .def_readwrite("final_state", &data::CrossSection::final_state)
            .def_readwrite("product_za", &data::CrossSection::product_za)
            .def("__repr__", [](const data::CrossSection& xs){
                std::ostringstream os;
                os << "CrossSection(parent_zai=" << xs.parent_zai << ", mt_number=" << xs.mt_number
                   << ", groups=" << (xs.energies.empty() ? 0 : xs.energies.size() - 1)
                   << ", final_state=" << xs.final_state << ", product_za=" << xs.product_za << ")";
                return os.str();
            });

        // A list of CrossSection that stays in C++ memory, as it is big. reaction_data[i] gives the cross section
        // in the data, not a copy. Do not keep these after you add to the list, as they can then become invalid.
        py::bind_vector<data::ReactionData>(m_core, "ReactionData")
            .def("find", [](py::object self, int parent_zai, std::optional<int> mt_number){
                    auto& reaction_data = self.cast<data::ReactionData&>();
                    py::list found;
                    for(auto& xs: reaction_data){
                        if((xs.parent_zai == parent_zai) && (!mt_number || (xs.mt_number == *mt_number))){
                            found.append(py::cast(&xs, py::return_value_policy::reference_internal, self));
                        }
                    }
                    return found;
                 }, py::arg("parent_zai"), py::arg("mt_number") = py::none(),
                 "the cross sections of the parent (and the reaction, if given), not copies")
            .def("remove_reactions", [](data::ReactionData& reaction_data, int parent_zai, std::optional<int> mt_number){
                    const std::size_t size_before = reaction_data.size();
                    reaction_data.erase(std::remove_if(reaction_data.begin(), reaction_data.end(),
                        [&](const data::CrossSection& xs){
                            return (xs.parent_zai == parent_zai) && (!mt_number || (xs.mt_number == *mt_number));
                        }), reaction_data.end());
                    return size_before - reaction_data.size();
                 }, py::arg("parent_zai"), py::arg("mt_number") = py::none(),
                 "removes the cross sections of the parent (and the reaction, if given), returns how many");

        // a cache or an ENDF tape
        m_core.def("reaction_data_from_file", &endf::read_reaction_data, py::arg("filename"));
        m_core.def("write_reaction_cache", &endf::write_reaction_cache, py::arg("reaction_data"), py::arg("filename"));
        m_core.def("is_reaction_cache", &endf::is_reaction_cache, py::arg("filename"));
        // with fission_yields (from fission_yields_from_file), fission makes the fission products,
        // else it goes to the sink
        m_core.def("reaction_mat", &data::construct_reaction_matrix,
                   py::arg("reaction_data"), py::arg("spectrum"), py::arg("fission_yields") = nullptr);
        m_core.def("reaction_mat_from_file", [](const std::string& filename, const core::Spectrum<double>& spectrum,
                                                const data::FissionYieldData* fission_yields){
            return data::construct_reaction_matrix(endf::read_reaction_data(filename), spectrum, fission_yields);
        }, py::arg("filename"), py::arg("spectrum"), py::arg("fission_yields") = nullptr);
        m_core.def("is_reaction_mt", &data::is_reaction_mt, py::arg("mt_number"),
                   "true if the MT is used for the matrix as a total, see REACTION_MAP. MT=4 and MT=5 are used per state");
        // (primary, [secondaries]), a primary of -1 is the sink
        m_core.def("reaction_products", &data::compute_reaction_products,
                   py::arg("parent_zai"), py::arg("mt_number"), py::arg("final_state") = 0);
        m_core.def("collapse_cross_section", &data::collapse_cross_section);

        // ---- fission yields ----
        py::class_<data::FissionYields>(m_core, "FissionYields",
            "The independent fission yields of one parent. energies are the incident neutron energies in eV, in order. "
            "yields has one dict (product ZAI -> yield) for each energy. "
            "Note: energies and yields are copied to python, so set them as a whole.")
            .def(py::init<>())
            .def(py::init([](int parent_zai, const std::vector<double>& energies,
                             const std::vector<std::map<int, double>>& yields,
                             const std::vector<std::map<int, double>>& uncertainties){
                    if(energies.size() != yields.size()){
                        throw std::invalid_argument("There must be one set of yields for each energy");
                    }
                    if(!uncertainties.empty() && (uncertainties.size() != yields.size())){
                        throw std::invalid_argument("There must be one set of uncertainties for each energy, or none");
                    }
                    return data::FissionYields{parent_zai, energies, yields, uncertainties};
                 }), py::arg("parent_zai"), py::arg("energies"), py::arg("yields"),
                 py::arg("uncertainties") = std::vector<std::map<int, double>>())
            .def_readwrite("parent_zai", &data::FissionYields::parent_zai)
            .def_readwrite("energies", &data::FissionYields::energies)
            .def_readwrite("yields", &data::FissionYields::yields)
            .def_readwrite("uncertainties", &data::FissionYields::uncertainties,
                           "the standard deviation of each yield (absolute), the same layout as yields; empty is none");

        // a dict of FissionYields by parent ZAI, fission_yields[zai] gives the yields in the data, not a copy
        py::bind_map<data::FissionYieldData>(m_core, "FissionYieldData");

        m_core.def("fission_yields_from_file", &endf::read_fission_yields_from_file, py::arg("filename"));
        m_core.def("fission_yield_energy_weights", &data::energy_weights);
        m_core.def("fission_yields_at_energy", &data::yields_at_energy);
        m_core.def("weighted_fission_yields", &data::weighted_yields);
        m_core.def("fission_yield_group_energy_weights", &data::group_energy_weights);
    }

    std::string _repr_estimate(const uncertainty::Estimate& e){
        std::ostringstream os;
        os << "Estimate(value=" << e.value << ", std=" << e.std;
        if(!std::isnan(e.lower)){
            os << ", mean=" << e.mean << ", lower=" << e.lower << ", upper=" << e.upper << ", std_error=" << e.std_error;
        }
        os << ")";
        return os.str();
    }

    uncertainty::NuclearData _nuclear_data(const data::DecayData& decay_data, const data::ReactionData* reaction_data,
                                           const data::FissionYieldData* fission_yields,
                                           const data::FissionYieldData* sf_yields,
                                           const uncertainty::ReactionCovarianceData* reaction_covariances){
        return uncertainty::NuclearData{&decay_data, reaction_data, fission_yields, sf_yields, reaction_covariances};
    }

    // standard normal samples from a scrambled Sobol sequence (scipy), one row for each sample. Needs the GIL.
    py::object _sobol_normal_samples(int samples, int dimensions, const py::object& seed){
        if(dimensions <= 0){
            return py::cast(Eigen::MatrixXd(samples, 0));
        }
        const py::module_ qmc = py::module_::import("scipy.stats.qmc");
        const py::module_ stats = py::module_::import("scipy.stats");
        const py::object sampler = qmc.attr("Sobol")(py::arg("d") = dimensions, py::arg("scramble") = true,
                                                     py::arg("seed") = seed);
        return stats.attr("norm").attr("ppf")(sampler.attr("random")(samples));
    }

    // the uncertainty propagation, nis.uncertainty
    void bind_uncertainty(py::module& m){
        namespace u = uncertainty;

        py::class_<u::ReactionKey>(m, "ReactionKey",
            "A reaction, for its uncertainty. product_zai is 0 for the whole reaction (all the residual states, MF=3), "
            "for MT=4 the ZAI of the isomer of the target, for MT=5 the ZAI of the product.")
            .def(py::init([](int parent_zai, int mt_number, int product_zai){
                    return u::ReactionKey{parent_zai, mt_number, product_zai};
                 }), py::arg("parent_zai"), py::arg("mt_number"), py::arg("product_zai") = 0)
            .def_readwrite("parent_zai", &u::ReactionKey::parent_zai)
            .def_readwrite("mt_number", &u::ReactionKey::mt_number)
            .def_readwrite("product_zai", &u::ReactionKey::product_zai)
            .def("__eq__", &u::ReactionKey::operator==)
            .def("__hash__", [](const u::ReactionKey& k){ return py::hash(py::make_tuple(k.parent_zai, k.mt_number, k.product_zai)); })
            .def("__repr__", [](const u::ReactionKey& k){ return "ReactionKey(" + u::reaction_name(k) + ")"; });

        py::class_<u::ReactionCovariance>(m, "ReactionCovariance",
            "The relative covariance of the cross sections of 2 reactions in energy groups (i.e. from ENDF MF=33 "
            "processed by ERRORR). relative_covariance[g, h] is for group g of first and group h of second. energies "
            "are the group bounds in eV; no energies is one group for all energies. Give each pair of 2 different "
            "reactions one time only.")
            .def(py::init([](const u::ReactionKey& first, const u::ReactionKey& second,
                             const std::vector<double>& energies, const Eigen::MatrixXd& relative_covariance){
                    return u::ReactionCovariance{first, second, energies, relative_covariance};
                 }), py::arg("first"), py::arg("second"), py::arg("energies"), py::arg("relative_covariance"))
            .def_readwrite("first", &u::ReactionCovariance::first)
            .def_readwrite("second", &u::ReactionCovariance::second)
            .def_readwrite("energies", &u::ReactionCovariance::energies)
            .def_readwrite("relative_covariance", &u::ReactionCovariance::relative_covariance);
        m.def("relative_uncertainty", &u::relative_uncertainty, py::arg("key"), py::arg("relative_std"),
              "a ReactionCovariance with one relative standard deviation for all energies, i.e. 0.1 for 10 %");
        m.def("reaction_name", &u::reaction_name, py::arg("key"));

        py::class_<u::Options>(m, "Options")
            .def(py::init<>())
            .def_readwrite("half_lives", &u::Options::half_lives)
            .def_readwrite("branching_ratios", &u::Options::branching_ratios)
            .def_readwrite("decay_energies", &u::Options::decay_energies)
            .def_readwrite("fission_yields", &u::Options::fission_yields)
            .def_readwrite("reactions", &u::Options::reactions)
            .def_readwrite("flux_uncertainty", &u::Options::flux_uncertainty,
                           "relative standard deviation of the flux of all the irradiation steps, i.e. 0.05")
            .def_readwrite("default_reaction_uncertainty", &u::Options::default_reaction_uncertainty,
                           "relative standard deviation of each reaction with no covariance data, 0 is none")
            .def_readwrite("threshold", &u::Options::threshold, "the results have the nuclides (above zero) with this number of atoms or more, as the values only results")
            .def_readwrite("budget_size", &u::Options::budget_size)
            .def_readwrite("budget_nuclides", &u::Options::budget_nuclides)
            .def_readwrite("samples", &u::Options::samples)
            .def_readwrite("seed", &u::Options::seed,
                           "the seed of the random numbers. None (the default) is a random seed, so each run has other "
                           "samples: UncertaintyResult.seed is the seed that is used, give it here to repeat a run")
            .def_readwrite("sampling", &u::Options::sampling,
                           "lhs (Latin hypercube), random, or sobol (a scrambled Sobol sequence, needs scipy; use a power "
                           "of 2 for the number of samples)")
            .def_readwrite("threads", &u::Options::threads, "0 uses all the cores. More threads than cores are not used");

        py::class_<u::ParameterInfo>(m, "ParameterInfo")
            .def_readonly("name", &u::ParameterInfo::name)
            .def_readonly("kind", &u::ParameterInfo::kind)
            .def_readonly("zai", &u::ParameterInfo::zai)
            .def_readonly("relative_uncertainty", &u::ParameterInfo::relative_uncertainty)
            .def_readonly("block", &u::ParameterInfo::block)
            .def("__repr__", [](const u::ParameterInfo& p){
                std::ostringstream os;
                os << "ParameterInfo(" << p.name << ", relative_uncertainty=" << p.relative_uncertainty << ")";
                return os.str();
            });

        py::class_<u::Estimate>(m, "Estimate")
            .def_readonly("value", &u::Estimate::value, "with the nominal data")
            .def_readonly("std", &u::Estimate::std, "the standard deviation")
            .def_readonly("mean", &u::Estimate::mean, "Monte Carlo: the mean of the samples")
            .def_readonly("lower", &u::Estimate::lower, "Monte Carlo: the 2.5 percentile")
            .def_readonly("upper", &u::Estimate::upper, "Monte Carlo: the 97.5 percentile")
            .def_readonly("std_error", &u::Estimate::std_error, "Monte Carlo: the standard error of std")
            .def_property_readonly("relative_std", &u::Estimate::relative_std)
            .def("__repr__", &_repr_estimate);

        py::class_<u::Contribution>(m, "Contribution")
            .def_readonly("name", &u::Contribution::name)
            .def_readonly("variance", &u::Contribution::variance)
            .def_readonly("fraction", &u::Contribution::fraction)
            .def("__repr__", [](const u::Contribution& c){
                std::ostringstream os;
                os << "Contribution(" << c.name << ", fraction=" << c.fraction << ")";
                return os.str();
            });

        py::class_<u::StepUncertainty>(m, "StepUncertainty")
            .def_readonly("nuclides", &u::StepUncertainty::nuclides)
            .def_readonly("activity", &u::StepUncertainty::activity)
            .def_readonly("heat", &u::StepUncertainty::heat)
            .def_readonly("heat_light_particle", &u::StepUncertainty::heat_light_particle)
            .def_readonly("heat_electromagnetic", &u::StepUncertainty::heat_electromagnetic)
            .def_readonly("heat_heavy_particle", &u::StepUncertainty::heat_heavy_particle)
            .def_readonly("activity_budget", &u::StepUncertainty::activity_budget)
            .def_readonly("heat_budget", &u::StepUncertainty::heat_budget)
            .def_readonly("nuclide_budgets", &u::StepUncertainty::nuclide_budgets);

        py::class_<u::UncertaintyResult>(m, "UncertaintyResult")
            .def_readonly("method", &u::UncertaintyResult::method)
            .def_readonly("samples", &u::UncertaintyResult::samples)
            .def_readonly("seed", &u::UncertaintyResult::seed,
                          "Monte Carlo: the seed of the samples (options.seed, or the random seed), to repeat the run. "
                          "None for normal_samples and for the linear method")
            .def_readonly("parameters", &u::UncertaintyResult::parameters)
            .def_readonly("steps", &u::UncertaintyResult::steps)
            .def_readonly("warnings", &u::UncertaintyResult::warnings,
                          "data that was given but is not used, i.e. the uncertainty of a reaction that is not in the data");

        m.def("read_reaction_uncertainties", &u::read_reaction_uncertainties_from_file, py::arg("filename"),
              "Reads a CSV file of reaction uncertainties: target,mt,relative_uncertainty[,product], i.e. Co59,102,0.05. "
              "The product is only for MT=4 (an isomer of the target) and MT=5, and they need it. Lines that start "
              "with # are comments, and a first line that starts with target is a header. A line that is not correct, "
              "or a reaction that is given 2 times, raises ValueError with the line number.");

        m.def("uncertain_parameters",
              [](const core::BasicModel<double>& model, const data::DecayData& decay_data,
                 const data::ReactionData* reaction_data, const data::FissionYieldData* fission_yields,
                 const data::FissionYieldData* sf_yields, const std::optional<u::ReactionCovarianceData>& reaction_covariances,
                 const u::Options& options){
                  return u::uncertain_parameters(model, _nuclear_data(decay_data, reaction_data, fission_yields,
                                                                      sf_yields, reaction_covariances ? &reaction_covariances.value() : nullptr), options);
              }, py::arg("model"), py::arg("decay_data"), py::arg("reaction_data") = nullptr,
              py::arg("fission_yields") = nullptr, py::arg("sf_yields") = nullptr,
              py::arg("reaction_covariances") = py::none(), py::arg("options") = u::Options(),
              "the uncertain parameters of the problem (the columns of normal_samples of propagate_monte_carlo)");

        m.def("propagate_linear",
              [](const core::BasicModel<double>& model, const data::DecayData& decay_data,
                 const data::ReactionData* reaction_data, const data::FissionYieldData* fission_yields,
                 const data::FissionYieldData* sf_yields, const std::optional<u::ReactionCovarianceData>& reaction_covariances,
                 const u::Options& options){
                  py::gil_scoped_release release;
                  return u::propagate_linear(model, _nuclear_data(decay_data, reaction_data, fission_yields,
                                                                  sf_yields, reaction_covariances ? &reaction_covariances.value() : nullptr), options);
              }, py::arg("model"), py::arg("decay_data"), py::arg("reaction_data") = nullptr,
              py::arg("fission_yields") = nullptr, py::arg("sf_yields") = nullptr,
              py::arg("reaction_covariances") = py::none(), py::arg("options") = u::Options(),
              R"pbdoc(
                  First order uncertainty propagation (the sandwich rule) with the exact derivatives of the CRAM48
                  solution of each step. Gives the standard deviation of each nuclide, of the activity and of the
                  decay heat, and the budget (the parameters that give the most variance).
                  The reactions need model.spectrum and reaction_data, as compute_steps.
              )pbdoc");

        m.def("propagate_monte_carlo",
              [](const core::BasicModel<double>& model, const data::DecayData& decay_data,
                 const data::ReactionData* reaction_data, const data::FissionYieldData* fission_yields,
                 const data::FissionYieldData* sf_yields, const std::optional<u::ReactionCovarianceData>& reaction_covariances,
                 const u::Options& options, std::optional<Eigen::MatrixXd> normal_samples){
                  py::gil_scoped_release release;
                  const auto nuclear_data = _nuclear_data(decay_data, reaction_data, fission_yields, sf_yields,
                                                          reaction_covariances ? &reaction_covariances.value() : nullptr);
                  if(normal_samples.has_value()){
                      return u::propagate_monte_carlo(model, nuclear_data, options, normal_samples.value());
                  }
                  if(options.sampling == "sobol"){
                      u::Options sobol_options = options;
                      const unsigned long long seed = options.seed.has_value() ? options.seed.value() : u::random_seed();
                      sobol_options.seed = seed;
                      const u::NormalSampler sobol = [seed](int samples, int parameters){
                          py::gil_scoped_acquire acquire;
                          return _sobol_normal_samples(samples, parameters, py::cast(seed)).cast<Eigen::MatrixXd>();
                      };
                      return u::propagate_monte_carlo(model, nuclear_data, sobol_options, sobol);
                  }
                  return u::propagate_monte_carlo(model, nuclear_data, options);
              }, py::arg("model"), py::arg("decay_data"), py::arg("reaction_data") = nullptr,
              py::arg("fission_yields") = nullptr, py::arg("sf_yields") = nullptr,
              py::arg("reaction_covariances") = py::none(), py::arg("options") = u::Options(),
              py::arg("normal_samples") = py::none(),
              R"pbdoc(
                  Monte Carlo uncertainty propagation with correlated lognormal parameters (the mean of each is its
                  nominal value). options.samples samples of options.sampling (Latin hypercube by default, or random,
                  or sobol), or give normal_samples: one row for each sample and one column for each parameter of
                  uncertain_parameters, standard normal. With no options.seed the seed is random (result.seed is
                  the seed, to repeat the run). The std_error of the results is for independent samples: for
                  lhs it is an upper limit, for sobol it does not apply (use independent repeats with other seeds).
              )pbdoc");

        m.def("normal_quantile", &u::normal_quantile, py::arg("p"));
        m.def("sobol_normal_samples", [](int samples, int dimensions, std::optional<unsigned long long> seed){
                return _sobol_normal_samples(samples, dimensions, seed.has_value() ? py::cast(*seed) : py::none());
              }, py::arg("samples"), py::arg("dimensions"), py::arg("seed") = py::none(),
              "standard normal samples from a scrambled Sobol sequence (scipy), for propagate_monte_carlo. "
              "Use a power of 2 for the number of samples.");
    }
}

PYBIND11_MODULE(pynis, m) {

    m.doc() = R"pbdoc(
        NIS library using pybind11

        ToDo: write

        A list:
            - Entry 1
            - Entry 2

    )pbdoc"; // optional module docstring

    // version
    m.attr("__version__") = "0.0.1";

    py::module m_core = m.def_submodule("core");

    using SpectrumPyType = core::Spectrum<double>;
    py::class_<SpectrumPyType, std::shared_ptr<SpectrumPyType>>(m_core, "Spectrum")
        .def(py::init<const std::vector<double>&, const std::vector<double>&>(), py::arg("x"), py::arg("y"))
        .def_property_readonly("x", &SpectrumPyType::xcopy)
        .def_property_readonly("y", &SpectrumPyType::ycopy);

    m_core.def("convert_by_energy", &core::convert_by_energy<double>);
    m_core.def("convert_by_lethargy", &core::convert_by_lethargy<double>);

    using TimeStepPyType = core::TimeStep<double>;
    py::class_<TimeStepPyType>(m_core, "TimeStep")
        .def(py::init<>())
        .def(py::init<double, std::optional<double>>(), py::arg("dt"), py::arg("flux") = py::none())
        .def_readwrite("dt", &TimeStepPyType::dt)
        .def_readwrite("flux", &TimeStepPyType::flux);

    using BasicModelPyType = core::BasicModel<double>;
    py::class_<BasicModelPyType>(m_core, "BasicModel")
        .def(py::init<>())
        .def_readwrite("nuclides", &BasicModelPyType::nuclides)
        .def_readwrite("dt", &BasicModelPyType::dt)
        .def_readwrite("spectrum", &BasicModelPyType::spectrum)
        .def_readwrite("steps", &BasicModelPyType::steps);

    using ModelResultPyType = core::ModelResult<double>;
    py::class_<ModelResultPyType>(m_core, "ModelResult")
        .def(py::init<>())
        .def_readwrite("nuclides", &ModelResultPyType::nuclides);

    m_core.def("filter_nuclides", &core::filter_nuclides<double>);


    using DecayEnergyDataPyType = core::DecayEnergyData<double>;
    py::class_<DecayEnergyDataPyType>(m_core, "DecayEnergyData")
        .def(py::init<>())
        .def_readwrite("decay_constants", &DecayEnergyDataPyType::decay_constants)
        .def_readwrite("light_particle", &DecayEnergyDataPyType::light_particle)
        .def_readwrite("electromagnetic", &DecayEnergyDataPyType::electromagnetic)
        .def_readwrite("heavy_particle", &DecayEnergyDataPyType::heavy_particle);

    using DecayHeatPyType = core::DecayHeat<double>;
    py::class_<DecayHeatPyType>(m_core, "DecayHeat")
        .def(py::init<>())
        .def_readwrite("light_particle", &DecayHeatPyType::light_particle)
        .def_readwrite("electromagnetic", &DecayHeatPyType::electromagnetic)
        .def_readwrite("heavy_particle", &DecayHeatPyType::heavy_particle)
        .def_property_readonly("total", &DecayHeatPyType::total);

    m_core.def("decay_energy_data_from_file", &endf::read_decay_energy_data_from_file, py::arg("filename"));
    m_core.def("compute_activities", &core::compute_activities<double>);
    m_core.def("compute_activity", &core::compute_activity<double>);
    m_core.def("compute_decay_heat", &core::compute_decay_heat<double>);
    m_core.def("vector_from_inventory", &io::helpers::vector_from_inventory<double>);

    bind_nuclear_data(m_core);

    py::module m_uncertainty = m.def_submodule("uncertainty", "uncertainty propagation of the nuclear data");
    bind_uncertainty(m_uncertainty);

    // solvers
    m_core.def("solver_cram48", &core::cram48::solve<double>);
    m_core.def("reachable_indices", &solver::reachable_indices<double>);
    m_core.def("solve_reachable", &solver::solve_reachable<double>);
    m_core.def("compute_inventory", py::overload_cast<const BasicModelPyType&, const Eigen::SparseMatrix<double>&, const solver::solver_func<double>&>(&solver::compute_inventory<double>));

    // the steps of a model: irradiation (with a flux) and cooling (flux 0) steps
    m_core.def("time_steps", &solver::time_steps<double>, py::arg("model"),
               "The steps of the model. A model with no steps is one step of model.dt.");
    m_core.def("flux_scale", &solver::flux_scale<double>, py::arg("step"), py::arg("spectrum_total"),
               "The factor for the reaction matrix in a step. The step flux is in n/m^2/s, the spectrum in n/cm^2/s.");
    m_core.def("compute_steps", [](const BasicModelPyType& model,
                                   const Eigen::SparseMatrix<double>& decay_mat,
                                   std::optional<Eigen::SparseMatrix<double>> reaction_mat,
                                   std::optional<double> spectrum_total,
                                   std::optional<solver::solver_func<double>> solver){
                   // no spectrum total given: the total of model.spectrum, the reaction matrix is made from it
                   const double total = spectrum_total.has_value() ? spectrum_total.value()
                                                                   : solver::spectrum_total(model);
                   // an empty matrix is no reactions
                   const Eigen::SparseMatrix<double> no_reactions;
                   return solver::compute_steps<double>(model, decay_mat,
                                                        reaction_mat.has_value() ? reaction_mat.value() : no_reactions,
                                                        total,
                                                        solver.has_value() ? solver.value() : &core::cram48::solve<double>);
               },
               py::arg("model"), py::arg("decay_mat"), py::arg("reaction_mat") = py::none(),
               py::arg("spectrum_total") = py::none(), py::arg("solver") = py::none(),
               R"pbdoc(
                   Solves each step of the model, each from the result of the step before.
                   Gives one result for each step.

                   The matrix of a step is decay_mat + reaction_mat * flux_scale(step, spectrum_total).
                   No reaction_mat is decay only. No spectrum_total uses the total of model.spectrum.
                   No solver uses CRAM48.
               )pbdoc");

    py::module m_data = m.def_submodule("data");
    // would be nice to make these all read only attributes, if possible
    m_data.def("ALL_ZAIS",  []() { return data::ALL_ZAIS; });
    m_data.def("Z_ELEMENT_MAP",  []() { return data::Z_ELEMENT_MAP; });
    m_data.attr("ZAI_SIZE") = py::int_(data::ZAI_SIZE);
    m_data.attr("SINK_INDEX") = py::int_(data::SINK_INDEX);

    py::module m_zai = m.def_submodule("zai");
    m_zai.def("META_STABLE_MAP",  []() { return zai::META_STABLE_MAP; });
    m_zai.def("get_z", &zai::get_z);
    m_zai.def("get_a", &zai::get_a);
    m_zai.def("get_i", &zai::get_i);
    m_zai.def("make", py::overload_cast<int, int, int>(&zai::make));
    m_zai.def("decompose", &zai::decompose);
    m_zai.def("get_from_name", &zai::get_from_name);
    m_zai.def("get_name_from", &zai::get_name_from);
}
