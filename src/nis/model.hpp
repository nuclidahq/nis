#ifndef CORE_MODEL_HPP
#define CORE_MODEL_HPP

#include <iostream>
#include <fstream>
#include <sstream>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "nis/spectrum.hpp"

namespace nis{
    namespace core{

        // one irradiation or cooling step of the input, a "dt <seconds> [flux]" line
        template<typename T=double>
        struct TimeStep {
            T dt;
            // total flux in n/m^2/s, the spectrum is normalised to it
            // 0 is a cooling step (decay only), no value uses the spectrum as it is given
            std::optional<T> flux;
        };

        // one "reaction <target> <mt> <relative_uncertainty> [product]" line of the uncertainty section,
        // the uncertainty library checks it (uncertainty::reaction_uncertainties)
        struct ReactionUncertaintyLine {
            // the line number in the input
            int line = 0;
            std::vector<std::string> fields;
            // the start of an error text for this line, i.e. "input line 12: "; empty is "input line <line>: "
            std::string where;
        };

        // the "uncertainty" section of the input. With no section, the nis program gives the values only. With a
        // section, the uncertainties of the nuclear data are propagated with the linear method (the default, it is
        // quick) or "method monte-carlo" (it samples them, slower); "method none" gives the values only. No value
        // uses the default of uncertainty::Options.
        template<typename T=double>
        struct UncertaintyInput {
            // "linear", "monte-carlo" or "none"
            std::string method = "linear";
            // the relative standard deviation of the flux of all the irradiation steps, i.e. 0.05
            T flux = T(0);
            // the relative standard deviation of each reaction that has no "reaction" line
            T default_reaction = T(0);
            std::vector<ReactionUncertaintyLine> reactions;
            // linear: the number of items in the budget of the activity and of the decay heat
            std::optional<int> budget;
            // linear: "forward" (each nuclide and the totals) or "adjoint" (the totals only, quicker for many parameters)
            std::optional<std::string> derivatives;
            // monte-carlo
            std::optional<int> samples;
            std::optional<unsigned long long> seed;
            std::optional<std::string> sampling;
            // 0 is all the cores
            std::optional<int> threads;
            // true if the input has an uncertainty section. The nis program gives the uncertainties only with a section.
            bool given = false;
        };

        template<typename T=double>
        struct BasicModel {
            // the step length for compute_inventory, the first step of the input
            // 0 (not valid, see validate.hpp) if the input gives no step
            T dt = T(0);
            std::map<std::string, T> nuclides;
            // we use a pointer here so we can
            // leave it null for decay only
            // otherwise we do a collapse for no reason
            std::shared_ptr<Spectrum<T>> spectrum = nullptr;
            // all the steps of the input, in order
            std::vector<TimeStep<T>> steps;
            UncertaintyInput<T> uncertainty;
        };

        template<typename T=double>
        struct ModelResult {
            std::map<std::string, T> nuclides;
        };

        template<typename T=double>
        ModelResult<T> filter_nuclides(const ModelResult<T>& unfiltered, T threshold){
            std::map<std::string, T> filtered_nuclides;
            std::copy_if(unfiltered.nuclides.begin(),
                         unfiltered.nuclides.end(),
                         std::inserter(filtered_nuclides, filtered_nuclides.begin()),
                         [threshold](const auto& nuclide){
                            return nuclide.second >= threshold;
                        }
            );
            return core::ModelResult<T>{filtered_nuclides};
        }

    }
}

#endif