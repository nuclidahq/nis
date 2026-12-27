#ifndef NIS_VALIDATE_HPP
#define NIS_VALIDATE_HPP

// Checks of an input before a run. An error means the run cannot give a correct result,
// a warning means the input is possible but unusual (for example a very high flux),
// so the user should check it before the run.

#include <cmath>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "nis/model.hpp"
#include "nis/nuclides.hpp"
#include "nis/zai.hpp"

namespace nis {
    namespace validate {

        // 1e19 n/m^2/s is 1e15 n/cm^2/s, about the peak flux of the highest flux research reactors
        constexpr double HIGH_FLUX = 1e19;

        struct Issue {
            enum class Level { Warning, Error };
            Level level;
            std::string message;

            bool is_error() const { return level == Level::Error; }
        };

        struct Options {
            // a flux above this (n/m^2/s) gives a warning
            double high_flux = HIGH_FLUX;
        };

        inline std::string format_number(double v){
            std::ostringstream ss;
            ss << v;
            return ss.str();
        }

        // true if NIS knows the nuclide name (else its atoms are not used). The sink of a result is known,
        // so a result can be the start of the next model, but its atoms are not used.
        inline bool known_nuclide(const std::string& name){
            return (name == zai::SINK_NAME) || (data::ZAI_MAP.find(zai::get_from_name(name)) != data::ZAI_MAP.end());
        }

        // the names that NIS does not know
        template<typename T=double>
        std::vector<std::string> unknown_nuclides(const std::map<std::string, T>& inventory){
            std::vector<std::string> names;
            for(const auto& n: inventory){
                if(!known_nuclide(n.first)){
                    names.push_back(n.first);
                }
            }
            return names;
        }

        // The errors of the nuclide names: the atoms of these nuclides would be left out of a run with no message
        template<typename T=double>
        std::vector<std::string> nuclide_name_errors(const std::map<std::string, T>& inventory){
            std::vector<std::string> errors;
            std::map<int, std::string> names;
            for(const auto& n: inventory){
                if(!known_nuclide(n.first)){
                    errors.push_back("Unknown nuclide \"" + n.first + "\" (write it as e.g. Co60 or Ag110m).");
                    continue;
                }
                const auto added = names.emplace(zai::get_from_name(n.first), n.first);
                if(!added.second){
                    errors.push_back("\"" + added.first->second + "\" and \"" + n.first + "\" are the same nuclide, give it one time.");
                }
            }
            return errors;
        }

        template<typename T=double>
        std::vector<Issue> check(const core::BasicModel<T>& model, const Options& options = Options()){
            std::vector<Issue> issues;
            const auto error = [&issues](const std::string& m){ issues.push_back({Issue::Level::Error, m}); };
            const auto warning = [&issues](const std::string& m){ issues.push_back({Issue::Level::Warning, m}); };

            // the nuclides
            if(model.nuclides.empty()){
                error("The input has no nuclides.");
            }
            for(const auto& message: nuclide_name_errors(model.nuclides)){
                error(message);
            }
            bool has_atoms = false;
            for(const auto& n: model.nuclides){
                const double atoms = static_cast<double>(n.second);
                if(!std::isfinite(atoms) || atoms < 0){
                    error("The atoms of " + n.first + " must be a number of 0 or more, not " + format_number(atoms) + ".");
                }
                else if(atoms > 0){
                    has_atoms = true;
                }
            }
            if(!model.nuclides.empty() && !has_atoms){
                warning("All the nuclides have 0 atoms, so the result is 0.");
            }

            // the steps
            std::vector<core::TimeStep<T>> steps = model.steps;
            if(steps.empty()){
                steps.push_back(core::TimeStep<T>{model.dt, std::nullopt});
            }
            bool needs_spectrum = false;
            for(std::size_t i = 0; i < steps.size(); ++i){
                const auto& s = steps[i];
                const std::string where = "Step " + std::to_string(i + 1);
                const double dt = static_cast<double>(s.dt);
                if(!std::isfinite(dt) || dt <= 0){
                    error(where + ": the time (dt) must be more than 0 s, not " + format_number(dt) + ".");
                }
                if(!s.flux.has_value()){
                    continue;
                }
                const double flux = static_cast<double>(s.flux.value());
                if(!std::isfinite(flux) || flux < 0){
                    error(where + ": the flux must be a number of 0 or more, not " + format_number(flux) + ".");
                    continue;
                }
                if(flux > 0){
                    needs_spectrum = true;
                }
                if(flux > options.high_flux){
                    warning(where + ": the flux " + format_number(flux) + " n/m^2/s (" + format_number(flux * 1e-4) +
                            " n/cm^2/s) is very high, more than " + format_number(options.high_flux) +
                            " n/m^2/s. Check the units: the flux of a step is in n/m^2/s, the spectrum is in n/cm^2/s.");
                }
            }

            // the spectrum
            if(model.spectrum == nullptr){
                if(needs_spectrum){
                    error("A step has a flux, so the input needs a spectrum.");
                }
                return issues;
            }
            const auto& energies = model.spectrum->x();
            const auto& values = model.spectrum->y();
            if(energies.size() != values.size() + 1){
                error("The spectrum must have one more energy (group bound) than values, it has " +
                      std::to_string(energies.size()) + " energies and " + std::to_string(values.size()) + " values.");
            }
            for(std::size_t i = 0; i < energies.size(); ++i){
                if(!std::isfinite(static_cast<double>(energies[i])) || energies[i] < 0){
                    error("The spectrum energy " + std::to_string(i + 1) + " must be 0 eV or more, not " + format_number(energies[i]) + ".");
                    break;
                }
                if(i > 0 && !(energies[i] > energies[i - 1])){
                    error("The spectrum energies must go up: energy " + std::to_string(i + 1) + " (" + format_number(energies[i]) +
                          " eV) is not more than energy " + std::to_string(i) + " (" + format_number(energies[i - 1]) + " eV).");
                    break;
                }
            }
            double total = 0.0;
            for(std::size_t i = 0; i < values.size(); ++i){
                const double v = static_cast<double>(values[i]);
                if(!std::isfinite(v) || v < 0){
                    error("The spectrum value " + std::to_string(i + 1) + " must be 0 or more, not " + format_number(v) + ".");
                    break;
                }
                total += v;
            }
            if(needs_spectrum && !(total > 0)){
                error("A step has a flux, so the spectrum must have a total above 0.");
            }
            if(!energies.empty() && energies.back() > 1e9){
                warning("The spectrum goes above 1 GeV (" + format_number(energies.back()) + " eV). The energies are in eV.");
            }
            return issues;
        }

        inline bool has_errors(const std::vector<Issue>& issues){
            for(const auto& i: issues){
                if(i.is_error()){
                    return true;
                }
            }
            return false;
        }

    }
}

#endif
