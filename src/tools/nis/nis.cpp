#include <iostream>
#include <map>
#include <cmath>
#include <optional>
#include <string>
#include <vector>

#include <CLI/CLI.hpp>

#include <Eigen/Core>
#include <Eigen/Dense>
#include <Eigen/Sparse>

#include "nis/decayheat.hpp"
#include "nis/model.hpp"
#include "nis/solver.hpp"
#include "nis/endf/core.hpp"
#include "nis/endf/decay.hpp"
#include "nis/endf/fission_yields.hpp"
#include "nis/endf/reaction.hpp"
#include "nis/endf/reaction_cache.hpp"
#include "nis/io/helpers.hpp"
#include "nis/validate.hpp"
#include "nis/uncertainty/uncertainty.hpp"

using namespace nis;
using nis::io::output::operator<<;

namespace {

    struct Options {
        std::string decay_data = "data.dec";
        std::string reaction_data = "";
        std::string fission_yields = "";
        std::string sf_yields = "";
        std::string input = "run.inp";
        double threshold = 1e10;
        // true if -t was given, then it wins over the threshold of a JSON input
        bool threshold_given = false;
        // the options below are off by default, so a run is the same as before them
        bool check_only = false;
        bool validate_input = false;
        bool strict = false;
        double high_flux = validate::HIGH_FLUX;
        std::string write_input = "";
        // what to do if a step fails: keep (the default, as before), error, stop or continue
        std::string on_failure = "keep";
    };

    void add_options(CLI::App& app, Options& options){
        // required for a run, but not for --check and --write-input (checked after the parse)
        app.add_option("-d,--decay-data", options.decay_data, "An single ENDF file containing all decay data")
          ->check(CLI::ExistingFile);
        app.add_option("-r,--reaction-data", options.reaction_data, "An single ENDF file containing all reaction data, or a cache of it from nis_cache, needed if the input has a spectrum")
          ->check(CLI::ExistingFile);
        app.add_option("-y,--fission-yields", options.fission_yields, "An ENDF file of neutron induced fission yields (MF=8 MT=454), so fission makes the fission products, else fission goes to the sink")
          ->check(CLI::ExistingFile);
        app.add_option("--sf-yields", options.sf_yields, "An ENDF file of spontaneous fission yields (MF=8 MT=454), so spontaneous fission makes the fission products, else it goes to the sink")
          ->check(CLI::ExistingFile);
        app.add_option("-i,--input", options.input, "Input file for inventory simulation, in the text format or in JSON (the format of the server, starts with '{')")
          ->required()
          ->check(CLI::ExistingFile);
        app.add_option("-t,--threshold", options.threshold, "Threshold number of atoms for inventory simulation (default 1e10, or the threshold of a JSON input)")
          ->check(CLI::PositiveNumber);
        app.add_flag("--check", options.check_only, "Only check the input: print its warnings and errors to stderr, and do not run (exit code 2 for an error)");
        app.add_flag("--validate", options.validate_input, "Check the input before the run: print its warnings and errors to stderr, and do not run if it has an error (exit code 2)");
        app.add_flag("--strict", options.strict, "With --check or --validate: a warning stops the run too");
        app.add_option("--high-flux", options.high_flux, "With --check or --validate: a step flux above this (n/m^2/s) gives a warning, default 1e19")
          ->check(CLI::PositiveNumber);
        app.add_option("--on-failure", options.on_failure, "If a step fails (the solver fails, or gives nan or inf): keep (the default: the solver error stops the run, a nan or inf result is used as it is), error (stop with an error that gives the step, no output), stop (the output of the steps before, then the error) or continue (set the nan and inf atoms to 0, a warning, and go on; if the solver fails, the same as stop)")
          ->check(CLI::IsMember({"keep", "error", "stop", "continue"}));
        app.add_option("--write-input", options.write_input, "Write the input to this file and do not run: JSON if the name ends in .json, else the text format");
    }

    // the settings of the uncertainty section of the input that the method does not use
    std::vector<std::string> unused_uncertainty_warnings(const core::UncertaintyInput<double>& input){
        std::vector<std::string> warnings;
        if(input.method == "none"){
            const bool other = (input.flux != 0.0) || (input.default_reaction != 0.0) || !input.reactions.empty() ||
                               input.budget || input.derivatives || input.samples || input.seed || input.sampling ||
                               input.threads;
            if(other){
                warnings.push_back("the uncertainty method is none, so the other uncertainty settings are not used");
            }
            return warnings;
        }
        if((input.method != "monte-carlo") && (input.samples || input.seed || input.sampling)){
            warnings.push_back("samples, seed and sampling are only for the uncertainty method monte-carlo, they are not used");
        }
        if((input.method != "linear") && input.budget){
            warnings.push_back("budget is only for the uncertainty method linear, it is not used");
        }
        if((input.method != "linear") && input.derivatives){
            warnings.push_back("derivatives is only for the uncertainty method linear, it is not used");
        }
        return warnings;
    }

    void warn_unused_settings(const core::UncertaintyInput<double>& input){
        for(const auto& message: unused_uncertainty_warnings(input)){
            std::cerr << "warning: " << message << "\n";
        }
    }

    uncertainty::Options uncertainty_options(const core::UncertaintyInput<double>& input, double threshold){
        uncertainty::Options options;
        options.flux_uncertainty = input.flux;
        options.default_reaction_uncertainty = input.default_reaction;
        options.threshold = threshold;
        options.budget_size = input.budget.value_or(0);
        options.derivatives = input.derivatives.value_or(options.derivatives);
        options.samples = input.samples.value_or(options.samples);
        // empty: a random seed, which the output gives
        options.seed = input.seed;
        options.sampling = input.sampling.value_or(options.sampling);
        options.threads = input.threads.value_or(options.threads);
        return options;
    }

    std::optional<data::FissionYieldData> read_yields(const std::string& filename){
        if(filename.empty()){
            return std::nullopt;
        }
        return endf::read_fission_yields_from_file(filename);
    }

    template<typename T>
    const T* pointer(const std::optional<T>& value){
        return value.has_value() ? &value.value() : nullptr;
    }

    // no value if the input has no spectrum
    std::optional<data::ReactionData> read_reactions(const core::BasicModel<double>& model, const std::string& filename){
        if(model.spectrum == nullptr){
            return std::nullopt;
        }
        if(filename.empty()){
            throw std::invalid_argument("The input has a spectrum, so reaction data (--reaction-data) is required.\n");
        }
        return endf::read_reaction_data(filename);
    }

    void print_step_header(const std::vector<core::TimeStep<double>>& steps, std::size_t i, double time,
                           double spectrum_total){
        if(steps.size() > 1){
            const auto& step = steps[i];
            const double scale = solver::flux_scale(step, spectrum_total);
            std::cout << "\nstep " << i + 1 << "\n    time " << time << "\n    flux " << step.flux.value_or(scale * spectrum_total * 1e4) << "\n";
        }
    }

    void print_result(const core::ModelResult<double>& result,
                      const core::DecayEnergyData<double>& energy_data,
                      double threshold){
        // filter out nuclides below a certain threshold
        std::cout << core::filter_nuclides<double>(result, threshold);

        // activity and decay heat use the full inventory, not the filtered one
        const Eigen::VectorX<double> inventory = io::helpers::vector_from_inventory<double>(result.nuclides);
        std::cout << "\nactivity\n    total " << core::compute_activity<double>(energy_data, inventory) << "\n";
        std::cout << core::compute_decay_heat<double>(energy_data, inventory);
    }

    void print_budget(const std::string& title, const std::vector<uncertainty::Contribution>& budget){
        if(budget.empty()){
            return;
        }
        std::cout << "\n" << title << "\n";
        for(const auto& c: budget){
            std::cout << "    " << c.fraction << " " << c.name << "\n";
        }
    }

    // the same as print_result, with the standard deviation after each value
    void print_uncertainty(const uncertainty::StepUncertainty& step, int budget){
        std::cout << "\nnuclides\n";
        for(const auto& [name, e]: step.nuclides){
            // the adjoint gives the values only for most nuclides (std is not a number)
            std::cout << "    " << name << " " << e.value;
            if(!std::isnan(e.std)){
                std::cout << " " << e.std;
            }
            std::cout << "\n";
        }
        std::cout << "\nactivity\n    total " << step.activity.value << " " << step.activity.std << "\n";
        std::cout << "\ndecay_heat\n";
        std::cout << "    total " << step.heat.value << " " << step.heat.std << "\n";
        std::cout << "    light_particle " << step.heat_light_particle.value << " " << step.heat_light_particle.std << "\n";
        std::cout << "    electromagnetic " << step.heat_electromagnetic.value << " " << step.heat_electromagnetic.std << "\n";
        std::cout << "    heavy_particle " << step.heat_heavy_particle.value << " " << step.heat_heavy_particle.std << "\n";
        if(budget > 0){
            print_budget("activity_budget", step.activity_budget);
            print_budget("decay_heat_budget", step.heat_budget);
        }
    }

    // the uncertainty run. It prints nothing if there is an error.
    void run_uncertainty(const core::BasicModel<double>& model, const core::UncertaintyInput<double>& input,
                         double threshold, const data::DecayData& decay_data,
                         const std::optional<data::ReactionData>& reaction_data,
                         const std::optional<data::FissionYieldData>& fission_yields,
                         const std::optional<data::FissionYieldData>& sf_yields,
                         const std::vector<core::TimeStep<double>>& steps, double spectrum_total){
        const uncertainty::Options u_options = uncertainty_options(input, threshold);
        std::optional<uncertainty::ReactionCovarianceData> covariances;
        if(!input.reactions.empty()){
            covariances = uncertainty::reaction_uncertainties(input.reactions);
        }
        const uncertainty::NuclearData nuclear_data{&decay_data, pointer(reaction_data), pointer(fission_yields),
                                                    pointer(sf_yields), pointer(covariances)};
        const auto result = input.method == "linear"
            ? uncertainty::propagate_linear(model, nuclear_data, u_options)
            : uncertainty::propagate_monte_carlo(model, nuclear_data, u_options);
        for(const auto& warning: result.warnings){
            std::cerr << "warning: " << warning << "\n";
        }
        std::cout << "uncertainty\n    method " << result.method << "\n    parameters " << result.parameters.size() << "\n";
        if((result.method == "linear") && (u_options.derivatives == "adjoint")){
            // the nuclides have the values only, but the budget nuclides
            std::cout << "    derivatives adjoint\n";
        }
        if(result.method == "monte_carlo"){
            std::cout << "    samples " << result.samples << "\n";
            if(result.seed.has_value()){
                // give it in the uncertainty section to repeat the run
                std::cout << "    seed " << result.seed.value() << "\n";
            }
        }
        double time = 0.0;
        for(std::size_t i = 0; i < steps.size(); ++i){
            time += steps[i].dt;
            print_step_header(steps, i, time, spectrum_total);
            print_uncertainty(result.steps[i], u_options.budget_size);
        }
    }

    // prints the warnings and errors of the input to stderr, true if the run can go on
    bool check_input(const core::BasicModel<double>& model, const Options& options){
        validate::Options validate_options;
        validate_options.high_flux = options.high_flux;
        bool ok = true;
        for(const auto& issue: validate::check<double>(model, validate_options)){
            std::cerr << (issue.is_error() ? "error: " : "warning: ") << issue.message << "\n";
            if(issue.is_error() || options.strict){
                ok = false;
            }
        }
        if(model.uncertainty.given){
            for(const auto& message: unused_uncertainty_warnings(model.uncertainty)){
                std::cerr << "warning: " << message << "\n";
                if(options.strict){
                    ok = false;
                }
            }
        }
        return ok;
    }

    // the callback for a failed step, from --on-failure; none for keep, so the run is the same as before
    solver::failure_callback<double> failure_callback(const Options& options, bool& failed){
        if(options.on_failure == "keep"){
            return nullptr;
        }
        const std::string mode = options.on_failure;
        return [mode, &failed](const solver::StepFailure<double>& failure){
            if(mode == "continue" && failure.kind == solver::StepFailure<double>::Kind::NotFinite){
                std::cerr << "warning: " << failure.message << "The atoms that are not finite are set to 0.\n";
                return solver::FailureAction::Continue;
            }
            if(mode == "error"){
                return solver::FailureAction::Throw;
            }
            failed = true;
            std::cerr << failure.message;
            if(failure.message.empty() || failure.message.back() != '\n'){
                std::cerr << "\n";
            }
            return solver::FailureAction::Stop;
        };
    }

    void print_input_error(const std::exception& ex){
        const std::string message = ex.what();
        std::cerr << message << ((message.empty() || (message.back() != '\n')) ? "\n" : "")
                  << "The input has errors, so NIS did not run.\n";
    }

    // the exit code: 0 if done, 1 if a step failed (--on-failure stop), 2 if the input has an error
    int run(const Options& options){
        io::json::Input<double> input;
        try{
            input = io::helpers::read_input_file<double>(options.input);
        }
        catch(const std::invalid_argument& ex){
            print_input_error(ex);
            return 2;
        }
        const auto& model = input.model;
        // the reaction lines of the uncertainty section are input too
        if(model.uncertainty.given && (model.uncertainty.method != "none") && !model.uncertainty.reactions.empty()){
            try{
                uncertainty::reaction_uncertainties(model.uncertainty.reactions);
            }
            catch(const std::invalid_argument& ex){
                print_input_error(ex);
                return 2;
            }
        }

        if(!options.write_input.empty()){
            io::helpers::write_input_file<double>(input, options.write_input);
            return 0;
        }
        if(options.check_only || options.validate_input){
            if(!check_input(model, options)){
                std::cerr << "The input has errors, so NIS did not run.\n";
                return 2;
            }
            if(options.check_only){
                std::cerr << "The input has no errors.\n";
                return 0;
            }
        }
        // -t wins over the threshold of a JSON input
        const double threshold = (!options.threshold_given && input.threshold.has_value()) ? input.threshold.value() : options.threshold;

        const std::optional<data::FissionYieldData> sf_yields = read_yields(options.sf_yields);
        const std::optional<data::FissionYieldData> fission_yields = read_yields(options.fission_yields);
        const data::DecayData decay_data = endf::read_decay_data_from_file(options.decay_data);
        const std::optional<data::ReactionData> reaction_data = read_reactions(model, options.reaction_data);
        const double spectrum_total = solver::spectrum_total(model);
        const auto steps = solver::time_steps(model);

        // the uncertainties only for an input with an uncertainty section (and a method that is not none), so the
        // output of the other inputs is the same as before
        const auto& uncertainty_input = model.uncertainty;
        if(uncertainty_input.given){
            if(!options.validate_input){
                warn_unused_settings(uncertainty_input);
            }
            if(uncertainty_input.method != "none"){
                if(options.on_failure != "keep"){
                    std::cerr << "warning: --on-failure is not used for the uncertainty run, a failed step stops it\n";
                }
                run_uncertainty(model, uncertainty_input, threshold, decay_data, reaction_data, fission_yields,
                                sf_yields, steps, spectrum_total);
                return 0;
            }
        }

        const Eigen::SparseMatrix<double> decay_mat = data::construct_decay_matrix(decay_data, pointer(sf_yields));
        const core::DecayEnergyData<double> energy_data = data::construct_decay_energy_data(decay_data);
        // the reaction matrix is linear in the flux, so make it once from the spectrum
        // as it is given, then scale it for the flux of each step. An empty matrix is no reactions.
        const Eigen::SparseMatrix<double> reaction_mat = reaction_data.has_value()
            ? data::construct_reaction_matrix(reaction_data.value(), *model.spectrum.get(), pointer(fission_yields))
            : Eigen::SparseMatrix<double>();

        // do computation using CRAM48 as default
        // permit other solvers in the future
        const solver::solver_func<double> solver_function = &core::cram48::solve<double>;
        bool failed = false;
        const auto results = solver::compute_steps<double>(model, decay_mat, reaction_mat,
                                                           spectrum_total, solver_function,
                                                           failure_callback(options, failed));
        double time = 0.0;
        // with --on-failure stop, the results stop before the failed step
        for(std::size_t i = 0; i < results.size(); ++i){
            time += steps[i].dt;
            print_step_header(steps, i, time, spectrum_total);
            print_result(results[i], energy_data, threshold);
        }
        return failed ? 1 : 0;
    }

}

int main(int argc, char **argv){

    Options options;
    CLI::App app{"NIS"};
    add_options(app, options);
    CLI11_PARSE(app, argc, argv);
    options.threshold_given = app.count("--threshold") > 0;
    // a run needs -d, as before the options that do not run (the same message and exit code as CLI11)
    if(!options.check_only && options.write_input.empty() && app.count("--decay-data") == 0){
      return app.exit(CLI::RequiredError("--decay-data"));
    }

    int code = 0;
    try{
      code = run(options);
    }
    catch(const std::exception& ex){
      const std::string message = ex.what();
      std::cerr << message << ((message.empty() || (message.back() != '\n')) ? "\n" : "");
      return 1;
    }
    catch(...){
      std::cerr << "There was an error - check the logs.\n";
      return 1;
    }

    return code;
}
