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

    struct DecayData {
        Eigen::SparseMatrix<double> matrix;
        core::DecayEnergyData<double> energy_data;
    };

    // the reaction matrix is linear in the flux, so make it once from the spectrum
    // as it is given, then scale it for the flux of each step
    struct ReactionData {
        Eigen::SparseMatrix<double> matrix;
        double spectrum_total = 0.0;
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

    // read the decay tape once, for the matrix and the decay energies
    // no value if no file is given
    std::optional<data::FissionYieldData> read_yields(const std::string& filename){
        if(filename.empty()){
            return std::nullopt;
        }
        return endf::read_fission_yields_from_file(filename);
    }

    DecayData read_decay_data(const std::string& filename, const std::optional<data::FissionYieldData>& sf_yields){
        const data::DecayData decay_data = endf::read_decay_data_from_file(filename);
        return DecayData{data::construct_decay_matrix(decay_data, sf_yields.has_value() ? &sf_yields.value() : nullptr),
                         data::construct_decay_energy_data(decay_data)};
    }

    // no value if the input has no spectrum
    std::optional<ReactionData> read_reaction_data(const core::BasicModel<double>& model,
                                                   const std::string& filename,
                                                   const std::optional<data::FissionYieldData>& fission_yields){
        if(model.spectrum == nullptr){
            return std::nullopt;
        }
        if(filename.empty()){
            throw std::invalid_argument("The input has a spectrum, so reaction data (--reaction-data) is required.\n");
        }

        ReactionData data;
        data.matrix = endf::construct_reaction_matrix(endf::read_reaction_data(filename), *model.spectrum.get(),
                                                      fission_yields.has_value() ? &fission_yields.value() : nullptr);
        for(const auto v: model.spectrum->y()){
            data.spectrum_total += v;
        }
        return data;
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

    // the exit code: 0 if done, 1 if a step failed (--on-failure stop), 2 if the input has an error
    int run(const Options& options){
        io::json::Input<double> input;
        try{
            input = io::helpers::read_input_file<double>(options.input);
        }
        catch(const std::invalid_argument& ex){
            std::cerr << ex.what() << "The input has errors, so NIS did not run.\n";
            return 2;
        }
        const auto& model = input.model;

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
        // also with no --validate, as the run would leave out these nuclides
        const auto name_errors = validate::nuclide_name_errors(model.nuclides);
        if(!name_errors.empty()){
            for(const auto& message: name_errors){
                std::cerr << "error: " << message << "\n";
            }
            std::cerr << "The input has errors, so NIS did not run.\n";
            return 2;
        }
        // -t wins over the threshold of a JSON input
        const double threshold = (!options.threshold_given && input.threshold.has_value()) ? input.threshold.value() : options.threshold;

        const DecayData decay = read_decay_data(options.decay_data, read_yields(options.sf_yields));
        const std::optional<ReactionData> reaction = read_reaction_data(model, options.reaction_data,
                                                                        read_yields(options.fission_yields));
        const double spectrum_total = reaction.has_value() ? reaction->spectrum_total : 0.0;

        // do computation using CRAM48 as default
        // permit other solvers in the future
        const solver::solver_func<double> solver_function = &core::cram48::solve<double>;
        // an empty matrix is no reactions
        const Eigen::SparseMatrix<double> no_reactions;
        const Eigen::SparseMatrix<double>& reaction_mat = reaction.has_value() ? reaction->matrix : no_reactions;
        bool failed = false;
        const auto results = solver::compute_steps<double>(model, decay.matrix, reaction_mat,
                                                           spectrum_total, solver_function,
                                                           failure_callback(options, failed));

        const auto steps = solver::time_steps(model);
        double time = 0.0;
        // with --on-failure stop, the results stop before the failed step
        for(std::size_t i = 0; i < results.size(); ++i){
            const auto& step = steps[i];
            time += step.dt;
            if(steps.size() > 1){
                const double scale = solver::flux_scale(step, spectrum_total);
                std::cout << "\nstep " << i + 1 << "\n    time " << time << "\n    flux " << step.flux.value_or(scale * spectrum_total * 1e4) << "\n";
            }
            print_result(results[i], decay.energy_data, threshold);
        }
        // e.g. the output goes to a file on a full disk
        std::cout.flush();
        if(!std::cout){
            throw std::runtime_error("Could not write all of the output.\n");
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
      std::cerr << ex.what();
      return 1;
    }
    catch(...){
      std::cerr << "There was an error - check the logs.\n";
      return 1;
    }

    return code;
}
