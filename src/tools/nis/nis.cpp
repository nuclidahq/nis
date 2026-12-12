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
#include "nis/uncertainty/uncertainty.hpp"

using namespace nis;

namespace {

    struct Options {
        std::string decay_data = "data.dec";
        std::string reaction_data = "";
        std::string fission_yields = "";
        std::string sf_yields = "";
        std::string input = "run.inp";
        double threshold = 1e10;
    };

    void add_options(CLI::App& app, Options& options){
        app.add_option("-d,--decay-data", options.decay_data, "An single ENDF file containing all decay data")
          ->required()
          ->check(CLI::ExistingFile);
        app.add_option("-r,--reaction-data", options.reaction_data, "An single ENDF file containing all reaction data, or a cache of it from nis_cache, needed if the input has a spectrum")
          ->check(CLI::ExistingFile);
        app.add_option("-y,--fission-yields", options.fission_yields, "An ENDF file of neutron induced fission yields (MF=8 MT=454), so fission makes the fission products, else fission goes to the sink")
          ->check(CLI::ExistingFile);
        app.add_option("--sf-yields", options.sf_yields, "An ENDF file of spontaneous fission yields (MF=8 MT=454), so spontaneous fission makes the fission products, else it goes to the sink")
          ->check(CLI::ExistingFile);
        app.add_option("-i,--input", options.input, "Input file for inventory simulation")
          ->required()
          ->check(CLI::ExistingFile);
        app.add_option("-t,--threshold", options.threshold, "Threshold number of atoms for inventory simulation")
          ->check(CLI::PositiveNumber);
    }

    // the settings of the uncertainty section of the input that the method does not use
    void warn_unused_settings(const core::UncertaintyInput<double>& input){
        const auto warn = [](const std::string& message){ std::cerr << "warning: " << message << "\n"; };
        if(input.method == "none"){
            const bool other = (input.flux != 0.0) || (input.default_reaction != 0.0) || !input.reactions.empty() ||
                               input.budget || input.samples || input.seed || input.sampling || input.threads;
            if(other){
                warn("the uncertainty method is none, so the other uncertainty settings are not used");
            }
            return;
        }
        if((input.method != "monte-carlo") && (input.samples || input.seed || input.sampling)){
            warn("samples, seed and sampling are only for the uncertainty method monte-carlo, they are not used");
        }
        if((input.method != "linear") && input.budget){
            warn("budget is only for the uncertainty method linear, it is not used");
        }
    }

    uncertainty::Options uncertainty_options(const core::UncertaintyInput<double>& input, double threshold){
        uncertainty::Options options;
        options.flux_uncertainty = input.flux;
        options.default_reaction_uncertainty = input.default_reaction;
        options.threshold = threshold;
        options.budget_size = input.budget.value_or(0);
        options.samples = input.samples.value_or(options.samples);
        options.seed = input.seed.value_or(options.seed);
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
            std::cout << "    " << name << " " << e.value << " " << e.std << "\n";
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
                         const Options& options, const data::DecayData& decay_data,
                         const std::optional<data::ReactionData>& reaction_data,
                         const std::optional<data::FissionYieldData>& fission_yields,
                         const std::optional<data::FissionYieldData>& sf_yields,
                         const std::vector<core::TimeStep<double>>& steps, double spectrum_total){
        const uncertainty::Options u_options = uncertainty_options(input, options.threshold);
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
        if(result.method == "monte_carlo"){
            std::cout << "    samples " << result.samples << "\n";
        }
        double time = 0.0;
        for(std::size_t i = 0; i < steps.size(); ++i){
            time += steps[i].dt;
            print_step_header(steps, i, time, spectrum_total);
            print_uncertainty(result.steps[i], u_options.budget_size);
        }
    }

    void run(const Options& options){
        const auto model = io::helpers::from_file<double, core::BasicModel>(options.input);

        const std::optional<data::FissionYieldData> sf_yields = read_yields(options.sf_yields);
        const std::optional<data::FissionYieldData> fission_yields = read_yields(options.fission_yields);
        const data::DecayData decay_data = endf::read_decay_data_from_file(options.decay_data);
        const std::optional<data::ReactionData> reaction_data = read_reactions(model, options.reaction_data);
        const double spectrum_total = solver::spectrum_total(model);
        const auto steps = solver::time_steps(model);

        const auto& input = model.uncertainty;
        warn_unused_settings(input);
        // With no uncertainty section the method is linear. If that fails (i.e. data that the uncertainty needs is
        // not correct) a deck that worked before the uncertainty was added must still work, so give a warning and the
        // values only. With a section, the error stops the program.
        bool done = false;
        if(input.method != "none"){
            try{
                run_uncertainty(model, input, options, decay_data, reaction_data, fission_yields, sf_yields,
                                steps, spectrum_total);
                done = true;
            }
            catch(const std::exception& ex){
                if(input.given){
                    throw;
                }
                std::cerr << "warning: the uncertainty is not given, because: " << ex.what()
                          << "\nwarning: the results are the values only (add an uncertainty section with method none "
                             "to not see this warning)\n";
            }
        }
        if(done){
            return;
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
        const auto results = solver::compute_steps<double>(model, decay_mat, reaction_mat,
                                                           spectrum_total, solver_function);
        double time = 0.0;
        for(std::size_t i = 0; i < steps.size(); ++i){
            time += steps[i].dt;
            print_step_header(steps, i, time, spectrum_total);
            print_result(results[i], energy_data, options.threshold);
        }
    }

}

int main(int argc, char **argv){

    Options options;
    CLI::App app{"NIS"};
    add_options(app, options);
    CLI11_PARSE(app, argc, argv);

    try{
      run(options);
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

    return 0;
}
