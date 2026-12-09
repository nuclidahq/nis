#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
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
        // uncertainty propagation: "" (none), "linear" or "monte-carlo"
        std::string uncertainty = "";
        int samples = 500;
        unsigned long long seed = 1;
        std::string sampling = "lhs";
        double flux_uncertainty = 0.0;
        std::string reaction_uncertainty = "";
        double default_reaction_uncertainty = 0.0;
        int budget = 0;
        int threads = 0;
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

        // uncertainty propagation
        app.add_option("-u,--uncertainty", options.uncertainty,
                       "Propagate the uncertainties of the nuclear data: linear (first order, exact derivatives, with a "
                       "budget) or monte-carlo (lognormal sampling). The output then has the standard deviation after each value")
          ->check(CLI::IsMember({"linear", "monte-carlo"}));
        app.add_option("--samples", options.samples, "Monte Carlo: the number of samples")
          ->check(CLI::Range(2, 100000000));
        app.add_option("--seed", options.seed, "Monte Carlo: the seed of the random numbers");
        app.add_option("--sampling", options.sampling, "Monte Carlo: lhs (Latin hypercube) or random")
          ->check(CLI::IsMember({"lhs", "random"}));
        app.add_option("--flux-uncertainty", options.flux_uncertainty,
                       "The relative standard deviation of the flux of all the irradiation steps, i.e. 0.05 for 5 %")
          ->check(CLI::NonNegativeNumber);
        app.add_option("--reaction-uncertainty", options.reaction_uncertainty,
                       "A CSV file of the relative standard deviations of reactions: target,mt,relative_uncertainty[,product], "
                       "i.e. Co59,102,0.05 (product only for MT=4 and MT=5, i.e. Fe56,5,0.2,Mn54)")
          ->check(CLI::ExistingFile);
        app.add_option("--default-reaction-uncertainty", options.default_reaction_uncertainty,
                       "The relative standard deviation of each reaction that is not in --reaction-uncertainty")
          ->check(CLI::NonNegativeNumber);
        app.add_option("--budget", options.budget,
                       "linear: give the N parameters that give the most variance of the activity and of the decay heat")
          ->check(CLI::NonNegativeNumber);
        app.add_option("--threads", options.threads, "The number of threads for the uncertainty propagation, 0 is all the cores")
          ->check(CLI::NonNegativeNumber);
    }

    std::string trim(const std::string& text){
        const auto first = text.find_first_not_of(" \t\r");
        if(first == std::string::npos){
            return "";
        }
        return text.substr(first, text.find_last_not_of(" \t\r") - first + 1);
    }

    // target,mt,relative_uncertainty[,product], one reaction per line. Lines starting with # are comments,
    // and a first line that starts with "target" is a header.
    uncertainty::ReactionCovarianceData read_reaction_uncertainties(const std::string& filename){
        std::ifstream file(filename);
        if(!file){
            throw std::invalid_argument("Can not open the reaction uncertainty file " + filename + "\n");
        }
        uncertainty::ReactionCovarianceData data;
        std::string line;
        int number = 0;
        while(std::getline(file, line)){
            ++number;
            line = trim(line);
            if(line.empty() || (line[0] == '#') || ((number == 1) && (line.rfind("target", 0) == 0))){
                continue;
            }
            std::vector<std::string> fields;
            std::stringstream ss(line);
            std::string field;
            while(std::getline(ss, field, ',')){
                fields.push_back(trim(field));
            }
            const std::string where = filename + " line " + std::to_string(number) + ": ";
            if((fields.size() < 3) || (fields.size() > 4)){
                throw std::invalid_argument(where + "give target,mt,relative_uncertainty[,product]\n");
            }
            const int target = zai::get_from_name(fields[0]);
            if(data::ZAI_MAP.count(target) == 0){
                throw std::invalid_argument(where + "unknown nuclide " + fields[0] + "\n");
            }
            int product = 0;
            if(fields.size() == 4){
                product = zai::get_from_name(fields[3]);
                if(data::ZAI_MAP.count(product) == 0){
                    throw std::invalid_argument(where + "unknown nuclide " + fields[3] + "\n");
                }
            }
            try{
                data.push_back(uncertainty::relative_uncertainty({target, std::stoi(fields[1]), product}, std::stod(fields[2])));
            }
            catch(const std::logic_error&){
                throw std::invalid_argument(where + "the MT and the uncertainty must be numbers\n");
            }
        }
        return data;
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

    void run(const Options& options){
        const auto model = io::helpers::from_file<double, core::BasicModel>(options.input);

        const std::optional<data::FissionYieldData> sf_yields = read_yields(options.sf_yields);
        const std::optional<data::FissionYieldData> fission_yields = read_yields(options.fission_yields);
        const data::DecayData decay_data = endf::read_decay_data_from_file(options.decay_data);
        const std::optional<data::ReactionData> reaction_data = read_reactions(model, options.reaction_data);
        double spectrum_total = 0.0;
        if(model.spectrum != nullptr){
            for(const auto v: model.spectrum->y()){
                spectrum_total += v;
            }
        }
        const auto steps = solver::time_steps(model);

        if(!options.uncertainty.empty()){
            uncertainty::Options u_options;
            u_options.flux_uncertainty = options.flux_uncertainty;
            u_options.default_reaction_uncertainty = options.default_reaction_uncertainty;
            u_options.threshold = options.threshold;
            u_options.budget_size = options.budget;
            u_options.samples = options.samples;
            u_options.seed = options.seed;
            u_options.sampling = options.sampling;
            u_options.threads = options.threads;
            std::optional<uncertainty::ReactionCovarianceData> covariances;
            if(!options.reaction_uncertainty.empty()){
                covariances = read_reaction_uncertainties(options.reaction_uncertainty);
            }
            const uncertainty::NuclearData nuclear_data{&decay_data, pointer(reaction_data), pointer(fission_yields),
                                                        pointer(sf_yields), pointer(covariances)};
            const auto result = options.uncertainty == "linear"
                ? uncertainty::propagate_linear(model, nuclear_data, u_options)
                : uncertainty::propagate_monte_carlo(model, nuclear_data, u_options);
            std::cout << "uncertainty\n    method " << result.method << "\n    parameters " << result.parameters.size() << "\n";
            if(result.method == "monte_carlo"){
                std::cout << "    samples " << result.samples << "\n";
            }
            double time = 0.0;
            for(std::size_t i = 0; i < steps.size(); ++i){
                time += steps[i].dt;
                print_step_header(steps, i, time, spectrum_total);
                print_uncertainty(result.steps[i], options.budget);
            }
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
      std::cerr << ex.what();
      return 1;
    }
    catch(...){
      std::cerr << "There was an error - check the logs.\n";
      return 1;
    }

    return 0;
}
