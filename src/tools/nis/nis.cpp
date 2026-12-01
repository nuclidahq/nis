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
#include "nis/endf/decay.hpp"
#include "nis/endf/fission_yields.hpp"
#include "nis/io/reaction_cache.hpp"
#include "nis/io/helpers.hpp"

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
        data.matrix = data::construct_reaction_matrix(io::read_reaction_data(filename), *model.spectrum.get(),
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

    void run(const Options& options){
        const auto model = io::helpers::from_file<double, core::BasicModel>(options.input);
        // dump input to std::out
        // std::cout << model;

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
        const auto results = solver::compute_steps<double>(model, decay.matrix, reaction_mat,
                                                           spectrum_total, solver_function);

        const auto steps = solver::time_steps(model);
        double time = 0.0;
        for(std::size_t i = 0; i < steps.size(); ++i){
            const auto& step = steps[i];
            time += step.dt;
            if(steps.size() > 1){
                const double scale = solver::flux_scale(step, spectrum_total);
                std::cout << "\nstep " << i + 1 << "\n    time " << time << "\n    flux " << step.flux.value_or(scale * spectrum_total * 1e4) << "\n";
            }
            print_result(results[i], decay.energy_data, options.threshold);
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
