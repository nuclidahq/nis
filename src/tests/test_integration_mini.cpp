// Integration tests with real nuclear data: FNS decks (irradiation, then cooling steps) run with a small
// extract of JEFF-3.1.1 (decay) and JEFF-4.0 (reactions) in src/tests/resources/mini, made by
// scripts/make_test_data.py. They go through all of NIS as the nis program does: read the ENDF tapes, make
// the decay matrix, collapse the cross sections on the spectrum of the deck, solve each step with CRAM48,
// and compute the activity and the decay heat.
//
// The results must be the same as in resources/mini/expected.csv (to a relative 1e-9, or 1e-14 of the largest
// value of the same kind in the step, as the machine and the compiler can change the last digits). If a change of the results is intended, make the file again:
//
//     NIS_WRITE_EXPECTED=1 ./build/bin/nistests "[integration]"
//
// and say why in the commit. The values are not physics references (the data is only an extract), they
// only show that NIS gives the same results as before.

#include <cmath>
#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include <Eigen/Sparse>

#include "nis/cram.hpp"
#include "nis/decayheat.hpp"
#include "nis/model.hpp"
#include "nis/solver.hpp"
#include "nis/data/decay.hpp"
#include "nis/endf/decay.hpp"
#include "nis/endf/reaction.hpp"
#include "nis/endf/reaction_cache.hpp"
#include "nis/io/helpers.hpp"

using namespace nis;

namespace {

    const std::string MINI = std::string(NIS_TEST_RESOURCES_DIR) + "/mini";
    const std::string DECAY = MINI + "/decay.dec";
    const std::string REACTIONS = MINI + "/reactions.reac";
    const std::string EXPECTED = MINI + "/expected.csv";

    const std::vector<std::string> DECKS = {
        "fns/Al/2000exp_5min", "fns/Al/1996exp_7hour",
        "fns/Co/2000exp_5min", "fns/Co/1996exp_7hour",
        "fns/Nb/2000exp_5min", "fns/Nb/1996exp_7hour",
    };

    // the atoms of each nuclide above this are in the expected results, at the end of the first and the last step
    constexpr double ATOMS_THRESHOLD = 1e3;
    constexpr double RELATIVE_TOLERANCE = 1e-9;
    // CRAM48 puts rounding noise of ~1e-16 of the largest inventory into the small ones, and it can change
    // with the machine. So a value is also close if it is within this fraction of the largest value of
    // the same kind (atoms, heat) in the same step. 1e-14 is 100 times the noise.
    constexpr double FLOOR_FRACTION = 1e-14;

    // (case, step, quantity) -> value
    using Results = std::map<std::tuple<std::string, int, std::string>, double>;

    struct Data {
        Eigen::SparseMatrix<double> decay_matrix;
        core::DecayEnergyData<double> energy_data;
        endf::ReactionData reactions;
    };

    const Data& mini_data(){
        static const Data d = [](){
            const data::DecayData decay = endf::read_decay_data_from_file(DECAY);
            return Data{data::construct_decay_matrix(decay), data::construct_decay_energy_data(decay),
                        endf::read_reaction_data(REACTIONS)};
        }();
        return d;
    }

    Results run_deck(const std::string& deck){
        const auto model = io::helpers::from_file<double, core::BasicModel>(std::string(NIS_BENCHMARKS_DIR) + "/" + deck + ".inp");
        REQUIRE( model.spectrum != nullptr );
        const Eigen::SparseMatrix<double> reaction_mat = endf::construct_reaction_matrix(mini_data().reactions, *model.spectrum);
        double spectrum_total = 0.0;
        for(const double v: model.spectrum->y()){
            spectrum_total += v;
        }
        const auto results = solver::compute_steps<double>(model, mini_data().decay_matrix, reaction_mat, spectrum_total,
                                                           &core::cram48::solve<double>);
        REQUIRE( results.size() == solver::time_steps(model).size() );

        Results out;
        for(std::size_t s = 0; s < results.size(); ++s){
            const int step = static_cast<int>(s) + 1;
            const Eigen::VectorXd inventory = io::helpers::vector_from_inventory<double>(results[s].nuclides);
            const auto heat = core::compute_decay_heat<double>(mini_data().energy_data, inventory);
            out[{deck, step, "activity"}] = core::compute_activity<double>(mini_data().energy_data, inventory);
            out[{deck, step, "heat_light"}] = heat.light_particle;
            out[{deck, step, "heat_em"}] = heat.electromagnetic;
            out[{deck, step, "heat_heavy"}] = heat.heavy_particle;
            if((s == 0) || (s + 1 == results.size())){
                for(const auto& [name, atoms]: results[s].nuclides){
                    if(atoms > ATOMS_THRESHOLD){
                        out[{deck, step, "atoms " + name}] = atoms;
                    }
                }
            }
        }
        return out;
    }

    Results run_all(){
        Results all;
        for(const auto& deck: DECKS){
            const Results r = run_deck(deck);
            all.insert(r.begin(), r.end());
        }
        return all;
    }

    void write(const Results& results){
        std::ofstream f(EXPECTED);
        REQUIRE( f.good() );
        f << "case,step,quantity,value\n";
        f << std::setprecision(17);
        for(const auto& [key, value]: results){
            f << std::get<0>(key) << "," << std::get<1>(key) << "," << std::get<2>(key) << "," << value << "\n";
        }
    }

    Results read(){
        std::ifstream f(EXPECTED);
        REQUIRE( f.good() );
        Results results;
        std::string line;
        std::getline(f, line);
        while(std::getline(f, line)){
            std::stringstream ss(line);
            std::string deck, step, quantity, value;
            std::getline(ss, deck, ',');
            std::getline(ss, step, ',');
            std::getline(ss, quantity, ',');
            std::getline(ss, value, ',');
            results[{deck, std::stoi(step), quantity}] = std::stod(value);
        }
        return results;
    }

    // the kind of a quantity: "atoms Co60" -> "atoms", "heat_em" -> "heat"
    std::string kind(const std::string& quantity){
        if(quantity.rfind("atoms", 0) == 0){
            return "atoms";
        }
        if(quantity.rfind("heat", 0) == 0){
            return "heat";
        }
        return quantity;
    }

    // (case, step, kind) -> the largest value of that kind in the step
    std::map<std::tuple<std::string, int, std::string>, double> largest(const Results& results){
        std::map<std::tuple<std::string, int, std::string>, double> scale;
        for(const auto& [key, value]: results){
            double& s = scale[{std::get<0>(key), std::get<1>(key), kind(std::get<2>(key))}];
            s = std::max(s, std::abs(value));
        }
        return scale;
    }

    bool close(double value, double expected, double scale){
        return std::abs(value - expected) <= std::max(RELATIVE_TOLERANCE*std::abs(expected), FLOOR_FRACTION*scale);
    }

    // a file in the temporary folder, removed at the end of the scope (also when a REQUIRE fails)
    struct TemporaryFile {
        std::filesystem::path path;
        explicit TemporaryFile(const std::string& name){
            std::random_device rd;
            path = std::filesystem::temp_directory_path() / (name + "." + std::to_string(rd()) + std::to_string(rd()));
        }
        ~TemporaryFile(){
            std::error_code ec;
            std::filesystem::remove(path, ec);
        }
    };
}

TEST_CASE( "FNS decks with the mini data give the expected results", "[integration]" ) {
    const Results results = run_all();
    const char* write_expected = std::getenv("NIS_WRITE_EXPECTED");
    if((write_expected != nullptr) && (std::string(write_expected) == "1")){
        write(results);
        WARN( "wrote " << EXPECTED << " (" << results.size() << " values)" );
        return;
    }

    const Results expected = read();
    REQUIRE( expected.size() > 100 );
    const auto scale = largest(expected);
    const auto scale_of = [&scale](const auto& key){
        const auto it = scale.find({std::get<0>(key), std::get<1>(key), kind(std::get<2>(key))});
        return (it == scale.end()) ? 0.0 : it->second;
    };
    int differ = 0;
    for(const auto& [key, value]: expected){
        const auto found = results.find(key);
        const double result = (found == results.end()) ? 0.0 : found->second;
        if(!close(result, value, scale_of(key))){
            if(++differ <= 20){
                UNSCOPED_INFO( std::get<0>(key) << " step " << std::get<1>(key) << " " << std::get<2>(key)
                               << ": " << std::setprecision(12) << result << ", expected " << value );
            }
        }
    }
    // a nuclide with many atoms that is not in the expected results
    for(const auto& [key, value]: results){
        if((expected.count(key) == 0) && (value > std::max(10*ATOMS_THRESHOLD, FLOOR_FRACTION*scale_of(key)))){
            if(++differ <= 20){
                UNSCOPED_INFO( std::get<0>(key) << " step " << std::get<1>(key) << " " << std::get<2>(key)
                               << ": " << value << ", not in the expected results" );
            }
        }
    }
    CHECK( differ == 0 );
}

TEST_CASE( "The reaction cache of the mini data gives the same reaction matrix", "[integration]" ) {
    // in the temporary folder, not in the source tree
    const TemporaryFile cache("nis_test_reactions.nisreac");
    endf::write_reaction_cache(mini_data().reactions, cache.path.string());
    REQUIRE( endf::is_reaction_cache(cache.path.string()) );
    const endf::ReactionData from_cache = endf::read_reaction_data(cache.path.string());

    const auto model = io::helpers::from_file<double, core::BasicModel>(std::string(NIS_BENCHMARKS_DIR) + "/fns/Co/2000exp_5min.inp");
    const Eigen::SparseMatrix<double> a = endf::construct_reaction_matrix(mini_data().reactions, *model.spectrum);
    const Eigen::SparseMatrix<double> b = endf::construct_reaction_matrix(from_cache, *model.spectrum);
    REQUIRE( a.nonZeros() > 0 );
    REQUIRE( a.nonZeros() == b.nonZeros() );
    REQUIRE( (a - b).norm() == 0.0 );
}
