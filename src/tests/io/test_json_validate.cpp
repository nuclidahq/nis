#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <Eigen/Sparse>

#include "nis/model.hpp"
#include "nis/nuclides.hpp"
#include "nis/solver.hpp"
#include "nis/validate.hpp"
#include "nis/zai.hpp"
#include "nis/io/helpers.hpp"
#include "nis/io/json.hpp"
#include "../temp_path.hpp"

using namespace nis;
using nis::io::input::operator<<;
using nis::io::input::operator>>;

namespace {

    const char* SERVER_INPUT = R"({
      "nuclides": {"Co59": 1e22, "Ni58": 6.020755827e+23},
      "steps": [
        {"dt": 86400, "flux": 100000000000000},
        {"dt": 15.599999999999994, "flux": 0},
        {"dt": 60}
      ],
      "spectrum": {"energies": [0.00001, 1, 20000000], "values": [0.5, 2.5]},
      "threshold": 10000000000
    })";

    core::BasicModel<double> good_model(){
        core::BasicModel<double> model;
        model.nuclides = {{"Co59", 1e22}};
        model.steps = {{3600.0, 1e14}, {60.0, 0.0}};
        model.dt = 3600.0;
        model.spectrum = std::make_shared<core::Spectrum<double>>(std::vector<double>{1e-5, 1.0, 2e7},
                                                                  std::vector<double>{1.0, 2.0});
        return model;
    }

    int count(const std::vector<validate::Issue>& issues, validate::Issue::Level level){
        int n = 0;
        for(const auto& i: issues){
            if(i.level == level){
                ++n;
            }
        }
        return n;
    }

    // a solver that gives the inventory as it is
    solver::solver_func<double> cram_free_identity(){
        return [](const Eigen::SparseMatrix<double>&, const Eigen::VectorX<double>& n0, double){ return Eigen::VectorX<double>(n0); };
    }

    bool any_contains(const std::vector<validate::Issue>& issues, const std::string& text){
        for(const auto& i: issues){
            if(i.message.find(text) != std::string::npos){
                return true;
            }
        }
        return false;
    }
}

TEST_CASE( "JSON input of the server", "[json]" ) {
    const auto input = io::json::input_from_string<double>(SERVER_INPUT);
    const auto& model = input.model;
    REQUIRE( model.nuclides.size() == 2 );
    REQUIRE( model.nuclides.at("Co59") == 1e22 );
    REQUIRE( model.nuclides.at("Ni58") == 6.020755827e+23 );
    REQUIRE( model.steps.size() == 3 );
    REQUIRE( model.dt == 86400.0 );
    REQUIRE( model.steps[0].flux == 1e14 );
    REQUIRE( model.steps[1].dt == 15.599999999999994 );
    REQUIRE( model.steps[1].flux == 0.0 );
    REQUIRE_FALSE( model.steps[2].flux.has_value() );
    REQUIRE( model.spectrum != nullptr );
    REQUIRE( model.spectrum->x() == std::vector<double>{1e-5, 1.0, 2e7} );
    REQUIRE( model.spectrum->y() == std::vector<double>{0.5, 2.5} );
    REQUIRE( input.threshold == 1e10 );
}

TEST_CASE( "JSON input with no spectrum and no threshold", "[json]" ) {
    const auto input = io::json::input_from_string<double>(R"({"nuclides": {"H3": 1e10}, "steps": [{"dt": 10}]})");
    REQUIRE( input.model.spectrum == nullptr );
    REQUIRE_FALSE( input.threshold.has_value() );
    REQUIRE( input.model.steps.size() == 1 );
}

TEST_CASE( "JSON write and read again gives the same values", "[json]" ) {
    const auto input = io::json::input_from_string<double>(SERVER_INPUT);
    std::ostringstream os;
    io::json::write_input<double>(os, input.model, input.threshold);
    const auto again = io::json::input_from_string<double>(os.str());
    REQUIRE( again.model.nuclides == input.model.nuclides );
    REQUIRE( again.model.spectrum->x() == input.model.spectrum->x() );
    REQUIRE( again.model.spectrum->y() == input.model.spectrum->y() );
    REQUIRE( again.threshold == input.threshold );
    REQUIRE( again.model.steps.size() == input.model.steps.size() );
    for(std::size_t i = 0; i < input.model.steps.size(); ++i){
        REQUIRE( again.model.steps[i].dt == input.model.steps[i].dt );
        REQUIRE( again.model.steps[i].flux == input.model.steps[i].flux );
    }
}

TEST_CASE( "Text input write and read again gives the same values", "[input]" ) {
    const auto input = io::json::input_from_string<double>(SERVER_INPUT);
    std::ostringstream os;
    os.precision(std::numeric_limits<double>::max_digits10);
    os << input.model;
    std::istringstream is(os.str());
    core::BasicModel<double> again;
    is >> again;
    REQUIRE( again.nuclides == input.model.nuclides );
    REQUIRE( again.steps[1].dt == 15.599999999999994 );
}

TEST_CASE( "Bad JSON input gives a clear error", "[json]" ) {
    // not JSON
    REQUIRE_THROWS_AS( io::json::input_from_string<double>(R"({"nuclides": {"H3": 1e10}, "steps": [{"dt": 10},]})"), std::invalid_argument );
    REQUIRE_THROWS_AS( io::json::input_from_string<double>(R"({"nuclides": {"H3": 1e10})"), std::invalid_argument );
    // no steps
    REQUIRE_THROWS_AS( io::json::input_from_string<double>(R"({"nuclides": {"H3": 1e10}})"), std::invalid_argument );
    REQUIRE_THROWS_AS( io::json::input_from_string<double>(R"({"nuclides": {"H3": 1e10}, "steps": []})"), std::invalid_argument );
    // a typing error in a key
    REQUIRE_THROWS_AS( io::json::input_from_string<double>(R"({"nuclides": {"H3": 1e10}, "step": [{"dt": 10}]})"), std::invalid_argument );
    REQUIRE_THROWS_AS( io::json::input_from_string<double>(R"({"nuclides": {"H3": 1e10}, "steps": [{"dt": 10, "flx": 1}]})"), std::invalid_argument );
    // atoms as a string
    REQUIRE_THROWS_AS( io::json::input_from_string<double>(R"({"nuclides": {"H3": "1e10"}, "steps": [{"dt": 10}]})"), std::invalid_argument );
    // the spectrum sizes
    REQUIRE_THROWS_AS( io::json::input_from_string<double>(
        R"({"nuclides": {"H3": 1e10}, "steps": [{"dt": 10}], "spectrum": {"energies": [1, 2], "values": [1, 2]}})"), std::invalid_argument );

    // the error gives the line of the problem
    try{
        io::json::input_from_string<double>("{\n\"nuclides\": {\"H3\": 1e10},\n\"steps\": [{\"dt\": 10} {\"dt\": 1}]}");
        FAIL( "no error" );
    }
    catch(const std::invalid_argument& ex){
        REQUIRE( std::string(ex.what()).find("line 3") != std::string::npos );
    }
}

TEST_CASE( "Validate a good input", "[validate]" ) {
    const auto issues = validate::check<double>(good_model());
    REQUIRE( issues.empty() );
    REQUIRE_FALSE( validate::has_errors(issues) );
}

TEST_CASE( "Validate warns for a high flux", "[validate]" ) {
    auto model = good_model();
    model.steps[0].flux = 1e20;
    const auto issues = validate::check<double>(model);
    REQUIRE( count(issues, validate::Issue::Level::Warning) == 1 );
    REQUIRE( count(issues, validate::Issue::Level::Error) == 0 );
    REQUIRE( any_contains(issues, "Step 1") );

    // the limit can be changed
    validate::Options options;
    options.high_flux = 1e21;
    REQUIRE( validate::check<double>(model, options).empty() );
}

TEST_CASE( "Validate gives errors for bad input", "[validate]" ) {
    SECTION( "unknown nuclide" ){
        auto model = good_model();
        model.nuclides["Xx99"] = 1.0;
        const auto issues = validate::check<double>(model);
        REQUIRE( validate::has_errors(issues) );
        REQUIRE( any_contains(issues, "Xx99") );
        REQUIRE( validate::unknown_nuclides<double>(model.nuclides) == std::vector<std::string>{"Xx99"} );
    }
    SECTION( "two names of the same nuclide" ){
        auto model = good_model();
        model.nuclides["co59"] = 1.0;
        const auto errors = validate::nuclide_errors<double>(model.nuclides);
        REQUIRE( errors == std::vector<std::string>{"\"Co59\" and \"co59\" are the same nuclide, give it one time."} );
        REQUIRE( any_contains(validate::check<double>(model), errors[0]) );
    }
    SECTION( "the errors that always stop a run" ){
        REQUIRE( validate::run_errors<double>(good_model()).empty() );
        REQUIRE( validate::run_errors<double>(core::BasicModel<double>{}).size() == 2 ); // no nuclides, and dt is 0
        auto model = good_model();
        model.steps[0].dt = -10.0; // back in time
        REQUIRE( validate::run_errors<double>(model).empty() );
        for(const double dt: {0.0, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}){
            model.steps[0].dt = dt;
            REQUIRE( validate::run_errors<double>(model).size() == 1 );
        }
        model = good_model();
        model.steps[0].flux = -1e14;
        REQUIRE( validate::run_errors<double>(model).size() == 1 );
    }
    SECTION( "the sink of a result is not an unknown nuclide" ){
        auto model = good_model();
        model.nuclides["SINK"] = 1.0;
        REQUIRE( validate::check<double>(model).empty() );
    }
    SECTION( "negative or nan atoms" ){
        auto model = good_model();
        model.nuclides["Co59"] = -1.0;
        REQUIRE( validate::has_errors(validate::check<double>(model)) );
        model.nuclides["Co59"] = std::numeric_limits<double>::quiet_NaN();
        REQUIRE( validate::has_errors(validate::check<double>(model)) );
    }
    SECTION( "no nuclides" ){
        auto model = good_model();
        model.nuclides.clear();
        REQUIRE( validate::has_errors(validate::check<double>(model)) );
    }
    SECTION( "dt of 0" ){
        auto model = good_model();
        model.steps[1].dt = 0.0;
        const auto issues = validate::check<double>(model);
        REQUIRE( validate::has_errors(issues) );
        REQUIRE( any_contains(issues, "Step 2") );
    }
    SECTION( "negative flux" ){
        auto model = good_model();
        model.steps[0].flux = -1e14;
        REQUIRE( validate::has_errors(validate::check<double>(model)) );
    }
    SECTION( "flux with no spectrum" ){
        auto model = good_model();
        model.spectrum = nullptr;
        REQUIRE( validate::has_errors(validate::check<double>(model)) );
        // only cooling needs no spectrum
        model.steps[0].flux = 0.0;
        REQUIRE_FALSE( validate::has_errors(validate::check<double>(model)) );
    }
    SECTION( "spectrum energies that do not go up" ){
        auto model = good_model();
        model.spectrum = std::make_shared<core::Spectrum<double>>(std::vector<double>{1e-5, 2e7, 1.0},
                                                                  std::vector<double>{1.0, 2.0});
        REQUIRE( validate::has_errors(validate::check<double>(model)) );
    }
    SECTION( "spectrum of all zeros with a flux" ){
        auto model = good_model();
        model.spectrum = std::make_shared<core::Spectrum<double>>(std::vector<double>{1e-5, 1.0, 2e7},
                                                                  std::vector<double>{0.0, 0.0});
        REQUIRE( validate::has_errors(validate::check<double>(model)) );
    }
    SECTION( "negative spectrum value" ){
        auto model = good_model();
        model.spectrum = std::make_shared<core::Spectrum<double>>(std::vector<double>{1e-5, 1.0, 2e7},
                                                                  std::vector<double>{1.0, -2.0});
        REQUIRE( validate::has_errors(validate::check<double>(model)) );
    }
}

TEST_CASE( "A failed step: no callback is as before, Throw gives the number of the step", "[solver]" ) {
    core::BasicModel<double> model;
    model.nuclides = {{"Co60", 1e20}};
    model.steps = {{10.0, std::nullopt}, {20.0, std::nullopt}};
    model.dt = 10.0;
    const int co60 = data::ZAI_MAP.at(zai::get_from_name("Co60"));
    Eigen::SparseMatrix<double> decay(data::ZAI_SIZE, data::ZAI_SIZE);
    decay.insert(co60, co60) = -1e-9;
    const Eigen::SparseMatrix<double> no_reactions;

    // good for the first step, nan for the second
    int calls = 0;
    const solver::solver_func<double> bad_solver = [&calls](const Eigen::SparseMatrix<double>&, const Eigen::VectorX<double>& n0, double){
        ++calls;
        Eigen::VectorX<double> nt = n0;
        if(calls == 2){
            nt(0) = std::numeric_limits<double>::quiet_NaN();
        }
        return nt;
    };
    // with no callback, nothing changes: the nan is used as it is (not in the results, 0 for the next step)
    const auto kept = solver::compute_steps<double>(model, decay, no_reactions, 0.0, bad_solver);
    REQUIRE( kept.size() == 2 );
    REQUIRE( kept[1].nuclides.count("Co60") == 0 );

    const solver::failure_callback<double> to_throw = [](const solver::StepFailure<double>&){ return solver::FailureAction::Throw; };
    calls = 0;
    try{
        solver::compute_steps<double>(model, decay, no_reactions, 0.0, bad_solver, to_throw);
        FAIL( "no error" );
    }
    catch(const solver::StepError& ex){
        REQUIRE( ex.step() == 2 );
        REQUIRE( std::string(ex.what()).find("Step 2 of 2") != std::string::npos );
    }

    // an exception of the solver gets the number of the step too
    const solver::solver_func<double> throwing_solver = [](const Eigen::SparseMatrix<double>&, const Eigen::VectorX<double>&, double) -> Eigen::VectorX<double> {
        throw std::runtime_error("LU failed");
    };
    try{
        solver::compute_steps<double>(model, decay, no_reactions, 0.0, throwing_solver, to_throw);
        FAIL( "no error" );
    }
    catch(const solver::StepError& ex){
        REQUIRE( ex.step() == 1 );
        REQUIRE( std::string(ex.what()).find("LU failed") != std::string::npos );
    }
    // with no callback, the exception of the solver goes to the caller as it is
    try{
        solver::compute_steps<double>(model, decay, no_reactions, 0.0, throwing_solver);
        FAIL( "no error" );
    }
    catch(const solver::StepError&){
        FAIL( "a StepError with no callback" );
    }
    catch(const std::runtime_error& ex){
        REQUIRE( std::string(ex.what()) == "LU failed" );
    }
}

TEST_CASE( "The failure callback decides what to do when a step fails", "[solver]" ) {
    core::BasicModel<double> model;
    model.nuclides = {{"Co60", 1e20}};
    model.steps = {{10.0, std::nullopt}, {20.0, std::nullopt}, {30.0, std::nullopt}};
    model.dt = 10.0;
    const int co60 = data::ZAI_MAP.at(zai::get_from_name("Co60"));
    Eigen::SparseMatrix<double> decay(data::ZAI_SIZE, data::ZAI_SIZE);
    decay.insert(co60, co60) = -1e-9;
    const Eigen::SparseMatrix<double> no_reactions;

    // nan for Co60 in the second step
    int calls = 0;
    // the solver gets only the nuclides that can be reached, here Co60 only
    const solver::solver_func<double> nan_solver = [&calls](const Eigen::SparseMatrix<double>&, const Eigen::VectorX<double>& n0, double){
        ++calls;
        Eigen::VectorX<double> nt = n0;
        if(calls == 2){
            nt(0) = std::numeric_limits<double>::quiet_NaN();
        }
        return nt;
    };

    std::vector<solver::StepFailure<double>> failures;
    const auto record = [&failures](solver::FailureAction action){
        return solver::failure_callback<double>([&failures, action](const solver::StepFailure<double>& f){
            failures.push_back(f);
            return action;
        });
    };

    SECTION( "Stop gives the results of the steps before" ){
        const auto results = solver::compute_steps<double>(model, decay, no_reactions, 0.0, nan_solver, record(solver::FailureAction::Stop));
        REQUIRE( results.size() == 1 );
        REQUIRE( failures.size() == 1 );
        REQUIRE( failures[0].kind == solver::StepFailure<double>::Kind::NotFinite );
        REQUIRE( failures[0].step == 2 );
        REQUIRE( failures[0].steps == 3 );
        REQUIRE( failures[0].time_step.dt == 20.0 );
        REQUIRE( failures[0].not_finite == 1 );
        REQUIRE( failures[0].message.find("Step 2 of 3") != std::string::npos );
    }
    SECTION( "Continue sets the nan to 0 and goes on" ){
        const auto results = solver::compute_steps<double>(model, decay, no_reactions, 0.0, nan_solver, record(solver::FailureAction::Continue));
        REQUIRE( results.size() == 3 );
        REQUIRE( failures.size() == 1 );
        REQUIRE( results[0].nuclides.count("Co60") == 1 );
        REQUIRE( results[1].nuclides.count("Co60") == 0 );
        REQUIRE( results[2].nuclides.count("Co60") == 0 );
    }
    SECTION( "Keep uses the nan as it is" ){
        const auto results = solver::compute_steps<double>(model, decay, no_reactions, 0.0, nan_solver, record(solver::FailureAction::Keep));
        REQUIRE( results.size() == 3 );
        REQUIRE( failures.size() == 1 );
        // the same as no callback
        calls = 0;
        const auto none = solver::compute_steps<double>(model, decay, no_reactions, 0.0, nan_solver);
        REQUIRE( none.size() == 3 );
        for(std::size_t k = 0; k < 3; ++k){
            REQUIRE( none[k].nuclides == results[k].nuclides );
        }
    }
    SECTION( "Throw gives a StepError" ){
        REQUIRE_THROWS_AS( solver::compute_steps<double>(model, decay, no_reactions, 0.0, nan_solver, record(solver::FailureAction::Throw)),
                           solver::StepError );
        REQUIRE( failures.size() == 1 );
    }
    SECTION( "A solver that throws: Stop gives the steps before, Continue is the same as Throw" ){
        const solver::solver_func<double> throwing = [&calls](const Eigen::SparseMatrix<double>&, const Eigen::VectorX<double>& n0, double){
            ++calls;
            if(calls == 3){
                throw std::runtime_error("LU failed");
            }
            return Eigen::VectorX<double>(n0);
        };
        const auto results = solver::compute_steps<double>(model, decay, no_reactions, 0.0, throwing, record(solver::FailureAction::Stop));
        REQUIRE( results.size() == 2 );
        REQUIRE( failures.back().kind == solver::StepFailure<double>::Kind::SolverError );
        REQUIRE( failures.back().step == 3 );
        REQUIRE( failures.back().message.find("LU failed") != std::string::npos );
        calls = 0;
        REQUIRE_THROWS_AS( solver::compute_steps<double>(model, decay, no_reactions, 0.0, throwing, record(solver::FailureAction::Continue)),
                           solver::StepError );
    }
    SECTION( "No failure, no call" ){
        const auto results = solver::compute_steps<double>(model, decay, no_reactions, 0.0, cram_free_identity(), record(solver::FailureAction::Throw));
        REQUIRE( results.size() == 3 );
        REQUIRE( failures.empty() );
    }
}

TEST_CASE( "read_input_file reads JSON and text", "[json]" ) {
    const std::string dir = NIS_TEST_RESOURCES_DIR;
    const std::string json_file = (unique_temp_path("nis_test_read_input_file.json")).string();
    {
        const auto input = io::json::input_from_string<double>(SERVER_INPUT);
        io::helpers::write_input_file<double>(input, json_file);
    }
    const auto from_json = io::helpers::read_input_file<double>(json_file);
    REQUIRE( from_json.threshold == 1e10 );
    REQUIRE( from_json.model.steps.size() == 3 );
    std::remove(json_file.c_str());

    REQUIRE_THROWS_AS( io::helpers::read_input_file<double>(dir + "/no_such_file.inp"), std::invalid_argument );
}
