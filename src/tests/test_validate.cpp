// Unit tests of the checks of an input before a run (nis/validate.hpp), the parts that
// test_json_validate.cpp does not test.

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <limits>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "nis/model.hpp"
#include "nis/validate.hpp"
#include "nis/zai.hpp"

using namespace nis;

namespace {

    using Level = validate::Issue::Level;

    core::BasicModel<double> cooling_model(){
        core::BasicModel<double> model;
        model.nuclides = {{"Co60", 1.0}};
        model.dt = 10.0;
        return model;
    }

    std::shared_ptr<core::Spectrum<double>> spectrum(const std::vector<double>& x, const std::vector<double>& y){
        return std::make_shared<core::Spectrum<double>>(x, y);
    }

    // the messages of the issues of this level
    std::vector<std::string> messages(const std::vector<validate::Issue>& issues, Level level){
        std::vector<std::string> out;
        for(const auto& i: issues){
            if(i.level == level){
                out.push_back(i.message);
            }
        }
        return out;
    }
}

TEST_CASE( "validate::format_number", "[validate]" ) {
    REQUIRE( validate::format_number(1.0) == "1" );
    REQUIRE( validate::format_number(1e19) == "1e+19" );
    REQUIRE( validate::format_number(-0.5) == "-0.5" );
    REQUIRE( validate::format_number(std::numeric_limits<double>::infinity()) == "inf" );
}

TEST_CASE( "validate::known_nuclide", "[validate]" ) {
    REQUIRE( validate::known_nuclide("Co60") );
    REQUIRE( validate::known_nuclide("Ag110m") );
    REQUIRE( validate::known_nuclide(zai::SINK_NAME) );
    REQUIRE_FALSE( validate::known_nuclide("Xx99") );
    REQUIRE_FALSE( validate::known_nuclide("") );
}

TEST_CASE( "validate::unknown_nuclides keeps the order of the names", "[validate]" ) {
    const std::map<std::string, double> inventory = {{"Zz1", 1.0}, {"Co60", 1.0}, {"Aa2", 0.0}};
    REQUIRE( validate::unknown_nuclides<double>(inventory) == std::vector<std::string>{"Aa2", "Zz1"} );
    REQUIRE( validate::unknown_nuclides<double>({}).empty() );
}

TEST_CASE( "validate::Issue::is_error and has_errors", "[validate]" ) {
    const validate::Issue warning{Level::Warning, "w"};
    const validate::Issue error{Level::Error, "e"};
    REQUIRE_FALSE( warning.is_error() );
    REQUIRE( error.is_error() );
    REQUIRE_FALSE( validate::has_errors({}) );
    REQUIRE_FALSE( validate::has_errors({warning, warning}) );
    REQUIRE( validate::has_errors({warning, error}) );
}

TEST_CASE( "validate::check: a model with no steps uses dt", "[validate]" ) {
    auto model = cooling_model();
    REQUIRE( validate::check<double>(model).empty() );
    model.dt = -1.0;
    const auto errors = messages(validate::check<double>(model), Level::Error);
    REQUIRE( errors == std::vector<std::string>{"Step 1: the time (dt) must be more than 0 s, not -1."} );
}

TEST_CASE( "validate::check: all the atoms 0 is a warning", "[validate]" ) {
    auto model = cooling_model();
    model.nuclides["Co60"] = 0.0;
    const auto issues = validate::check<double>(model);
    REQUIRE( messages(issues, Level::Warning) == std::vector<std::string>{"All the nuclides have 0 atoms, so the result is 0."} );
    REQUIRE_FALSE( validate::has_errors(issues) );
}

TEST_CASE( "validate::check: a flux that is nan is an error, and a step with no flux is fine", "[validate]" ) {
    auto model = cooling_model();
    model.steps = {{1.0, std::numeric_limits<double>::quiet_NaN()}, {1.0, std::nullopt}};
    const auto errors = messages(validate::check<double>(model), Level::Error);
    REQUIRE( errors == std::vector<std::string>{"Step 1: the flux must be a number of 0 or more, not nan."} );
}

TEST_CASE( "validate::check of the spectrum", "[validate]" ) {
    auto model = cooling_model();
    model.steps = {{1.0, 1e10}};

    SECTION( "a negative energy" ){
        model.spectrum = spectrum({-1.0, 1.0}, {1.0});
        const auto errors = messages(validate::check<double>(model), Level::Error);
        REQUIRE( errors == std::vector<std::string>{"The spectrum energy 1 must be 0 eV or more, not -1."} );
    }
    SECTION( "energies that do not go up" ){
        model.spectrum = spectrum({1.0, 1.0}, {1.0});
        const auto errors = messages(validate::check<double>(model), Level::Error);
        REQUIRE( errors.size() == 1 );
        REQUIRE_THAT( errors[0], Catch::Matchers::ContainsSubstring("energy 2 (1 eV) is not more than energy 1 (1 eV)") );
    }
    SECTION( "a value that is nan" ){
        model.spectrum = spectrum({1.0, 2.0, 3.0}, {1.0, std::numeric_limits<double>::quiet_NaN()});
        const auto errors = messages(validate::check<double>(model), Level::Error);
        REQUIRE( errors == std::vector<std::string>{"The spectrum value 2 must be 0 or more, not nan."} );
    }
    SECTION( "above 1 GeV is a warning" ){
        model.spectrum = spectrum({1.0, 2e9}, {1.0});
        const auto issues = validate::check<double>(model);
        REQUIRE_FALSE( validate::has_errors(issues) );
        REQUIRE( messages(issues, Level::Warning) ==
                 std::vector<std::string>{"The spectrum goes above 1 GeV (2e+09 eV). The energies are in eV."} );
    }
    SECTION( "a spectrum of all zeros with only cooling is fine" ){
        model.steps = {{1.0, 0.0}};
        model.spectrum = spectrum({1.0, 2.0}, {0.0});
        REQUIRE( validate::check<double>(model).empty() );
    }
}
