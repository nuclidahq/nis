#include <filesystem>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <cmath>
#include <iostream>
#include <limits>
#include <map>

#include <Eigen/Core>

#include "nis/nuclides.hpp"
#include "nis/model.hpp"
#include "nis/util.hpp"
#include "nis/zai.hpp"
#include "nis/io/helpers.hpp"

using namespace nis;
using namespace nis::io;
using nis::io::input::operator<<;
using nis::io::input::operator>>;
using nis::io::output::operator<<;
using nis::io::output::operator>>;

TEST_CASE( "Vec to inventory", "[vector_from_inventory]" ) {
    const std::map<std::string, double> inv = {
        {"He3", 23.4},
        {"Mg27", 78.345e4},
        {"Xe123", 45.67},
        {"NotValid", 235.07},
        // empty string should not be a problem
        {"", 1.03},
    };
    const Eigen::VectorX<double> vec = helpers::vector_from_inventory<double>(inv);

    const int he3_index = data::ZAI_MAP.at(20030);
    const int mg27_index = data::ZAI_MAP.at(120270);
    const int Xe123_index = data::ZAI_MAP.at(541230);

    REQUIRE( vec.size() == data::ZAI_SIZE );
    REQUIRE( vec(he3_index) == 23.4 );
    REQUIRE( vec(mg27_index) == 78.345e4 );
    REQUIRE( vec(Xe123_index) == 45.67 );
    // REQUIRE( vec(sink_index) == 235.07 );
    for(int i=0;i<vec.size();++i){
        if((i != he3_index) && (i != mg27_index) && (i != Xe123_index)){
            REQUIRE( vec(i) == 0.0 );
        }
    }
}

TEST_CASE( "Inventory to vec", "[inventory_from_vector]" ) {
    const int he3_index = data::ZAI_MAP.at(20030);
    const int mg27_index = data::ZAI_MAP.at(120270);
    const int Xe123_index = data::ZAI_MAP.at(541230);
    Eigen::VectorX<double> vec = Eigen::VectorX<double>::Zero(data::ZAI_SIZE);
    vec(he3_index) = 23.4;
    vec(mg27_index) = 78.345e4;
    vec(Xe123_index) = 45.67;
    vec(data::SINK_INDEX) = 235.07;

    const std::map<std::string, double> inv = helpers::inventory_from_vector<double>(vec);

    REQUIRE( inv.size() == 4 );
    REQUIRE( inv.at("SINK") == 235.07 );
    REQUIRE( inv.at("He3") == 23.4 );
    REQUIRE( inv.at("Mg27") == 78.345e4 );
    REQUIRE( inv.at("Xe123")  == 45.67 );
}
TEST_CASE( "Input with spectrum and steps", "[input]" ) {
    std::istringstream is(
        "dt 3600 1e+14\n"
        "dt 60 0\n"
        "dt 3e+06\n"
        "\n"
        "nuclides\n"
        "    Co59 1e+20\n"
        "\n"
        "spectrum\n"
        "    0 10 20\n"
        "    5e+15 1e+15\n");
    core::BasicModel<double> model;
    is >> model;

    // the first step is also dt
    REQUIRE( model.dt == 3600.0 );
    REQUIRE( model.nuclides.size() == 1 );
    REQUIRE( model.nuclides.at("Co59") == 1e20 );
    REQUIRE( model.spectrum != nullptr );
    REQUIRE( model.spectrum->x() == std::vector<double>{0.0, 10.0, 20.0} );
    REQUIRE( model.spectrum->y() == std::vector<double>{5e15, 1e15} );
    REQUIRE( model.steps.size() == 3 );
    REQUIRE( model.steps[0].dt == 3600.0 );
    REQUIRE( model.steps[0].flux == 1e14 );
    REQUIRE( model.steps[1].dt == 60.0 );
    REQUIRE( model.steps[1].flux == 0.0 );
    REQUIRE( model.steps[2].dt == 3e6 );
    REQUIRE_FALSE( model.steps[2].flux.has_value() );

    // write it and read it again
    std::ostringstream os;
    os << model;
    std::istringstream again(os.str());
    core::BasicModel<double> copy;
    again >> copy;
    REQUIRE( copy.dt == model.dt );
    REQUIRE( copy.nuclides == model.nuclides );
    REQUIRE( copy.steps.size() == 3 );
    for(std::size_t i = 0; i < 3; ++i){
        REQUIRE( copy.steps[i].dt == model.steps[i].dt );
        REQUIRE( copy.steps[i].flux == model.steps[i].flux );
    }
}

TEST_CASE( "The indent of the input does not matter", "[input]" ) {
    for(const std::string indent: {"", " ", "  ", "    ", "        ", "\t"}){
        std::istringstream is("dt 10\n\nnuclides\n" + indent + "Co59 1e+20\n" + indent + "H3 2\n\n"
                              "spectrum\n" + indent + "0 10 20\n" + indent + "5e+15 1e+15\n");
        core::BasicModel<double> model;
        is >> model;
        REQUIRE( model.nuclides == std::map<std::string, double>{{"Co59", 1e20}, {"H3", 2.0}} );
        REQUIRE( model.spectrum->x() == std::vector<double>{0.0, 10.0, 20.0} );
        REQUIRE( model.spectrum->y() == std::vector<double>{5e15, 1e15} );
    }
}

TEST_CASE( "A line with only whitespace ends a block of the input", "[input]" ) {
    // else the spectrum line is read as a nuclide, and the run is decay only with no error
    for(const std::string blank: {"", " ", "  ", "    ", "      ", "\t", " \t "}){
        std::istringstream is("dt 10 1e18\n" + blank + "\nnuclides\n    U235 1e22\n" + blank + "\n"
                              "spectrum\n    0.02 0.03\n    1e14\n" + blank + "\ndt 20\n");
        core::BasicModel<double> model;
        is >> model;
        REQUIRE( model.nuclides == std::map<std::string, double>{{"U235", 1e22}} );
        REQUIRE( model.spectrum != nullptr );
        REQUIRE( model.spectrum->x() == std::vector<double>{0.02, 0.03} );
        REQUIRE( model.spectrum->y() == std::vector<double>{1e14} );
        REQUIRE( model.steps.size() == 2 );

        // the same for a result
        std::istringstream result_is("nuclides\n    H3 5\n" + blank + "\nactivity\n    total 7\n");
        core::ModelResult<double> result;
        result_is >> result;
        REQUIRE( result.nuclides == std::map<std::string, double>{{"H3", 5.0}} );
    }
}

TEST_CASE( "Input with one dt", "[input]" ) {
    std::istringstream is("dt 10\n\nnuclides\n    H3 1e+10\n");
    core::BasicModel<double> model;
    is >> model;
    REQUIRE( model.dt == 10.0 );
    REQUIRE( model.steps.size() == 1 );
    REQUIRE_FALSE( model.steps[0].flux.has_value() );
    REQUIRE( model.spectrum == nullptr );
}

TEST_CASE( "Input with no uncertainty section", "[input][uncertainty]" ) {
    std::istringstream is("dt 10\n\nnuclides\n    H3 1e+10\n");
    core::BasicModel<double> model;
    is >> model;
    // the linear method is the default
    REQUIRE( model.uncertainty.method == "linear" );
    REQUIRE( model.uncertainty.flux == 0.0 );
    REQUIRE( model.uncertainty.reactions.empty() );
    REQUIRE_FALSE( model.uncertainty.samples.has_value() );
    REQUIRE_FALSE( model.uncertainty.given );
    // and the deck stays as it is
    std::ostringstream os;
    os << model;
    REQUIRE( os.str().find("uncertainty") == std::string::npos );
}

TEST_CASE( "Input with an uncertainty section", "[input][uncertainty]" ) {
    const std::string text =
        "dt 10\n"
        "\n"
        "uncertainty\n"
        "    method monte-carlo\n"
        "    # a comment\n"
        "    flux 0.02\n"
        "    default_reaction 0.1\n"
        "    reaction Co59 102 0.05\n"
        "    reaction Fe56 5 0.2 Mn54\n"
        "    samples 1000\n"
        "    seed 7\n"
        "    sampling random\n"
        "    threads 2\n"
        "    budget 5\n"
        "\n"
        "nuclides\n"
        "    H3 1e+10\n";
    std::istringstream is(text);
    core::BasicModel<double> model;
    is >> model;
    const auto check = [](const core::UncertaintyInput<double>& u){
        REQUIRE( u.method == "monte-carlo" );
        REQUIRE( u.flux == 0.02 );
        REQUIRE( u.default_reaction == 0.1 );
        REQUIRE( u.reactions.size() == 2 );
        REQUIRE( u.reactions[1].fields == std::vector<std::string>{"Fe56", "5", "0.2", "Mn54"} );
        REQUIRE( u.samples == 1000 );
        REQUIRE( u.seed == 7ULL );
        REQUIRE( u.sampling == std::string("random") );
        REQUIRE( u.threads == 2 );
        REQUIRE( u.budget == 5 );
    };
    check(model.uncertainty);
    REQUIRE( model.uncertainty.reactions[0].line == 8 );
    REQUIRE( model.nuclides.at("H3") == 1e10 );

    // write it and read it again
    std::ostringstream os;
    os << model;
    std::istringstream again(os.str());
    core::BasicModel<double> copy;
    again >> copy;
    check(copy.uncertainty);
}

TEST_CASE( "Input with an uncertainty section is the same when it is written and read again", "[input][uncertainty]" ) {
    const auto round_trip = [](const std::string& section){
        std::istringstream is("dt 10\n\nnuclides\n    H3 1e+10\n\nuncertainty\n" + section);
        core::BasicModel<double> model;
        is >> model;
        REQUIRE( model.uncertainty.given );
        std::ostringstream os;
        os << model;
        std::istringstream again(os.str());
        core::BasicModel<double> read;
        again >> read;
        REQUIRE( read.uncertainty.given );
        return std::make_pair(model.uncertainty, read.uncertainty);
    };
    // all the digits of the values
    const auto [first, second] = round_trip("    flux 0.0123456789012345\n    default_reaction 0.987654321098765\n");
    REQUIRE( second.flux == first.flux );
    REQUIRE( second.default_reaction == first.default_reaction );
    // the shortest text that gives the same value
    const auto [short_first, short_second] = round_trip("    flux 0.1\n    default_reaction 3e-05\n");
    REQUIRE( short_second.flux == 0.1 );
    REQUIRE( short_second.default_reaction == 3e-05 );
    std::istringstream is("dt 10\n\nnuclides\n    H3 1e+10\n\nuncertainty\n    flux 0.1\n");
    core::BasicModel<double> model;
    is >> model;
    std::ostringstream os;
    os << model;
    REQUIRE( os.str().find("    flux 0.1\n") != std::string::npos );
    // a subnormal value (i.e. set in C++) is also written
    const std::string subnormal = io::input::detail::exact_number(1e-310);
    REQUIRE( std::strtod(subnormal.c_str(), nullptr) == 1e-310 );
    // a section with only the default values is also written
    const auto [given, read] = round_trip("    method linear\n");
    REQUIRE( read.method == "linear" );
}

TEST_CASE( "Input with an uncertainty section that is not correct", "[input][uncertainty]" ) {
    using Catch::Matchers::ContainsSubstring;
    const auto read = [](const std::string& section){
        std::istringstream is("dt 10\n\nnuclides\n    H3 1e+10\n\nuncertainty\n" + section);
        core::BasicModel<double> model;
        is >> model;
        return model;
    };
    REQUIRE_THROWS_WITH( read("    metod linear\n"), ContainsSubstring("input line 7: unknown uncertainty setting metod") );
    REQUIRE_THROWS_WITH( read("    method quick\n"), ContainsSubstring("method must be one of linear, monte-carlo, none") );
    REQUIRE_THROWS_WITH( read("    sampling sobol\n"), ContainsSubstring("sampling must be one of lhs, random") );
    REQUIRE_THROWS_WITH( read("    flux -1\n"), ContainsSubstring("not negative") );
    REQUIRE_THROWS_WITH( read("    flux 1e\n"), ContainsSubstring("flux must be a number") );
    REQUIRE_THROWS_WITH( read("    default_reaction nan\n"), ContainsSubstring("default_reaction must be a number") );
    REQUIRE_THROWS_WITH( read("    samples 1\n"), ContainsSubstring("from 2 to 1000000") );
    REQUIRE_THROWS_WITH( read("    samples 2.5\n"), ContainsSubstring("whole number") );
    REQUIRE_THROWS_WITH( read("    budget -1\n"), ContainsSubstring("whole number") );
    REQUIRE_THROWS_WITH( read("    seed\n"), ContainsSubstring("seed needs one value") );
    // all the 64 bit seeds, and no larger one
    REQUIRE( read("    seed 18446744073709551615\n").uncertainty.seed == std::numeric_limits<unsigned long long>::max() );
    REQUIRE_THROWS_WITH( read("    seed 18446744073709551616\n"), ContainsSubstring("seed must be a whole number") );
    REQUIRE_THROWS_WITH( read("    seed 100000000000000000000\n"), ContainsSubstring("seed must be a whole number") );
    REQUIRE_THROWS_WITH( read("    method linear\n    method none\n"), ContainsSubstring("input line 8: method is given two times") );
    REQUIRE_THROWS_WITH( read("    method linear\n\nuncertainty\n"), ContainsSubstring("uncertainty section is given two times") );
    // the reaction lines are checked by the uncertainty library (uncertainty::reaction_uncertainties)
    REQUIRE( read("    reaction Xx1 102\n").uncertainty.reactions.size() == 1 );
}

// compute_steps keeps the inventory as a vector between the steps (clean_between_steps).
// That gives the same result as the map of names only if the name of each nuclide gives its ZAI again.
TEST_CASE( "The name of each nuclide gives its ZAI and its index again", "[inventory_from_vector]" ) {
    for(int i=0; i<data::MAX_SIZE; ++i){
        const int z = data::ALL_ZAIS[i];
        const std::string name = zai::get_name_from(z);
        REQUIRE( !name.empty() );
        REQUIRE( zai::get_from_name(name) == z );
        REQUIRE( data::ZAI_MAP.at(z) == i );
    }
}

TEST_CASE( "clean_between_steps is the same as the inventory and back", "[clean_between_steps]" ) {
    Eigen::VectorX<double> vec = Eigen::VectorX<double>::Zero(data::ZAI_SIZE);
    for(int i=0; i<vec.size(); ++i){
        switch(i % 5){
            case 0: vec(i) = 1.5e10 + i; break;
            case 1: vec(i) = -1e-3*i; break;
            case 2: vec(i) = 0.0; break;
            case 3: vec(i) = std::nan(""); break;
            default: vec(i) = 1e-30*i; break;
        }
    }
    vec(data::SINK_INDEX) = 7.0;

    const Eigen::VectorX<double> expected = helpers::vector_from_inventory<double>(helpers::inventory_from_vector<double>(vec));
    const Eigen::VectorX<double> cleaned = helpers::clean_between_steps<double>(vec);
    REQUIRE( cleaned.size() == expected.size() );
    for(int i=0; i<vec.size(); ++i){
        REQUIRE( cleaned(i) == expected(i) );
    }
    REQUIRE( cleaned(data::SINK_INDEX) == 0.0 );
}

TEST_CASE( "filter_nuclides keeps the type", "[filter_nuclides]" ) {
    const core::ModelResult<float> result{{{"H1", 1.0f}, {"He4", 0.1f}}};
    const core::ModelResult<float> filtered = core::filter_nuclides<float>(result, 0.5f);
    REQUIRE( filtered.nuclides.size() == 1 );
    REQUIRE( filtered.nuclides.at("H1") == 1.0f );
}

TEST_CASE( "a dt line that is not valid is an error", "[input]" ) {
    for(const std::string line: {"dt", "dt ", "dt abc", "dt abc 0", "dt=60", "dtfoo 123", "dt 60s", "dt 60 abc", "dt 60 0 1"}){
        INFO( line );
        // between two good steps: it must not be left out
        std::istringstream is("dt 3600 0\n" + line + "\ndt 600 0\n\nnuclides\n    Co59 1e+20\n");
        core::BasicModel<double> model;
        REQUIRE_THROWS_AS( is >> model, std::invalid_argument );
    }
}

TEST_CASE( "the dt lines that are valid", "[input]" ) {
    std::istringstream is("dt 3600 1e14\r\ndt\t60   0  \ndt 600\ndt 5 # a comment\ndt 6 2 # a comment\n\nnuclides\n    Co59 1e+20\n");
    core::BasicModel<double> model;
    is >> model;
    REQUIRE( model.dt == 3600.0 );
    REQUIRE( model.steps.size() == 5 );
    REQUIRE( model.steps[0].flux == 1e14 );
    REQUIRE( model.steps[1].dt == 60.0 );
    REQUIRE( model.steps[1].flux == 0.0 );
    REQUIRE( model.steps[2].dt == 600.0 );
    REQUIRE_FALSE( model.steps[2].flux.has_value() );
    REQUIRE( model.steps[3].dt == 5.0 );
    REQUIRE_FALSE( model.steps[3].flux.has_value() );
    REQUIRE( model.steps[4].flux == 2.0 );
}

TEST_CASE( "a line of the input that is not valid is an error", "[input]" ) {
    for(const std::string text: {
            // no atoms: not the atoms of the line before
            "nuclides\n    Fe56 1e20\n    Co60\n",
            "nuclides\n    Co60 1e20 2\n",
            "nuclides\n    Co60 abc\n",
            // not 1 atom
            "nuclides\n    Co60 1D20\n",
            "nuclides\n    Co60 1e999\n",
            // no empty line at the end of the block: not a nuclide with the name dt
            "nuclides\n    Co60 1e20\ndt 60\n",
            // a comment ends the block: Fe56 must not be left out
            "nuclides\n    Co60 1e20\n# more\n    Fe56 1e20\n",
            "DT 60 0\n", "flux 1e14\n", "Nuclides\n    Co60 1e20\n",
            "spectrum\n    1 2 3x\n    1 1\n",
            "spectrum\n    1 2 3\n    1 1\n    1 1\n"}){
        INFO( text );
        std::istringstream is("dt 3600 0\n\n" + text);
        core::BasicModel<double> model;
        REQUIRE_THROWS_AS( is >> model, std::invalid_argument );
    }
}

TEST_CASE( "The line ends of Windows, spaces, tabs and comments do not change the input", "[input]" ) {
    for(const std::string text: {
            "dt 3600 1e14\r\ndt 60 0\r\n\r\nnuclides\r\n    Co59 1e+20\r\n    H3 2\r\n\r\nspectrum\r\n    0 10 20\r\n    5 1\r\n",
            "  dt 3600 1e14\n\tdt 60 0\n\n  nuclides  \n    Co59\t1e+20 # the target\n    H3 2\n\n  spectrum # eV\n    0\t10\t20\n    5\t1 # n/cm2/s\n"}){
        INFO( text );
        std::istringstream is(text);
        core::BasicModel<double> model;
        is >> model;
        REQUIRE( model.steps.size() == 2 );
        REQUIRE( model.steps[0].flux == 1e14 );
        REQUIRE( model.steps[1].flux == 0.0 );
        REQUIRE( model.nuclides == std::map<std::string, double>{{"Co59", 1e20}, {"H3", 2.0}} );
        REQUIRE( model.spectrum != nullptr );
        REQUIRE( model.spectrum->x() == std::vector<double>{0.0, 10.0, 20.0} );
        REQUIRE( model.spectrum->y() == std::vector<double>{5.0, 1.0} );
    }
}

TEST_CASE( "an input with no dt line has a dt of 0", "[input]" ) {
    std::istringstream is("nuclides\n    Co59 1e+20\n");
    core::BasicModel<double> model;
    is >> model;
    REQUIRE( model.steps.empty() );
    REQUIRE( model.dt == 0.0 );
}

TEST_CASE( "from_file throws on missing file", "[helpers]" ) {
    REQUIRE_THROWS_AS( (helpers::from_file<double, core::BasicModel>("no_such_file.inp")), std::runtime_error );
}

TEST_CASE( "to_file and from_file with a model and with a result", "[helpers]" ) {
    const std::string filename = (std::filesystem::temp_directory_path() / "nis_test_to_file.txt").string();
    core::BasicModel<double> model;
    model.dt = 7.0;
    model.nuclides = {{"H3", 3.0}};
    helpers::to_file<double, core::BasicModel>(model, filename);
    REQUIRE( helpers::from_file<double, core::BasicModel>(filename).dt == 7.0 );

    helpers::to_file<double, core::ModelResult>(core::ModelResult<double>{{{"He4", 1.0}}}, filename);
    REQUIRE( helpers::from_file<double, core::ModelResult>(filename).nuclides.at("He4") == 1.0 );
    std::filesystem::remove(filename);
}
