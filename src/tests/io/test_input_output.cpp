// Unit tests of the text input and output (nis/io/input.hpp, nis/io/output.hpp)
// and of the file helpers (nis/io/helpers.hpp).

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <Eigen/Core>

#include "nis/model.hpp"
#include "nis/nuclides.hpp"
#include "nis/zai.hpp"
#include "nis/io/helpers.hpp"
#include "nis/io/input.hpp"
#include "nis/io/output.hpp"
#include "../temp_path.hpp"

using namespace nis;
using namespace nis::io;
using nis::io::input::operator<<;
using nis::io::input::operator>>;
using nis::io::output::operator<<;
using nis::io::output::operator>>;

using Catch::Matchers::ContainsSubstring;

namespace {

    // a file in the temp directory, removed at the end of the test
    struct TempFile {
        explicit TempFile(const std::string& name) : path(unique_temp_path(name)) {}
        ~TempFile(){
            std::error_code ec;
            std::filesystem::remove(path, ec);
        }
        std::string str() const { return path.string(); }
        std::filesystem::path path;
    };

    std::string read_all(const std::string& filename){
        std::ifstream in(filename);
        std::ostringstream ss;
        ss << in.rdbuf();
        return ss.str();
    }

    core::BasicModel<double> model_from(const std::string& text){
        std::istringstream is(text);
        return input::Deserialize<double>(is);
    }

    // a directory is not a file, so it cannot be read or written
    std::string a_directory(){
        return std::filesystem::temp_directory_path().string();
    }
}

TEST_CASE( "input::Serialize of a model with steps and a spectrum", "[input]" ) {
    core::BasicModel<double> model;
    model.dt = 10.0;
    model.steps = {{10.0, 1e14}, {20.0, std::nullopt}};
    model.nuclides = {{"Co59", 2.5}};
    model.spectrum = std::make_shared<core::Spectrum<double>>(std::vector<double>{1.0, 2.0}, std::vector<double>{3.0});

    std::ostringstream os;
    input::Serialize<double>(os, model);
    REQUIRE( os.str() == "dt 10 1e+14\ndt 20\n\nnuclides\n    Co59 2.5\n\nspectrum\n    1 2 \n    3 \n" );
}

TEST_CASE( "input::Serialize of a model with no steps writes dt", "[input]" ) {
    core::BasicModel<double> model;
    model.dt = 5.0;
    model.nuclides = {{"H3", 1.0}, {"He3", 2.0}};

    std::ostringstream os;
    os << model;
    // no spectrum block
    REQUIRE( os.str() == "dt 5\n\nnuclides\n    H3 1\n    He3 2\n" );

    // read again: one step of dt with no flux
    const auto again = model_from(os.str());
    REQUIRE( again.dt == 5.0 );
    REQUIRE( again.steps.size() == 1 );
    REQUIRE_FALSE( again.steps[0].flux.has_value() );
    REQUIRE( again.nuclides == model.nuclides );
}

TEST_CASE( "input::Deserialize skips comments and empty lines", "[input]" ) {
    const auto model = model_from("# a comment\n\ndt 3 0\n#\nnuclides\n    U235 7\n# end of the nuclides\n");
    REQUIRE( model.dt == 3.0 );
    REQUIRE( model.steps.size() == 1 );
    REQUIRE( model.steps[0].flux == 0.0 );
    REQUIRE( model.nuclides == std::map<std::string, double>{{"U235", 7.0}} );
    // a comment ends the block of nuclides, so a nuclide after it is an error, it is not left out
    REQUIRE_THROWS_WITH( model_from("dt 3 0\n\nnuclides\n    U235 7\n# more\n    U238 8\n"), ContainsSubstring("U238 8") );
}

TEST_CASE( "input::Deserialize of an empty stream is an empty model", "[input]" ) {
    const auto model = model_from("");
    REQUIRE( model.nuclides.empty() );
    REQUIRE( model.steps.empty() );
    REQUIRE( model.spectrum == nullptr );
}

TEST_CASE( "input::Deserialize: the first dt is the dt of the model", "[input]" ) {
    const auto model = model_from("dt 1\ndt 2 5e10\ndt 3\n");
    REQUIRE( model.dt == 1.0 );
    REQUIRE( model.steps.size() == 3 );
    REQUIRE( model.steps[1].dt == 2.0 );
    REQUIRE( model.steps[1].flux == 5e10 );
}

TEST_CASE( "input::Deserialize: a comment ends the spectrum block", "[input]" ) {
    // the values are not read, so the spectrum has no values and is not valid
    REQUIRE_THROWS_AS( model_from("spectrum\n    1 2\n# no values\n"), std::invalid_argument );
    // a spectrum with one energy too many is not valid
    REQUIRE_THROWS_AS( model_from("spectrum\n    1 2 3\n    1\n"), std::invalid_argument );
    // the block ends after its two lines
    const auto model = model_from("spectrum\n    1 2\n    5\nnuclides\n    H3 1\n");
    REQUIRE( model.spectrum->y() == std::vector<double>{5.0} );
    REQUIRE( model.nuclides.at("H3") == 1.0 );
}

TEST_CASE( "input::Deserialize: bad numbers give an exception", "[input]" ) {
    REQUIRE_THROWS_AS( model_from("nuclides\n    H3 abc\n"), std::invalid_argument );
    REQUIRE_THROWS_AS( model_from("spectrum\n    1 x\n    1\n"), std::invalid_argument );
}

TEST_CASE( "input::Deserialize: a nuclide with no atoms gives an exception", "[input]" ) {
    // the atoms of the line before must not be used for it
    REQUIRE_THROWS_WITH( model_from("nuclides\n    H3 1\n    Co60\n"), ContainsSubstring("Co60") );
    REQUIRE_THROWS_AS( model_from("nuclides\n    Co60\n"), std::invalid_argument );
}

TEST_CASE( "input::Deserialize: a dt line with no time gives an exception", "[input]" ) {
    REQUIRE_THROWS_WITH( model_from("dt\n"), ContainsSubstring("dt") );
    REQUIRE_THROWS_AS( model_from("dt abc\n"), std::invalid_argument );
    // a dt with no space before the number
    REQUIRE_THROWS_WITH( model_from("dt3600\n"), ContainsSubstring("dt3600") );
}

TEST_CASE( "output::Serialize and Deserialize of a result", "[output]" ) {
    core::ModelResult<double> result;
    result.nuclides = {{"Co60", 1.5e10}, {"Ni60", 2.0}};

    std::ostringstream os;
    output::Serialize<double>(os, result);
    REQUIRE( os.str() == "\nnuclides\n    Co60 1.5e+10\n    Ni60 2\n" );

    std::istringstream is("# a result\n" + os.str());
    const auto again = output::Deserialize<double>(is);
    REQUIRE( again.nuclides == result.nuclides );

    // the same with the stream operators
    std::ostringstream os2;
    os2 << result;
    REQUIRE( os2.str() == os.str() );
    std::istringstream is2(os2.str());
    core::ModelResult<double> read;
    is2 >> read;
    REQUIRE( read.nuclides == result.nuclides );
}

TEST_CASE( "output::Deserialize skips other blocks and comments", "[output]" ) {
    std::istringstream is("activity\n    total 3\n\nnuclides\n    H3 4\n# a comment does not end the block\n    H1 9 # atoms\n\ndecay_heat\n    total 2\n");
    const auto result = output::Deserialize<double>(is);
    REQUIRE( result.nuclides == std::map<std::string, double>{{"H1", 9.0}, {"H3", 4.0}} );

    std::istringstream bad("nuclides\n    H3\n");
    REQUIRE_THROWS_AS( output::Deserialize<double>(bad), std::invalid_argument );
}

TEST_CASE( "output::Deserialize reads Windows line ends and spaces at the end", "[output]" ) {
    std::istringstream is("nuclides \r\n    Co60 5\r\n\r\nactivity\r\n");
    REQUIRE( output::Deserialize<double>(is).nuclides == std::map<std::string, double>{{"Co60", 5.0}} );
}

TEST_CASE( "output::Deserialize gives an error for a line that is not valid", "[output]" ) {
    // each of these gave a wrong number of atoms with no message
    for(const std::string text: {"nuclides\n    Co60 1D20\n", "nuclides\n    Co60 1 2\n", "nuclides\n    Co60 1\n    Co60 2\n",
                                 "step 1\n\nnuclides\n    H1 1\n\nstep 2\n\nnuclides\n    H2 1\n"}){
        INFO( text );
        std::istringstream is(text);
        REQUIRE_THROWS_AS( output::Deserialize<double>(is), std::invalid_argument );
    }
}

TEST_CASE( "input::Deserialize gives an error for a nuclide or a spectrum that is given two times", "[input]" ) {
    REQUIRE_THROWS_WITH( model_from("dt 1\n\nnuclides\n    H3 1\n    H3 2\n"), ContainsSubstring("H3") );
    // in two blocks too
    REQUIRE_THROWS_AS( model_from("nuclides\n    H3 1\n\nnuclides\n    H3 2\n"), std::invalid_argument );
    REQUIRE_THROWS_WITH( model_from("spectrum\n    1 2\n    5\n\nspectrum\n    1 2\n    6\n"), ContainsSubstring("two times") );
    // two blocks with different nuclides are correct
    REQUIRE( model_from("nuclides\n    H3 1\n\nnuclides\n    H2 2\n").nuclides.size() == 2 );
}

TEST_CASE( "vector_from_inventory and inventory_from_vector with the sink and a threshold", "[inventory_from_vector]" ) {
    Eigen::VectorX<double> vec = Eigen::VectorX<double>::Zero(data::ZAI_SIZE);
    vec(data::ZAI_MAP.at(10030)) = 5.0;
    vec(data::ZAI_MAP.at(270600)) = 0.5;
    vec(data::SINK_INDEX) = 2.0;

    const auto all = helpers::inventory_from_vector<double>(vec);
    REQUIRE( all == std::map<std::string, double>{{"H3", 5.0}, {"Co60", 0.5}, {zai::SINK_NAME, 2.0}} );

    // a value must be above the threshold to be kept
    const auto above = helpers::inventory_from_vector<double>(vec, 0.5);
    REQUIRE( above == std::map<std::string, double>{{"H3", 5.0}, {zai::SINK_NAME, 2.0}} );

    // the sink name is not a nuclide, so it is not put back
    const Eigen::VectorX<double> back = helpers::vector_from_inventory<double>(all);
    REQUIRE( back(data::ZAI_MAP.at(10030)) == 5.0 );
    REQUIRE( back(data::SINK_INDEX) == 0.0 );
}

TEST_CASE( "to_file and from_file write and read a model", "[helpers]" ) {
    TempFile file("nis_test_to_file.inp");
    core::BasicModel<double> model;
    model.dt = 7.0;
    model.nuclides = {{"H3", 3.0}};
    helpers::to_file<double, core::BasicModel>(model, file.str());
    REQUIRE( read_all(file.str()) == "dt 7\n\nnuclides\n    H3 3\n" );

    const auto again = helpers::from_file<double, core::BasicModel>(file.str());
    REQUIRE( again.dt == 7.0 );
    REQUIRE( again.nuclides == model.nuclides );

    // a result too
    TempFile result_file("nis_test_to_file.out");
    helpers::to_file<double, core::ModelResult>(core::ModelResult<double>{{{"He4", 1.0}}}, result_file.str());
    REQUIRE( helpers::from_file<double, core::ModelResult>(result_file.str()).nuclides.at("He4") == 1.0 );
}

TEST_CASE( "from_file and to_file with a file that cannot be opened", "[helpers]" ) {
    REQUIRE_THROWS_WITH( (helpers::from_file<double, core::BasicModel>("no_such_dir/no_such_file.inp")),
                         ContainsSubstring("Error opening file: no_such_dir/no_such_file.inp") );
    REQUIRE_THROWS_WITH( (helpers::to_file<double, core::BasicModel>(core::BasicModel<double>{}, a_directory())),
                         ContainsSubstring("Error opening file") );
}

TEST_CASE( "read_input_file and write_input_file with bad file names", "[helpers]" ) {
    REQUIRE_THROWS_WITH( helpers::read_input_file<double>("no_such_dir/no_such_file.inp"),
                         ContainsSubstring("Cannot open the input file: no_such_dir/no_such_file.inp") );
    REQUIRE_THROWS_WITH( helpers::write_input_file<double>(json::Input<double>{}, a_directory()),
                         ContainsSubstring("Cannot write the input file") );
    // some systems open a directory: this must not give an empty input, and it is the same error as for a missing file
    REQUIRE_THROWS_AS( helpers::read_input_file<double>(a_directory()), std::invalid_argument );
    REQUIRE_THROWS_WITH( helpers::read_input_file<double>(a_directory()), ContainsSubstring("folder") );
    REQUIRE_THROWS_AS( (helpers::from_file<double, core::BasicModel>(a_directory())), std::runtime_error );
}

TEST_CASE( "read_text reads all of a long file", "[helpers]" ) {
    TempFile file("nis_test_long.txt");
    // around the size of the part that is read at one time, and no text
    for(const std::size_t size: {0, 1, 65535, 65536, 65537, 200000}){
        std::string text(size, 'x');
        for(std::size_t i = 0; i < size; i += 7){
            text[i] = static_cast<char>('a' + i % 26);
        }
        std::ofstream(file.path, std::ios::binary) << text;
        REQUIRE( helpers::read_text<std::runtime_error>(file.str(), "") == text );
    }
}

TEST_CASE( "a write to a full disk gives an error", "[helpers]" ) {
    if(!std::filesystem::exists("/dev/full")){
        SKIP( "needs /dev/full" );
    }
    json::Input<double> input;
    input.model.nuclides = {{"H3", 1.0}};
    REQUIRE_THROWS_AS( helpers::write_input_file<double>(input, "/dev/full"), std::runtime_error );
    REQUIRE_THROWS_AS( (helpers::to_file<double, core::BasicModel>(input.model, "/dev/full")), std::runtime_error );
}

TEST_CASE( "to_file keeps the full precision", "[helpers]" ) {
    TempFile file("nis_test_precision.inp");
    core::BasicModel<double> model;
    model.dt = 1.0/3.0;
    model.nuclides = {{"H3", 1.0/7.0}};
    helpers::to_file<double, core::BasicModel>(model, file.str());
    const auto again = helpers::from_file<double, core::BasicModel>(file.str());
    REQUIRE( again.dt == model.dt );
    REQUIRE( again.nuclides == model.nuclides );
}

TEST_CASE( "write_input_file in the text format, read again", "[helpers]" ) {
    TempFile file("nis_test_write_input.inp");
    json::Input<double> input;
    input.model.dt = 1.0/3.0;
    input.model.steps = {{1.0/3.0, 1e14}};
    input.model.nuclides = {{"Co59", 0.1}};
    input.threshold = 5.0;
    helpers::write_input_file<double>(input, file.str());

    // the text format: full precision, and no threshold
    const auto again = helpers::read_input_file<double>(file.str());
    REQUIRE( again.model.dt == input.model.dt );
    REQUIRE( again.model.steps[0].flux == 1e14 );
    REQUIRE( again.model.nuclides == input.model.nuclides );
    REQUIRE_FALSE( again.threshold.has_value() );

    // a name that ends in .json gives JSON, with the threshold
    TempFile json_file("nis_test_write_input.json");
    helpers::write_input_file<double>(input, json_file.str());
    REQUIRE( read_all(json_file.str()).front() == '{' );
    REQUIRE( helpers::read_input_file<double>(json_file.str()).threshold == 5.0 );
}
