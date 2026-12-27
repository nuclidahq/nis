// Unit tests of the ENDF readers on small tapes made in the test: the paths that the tapes of
// test_reaction.cpp, test_fission_yields.cpp and test_decayheat.cpp do not take (other kinds of
// sections, missing sections, and bad tapes).

#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <ENDFtk.hpp>

#include "nis/nuclides.hpp"
#include "nis/spectrum.hpp"
#include "nis/endf/core.hpp"
#include "nis/endf/decay.hpp"
#include "nis/endf/fission_yields.hpp"
#include "nis/endf/reaction.hpp"
#include "nis/endf/reaction_cache.hpp"
#include "../temp_path.hpp"

using namespace nis;
using namespace nis::endf;

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::Equals;

namespace {

    // a file in the temp directory, removed at the end of the test
    class TempFile {
    public:
        explicit TempFile(const std::string& name, const std::string& content = "")
            : path_(unique_temp_path(name)){
            std::ofstream out(path_, std::ios::binary);
            out << content;
        }
        ~TempFile(){
            std::error_code ec;
            std::filesystem::remove(path_, ec);
        }
        TempFile(const TempFile&) = delete;
        TempFile& operator=(const TempFile&) = delete;
        std::string path() const { return path_.string(); }
    private:
        std::filesystem::path path_;
    };

    // --- a small ENDF writer: each record is 66 characters of fields, then MAT, MF and MT ---

    std::string number(double value){
        // 1.000000e+07 -> 1.000000+7
        char text[32];
        std::snprintf(text, sizeof(text), "%.6e", value);
        const std::string s(text);
        const auto e = s.find('e');
        const std::string exponent = std::to_string(std::stoi(s.substr(e + 2)));
        return s.substr(0, e) + s[e + 1] + exponent;
    }

    std::string record(const std::vector<std::string>& fields, int mat, int mf, int mt){
        std::ostringstream os;
        for(const auto& f: fields){
            os << std::setw(11) << f;
        }
        std::string content = os.str();
        content.resize(66, ' ');
        std::ostringstream line;
        line << content << std::setw(4) << mat << std::setw(2) << mf << std::setw(3) << mt << "     \n";
        return line.str();
    }

    std::string send(int mat, int mf){
        return record({}, mat, mf, 0);
    }

    std::string fend(int mat){
        return record({}, mat, 0, 0);
    }

    std::string mend(){
        return record({}, 0, 0, 0);
    }

    std::string tend(){
        return record({}, -1, 0, 0);
    }

    std::string tpid(){
        return record({"nis test tape"}, 1, 0, 0);
    }

    // MF=1 MT=451 with no text and a directory of the sections
    std::string mf1(double za, double awr, int mat, const std::vector<std::pair<int, int>>& sections, int liso = 0){
        std::string s;
        s += record({number(za), number(awr), "0", "0", "0", "0"}, mat, 1, 451);
        s += record({number(0.0), number(0.0), "0", std::to_string(liso), "0", "6"}, mat, 1, 451);
        s += record({number(1.0), number(2e7), "0", "0", "10", "8"}, mat, 1, 451);
        s += record({number(0.0), number(0.0), "0", "0", "0", std::to_string(sections.size())}, mat, 1, 451);
        for(const auto& [mf, mt]: sections){
            s += record({"", "", std::to_string(mf), std::to_string(mt), "5", "0"}, mat, 1, 451);
        }
        s += send(mat, 1);
        s += fend(mat);
        return s;
    }

    // the interpolation and the (energy, value) pairs of a TAB1 record
    std::string tab1_data(const std::vector<double>& energies, const std::vector<double>& values,
                          int interpolation, int mat, int mf, int mt){
        std::string s = record({std::to_string(energies.size()), std::to_string(interpolation)}, mat, mf, mt);
        std::vector<std::string> fields;
        for(std::size_t i = 0; i < energies.size(); ++i){
            fields.push_back(number(energies[i]));
            fields.push_back(number(values[i]));
            if(fields.size() == 6){
                s += record(fields, mat, mf, mt);
                fields.clear();
            }
        }
        if(!fields.empty()){
            s += record(fields, mat, mf, mt);
        }
        return s;
    }

    // one MF=3 section, with LR for an inelastic level
    std::string mf3(double za, double awr, int mat, int mt, const std::vector<double>& energies,
                    const std::vector<double>& values, int lr = 0, int interpolation = 1){
        std::string s = record({number(za), number(awr), "0", "0", "0", "0"}, mat, 3, mt);
        s += record({number(0.0), number(0.0), "0", std::to_string(lr), "1", std::to_string(energies.size())}, mat, 3, mt);
        s += tab1_data(energies, values, interpolation, mat, 3, mt);
        s += send(mat, 3);
        return s;
    }

    struct Product {
        int izap;
        int lfs;
        std::vector<double> energies;
        std::vector<double> values;
    };

    // one MF=10 section
    std::string mf10(double za, double awr, int mat, int mt, const std::vector<Product>& products){
        std::string s = record({number(za), number(awr), "0", "0", std::to_string(products.size()), "0"}, mat, 10, mt);
        for(const auto& p: products){
            s += record({number(0.0), number(0.0), std::to_string(p.izap), std::to_string(p.lfs), "1",
                         std::to_string(p.energies.size())}, mat, 10, mt);
            s += tab1_data(p.energies, p.values, 1, mat, 10, mt);
        }
        s += send(mat, 10);
        return s;
    }

    const std::vector<double> E = {1.0, 1e6, 2e7};

    // Li7: elastic (not used), a level that does not break up, and one that breaks up as (n,na)
    std::string li7(int interpolation = 1){
        return mf1(3007.0, 6.955, 325, {{3, 2}, {3, 51}, {3, 52}})
            + mf3(3007.0, 6.955, 325, 2, E, {1.0, 1.0, 1.0})
            + mf3(3007.0, 6.955, 325, 51, E, {0.0, 0.2, 0.2})
            + mf3(3007.0, 6.955, 325, 52, E, {0.0, 0.3, 0.3}, 22, interpolation)
            + fend(325) + mend();
    }

    // U235: fission, and (n,g) with MF=10 data for U236 and for a product that is not the residual
    std::string u235(){
        return mf1(92235.0, 233.02, 9228, {{3, 18}, {3, 102}, {10, 102}})
            + mf3(92235.0, 233.02, 9228, 18, E, {500.0, 1.0, 1.0})
            + mf3(92235.0, 233.02, 9228, 102, E, {90.0, 0.1, 0.1})
            + fend(9228)
            + mf10(92235.0, 233.02, 9228, 102, {{92236, 0, E, {80.0, 0.1, 0.1}}, {92237, 0, E, {1.0, 1.0, 1.0}}})
            + fend(9228) + mend();
    }

    // a nuclide NIS does not track
    std::string untracked(){
        return mf1(118299.0, 297.0, 9999, {{3, 102}})
            + mf3(118299.0, 297.0, 9999, 102, E, {1.0, 1.0, 1.0})
            + fend(9999) + mend();
    }

    std::string reaction_tape(){
        return tpid() + li7() + u235() + untracked() + tend();
    }

    void check_reaction_tape_data(const ReactionData& data){
        REQUIRE( data.size() == 4 );
        // the level that breaks up is the reaction of its products
        REQUIRE( data[0].parent_zai == 30070 );
        REQUIRE( data[0].mt_number == 22 );
        REQUIRE( data[0].energies == E );
        REQUIRE( data[0].values == std::vector<double>{0.0, 0.3, 0.3} );
        REQUIRE( data[0].final_state == ALL_STATES );
        // fission has no MF=10 data, as it has no residual
        REQUIRE( data[1].parent_zai == 922350 );
        REQUIRE( data[1].mt_number == FISSION_MT );
        REQUIRE( data[2].mt_number == 102 );
        REQUIRE( data[2].final_state == ALL_STATES );
        // only the residual of MF=10
        REQUIRE( data[3].mt_number == 102 );
        REQUIRE( data[3].final_state == 0 );
        REQUIRE( data[3].values == std::vector<double>{80.0, 0.1, 0.1} );
    }

    // MF=1 MT=451 (LISO=1) and MF=8 MT=454 with 2 energies, the same as test_fission_yields.cpp
    const std::string yield_tape = R"(
 test fission yield tape                                             1 0  0    0
 9.524200+4 2.400000+2          0          0          0          09547 1451    1
 0.000000+0 0.000000+0          0          1          0          69547 1451    2
 1.000000+0 0.000000+0          0          0          0          09547 1451    3
 0.000000+0 0.000000+0          0          0          0          19547 1451    4
 test                                                             9547 1451    5
                                1        451          5          09547 1451    6
                                                                  9547 1  099999
                                                                  9547 0  0    0
 9.524200+4 2.400000+2          2          0          0          09547 8454    1
 2.530000-2 0.000000+0          0          0         12          39547 8454    2
 5.413500+4 0.000000+0 1.000000-2 1.000000-3 5.513700+4 0.000000+09547 8454    3
 6.000000-2 1.000000-3 5.613700+4 1.000000+0 2.000000-3 0.000000+09547 8454    4
 1.400000+7 0.000000+0          2          0         12          39547 8454    5
 5.413500+4 0.000000+0 3.000000-2 1.000000-3 5.513700+4 0.000000+09547 8454    6
 5.000000-2 1.000000-3 5.613700+4 1.000000+0 4.000000-3 0.000000+09547 8454    7
                                                                  9547 8  099999
                                                                  9547 0  0    0
                                                                     0 0  0    0
                                                                    -1 0  0    0
)";

    // the lines of the yield tape (without the first empty line), so a test can change some
    std::vector<std::string> yield_lines(){
        std::vector<std::string> lines;
        std::istringstream is(yield_tape.substr(1));
        std::string line;
        while(std::getline(is, line)){
            lines.push_back(line);
        }
        return lines;
    }

    std::string join(const std::vector<std::string>& lines){
        std::string s;
        for(const auto& l: lines){
            s += l + "\n";
        }
        return s;
    }

    // the yield tape with no MF=1 (its 8 lines)
    std::string yields_without_mf1(){
        auto lines = yield_lines();
        lines.erase(lines.begin() + 1, lines.begin() + 9);
        return join(lines);
    }

    FissionYieldData yields_of(const std::string& tape){
        return read_fission_yields_from_tape(njoy::ENDFtk::tree::Tape(tape));
    }
}

TEST_CASE( "The ENDF writer of the tests makes ENDF numbers and records", "[endf]" ) {
    REQUIRE( number(1.0) == "1.000000+0" );
    REQUIRE( number(2e7) == "2.000000+7" );
    REQUIRE( number(0.0253) == "2.530000-2" );
    REQUIRE( record({"1", "2"}, 325, 3, 2).size() == 81 );
}

TEST_CASE( "read_reaction_data_from_tape: breakup levels, fission, MF=10 products and a nuclide we do not track", "[endf]" ) {
    check_reaction_tape_data(read_reaction_data_from_tape(njoy::ENDFtk::tree::Tape(reaction_tape())));
}

TEST_CASE( "read_reaction_data_from_file: the same, with CRLF line ends and empty lines", "[endf]" ) {
    std::string crlf;
    std::istringstream is(reaction_tape());
    std::string line;
    while(std::getline(is, line)){
        crlf += line + "\r\n";
        // an empty line after the TPID and after each MEND
        if(line.substr(66, 4) == "   0" || line.substr(66, 4) == "   1"){
            crlf += "\r\n";
        }
    }
    const TempFile file("nis_test_crlf_tape.endf", crlf);
    check_reaction_tape_data(read_reaction_data_from_file(file.path()));
}

TEST_CASE( "read_reaction_data_from_file: a line that is too short is an error", "[endf]" ) {
    // too short for the MAT number
    const TempFile short_mat("nis_test_short_mat.endf", tpid() + "short line\n");
    REQUIRE_THROWS_WITH( read_reaction_data_from_file(short_mat.path()), Equals("ENDF line is too short: 'short line'") );
    // a MAT number, but no MT
    const std::string no_mt = std::string(66, ' ') + "325 3";
    const TempFile short_mt("nis_test_short_mt.endf", tpid() + no_mt + "\n");
    REQUIRE_THROWS_WITH( read_reaction_data_from_file(short_mt.path()), Equals("ENDF line is too short: '" + no_mt + "'") );
}

TEST_CASE( "read_reaction_data_from_file: a material with no MF=3 has no reactions", "[endf]" ) {
    const TempFile file("nis_test_no_mf3.endf", yield_tape.substr(1));
    REQUIRE( read_reaction_data_from_file(file.path()).empty() );
}

TEST_CASE( "read_reaction_data: only INT=1 cross sections", "[endf]" ) {
    const njoy::ENDFtk::tree::Tape tape(tpid() + li7(2) + tend());
    REQUIRE_THROWS_WITH( read_reaction_data_from_tape(tape),
                         Equals("Only INT=1 (histogram) cross sections are supported, found INT=2 for ZAI=30070 MF=3 MT=52") );
}

TEST_CASE( "construct_reaction_matrix_from_tape and _from_file", "[endf]" ) {
    const core::Spectrum<double> spectrum(E, {1e10, 1e12});
    const std::string text = reaction_tape();
    const Eigen::SparseMatrix<double> expected = construct_reaction_matrix(
        read_reaction_data_from_tape(njoy::ENDFtk::tree::Tape(text)), spectrum);
    REQUIRE( expected.nonZeros() > 0 );

    const Eigen::SparseMatrix<double> from_tape = construct_reaction_matrix_from_tape(njoy::ENDFtk::tree::Tape(text), spectrum);
    const TempFile file("nis_test_matrix_tape.endf", text);
    const Eigen::SparseMatrix<double> from_file = construct_reaction_matrix_from_file(file.path(), spectrum);
    REQUIRE( Eigen::SparseMatrix<double>(from_tape - expected).norm() == 0.0 );
    REQUIRE( Eigen::SparseMatrix<double>(from_file - expected).norm() == 0.0 );
}

TEST_CASE( "get_parent_zai needs MF=1 MT=451", "[endf]" ) {
    const njoy::ENDFtk::tree::Tape with_mf1(reaction_tape());
    REQUIRE( get_parent_zai(with_mf1.material(9228).front()) == 922350 );
    const njoy::ENDFtk::tree::Tape without_mf1(yields_without_mf1());
    REQUIRE_THROWS_WITH( get_parent_zai(without_mf1.material(9547).front()),
                         Equals("Material has no MF=1 MT=451 section, cannot get the parent ZAI") );
}

TEST_CASE( "read_fission_yields: the isomer of the parent from LISO, or the ground state", "[endf]" ) {
    REQUIRE( yields_of(yield_tape.substr(1)).count(952421) == 1 );
    // no MF=1
    REQUIRE( yields_of(yields_without_mf1()).count(952420) == 1 );
    // a blank LISO
    auto blank = yield_lines();
    blank[2].replace(33, 11, std::string(11, ' '));
    REQUIRE( yields_of(join(blank)).count(952420) == 1 );
    // MF=1 MT=451 with only its first line
    auto one_line = yield_lines();
    one_line.erase(one_line.begin() + 2, one_line.begin() + 7);
    REQUIRE( yields_of(join(one_line)).count(952420) == 1 );
}

TEST_CASE( "read_fission_yields: the energies must be in order", "[endf]" ) {
    auto lines = yield_lines();
    // 14 MeV first
    lines[10].replace(0, 11, " 2.000000+7");
    REQUIRE_THROWS_WITH( yields_of(join(lines)), Equals("The fission yield energies of ZAI 952421 are not in order") );
}

TEST_CASE( "read_fission_yields: a tape with no yields", "[endf]" ) {
    REQUIRE( read_fission_yields_from_tape(njoy::ENDFtk::tree::Tape(reaction_tape())).empty() );
}

TEST_CASE( "read_decay_data: materials with no MF=8, or no MT=457 in MF=8", "[endf]" ) {
    // the reaction tape has no MF=8, the yield tape has MF=8 MT=454 only
    REQUIRE( read_decay_data_from_tape(njoy::ENDFtk::tree::Tape(reaction_tape())).empty() );
    REQUIRE( read_decay_data_from_tape(njoy::ENDFtk::tree::Tape(yield_tape.substr(1))).empty() );
}

TEST_CASE( "construct_decay_matrix_from_file and read_decay_energy_data_from_file", "[endf]" ) {
    // a tape with no decay data: an empty matrix of all the nuclides, and no decay energy
    const TempFile file("nis_test_no_decay.endf", yield_tape.substr(1));
    const Eigen::SparseMatrix<double> mat = construct_decay_matrix_from_file(file.path());
    REQUIRE( mat.rows() == data::ZAI_SIZE );
    REQUIRE( mat.nonZeros() == 0 );
    const auto energy = read_decay_energy_data_from_file(file.path());
    REQUIRE( energy.decay_constants.size() == data::ZAI_SIZE );
    REQUIRE( energy.decay_constants.sum() == 0.0 );
}

TEST_CASE( "reaction cache: the error paths", "[endf]" ) {
    const ReactionData one = {CrossSection{260560, 102, {1.0, 2.0}, {1.0, 1.0}}};
    const TempFile cache("nis_test_errors.nisreac");

    SECTION( "a file that cannot be opened" ){
        const std::string directory = std::filesystem::temp_directory_path().string();
        REQUIRE_THROWS_WITH( write_reaction_cache(one, directory),
                             Equals("Could not open file '" + directory + "' to write") );
        REQUIRE_THROWS_WITH( read_reaction_cache("no_such_file.nisreac"),
                             Equals("Could not open file 'no_such_file.nisreac'") );
    }
    SECTION( "a cross section with more energies than values" ){
        const ReactionData bad = {CrossSection{260560, 102, {1.0, 2.0}, {1.0}}};
        REQUIRE_THROWS_WITH( write_reaction_cache(bad, cache.path()),
                             Equals("A cross section must have the same number of energies and values") );
    }
    SECTION( "a write that fails" ){
        if(std::filesystem::exists("/dev/full")){
            REQUIRE_THROWS_WITH( write_reaction_cache(one, "/dev/full"),
                                 Equals("Could not write the reaction cache '/dev/full'") );
        }
    }
    SECTION( "a cache that ends in the values" ){
        write_reaction_cache(one, cache.path());
        std::filesystem::resize_file(cache.path(), std::filesystem::file_size(cache.path()) - 4);
        REQUIRE_THROWS_WITH( read_reaction_cache(cache.path()), Equals("The reaction cache ends too soon") );
    }
    SECTION( "a grid that is not in the cache" ){
        write_reaction_cache(one, cache.path());
        // the header (16 bytes), the number of grids (8 bytes), 1 grid of 2 energies (24 bytes), the number of
        // cross sections (8 bytes), then the ZAI, MT, state and ZA (16 bytes) and the grid of the first cross section
        std::fstream f(cache.path(), std::ios::in | std::ios::out | std::ios::binary);
        f.seekp(16 + 8 + 24 + 8 + 16);
        const std::uint32_t grid = 5;
        f.write(reinterpret_cast<const char*>(&grid), sizeof(grid));
        f.close();
        REQUIRE_THROWS_WITH( read_reaction_cache(cache.path()),
                             Equals("The reaction cache '" + cache.path() + "' is not valid") );
    }
}
