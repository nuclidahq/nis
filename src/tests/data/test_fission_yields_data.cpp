// Unit tests of the fission yield maths with no file format (nis/data/fission_yields.hpp).

#include <cmath>
#include <map>
#include <stdexcept>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "nis/data/fission_yields.hpp"

using namespace nis;
using namespace nis::data;

using Catch::Matchers::WithinRel;
using Catch::Matchers::WithinAbs;

namespace {
    // two products at two energies
    FissionYields two_sets(){
        FissionYields y;
        y.parent_zai = 922350;
        y.energies = {1.0, 100.0};
        y.yields = {{{541350, 0.1}, {551370, 0.2}}, {{541350, 0.3}, {380900, 0.4}}};
        return y;
    }
}

TEST_CASE( "group_mid_energy: in lethargy, or in energy from 0", "[fission_yields]" ) {
    REQUIRE_THAT( group_mid_energy(1.0, 100.0), WithinRel(10.0, 1e-15) );
    REQUIRE_THAT( group_mid_energy(2.0, 8.0), WithinRel(4.0, 1e-15) );
    REQUIRE( group_mid_energy(0.0, 10.0) == 5.0 );
    // a negative low bound is the same as 0
    REQUIRE( group_mid_energy(-1.0, 10.0) == 5.0 );
}

TEST_CASE( "energy_weights at, between and outside the energies", "[fission_yields]" ) {
    REQUIRE_THROWS_WITH( energy_weights({}, 1.0), "No fission yield energies" );
    // one energy: always all of it
    REQUIRE( energy_weights({5.0}, 1.0) == std::vector<double>{1.0} );
    REQUIRE( energy_weights({5.0}, 9.0) == std::vector<double>{1.0} );
    // at an energy: all of that set
    REQUIRE( energy_weights({1.0, 2.0, 3.0}, 2.0) == std::vector<double>{0.0, 1.0, 0.0} );
    // between: linear
    const auto w = energy_weights({1.0, 2.0, 3.0}, 2.25);
    REQUIRE_THAT( w[1], WithinRel(0.75, 1e-15) );
    REQUIRE_THAT( w[2], WithinRel(0.25, 1e-15) );
    REQUIRE( w[0] == 0.0 );
    // outside: the nearest
    REQUIRE( energy_weights({1.0, 2.0}, 0.5) == std::vector<double>{1.0, 0.0} );
    REQUIRE( energy_weights({1.0, 2.0}, 7.0) == std::vector<double>{0.0, 1.0} );
}

TEST_CASE( "yields_at_energy mixes the sets and keeps all the products", "[fission_yields]" ) {
    const auto y = yields_at_energy(two_sets(), 50.5);
    REQUIRE( y.size() == 3 );
    REQUIRE_THAT( y.at(541350), WithinRel(0.2, 1e-12) );
    REQUIRE_THAT( y.at(551370), WithinRel(0.1, 1e-12) );
    REQUIRE_THAT( y.at(380900), WithinRel(0.2, 1e-12) );
    // at the first energy, only the first set: no product of the second
    const auto first = yields_at_energy(two_sets(), 1.0);
    REQUIRE( first == std::map<int, double>{{541350, 0.1}, {551370, 0.2}} );
}

TEST_CASE( "weighted_yields: the groups are weighted by their fission rate", "[fission_yields]" ) {
    const auto yields = two_sets();
    // one group at 1-100 eV (mid 10 eV) and one at 100-1e4 (mid 1000 eV, above the last energy)
    const std::vector<double> bounds = {1.0, 100.0, 1e4};
    const auto y = weighted_yields(yields, bounds, {1.0, 3.0});
    // the first group: w = (10 - 1)/99 for the second set
    const double f = 9.0/99.0;
    const double xe = 0.25*((1.0 - f)*0.1 + f*0.3) + 0.75*0.3;
    REQUIRE_THAT( y.at(541350), WithinRel(xe, 1e-12) );
    REQUIRE_THAT( y.at(551370), WithinRel(0.25*(1.0 - f)*0.2, 1e-12) );
    REQUIRE_THAT( y.at(380900), WithinRel(0.25*f*0.4 + 0.75*0.4, 1e-12) );
}

TEST_CASE( "weighted_yields with no fissions or negative rates gives the first set", "[fission_yields]" ) {
    const auto yields = two_sets();
    REQUIRE( weighted_yields(yields, {1.0, 100.0, 1e4}, {0.0, 0.0}) == yields.yields[0] );
    REQUIRE( weighted_yields(yields, {1.0, 100.0, 1e4}, {-1.0, 0.0}) == yields.yields[0] );
    // a negative rate is left out
    const auto y = weighted_yields(yields, {1.0, 100.0, 1e4}, {-1.0, 2.0});
    REQUIRE( y == yields.yields[1] );
}

TEST_CASE( "weighted_yields needs one more bound than rates", "[fission_yields]" ) {
    REQUIRE_THROWS_WITH( weighted_yields(two_sets(), {1.0, 2.0}, {1.0, 2.0}),
                         "There must be one more group bound than group rates" );
    REQUIRE_THROWS_AS( weighted_yields(two_sets(), {}, {}), std::invalid_argument );
}

TEST_CASE( "group_energy_weights of yields with no energies is an error", "[fission_yields]" ) {
    // also with no fissions, where it used the first energy
    REQUIRE_THROWS_WITH( group_energy_weights(FissionYields{}, {1.0, 100.0}, {0.0}),
                         "The fission yields have no energies" );
    REQUIRE_THROWS_AS( group_energy_weights(FissionYields{}, {1.0, 100.0}, {1.0}), std::invalid_argument );
}
