#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "nis/abundances.hpp"
#include "nis/zai.hpp"

using namespace nis::data;
using Catch::Matchers::WithinAbs;

TEST_CASE( "The natural abundances of an element sum to 1", "[abundances]" ) {
    REQUIRE( NATURAL_ABUNDANCES.size() == 83 );
    for (const auto& [z, isotopes]: NATURAL_ABUNDANCES) {
        double sum = 0.0;
        for (const auto& [zai, fraction]: isotopes) {
            REQUIRE( nis::zai::get_z(zai) == z );
            REQUIRE( ISOTOPE_MASSES.count(zai) == 1 );
            sum += fraction;
        }
        REQUIRE_THAT( sum, WithinAbs(1.0, 1e-5) );      // 6 digits
    }
}

TEST_CASE( "Natural tungsten", "[abundances]" ) {
    const auto& tungsten = NATURAL_ABUNDANCES.at(74);
    REQUIRE( tungsten.size() == 5 );
    REQUIRE_THAT( tungsten.at(741840), WithinAbs(0.3064, 1e-12) );
    double molar_mass = 0.0;
    for (const auto& [zai, fraction]: tungsten) {
        molar_mass += fraction*ISOTOPE_MASSES.at(zai);
    }
    REQUIRE_THAT( molar_mass, WithinAbs(183.84, 0.01) );
}
