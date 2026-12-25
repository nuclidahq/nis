#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "nis/abundances.hpp"
#include "nis/zai.hpp"

using namespace nis::data;
using Catch::Matchers::WithinAbs;

// Regression tests: the values are those of the sources (checked by hand), so a change to the table fails here.
//   compositions: CIAAW, Isotopic compositions of the elements 2024 (www.ciaaw.org), and NIST (Atomic Weights and
//                 Isotopic Compositions) for the elements where CIAAW gives only a range
//   masses:       AME2020 (massround.mas20.txt)
// If the table must change (a new CIAAW table), run scripts/make_abundances.py, check the changes against the
// sources, and then change the values here.

namespace {
    void require_composition(int z, const std::map<int, double>& expected) {
        const auto& isotopes = NATURAL_ABUNDANCES.at(z);
        REQUIRE( isotopes.size() == expected.size() );
        for (const auto& [zai, fraction]: expected) {
            REQUIRE( isotopes.count(zai) == 1 );
            REQUIRE_THAT( isotopes.at(zai), WithinAbs(fraction, 1e-12) );
        }
    }
}

TEST_CASE( "The natural abundances of an element sum to 1", "[abundances]" ) {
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

TEST_CASE( "The table of natural abundances does not change", "[abundances]" ) {
    // 84 elements: all from H to U, but Tc, Pm and Po to Ac (no natural isotopes)
    REQUIRE( NATURAL_ABUNDANCES.size() == 84 );
    REQUIRE( NATURAL_ABUNDANCES.count(43) == 0 );
    REQUIRE( NATURAL_ABUNDANCES.count(61) == 0 );
    for (int z = 84; z <= 89; ++z) {
        REQUIRE( NATURAL_ABUNDANCES.count(z) == 0 );
    }
    std::size_t isotopes = 0;
    double fingerprint = 0.0;       // the sum of ZAI x fraction: a change of 1e-6 to any fraction changes it by 0.01
    for (const auto& [z, composition]: NATURAL_ABUNDANCES) {
        isotopes += composition.size();
        for (const auto& [zai, fraction]: composition) {
            fingerprint += zai*fraction;
        }
    }
    REQUIRE( isotopes == 289 );
    REQUIRE_THAT( fingerprint, WithinAbs(36637551.1089, 1e-3) );
}

TEST_CASE( "Natural abundances of some elements", "[abundances]" ) {
    // NIST (the CIAAW values are ranges)
    require_composition(1, {{10010, 0.999885}, {10020, 0.000115}});
    require_composition(3, {{30060, 0.0759}, {30070, 0.9241}});            // not 0.0485, the center of the range
    require_composition(5, {{50100, 0.199}, {50110, 0.801}});
    require_composition(82, {{822040, 0.014}, {822060, 0.241}, {822070, 0.221}, {822080, 0.524}});
    // CIAAW 2024
    require_composition(26, {{260540, 0.05845}, {260560, 0.91754}, {260570, 0.02119}, {260580, 0.00282}});
    require_composition(40, {{400900, 0.5147}, {400910, 0.1123}, {400920, 0.1716}, {400940, 0.1736},
                             {400960, 0.0278}});                                   // revised in 2024
    require_composition(71, {{711750, 0.97414}, {711760, 0.02586}});               // revised in 2024
    require_composition(73, {{731801, 0.0001176}, {731810, 0.999882}});            // natural Ta180 is Ta180m
    require_composition(74, {{741800, 0.0012}, {741820, 0.265}, {741830, 0.1431}, {741840, 0.3064},
                             {741860, 0.2843}});
    require_composition(92, {{922340, 0.000054}, {922350, 0.007204}, {922380, 0.992742}});
}

TEST_CASE( "The isotope masses do not change", "[abundances]" ) {
    REQUIRE( ISOTOPE_MASSES.size() == 289 );
    REQUIRE_THAT( ISOTOPE_MASSES.at(30060), WithinAbs(6.0151228874, 1e-12) );
    REQUIRE_THAT( ISOTOPE_MASSES.at(731801), WithinAbs(179.9474676, 1e-12) );
    REQUIRE_THAT( ISOTOPE_MASSES.at(741840), WithinAbs(183.9509332, 1e-12) );
    REQUIRE_THAT( ISOTOPE_MASSES.at(922380), WithinAbs(238.0507869, 1e-12) );
    double sum = 0.0;               // a change of 1e-8 u to any mass changes it
    for (const auto& [zai, mass]: ISOTOPE_MASSES) {
        sum += mass;
    }
    REQUIRE_THAT( sum, WithinAbs(32584.80940796, 5e-9) );
}

TEST_CASE( "The molar mass of natural tungsten", "[abundances]" ) {
    double molar_mass = 0.0;
    for (const auto& [zai, fraction]: NATURAL_ABUNDANCES.at(74)) {
        molar_mass += fraction*ISOTOPE_MASSES.at(zai);
    }
    REQUIRE_THAT( molar_mass, WithinAbs(183.84, 0.01) );   // the standard atomic weight 183.84(1)
}
