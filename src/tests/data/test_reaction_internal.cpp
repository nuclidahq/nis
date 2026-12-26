// Unit tests of the reaction data helpers: is_light_particle, is_reaction_mt, and the parts that
// the reaction matrix and its gradient share (nis/data/reaction_internal.hpp).

#include <map>
#include <optional>
#include <stdexcept>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <Eigen/Sparse>

#include "nis/nuclides.hpp"
#include "nis/spectrum.hpp"
#include "nis/zai.hpp"
#include "nis/data/fission_yields.hpp"
#include "nis/data/reaction.hpp"
#include "nis/data/reaction_internal.hpp"

using namespace nis;
using namespace nis::data;

using Catch::Matchers::WithinRel;
using Catch::Matchers::WithinAbs;

namespace {
    constexpr int CO59 = 270590;
    constexpr int CO60 = 270600;
    constexpr int CO60M = 270601;
    constexpr int IN115 = 491150;
    constexpr int MN55 = 250550;
    constexpr int U235 = 922350;
    // not in the nuclides of NIS
    constexpr int UNTRACKED = 1182990;

    CrossSection xs(int parent, int mt, int state = ALL_STATES, int product_za = 0){
        CrossSection c{parent, mt, {1.0, 2.0}, {1.0, 1.0}, state, product_za};
        return c;
    }

    int index(int zai){
        return ZAI_MAP.at(zai);
    }
}

TEST_CASE( "is_light_particle", "[reaction]" ) {
    for(const int za: {1, 1001, 1002, 1003, 2003, 2004}){
        REQUIRE( is_light_particle(za) );
    }
    REQUIRE_FALSE( is_light_particle(0) );
    REQUIRE_FALSE( is_light_particle(2005) );
    REQUIRE_FALSE( is_light_particle(25054) );
    // a ZAI is not a ZA
    REQUIRE_FALSE( is_light_particle(PROTON) );
}

TEST_CASE( "is_reaction_mt", "[reaction]" ) {
    REQUIRE( is_reaction_mt(FISSION_MT) );
    REQUIRE( is_reaction_mt(102) );
    REQUIRE( is_reaction_mt(16) );
    // sums, elastic, (n,n') and (n,anything) are not
    for(const int mt: {1, 2, 3, INELASTIC_MT, ANYTHING_MT, 51, 999}){
        REQUIRE_FALSE( is_reaction_mt(mt) );
    }
}

TEST_CASE( "breakup_reaction_mt", "[reaction]" ) {
    // the LR of an inelastic level is the MT of the breakup, if we know it
    REQUIRE( breakup_reaction_mt(22) == 22 );
    REQUIRE( breakup_reaction_mt(28) == 28 );
    REQUIRE( breakup_reaction_mt(0) == 0 );
    REQUIRE( breakup_reaction_mt(39) == 0 );
}

TEST_CASE( "internal::check_cross_section", "[reaction_internal]" ) {
    REQUIRE_NOTHROW( internal::check_cross_section({1.0, 2.0}, {3.0, 4.0}) );
    REQUIRE_THROWS_AS( internal::check_cross_section({1.0}, {3.0}), std::invalid_argument );
    REQUIRE_THROWS_AS( internal::check_cross_section({1.0, 2.0}, {3.0}), std::invalid_argument );
}

TEST_CASE( "internal::collapse_on_groups leaves out the last value", "[reaction_internal]" ) {
    REQUIRE_THAT( internal::collapse_on_groups({2.0, 3.0}, {10.0, 100.0, 1e6}), WithinRel(320.0*BARN_TO_CM2, 1e-15) );
    REQUIRE( internal::collapse_on_groups({}, {5.0}) == 0.0 );
}

TEST_CASE( "internal::lethargy_conversion gives the weights of convert_by_lethargy", "[reaction_internal]" ) {
    const std::vector<double> in = {0.0, 1.0, 100.0, 1e4};
    const std::vector<double> out = {0.5, 10.0, 1e4, 2e4};
    const auto terms = internal::lethargy_conversion(in, out);

    // the same as the conversion of each input group with a value of 1 alone
    for(std::size_t g = 0; g + 1 < in.size(); ++g){
        std::vector<double> values(in.size() - 1, 0.0);
        values[g] = 1.0;
        const auto converted = core::convert_by_lethargy<double>(core::Spectrum<double>(in, values), out).y();
        std::vector<double> from_terms(out.size() - 1, 0.0);
        for(const auto& t: terms){
            if(t.in == g){
                from_terms[t.out] += t.weight;
            }
        }
        for(std::size_t h = 0; h < from_terms.size(); ++h){
            REQUIRE_THAT( from_terms[h], WithinAbs(converted[h], 1e-14) );
        }
    }
    // the same bounds: one term for each group, of weight 1
    const auto same = internal::lethargy_conversion(in, in);
    REQUIRE( same.size() == 3 );
    for(std::size_t k = 0; k < same.size(); ++k){
        REQUIRE( same[k].in == k );
        REQUIRE( same[k].out == k );
        REQUIRE_THAT( same[k].weight, WithinRel(1.0, 1e-15) );
    }
    // fewer than 2 bounds: no groups, no terms
    REQUIRE( internal::lethargy_conversion({1.0}, out).empty() );
    REQUIRE( internal::lethargy_conversion(in, {}).empty() );
    // no overlap: no terms
    REQUIRE( internal::lethargy_conversion({1.0, 2.0}, {3.0, 4.0}).empty() );
}

TEST_CASE( "internal::is_tracked, index_or_sink and tracked_or_ground", "[reaction_internal]" ) {
    REQUIRE( internal::is_tracked(CO60) );
    REQUIRE_FALSE( internal::is_tracked(UNTRACKED) );
    REQUIRE( internal::index_or_sink(CO60) == index(CO60) );
    REQUIRE( internal::index_or_sink(UNTRACKED) == SINK_INDEX );
    REQUIRE( internal::tracked_or_ground(CO60M) == CO60M );
    // Co60n is not tracked
    REQUIRE( internal::tracked_or_ground(270602) == CO60 );
}

TEST_CASE( "internal::tracked_final_state", "[reaction_internal]" ) {
    // Co59 (n,g) Co60m is tracked
    REQUIRE( internal::tracked_final_state(CO59, 102, 1) == 1 );
    // Co60n is not, so the ground state
    REQUIRE( internal::tracked_final_state(CO59, 102, 2) == 0 );
    // fission has no residual
    REQUIRE( internal::tracked_final_state(U235, FISSION_MT, 3) == 3 );
}

TEST_CASE( "internal::uses_yields and is_split_by_state", "[reaction_internal]" ) {
    FissionYieldData yields;
    yields[U235] = FissionYields{U235, {0.0253}, {{{541350, 0.06}}}};

    REQUIRE( internal::uses_yields(xs(U235, FISSION_MT), &yields) );
    REQUIRE_FALSE( internal::uses_yields(xs(U235, FISSION_MT), nullptr) );
    // no yields for this parent
    REQUIRE_FALSE( internal::uses_yields(xs(922380, FISSION_MT), &yields) );
    // only the total (all the states)
    REQUIRE_FALSE( internal::uses_yields(xs(U235, FISSION_MT, 0), &yields) );
    REQUIRE_FALSE( internal::uses_yields(xs(U235, 102), &yields) );

    REQUIRE( internal::is_split_by_state(xs(CO59, 102), nullptr) );
    REQUIRE( internal::is_split_by_state(xs(U235, FISSION_MT), nullptr) );
    REQUIRE_FALSE( internal::is_split_by_state(xs(U235, FISSION_MT), &yields) );
    REQUIRE_FALSE( internal::is_split_by_state(xs(IN115, INELASTIC_MT, 1), nullptr) );
    REQUIRE_FALSE( internal::is_split_by_state(xs(MN55, ANYTHING_MT, 0, 25054), nullptr) );
    REQUIRE_FALSE( internal::is_split_by_state(xs(CO59, 2), nullptr) );
}

TEST_CASE( "internal::inelastic_product and anything_product", "[reaction_internal]" ) {
    REQUIRE( internal::inelastic_product(xs(IN115, INELASTIC_MT, 1)) == 491151 );
    REQUIRE( internal::anything_product(xs(MN55, ANYTHING_MT, 0, 25054)) == 250540 );
    REQUIRE( internal::anything_product(xs(MN55, ANYTHING_MT, 1, 25054)) == 250541 );
    // a total (ALL_STATES) is the ground state
    REQUIRE( internal::anything_product(xs(MN55, ANYTHING_MT, ALL_STATES, 25054)) == 250540 );
}

TEST_CASE( "internal::is_transfer_mt, transfer_of and is_used", "[reaction_internal]" ) {
    REQUIRE( internal::is_transfer_mt(INELASTIC_MT) );
    REQUIRE( internal::is_transfer_mt(ANYTHING_MT) );
    REQUIRE_FALSE( internal::is_transfer_mt(102) );

    // (n,n') to the isomer: the parent is lost
    const auto in115m = internal::transfer_of(xs(IN115, INELASTIC_MT, 1));
    REQUIRE( in115m.has_value() );
    REQUIRE( in115m->product == 491151 );
    REQUIRE( in115m->parent_loss );
    // (n,n') to the ground state, or to an isomer that is not tracked, makes no change
    REQUIRE_FALSE( internal::transfer_of(xs(IN115, INELASTIC_MT, 0)).has_value() );
    REQUIRE_FALSE( internal::transfer_of(xs(IN115, INELASTIC_MT, ALL_STATES)).has_value() );
    REQUIRE_FALSE( internal::transfer_of(xs(IN115, INELASTIC_MT, 5)).has_value() );

    // (n,anything): a residual is a loss, a light particle is not
    const auto mn54 = internal::transfer_of(xs(MN55, ANYTHING_MT, 0, 25054));
    REQUIRE( mn54->product == 250540 );
    REQUIRE( mn54->parent_loss );
    const auto alpha = internal::transfer_of(xs(MN55, ANYTHING_MT, 0, 2004));
    REQUIRE( alpha->product == zai::ALPHA );
    REQUIRE_FALSE( alpha->parent_loss );
    // an isomer that is not tracked goes to the ground state
    REQUIRE( internal::transfer_of(xs(MN55, ANYTHING_MT, 7, 25054))->product == 250540 );
    // no product, photons, and the free neutron make no change
    REQUIRE_FALSE( internal::transfer_of(xs(MN55, ANYTHING_MT, 0, 0)).has_value() );
    REQUIRE_FALSE( internal::transfer_of(xs(MN55, ANYTHING_MT, 0, -1)).has_value() );
    REQUIRE_FALSE( internal::transfer_of(xs(MN55, ANYTHING_MT, 0, 1)).has_value() );
    // another MT is not a transfer
    REQUIRE_FALSE( internal::transfer_of(xs(CO59, 102)).has_value() );

    REQUIRE( internal::is_used(xs(CO59, 102)) );
    REQUIRE( internal::is_used(xs(IN115, INELASTIC_MT, 1)) );
    REQUIRE_FALSE( internal::is_used(xs(IN115, INELASTIC_MT, 0)) );
    REQUIRE_FALSE( internal::is_used(xs(CO59, 2)) );
}

TEST_CASE( "internal::ReactionRates adds the total and the states", "[reaction_internal]" ) {
    internal::ReactionRates r;
    REQUIRE( r.states_sum() == 0.0 );
    r.add(ALL_STATES, 2.0);
    r.add(ALL_STATES, 1.0);
    r.add(0, 0.5);
    r.add(1, 0.25);
    r.add(1, 0.25);
    REQUIRE( r.total == 3.0 );
    REQUIRE( r.states == std::map<int, double>{{0, 0.5}, {1, 0.5}} );
    REQUIRE( r.states_sum() == 1.0 );
}

TEST_CASE( "internal::EnergyGrids gives each grid once", "[reaction_internal]" ) {
    const ReactionData data = {
        {CO59, 102, {1.0, 2.0}, {1.0, 1.0}},
        {CO59, 16, {1.0, 3.0}, {1.0, 1.0}},
        {CO60, 102, {1.0, 2.0}, {5.0, 5.0}},
    };
    const internal::EnergyGrids grids(data);
    REQUIRE( grids.size() == 2 );
    REQUIRE( grids.of(0) == 0 );
    REQUIRE( grids.of(1) == 1 );
    REQUIRE( grids.of(2) == 0 );
    REQUIRE( grids.energies(0) == std::vector<double>{1.0, 2.0} );
    REQUIRE( grids.energies(1) == std::vector<double>{1.0, 3.0} );
    REQUIRE( internal::EnergyGrids(ReactionData{}).size() == 0 );
}

TEST_CASE( "internal::GridFlux converts the spectrum to each grid and collapses", "[reaction_internal]" ) {
    const ReactionData data = {
        {CO59, 102, {1.0, 10.0, 100.0}, {2.0, 3.0, 0.0}},
        {CO59, 16, {1.0, 100.0}, {4.0, 4.0}},
        {CO59, 103, {1.0, 100.0}, {4.0}},
    };
    const core::Spectrum<double> spectrum({1.0, 100.0}, {10.0});
    internal::GridFlux flux(data, spectrum);
    REQUIRE( flux.grids().size() == 2 );
    // the flux by lethargy: half in each group
    REQUIRE_THAT( flux.on(0)[0], WithinRel(5.0, 1e-14) );
    REQUIRE_THAT( flux.of_cross_section(0)[1], WithinRel(5.0, 1e-14) );
    REQUIRE( flux.of_cross_section(1) == std::vector<double>{10.0} );
    // the same vector each time
    REQUIRE( &flux.on(0) == &flux.of_cross_section(0) );
    REQUIRE_THAT( flux.collapse(0, data[0]), WithinRel((5.0*2.0 + 5.0*3.0)*BARN_TO_CM2, 1e-14) );
    REQUIRE_THAT( flux.collapse(1, data[1]), WithinRel(40.0*BARN_TO_CM2, 1e-14) );
    // a bad cross section is checked
    REQUIRE_THROWS_AS( flux.collapse(2, data[2]), std::invalid_argument );
}

TEST_CASE( "construct_reaction_matrix: fission with yields of no rate or of a parent that is not tracked", "[reaction]" ) {
    FissionYieldData yields;
    yields[U235] = FissionYields{U235, {0.0253}, {{{541350, 0.06}}}};
    yields[UNTRACKED] = FissionYields{UNTRACKED, {0.0253}, {{{541350, 0.06}}}};
    const ReactionData data = {
        {U235, FISSION_MT, {1.0, 2.0}, {0.0, 0.0}},
        {UNTRACKED, FISSION_MT, {1.0, 2.0}, {5.0, 5.0}},
    };
    const core::Spectrum<double> spectrum({1.0, 2.0}, {1e10});
    const auto mat = construct_reaction_matrix(data, spectrum, &yields);
    REQUIRE( mat.nonZeros() == 0 );
}

TEST_CASE( "reaction_matrix_pattern has the secondaries of a reaction", "[reaction]" ) {
    // Co59 (n,p) Fe59 and a proton, and Co59 (n,a) Mn56 and an alpha, a reaction that is not used, and
    // a parent that is not tracked
    const ReactionData data = {
        {CO59, 103, {1.0, 2.0}, {0.0, 0.0}},
        {CO59, 107, {1.0, 2.0}, {0.0, 0.0}},
        {CO59, 2, {1.0, 2.0}, {1.0, 1.0}},
        {UNTRACKED, 102, {1.0, 2.0}, {1.0, 1.0}},
    };
    const auto pattern = reaction_matrix_pattern(data);
    const int p = index(CO59);
    REQUIRE( pattern.nonZeros() == 5 );
    for(const int daughter: {CO59, 260590, PROTON, 250560, zai::ALPHA}){
        // in the pattern, with the value 0
        bool found = false;
        for(Eigen::SparseMatrix<double>::InnerIterator it(pattern, index(daughter)); it; ++it){
            found = found || (it.row() == p);
        }
        REQUIRE( found );
        REQUIRE( pattern.coeff(p, index(daughter)) == 0.0 );
    }
}
