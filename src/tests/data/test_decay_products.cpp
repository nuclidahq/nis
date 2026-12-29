// Unit tests of the products of each decay mode (nis/data/decay_products.hpp).

#include <tuple>
#include <variant>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "nis/zai.hpp"
#include "nis/data/decay.hpp"
#include "nis/data/decay_products.hpp"

using namespace nis;
using namespace nis::data;

namespace {
    constexpr int CO60 = 270600;
    constexpr int CO60M = 270601;
    constexpr int PO210 = 842100;

    template<typename Products>
    void check(int parent, int primary, const std::vector<int>& secondaries){
        const DecayProductT p = Products().get_products(parent);
        REQUIRE( std::get<0>(p) == primary );
        REQUIRE( std::get<1>(p) == secondaries );
    }
}

TEST_CASE( "get_products of each decay mode", "[decay_products]" ) {
    // a gamma does not change the nuclide
    check<GammaRayReactionProducts>(CO60M, CO60M, {});
    // beta-: Z + 1
    check<BetaMinusDecayReactionProducts>(CO60, 280600, {});
    // beta+ and electron capture: Z - 1
    check<BetaPlusDecayReactionProducts>(CO60, 260600, {});
    // the state is kept (see the TODO in ITDecayReactionProducts)
    check<ITDecayReactionProducts>(CO60M, CO60M, {});
    // alpha: Z - 2, A - 4 and an alpha
    check<AlphaDecayReactionProducts>(PO210, 822060, {zai::ALPHA});
    // neutron emission: A - 1
    check<NeutronEmissionDecayReactionProducts>(CO60, 270590, {});
    // spontaneous fission and to the sink have no daughter here
    check<SFDecayReactionProducts>(CO60, -1, {});
    check<ToSinkDecayReactionProducts>(CO60, -1, {});
    // proton emission: Z - 1, A - 1 and a proton
    check<ProtonEmissionDecayReactionProducts>(CO60, 260590, {zai::PROTON});
}

TEST_CASE( "get_products keeps the state of the parent", "[decay_products]" ) {
    check<BetaMinusDecayReactionProducts>(CO60M, 280601, {});
    check<AlphaDecayReactionProducts>(842101, 822061, {zai::ALPHA});
}

TEST_CASE( "DECAY_MAP gives the products of each RTYP", "[decay_products]" ) {
    const auto products = [](int rtyp, int parent){
        return std::visit([parent](const auto& c){ return c.get_products(parent); }, DECAY_MAP.at(rtyp));
    };
    REQUIRE( DECAY_MAP.size() == 11 );
    REQUIRE( std::get<0>(products(0, CO60M)) == CO60M );
    REQUIRE( std::get<0>(products(1, CO60)) == 280600 );
    REQUIRE( std::get<0>(products(2, CO60)) == 260600 );
    REQUIRE( std::get<0>(products(3, CO60M)) == CO60M );
    REQUIRE( std::get<0>(products(4, PO210)) == 822060 );
    REQUIRE( std::get<0>(products(5, CO60)) == 270590 );
    REQUIRE( std::get<0>(products(6, CO60)) == -1 );
    REQUIRE( std::get<0>(products(7, CO60)) == 260590 );
    // 8 is beta- too, 9 is a gamma, 10 is to the sink
    REQUIRE( std::get<0>(products(8, CO60)) == 280600 );
    REQUIRE( std::get<0>(products(9, CO60M)) == CO60M );
    REQUIRE( std::get<0>(products(10, CO60)) == -1 );
}
