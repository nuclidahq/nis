#include <catch2/catch_test_macros.hpp>

#include "nis/endf/decay.hpp"

using namespace nis;
using namespace nis::endf;

TEST_CASE( "Expand the rtype from endf", "[expand_rtypes]" ) {
    REQUIRE( expand_rtypes(1.2) == std::vector<int>{1, 2} );
    REQUIRE( expand_rtypes(1.0) == std::vector<int>{1} );
    REQUIRE( expand_rtypes(0) == std::vector<int>{0} );
    REQUIRE( expand_rtypes(0.1) == std::vector<int>{0} );
    REQUIRE( expand_rtypes(4.5552) == std::vector<int>{4,5,5,5,2} );
    REQUIRE( expand_rtypes(1.30231) == std::vector<int>{1,3} );
    REQUIRE( expand_rtypes(10) == std::vector<int>{10} );
    // this is a bug
    REQUIRE( expand_rtypes(10.1) == std::vector<int>{10, 1} );
    // 11 is not mapped
    REQUIRE( expand_rtypes(11) == std::vector<int>{} );
    REQUIRE( expand_rtypes(11.2) == std::vector<int>{} );
    // 30 is not mapped
    REQUIRE( expand_rtypes(30) == std::vector<int>{} );
}


TEST_CASE( "The decay types of an rtype" ) {
    using data::DecayType;
    REQUIRE( decay_types(1.0) == std::vector<DecayType>{DecayType::BETA_MINUS} );
    REQUIRE( decay_types(1.5) == std::vector<DecayType>{DecayType::BETA_MINUS, DecayType::NEUTRON} );
    REQUIRE( decay_types(2.7) == std::vector<DecayType>{DecayType::BETA_PLUS, DecayType::PROTON} );
    REQUIRE( decay_types(3.0) == std::vector<DecayType>{DecayType::ISOMERIC_TRANSITION} );
    REQUIRE( decay_types(4.0) == std::vector<DecayType>{DecayType::ALPHA} );
    REQUIRE( decay_types(6.0) == std::vector<DecayType>{DecayType::SPONTANEOUS_FISSION} );
    REQUIRE( decay_types(10) == std::vector<DecayType>{DecayType::UNKNOWN} );
    // not a decay type
    REQUIRE( decay_types(11) == std::vector<DecayType>{DecayType::UNKNOWN} );
}
