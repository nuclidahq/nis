#include <cmath>
#include <limits>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "nis/histogram.hpp"
#include "nis/physics.hpp"
#include "nis/spectrum.hpp"

using namespace nis;

using Catch::Matchers::WithinRel;

TEST_CASE( "The physics constants", "[physics]" ) {
    REQUIRE_THAT( physics::LN_2, WithinRel(0.6931471805599453, 1e-15) );
    REQUIRE( physics::EV_TO_J == 1.602176634e-19 );
}

TEST_CASE( "compute_decay_const is ln 2 over the half-life", "[physics]" ) {
    REQUIRE_THAT( physics::compute_decay_const(1.0), WithinRel(std::log(2.0), 1e-15) );
    REQUIRE_THAT( physics::compute_decay_const(10.0), WithinRel(std::log(2.0)/10.0, 1e-15) );
    // a stable nuclide (infinite half-life) has no decay
    REQUIRE( physics::compute_decay_const(std::numeric_limits<double>::infinity()) == 0.0 );
}

TEST_CASE( "Edge width, log_ratio and equality", "[spectrum]" ) {
    const core::Edge<double> edge(1.0, 100.0);
    REQUIRE( edge.lower() == 1.0 );
    REQUIRE( edge.upper() == 100.0 );
    REQUIRE( edge.width() == 99.0 );
    REQUIRE_THAT( edge.log_ratio(), WithinRel(std::log(100.0), 1e-15) );
    REQUIRE( edge == core::Edge<double>(1.0, 100.0) );
    REQUIRE_FALSE( edge == core::Edge<double>(1.0, 10.0) );
    REQUIRE_FALSE( edge == core::Edge<double>(2.0, 100.0) );

    // an edge from 0 has no lethargy width, log_ratio gives 1
    REQUIRE( core::Edge<double>(0.0, 5.0).log_ratio() == 1.0 );
    // an edge of zero width is allowed
    REQUIRE( core::Edge<double>(3.0, 3.0).width() == 0.0 );
}

TEST_CASE( "Edge energies that go down or are nan give an exception", "[spectrum]" ) {
    REQUIRE_THROWS_AS( core::Edge<double>(2.0, 1.0), std::invalid_argument );
    REQUIRE_THROWS_AS( core::Edge<double>(std::nan(""), 1.0), std::invalid_argument );
}

TEST_CASE( "Histogram keeps and copies its values", "[histogram]" ) {
    const core::Spectrum<double> s({1.0, 2.0, 3.0}, {4.0, 5.0});
    REQUIRE( s.x() == std::vector<double>{1.0, 2.0, 3.0} );
    REQUIRE( s.y() == std::vector<double>{4.0, 5.0} );
    std::vector<double> x = s.xcopy();
    std::vector<double> y = s.ycopy();
    x[0] = 10.0;
    y[0] = 10.0;
    // a copy does not change the histogram
    REQUIRE( s.x()[0] == 1.0 );
    REQUIRE( s.y()[0] == 4.0 );

    REQUIRE_THROWS_WITH( core::Spectrum<double>({1.0}, {}),
                         "A spectrum needs at least 2 energies (group bounds), and one more energy than values. It has 1 energies and 0 values.\n" );
    REQUIRE_THROWS_AS( core::Spectrum<double>({1.0, 2.0}, {1.0, 2.0}), std::invalid_argument );
}
