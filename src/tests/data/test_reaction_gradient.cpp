// Fast unit tests of data::reaction_matrix_gradient: no solve, J is a fixed linear sum of the entries of the
// reaction matrix, J = sum D(i, j) R(i, j), so dJ/dR = D. Each gradient is compared with a finite difference
// of construct_reaction_matrix. test_gradient.cpp tests the same through the solver (slower).

#include <cmath>
#include <functional>
#include <stdexcept>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <Eigen/Sparse>

#include "nis/nuclides.hpp"
#include "nis/spectrum.hpp"
#include "nis/zai.hpp"
#include "nis/data/fission_yields.hpp"
#include "nis/data/reaction.hpp"

using namespace nis;
using namespace nis::data;

using Catch::Matchers::WithinAbs;

namespace {
    constexpr int CO59 = 270590;
    constexpr int IN115 = 491150;
    constexpr int MN55 = 250550;
    constexpr int U235 = 922350;

    const std::vector<double> BOUNDS = {1e-5, 1.0, 1e3, 1e5, 2e7};
    const std::vector<double> GRID = {1e-5, 0.5, 1e4, 2e7};

    // the paths: (n,p) with a proton, (n,g) split by state with the ground state, (n,2n) with only the isomer
    // in MF=10, (n,n') to an isomer, (n,anything) and fission with yields at 2 energies
    ReactionData test_data(){
        ReactionData d = {
            {CO59, 103, GRID, {0.0, 0.2, 0.4, 0.4}},
            {CO59, 102, GRID, {30.0, 5.0, 0.1, 0.1}},
            {CO59, 102, GRID, {20.0, 3.0, 0.05, 0.05}, 0},
            {CO59, 102, GRID, {12.0, 2.5, 0.06, 0.06}, 1},
            {CO59, 16, GRID, {0.0, 0.0, 0.6, 0.6}},
            {CO59, 16, GRID, {0.0, 0.0, 0.25, 0.25}, 1},
            {IN115, INELASTIC_MT, GRID, {0.0, 0.1, 0.3, 0.3}, 1},
            {MN55, ANYTHING_MT, GRID, {0.0, 0.0, 0.4, 0.4}, 0, 25054},
            {MN55, ANYTHING_MT, GRID, {0.0, 0.0, 0.2, 0.2}, 0, 2004},
            {U235, FISSION_MT, GRID, {500.0, 50.0, 1.2, 1.2}},
        };
        return d;
    }

    FissionYieldData test_yields(){
        FissionYieldData y;
        y[U235] = FissionYields{U235, {0.0253, 1.4e7}, {{{541350, 0.065}, {380900, 0.058}},
                                                        {{541350, 0.040}, {380900, 0.045}}}};
        return y;
    }

    // dJ/dR: a different weight for each entry of the pattern
    Eigen::SparseMatrix<double> d_matrix(const ReactionData& data, const FissionYieldData* yields){
        Eigen::SparseMatrix<double> d = reaction_matrix_pattern(data, yields);
        for(int k = 0; k < d.nonZeros(); ++k){
            d.valuePtr()[k] = 1.0 + 0.37*k - 0.05*k*k;
        }
        return d;
    }

    double J(const ReactionData& data, const std::vector<double>& spectrum, const Eigen::SparseMatrix<double>& d,
             const FissionYieldData* yields){
        const Eigen::SparseMatrix<double> r = construct_reaction_matrix(data, core::Spectrum<double>(BOUNDS, spectrum), yields);
        return r.cwiseProduct(d).sum();
    }

    double central_difference(const std::function<double(double)>& f, double x){
        const double h = (x != 0.0) ? std::abs(x)*1e-6 : 1e-6;
        return (f(x + h) - f(x - h))/(2.0*h);
    }

    void check_against_finite_differences(const ReactionData& data, const std::vector<double>& spectrum,
                                          const FissionYieldData* yields){
        const Eigen::SparseMatrix<double> d = d_matrix(data, yields);
        const ReactionGradient g = reaction_matrix_gradient(data, core::Spectrum<double>(BOUNDS, spectrum), d, yields);
        REQUIRE( g.d_spectrum.size() == spectrum.size() );
        REQUIRE( g.d_xs_values.size() == data.size() );
        REQUIRE( g.d_xs_scale.size() == data.size() );

        const double scale = std::abs(J(data, spectrum, d, yields));
        for(std::size_t s = 0; s < spectrum.size(); ++s){
            const double fd = central_difference([&](double v){
                std::vector<double> changed = spectrum;
                changed[s] = v;
                return J(data, changed, d, yields);
            }, spectrum[s]);
            REQUIRE_THAT( g.d_spectrum[s]*spectrum[s], WithinAbs(fd*spectrum[s], 1e-7*scale) );
        }
        for(std::size_t i = 0; i < data.size(); ++i){
            REQUIRE( g.d_xs_values[i].size() == data[i].values.size() );
            double scale_sum = 0.0;
            for(std::size_t h = 0; h < data[i].values.size(); ++h){
                const double value = data[i].values[h];
                const double fd = central_difference([&](double v){
                    ReactionData changed = data;
                    changed[i].values[h] = v;
                    return J(changed, spectrum, d, yields);
                }, value);
                REQUIRE_THAT( g.d_xs_values[i][h], WithinAbs(fd, 1e-6*std::abs(fd) + 1e-30*scale) );
                scale_sum += value*g.d_xs_values[i][h];
            }
            REQUIRE_THAT( g.d_xs_scale[i], WithinAbs(scale_sum, 1e-12*std::abs(scale_sum) + 1e-300) );
        }
    }
}

TEST_CASE( "reaction_matrix_gradient agrees with a finite difference of construct_reaction_matrix", "[reaction_gradient]" ) {
    const auto yields = test_yields();
    check_against_finite_differences(test_data(), {2e12, 5e12, 1e13, 3e13}, &yields);
    // with no yields, fission goes to the sink
    check_against_finite_differences(test_data(), {2e12, 5e12, 1e13, 3e13}, nullptr);
}

TEST_CASE( "reaction_matrix_gradient: dJ/dR must have the size of the reaction matrix", "[reaction_gradient]" ) {
    const core::Spectrum<double> spectrum(BOUNDS, {1.0, 1.0, 1.0, 1.0});
    const Eigen::SparseMatrix<double> small(3, 3);
    REQUIRE_THROWS_WITH( reaction_matrix_gradient(test_data(), spectrum, small),
                         Catch::Matchers::ContainsSubstring("must have the size of the reaction matrix") );
}

TEST_CASE( "reaction_matrix_gradient: a bad cross section that is used is an error", "[reaction_gradient]" ) {
    const core::Spectrum<double> spectrum(BOUNDS, {1.0, 1.0, 1.0, 1.0});
    const Eigen::SparseMatrix<double> d(ZAI_SIZE, ZAI_SIZE);
    const ReactionData bad = {{CO59, 102, {1.0, 2.0}, {1.0}}};
    REQUIRE_THROWS_AS( reaction_matrix_gradient(bad, spectrum, d), std::invalid_argument );
    // one that is not used is not checked
    const ReactionData not_used = {{CO59, 2, {1.0, 2.0}, {1.0}}};
    REQUIRE_NOTHROW( reaction_matrix_gradient(not_used, spectrum, d) );
}

TEST_CASE( "reaction_matrix_gradient is 0 for a cross section that is not used or has no gradient", "[reaction_gradient]" ) {
    const core::Spectrum<double> spectrum(BOUNDS, {1.0, 2.0, 3.0, 4.0});
    const ReactionData data = {
        // elastic is not used
        {CO59, 2, GRID, {1.0, 1.0, 1.0, 1.0}},
        // a parent with no gradient in its row
        {IN115, 102, GRID, {1.0, 1.0, 1.0, 1.0}},
        // a parent that is not tracked
        {1182990, 102, GRID, {1.0, 1.0, 1.0, 1.0}},
    };
    // a gradient only in the row of Co59
    Eigen::SparseMatrix<double> d(ZAI_SIZE, ZAI_SIZE);
    d.insert(ZAI_MAP.at(CO59), ZAI_MAP.at(CO59)) = 1.0;
    const ReactionGradient g = reaction_matrix_gradient(data, spectrum, d);
    REQUIRE( g.d_spectrum == std::vector<double>(4, 0.0) );
    for(const auto& v: g.d_xs_values){
        REQUIRE( v == std::vector<double>(4, 0.0) );
    }
    REQUIRE( g.d_xs_scale == std::vector<double>(3, 0.0) );

    // no data at all
    const ReactionGradient none = reaction_matrix_gradient({}, spectrum, d);
    REQUIRE( none.d_spectrum == std::vector<double>(4, 0.0) );
    REQUIRE( none.d_xs_values.empty() );
    REQUIRE( none.d_xs_scale.empty() );
}

TEST_CASE( "reaction_matrix_gradient: a kink next to fission with yields", "[reaction_gradient]" ) {
    // MF=10 data for fission (a state) with all the rates 0 is a kink, and the fission with yields of the same
    // reaction is not part of the split
    const auto yields = test_yields();
    const ReactionData data = {
        {U235, FISSION_MT, GRID, {500.0, 50.0, 1.2, 1.2}},
        {U235, FISSION_MT, GRID, {0.0, 0.0, 0.0, 0.0}, 0},
    };
    const std::vector<double> spectrum = {2e12, 5e12, 1e13, 3e13};
    const Eigen::SparseMatrix<double> d = d_matrix(data, &yields);
    const ReactionGradient g = reaction_matrix_gradient(data, core::Spectrum<double>(BOUNDS, spectrum), d, &yields);
    // the spectrum gradient is that of the fission with yields only: the same as with no MF=10 data
    const ReactionGradient fission_only = reaction_matrix_gradient({data[0]}, core::Spectrum<double>(BOUNDS, spectrum), d, &yields);
    for(std::size_t s = 0; s < spectrum.size(); ++s){
        REQUIRE_THAT( g.d_spectrum[s], WithinAbs(fission_only.d_spectrum[s], 1e-12*std::abs(fission_only.d_spectrum[s])) );
    }
    REQUIRE( g.d_xs_values[0] == fission_only.d_xs_values[0] );
}
