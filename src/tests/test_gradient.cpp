// The gradient of a model result with respect to the spectrum and the cross sections
// (data::reaction_matrix_gradient and solver::compute_model_gradient). Each gradient is compared with a
// finite difference of compute_steps with the reaction matrix made again. No nuclear data is needed.

#include <cmath>
#include <cstdlib>
#include <functional>
#include <memory>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <Eigen/Sparse>

#include "nis/cram.hpp"
#include "nis/io/helpers.hpp"
#include "nis/gradient.hpp"
#include "nis/nuclides.hpp"
#include "nis/solver.hpp"
#include "nis/spectrum.hpp"
#include "nis/data/fission_yields.hpp"
#include "nis/data/reaction.hpp"

using namespace nis;

using Catch::Matchers::WithinRel;
using Catch::Matchers::WithinAbs;

namespace {

    const solver::solver_func<double> cram = &core::cram48::solve<double>;

    constexpr int CO58 = 270580;
    constexpr int CO58M = 270581;
    constexpr int CO59 = 270590;
    constexpr int CO60 = 270600;
    constexpr int CO60M = 270601;
    constexpr int NI60 = 280600;
    constexpr int FE55 = 260550;
    constexpr int FE56 = 260560;
    constexpr int MN54 = 250540;
    constexpr int MN55 = 250550;
    constexpr int MN56 = 250560;
    constexpr int IN115 = 491150;
    constexpr int IN115M = 491151;
    constexpr int IN114 = 491140;
    constexpr int IN114M = 491141;
    constexpr int IN116 = 491160;
    constexpr int IN116M = 491161;
    constexpr int U235 = 922350;
    constexpr int XE135 = 541350;
    constexpr int SR90 = 380900;
    constexpr int HE4 = 20040;

    int index(int zai){
        return data::ZAI_MAP.at(zai);
    }

    // a grid that is not the grid of the spectrum, so the conversion of the spectrum is tested too
    const std::vector<double> GRID_A = {1e-5, 0.5, 1e4, 1e6, 2e7};
    const std::vector<double> GRID_B = {1e-5, 1e5, 2e7};

    // Each path of construct_reaction_matrix:
    //  - Co59 (n,g): a total and MF=10 with the ground state (the split by the fraction of each state)
    //  - Co59 (n,2n): a total and MF=10 with only the isomer (the isomer as given, the rest to the ground)
    //  - Fe56 (n,2n): a threshold reaction, a total only
    //  - In115 (n,n') to In115m (MT=4)
    //  - Mn55 (n,anything) to Mn54 and He4 (MT=5)
    //  - U235 fission with yields at 2 energies
    data::ReactionData reaction_data(){
        data::ReactionData d = {
            {CO59, 102, GRID_A, {30.0, 5.0, 0.1, 0.01, 0.01}},
            {CO59, 102, GRID_A, {20.0, 3.0, 0.05, 0.004, 0.004}, 0},
            {CO59, 102, GRID_A, {12.0, 2.5, 0.06, 0.007, 0.007}, 1},
            {CO59, 16, GRID_B, {0.0, 0.6, 0.6}},
            {CO59, 16, GRID_B, {0.0, 0.25, 0.25}, 1},
            {FE56, 16, GRID_A, {0.0, 0.0, 0.0, 0.05, 0.05}},
            {IN115, 4, GRID_B, {0.0, 0.3, 0.3}, 1},
            {U235, data::FISSION_MT, GRID_A, {500.0, 50.0, 2.0, 1.2, 1.2}},
        };
        data::CrossSection mn54{MN55, data::ANYTHING_MT, GRID_B, {0.0, 0.4, 0.4}};
        mn54.product_za = 25054;
        data::CrossSection he4{MN55, data::ANYTHING_MT, GRID_B, {0.0, 0.2, 0.2}};
        he4.product_za = 2004;
        d.push_back(mn54);
        d.push_back(he4);
        return d;
    }

    // The kinks of split_rate_by_state: reactions with MF=10 data where the spectrum has no flux.
    // With KINK_SPECTRUM (no flux above 1e3 eV):
    //  - In115 (n,g): ground and isomer, total rate 0, and the fraction of the isomer changes with energy
    //  - In115 (n,2n): only the isomer, a total rate above 0 (from below 1e3 eV), but no isomer rate
    const std::vector<double> GRID_C = {1e-5, 1e3, 1e5, 2e7};
    const std::vector<double> KINK_SPECTRUM = {2e12, 5e12, 0.0, 0.0};

    data::ReactionData kink_data(){
        data::ReactionData d = reaction_data();
        d.push_back({IN115, 102, GRID_C, {0.0, 0.4, 0.8, 0.8}});
        d.push_back({IN115, 102, GRID_C, {0.0, 0.1, 0.6, 0.6}, 0});
        d.push_back({IN115, 102, GRID_C, {0.0, 0.3, 0.2, 0.2}, 1});
        d.push_back({IN115, 16, GRID_C, {0.3, 0.0, 0.5, 0.5}});
        d.push_back({IN115, 16, GRID_C, {0.0, 0.0, 0.2, 0.2}, 1});
        return d;
    }

    data::FissionYieldData fission_yields(){
        data::FissionYieldData y;
        y[U235] = data::FissionYields{U235, {0.0253, 5e5, 1.4e7},
                                      {{{XE135, 0.065}, {SR90, 0.058}},
                                       {{XE135, 0.060}, {SR90, 0.055}},
                                       {{XE135, 0.040}, {SR90, 0.045}}}};
        return y;
    }

    Eigen::SparseMatrix<double> decay_matrix(){
        const double co60 = std::log(2.0)/1.663e8;
        const double co60m = std::log(2.0)/628.0;
        const double co58 = std::log(2.0)/6.12e6;
        const double co58m = std::log(2.0)/32.9e3;
        const std::vector<Eigen::Triplet<double>> t = {
            {index(CO60), index(CO60), -co60}, {index(CO60), index(NI60), co60},
            {index(CO60M), index(CO60M), -co60m}, {index(CO60M), index(CO60), co60m},
            {index(CO58M), index(CO58M), -co58m}, {index(CO58M), index(CO58), co58m},
            {index(CO58), index(CO58), -co58}, {index(CO58), data::SINK_INDEX, co58},
        };
        Eigen::SparseMatrix<double> mat(data::ZAI_SIZE, data::ZAI_SIZE);
        mat.setFromTriplets(t.begin(), t.end());
        return mat;
    }

    // a result that uses the products of all the paths
    Eigen::VectorX<double> weights(){
        Eigen::VectorX<double> w = Eigen::VectorX<double>::Zero(data::ZAI_SIZE);
        w(index(CO60)) = 1.0;
        w(index(CO60M)) = 2.0;
        w(index(CO58)) = 3.0;
        w(index(CO58M)) = 0.5;
        w(index(NI60)) = 0.3;
        w(index(FE55)) = 4.0;
        w(index(IN115M)) = 1.5;
        w(index(MN54)) = 2.5;
        w(index(HE4)) = 0.7;
        w(index(XE135)) = 5.0;
        w(index(SR90)) = 6.0;
        w(index(CO59)) = 0.01;
        w(index(MN56)) = 0.2;
        w(index(IN114)) = 0.9;
        w(index(IN114M)) = 3.5;
        w(index(IN116)) = 1.1;
        w(index(IN116M)) = 4.5;
        return w;
    }

    const std::vector<double> SPECTRUM_BOUNDS = {1e-5, 1.0, 1e3, 1e5, 2e7};

    core::BasicModel<double> make_model(const std::vector<double>& spectrum_values,
                                        const std::vector<core::TimeStep<double>>& steps){
        core::BasicModel<double> model;
        model.nuclides = {{"Co59", 1e20}, {"Fe56", 2e20}, {"In115", 5e19}, {"Mn55", 3e19}, {"U235", 1e18}};
        model.spectrum = std::make_shared<core::Spectrum<double>>(SPECTRUM_BOUNDS, spectrum_values);
        model.steps = steps;
        model.dt = steps.front().dt;
        return model;
    }

    // J by compute_steps, with the reaction matrix made from the data and the spectrum of the model
    double J(const core::BasicModel<double>& model, const data::ReactionData& data, std::optional<double> total=std::nullopt){
        const auto yields = fission_yields();
        double sum = 0.0;
        for(const auto v: model.spectrum->y()){
            sum += v;
        }
        const auto reaction_mat = data::construct_reaction_matrix(data, *model.spectrum, &yields);
        const auto results = solver::compute_steps<double>(model, decay_matrix(), reaction_mat,
                                                           total.has_value() ? total.value() : sum, cram);
        const auto n = io::helpers::vector_from_inventory<double>(results.back().nuclides);
        return weights().dot(n);
    }

    double central_difference(const std::function<double(double)>& f, double x, double relative_step=1e-5){
        const double h = (x != 0.0) ? std::abs(x)*relative_step : relative_step;
        return (f(x + h) - f(x - h)) / (2.0*h);
    }

    const std::vector<double> SPECTRUM = {2e12, 5e12, 1e13, 3e13};
    const std::vector<core::TimeStep<double>> STEPS = {{3.0e6, 2e17}, {86400.0, 0.0}, {1.0e6, 5e17}, {3.0e5, 0.0}};
}

TEST_CASE( "reaction_matrix_pattern has all the entries, with 0" ) {
    const auto yields = fission_yields();
    const auto pattern = data::reaction_matrix_pattern(reaction_data(), &yields);
    REQUIRE( pattern.nonZeros() > 0 );
    for(int k=0; k<pattern.nonZeros(); ++k){
        REQUIRE( pattern.valuePtr()[k] == 0.0 );
    }
    // the matrix of any spectrum has only entries in the pattern
    const core::Spectrum<double> low_only({1e-5, 1.0}, {1e12});
    const auto mat = data::construct_reaction_matrix(reaction_data(), low_only, &yields);
    const Eigen::SparseMatrix<double> both = mat + pattern;
    REQUIRE( both.nonZeros() == pattern.nonZeros() );
    // the threshold reaction is in the pattern
    REQUIRE( mat.coeff(index(FE56), index(FE55)) == 0.0 );
    bool found = false;
    for(Eigen::SparseMatrix<double>::InnerIterator it(pattern, index(FE55)); it; ++it){
        found = found || (it.row() == index(FE56));
    }
    REQUIRE( found );
}

TEST_CASE( "compute_model_gradient: the result is the same as compute_steps" ) {
    const auto yields = fission_yields();
    const auto model = make_model(SPECTRUM, STEPS);
    const auto g = solver::compute_model_gradient(model, decay_matrix(), reaction_data(), weights(), &yields);
    REQUIRE_THAT( g.steps.value, WithinRel(J(model, reaction_data()), 1e-12) );
    REQUIRE( g.d_spectrum.size() == SPECTRUM.size() );
    REQUIRE( g.d_xs_values.size() == reaction_data().size() );
}

TEST_CASE( "compute_model_gradient: the forward and the backward (adjoint) results are the same" ) {
    // the inventory is linear in the start atoms, so w . n(end) = dJ/dn0 . n0 for any weights w:
    // the dot-product test of an adjoint (the sink is set to 0 between the steps, so it has no weight)
    const auto yields = fission_yields();
    const auto model = make_model(SPECTRUM, STEPS);
    const Eigen::VectorX<double> n0 = io::helpers::vector_from_inventory<double>(model.nuclides);
    for(unsigned seed=1; seed<=3; ++seed){
        std::srand(seed);
        Eigen::VectorX<double> w = (Eigen::VectorX<double>::Random(n0.size()).array() + 1.0).matrix();
        // the sink too: it is set to 0 between the steps, and the adjoint does the same
        const auto g = solver::compute_model_gradient(model, decay_matrix(), reaction_data(), w, &yields);
        REQUIRE_THAT( g.steps.d_n0.dot(n0), WithinRel(g.steps.value, 1e-13) );
    }
}

TEST_CASE( "compute_model_gradient: a given reaction pattern gives the same results" ) {
    const auto yields = fission_yields();
    const auto model = make_model(SPECTRUM, STEPS);
    const auto made_here = solver::compute_model_gradient(model, decay_matrix(), reaction_data(), weights(), &yields);
    const Eigen::SparseMatrix<double> pattern = data::reaction_matrix_pattern(reaction_data(), &yields);
    const auto given = solver::compute_model_gradient(model, decay_matrix(), reaction_data(), weights(), &yields,
                                                      std::nullopt, false, &pattern);
    REQUIRE( given.steps.value == made_here.steps.value );
    REQUIRE( given.d_spectrum == made_here.d_spectrum );
    REQUIRE( given.d_xs_values == made_here.d_xs_values );
    REQUIRE( given.steps.d_reaction_mat.nonZeros() == made_here.steps.d_reaction_mat.nonZeros() );

    const Eigen::SparseMatrix<double> too_small(3, 3);
    REQUIRE_THROWS_AS( solver::compute_model_gradient(model, decay_matrix(), reaction_data(), weights(), &yields,
                                                      std::nullopt, false, &too_small), std::invalid_argument );
}

// StepMatrices keeps references to its matrices, so a temporary matrix must not compile
static_assert(!std::is_constructible_v<solver::detail::StepMatrices<double>, Eigen::SparseMatrix<double>,
                                       const Eigen::SparseMatrix<double>&, const std::vector<core::TimeStep<double>>&, double>);
static_assert(!std::is_constructible_v<solver::detail::StepMatrices<double>, const Eigen::SparseMatrix<double>&,
                                       Eigen::SparseMatrix<double>, const std::vector<core::TimeStep<double>>&, double>);
static_assert(std::is_constructible_v<solver::detail::StepMatrices<double>, const Eigen::SparseMatrix<double>&,
                                      const Eigen::SparseMatrix<double>&, const std::vector<core::TimeStep<double>>&, double>);

TEST_CASE( "compute_model_gradient: reachable_only gives the same results" ) {
    const auto yields = fission_yields();
    const auto model = make_model(SPECTRUM, STEPS);
    const auto full = solver::compute_model_gradient(model, decay_matrix(), reaction_data(), weights(), &yields);
    const auto reduced = solver::compute_model_gradient(model, decay_matrix(), reaction_data(), weights(), &yields,
                                                        std::nullopt, true);
    REQUIRE_THAT( reduced.steps.value, WithinRel(full.steps.value, 1e-13) );
    for(std::size_t s=0; s<STEPS.size(); ++s){
        REQUIRE_THAT( reduced.steps.d_dt[s], WithinRel(full.steps.d_dt[s], 1e-10) );
        REQUIRE_THAT( reduced.steps.d_flux[s], WithinRel(full.steps.d_flux[s], 1e-10) );
        REQUIRE( (reduced.steps.nt[s] - full.steps.nt[s]).norm() <= 1e-12*full.steps.nt[s].norm() );
    }
    for(std::size_t g=0; g<full.d_spectrum.size(); ++g){
        REQUIRE_THAT( reduced.d_spectrum[g], WithinRel(full.d_spectrum[g], 1e-10) );
    }
    for(std::size_t i=0; i<full.d_xs_values.size(); ++i){
        for(std::size_t h=0; h<full.d_xs_values[i].size(); ++h){
            REQUIRE_THAT( reduced.d_xs_values[i][h], WithinAbs(full.d_xs_values[i][h], 1e-10*std::abs(full.steps.value)) );
        }
    }
    // the same entries of the matrices: a reaction with no rate still has a gradient
    REQUIRE( reduced.steps.d_reaction_mat.nonZeros() == full.steps.d_reaction_mat.nonZeros() );
    REQUIRE( reduced.steps.d_decay_mat.nonZeros() == full.steps.d_decay_mat.nonZeros() );
    REQUIRE( Eigen::MatrixXd(reduced.steps.d_reaction_mat - full.steps.d_reaction_mat).norm()
             <= 1e-10*Eigen::MatrixXd(full.steps.d_reaction_mat).norm() );
    // dJ/dn0 is the same for the nuclides at the start, and 0 for a nuclide that is not reached
    for(const auto& [name, atoms]: model.nuclides){
        const int i = index(zai::get_from_name(name));
        REQUIRE_THAT( reduced.steps.d_n0(i), WithinRel(full.steps.d_n0(i), 1e-10) );
    }
    REQUIRE( reduced.steps.d_n0(index(791970)) == 0.0 );       // Au197: nothing makes it here
}

TEST_CASE( "compute_model_gradient: dJ/d(spectrum) agrees with a finite difference" ) {
    const auto yields = fission_yields();

    SECTION( "steps with a flux: the spectrum is normalised, only its shape matters" ) {
        const auto g = solver::compute_model_gradient(make_model(SPECTRUM, STEPS), decay_matrix(), reaction_data(), weights(), &yields);
        double along = 0.0;
        for(std::size_t k=0; k<SPECTRUM.size(); ++k){
            const auto f = [&](double x){
                auto s = SPECTRUM;
                s[k] = x;
                return J(make_model(s, STEPS), reaction_data());
            };
            const double fd = central_difference(f, SPECTRUM[k]);
            INFO( "group " << k );
            REQUIRE_THAT( g.d_spectrum[k], WithinAbs(fd, 1e-5*std::abs(fd) + 1e-9*std::abs(g.steps.value)/SPECTRUM[k]) );
            along += g.d_spectrum[k]*SPECTRUM[k];
        }
        // J does not change when all the groups are scaled together
        REQUIRE_THAT( along, WithinAbs(0.0, 1e-8*std::abs(g.steps.value)) );
    }

    SECTION( "steps with no flux: the spectrum as it is given" ) {
        const std::vector<core::TimeStep<double>> steps = {{3.0e6, std::nullopt}, {86400.0, 0.0}};
        const auto g = solver::compute_model_gradient(make_model(SPECTRUM, steps), decay_matrix(), reaction_data(), weights(), &yields);
        for(std::size_t k=0; k<SPECTRUM.size(); ++k){
            const auto f = [&](double x){
                auto s = SPECTRUM;
                s[k] = x;
                return J(make_model(s, steps), reaction_data());
            };
            INFO( "group " << k );
            REQUIRE_THAT( g.d_spectrum[k], WithinRel(central_difference(f, SPECTRUM[k]), 1e-5) );
        }
    }

    SECTION( "a spectrum total that is given is kept" ) {
        const double total = 1e13;
        const auto g = solver::compute_model_gradient(make_model(SPECTRUM, STEPS), decay_matrix(), reaction_data(), weights(),
                                                      &yields, total);
        REQUIRE_THAT( g.steps.value, WithinRel(J(make_model(SPECTRUM, STEPS), reaction_data(), total), 1e-12) );
        for(std::size_t k=0; k<SPECTRUM.size(); ++k){
            const auto f = [&](double x){
                auto s = SPECTRUM;
                s[k] = x;
                return J(make_model(s, STEPS), reaction_data(), total);
            };
            INFO( "group " << k );
            REQUIRE_THAT( g.d_spectrum[k], WithinRel(central_difference(f, SPECTRUM[k]), 1e-5) );
        }
    }
}

TEST_CASE( "compute_model_gradient: a group with no flux gets a gradient" ) {
    // no flux above 1e5 eV: the threshold reactions have no rate, but a flux there would make Fe55, Co58 ...
    const std::vector<double> spectrum = {2e12, 5e12, 1e13, 0.0};
    const std::vector<core::TimeStep<double>> steps = {{3.0e6, std::nullopt}};
    const auto yields = fission_yields();
    const auto g = solver::compute_model_gradient(make_model(spectrum, steps), decay_matrix(), reaction_data(), weights(), &yields);
    const double h = 1e8;
    auto s = spectrum;
    s[3] = h;
    const double fd = (J(make_model(s, steps), reaction_data()) - J(make_model(spectrum, steps), reaction_data())) / h;
    REQUIRE( g.d_spectrum[3] > 0.0 );
    REQUIRE_THAT( g.d_spectrum[3], WithinRel(fd, 1e-4) );
}

TEST_CASE( "compute_model_gradient: dJ/d(cross section) agrees with a finite difference" ) {
    const auto yields = fission_yields();
    const auto model = make_model(SPECTRUM, STEPS);
    const auto data = reaction_data();
    const auto g = solver::compute_model_gradient(model, decay_matrix(), data, weights(), &yields);
    for(std::size_t i=0; i<data.size(); ++i){
        // the last value has no group
        REQUIRE( g.d_xs_values[i].back() == 0.0 );
        for(std::size_t h=0; h+1<data[i].values.size(); ++h){
            const auto f = [&](double x){
                auto d = data;
                d[i].values[h] = x;
                return J(model, d);
            };
            // J is close to linear in a value, so a large step: the rounding of J (~1e-16 J) over h is the noise.
            // A value of 0 (below a threshold): a one-sided difference.
            const double v = data[i].values[h];
            const double step = (v > 0.0) ? 1e-3*v : 1e-3;
            const double fd = (v > 0.0) ? (f(v + step) - f(v - step))/(2.0*step) : (f(step) - f(0.0))/step;
            const double noise = 1e-14*std::abs(g.steps.value)/step;
            INFO( "cross section " << i << " (MT " << data[i].mt_number << ", state " << data[i].final_state << "), group " << h );
            REQUIRE_THAT( g.d_xs_values[i][h], WithinAbs(fd, 1e-5*std::abs(fd) + noise) );
        }
    }
}

TEST_CASE( "compute_model_gradient: a cross section with all its values 0 gets a gradient" ) {
    // Co59 (n,2n) to Co58m, all 0: its entry is in the pattern, so its values have a gradient
    const auto yields = fission_yields();
    const auto model = make_model(SPECTRUM, STEPS);
    auto data = reaction_data();
    data[4].values = {0.0, 0.0, 0.0};
    const auto pattern = data::reaction_matrix_pattern(data, &yields);
    const auto g = solver::compute_model_gradient(model, decay_matrix(), data, weights(), &yields, std::nullopt,
                                                  true, &pattern);
    for(std::size_t h=0; h+1<data[4].values.size(); ++h){
        const double step = 1e-3;
        auto changed = data;
        changed[4].values[h] = step;
        const double fd = (J(model, changed) - J(model, data))/step;
        INFO( "group " << h );
        REQUIRE( g.d_xs_values[4][h] != 0.0 );
        REQUIRE_THAT( g.d_xs_values[4][h], WithinAbs(fd, 1e-5*std::abs(fd) + 1e-14*std::abs(g.steps.value)/step) );
    }
}

TEST_CASE( "compute_model_gradient: d_xs_scale is the sum of the values times d_xs_values" ) {
    const auto yields = fission_yields();
    const auto data = reaction_data();
    const auto g = solver::compute_model_gradient(make_model(SPECTRUM, STEPS), decay_matrix(), data, weights(), &yields);
    REQUIRE( g.d_xs_scale.size() == data.size() );
    for(std::size_t i=0; i<data.size(); ++i){
        double sum = 0.0;
        for(std::size_t h=0; h<data[i].values.size(); ++h){
            sum += data[i].values[h]*g.d_xs_values[i][h];
        }
        REQUIRE( g.d_xs_scale[i] == sum );
    }
}

TEST_CASE( "compute_model_gradient: a decay matrix of the wrong size is an error" ) {
    Eigen::SparseMatrix<double> small(10, 10);
    REQUIRE_THROWS_AS( solver::compute_model_gradient(make_model(SPECTRUM, STEPS), small, reaction_data(), weights()),
                       std::invalid_argument );
}

TEST_CASE( "compute_model_gradient with no spectrum is decay only" ) {
    core::BasicModel<double> model;
    model.nuclides = {{"Co60", 1e20}};
    model.steps = {{1e7, std::nullopt}};
    model.dt = 1e7;
    const auto g = solver::compute_model_gradient(model, decay_matrix(), reaction_data(), weights());
    REQUIRE( g.d_spectrum.empty() );
    REQUIRE( g.d_xs_values.empty() );
    REQUIRE_THAT( g.steps.d_n0(index(CO60)), WithinRel(1.0*std::exp(-std::log(2.0)/1.663e8*1e7) + 0.3*(1.0 - std::exp(-std::log(2.0)/1.663e8*1e7)), 1e-10) );
}

TEST_CASE( "compute_model_gradient: the kinks of the split by state, against a one-sided finite difference" ) {
    // At the kinks J has no gradient (the change for more flux is not minus the change for less), so the gradient is
    // the one-sided one, for more flux in one group or a larger value of one cross section.
    const auto yields = fission_yields();
    const auto data = kink_data();

    for(const auto& steps: {std::vector<core::TimeStep<double>>{{3.0e6, std::nullopt}}, STEPS}){
        const auto model = make_model(KINK_SPECTRUM, steps);
        const auto g = solver::compute_model_gradient(model, decay_matrix(), data, weights(), &yields);
        REQUIRE_THAT( g.steps.value, WithinRel(J(model, data), 1e-12) );
        const double J0 = J(model, data);

        {
            // more flux in a group with none: the MF=10 fractions of that group
            for(const std::size_t k: {std::size_t(2), std::size_t(3)}){
                const double h = 1e8;
                auto s = KINK_SPECTRUM;
                s[k] = h;
                const double fd = (J(make_model(s, steps), data) - J0)/h;
                INFO( "group " << k << ", " << steps.size() << " steps" );
                REQUIRE( fd != 0.0 );
                REQUIRE_THAT( g.d_spectrum[k], WithinRel(fd, 1e-4) );
            }
        }

        {
            // a larger value of one cross section
            for(std::size_t i=reaction_data().size(); i<data.size(); ++i){
                for(std::size_t h=0; h+1<data[i].values.size(); ++h){
                    const double v = data[i].values[h];
                    const double step = (v > 0.0) ? 1e-4*v : 1e-4;
                    auto d = data;
                    d[i].values[h] = v + step;
                    const double fd = (J(model, d) - J0)/step;
                    const double noise = 1e-14*std::abs(J0)/step;
                    INFO( "cross section " << i << " (MT " << data[i].mt_number << ", state " << data[i].final_state
                          << "), group " << h << ", " << steps.size() << " steps" );
                    REQUIRE_THAT( g.d_xs_values[i][h], WithinAbs(fd, 1e-4*std::abs(fd) + noise) );
                }
            }
        }
    }
}
