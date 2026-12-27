// Unit tests of the parts of the linear method (nis/uncertainty/linear_detail.hpp). Each part is tested on its own
// with small hand-made values, and the derivatives on a small decay chain (Sr90 -> Y90 -> Zr90) against finite
// differences of the CRAM solve. All the tests are quick (a few ms).

#include <cmath>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "nis/cram.hpp"
#include "nis/nuclides.hpp"
#include "nis/physics.hpp"
#include "nis/zai.hpp"
#include "nis/uncertainty/linear_detail.hpp"

using namespace nis;
namespace L = nis::uncertainty::detail::linear;
namespace D = nis::uncertainty::detail;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using Catch::Matchers::ContainsSubstring;

namespace {

    int index_of(const std::string& name){
        return data::ZAI_MAP.at(zai::get_from_name(name));
    }

    D::Block block(const std::string& name, std::vector<int> parameters, Eigen::MatrixXd factor){
        D::Block b;
        b.name = name;
        b.parameters = std::move(parameters);
        b.factor = std::move(factor);
        b.relative_covariance = b.factor*b.factor.transpose();
        return b;
    }

    Eigen::MatrixXd one(double v){
        return Eigen::MatrixXd::Constant(1, 1, v);
    }

    Eigen::RowVectorXd row(std::initializer_list<double> values){
        Eigen::RowVectorXd r(static_cast<int>(values.size()));
        int i = 0;
        for(const double v: values){
            r(i++) = v;
        }
        return r;
    }

    // Sr90 -> Y90 -> Zr90 with uncertain half-lives and decay energies
    data::DecayData sr90_chain(){
        data::DecayNuclide sr90;
        sr90.half_life = 9.085e8;
        sr90.half_life_uncertainty = 0.01*sr90.half_life;
        sr90.modes = {data::DecayMode{1.0, 1.0, 0}};
        sr90.light_particle = 1.96e5;
        sr90.light_particle_uncertainty = 1e3;
        data::DecayNuclide y90;
        y90.half_life = 2.3076e5;
        y90.half_life_uncertainty = 0.02*y90.half_life;
        y90.modes = {data::DecayMode{1.0, 1.0, 0}};
        y90.light_particle = 9.33e5;
        y90.light_particle_uncertainty = 2e3;
        y90.electromagnetic = 1e2;
        return {{zai::get_from_name("Sr90"), sr90}, {zai::get_from_name("Y90"), y90}};
    }

    core::BasicModel<double> sr90_model(){
        core::BasicModel<double> model;
        model.nuclides = {{"Sr90", 1e20}};
        model.dt = 1e5;
        model.steps = {core::TimeStep<double>{1e5, std::nullopt}, core::TimeStep<double>{3e5, std::nullopt}};
        return model;
    }

    // the chain, its setup and its reduced problem, made one time for all the tests
    struct Chain {
        data::DecayData decay = sr90_chain();
        core::BasicModel<double> model = sr90_model();
        uncertainty::Options options;
        D::Setup setup;
        L::ReducedProblem problem;

        Chain(){
            options.budget_nuclides = {"Y90", "Co60"};
            options.threads = 1;
            setup = D::make_setup(model, uncertainty::NuclearData{&decay}, options);
            problem = L::reduced_problem(setup, model);
        }

        int reduced(const std::string& name) const {
            return problem.position[index_of(name)];
        }
    };

    const Chain& chain(){
        static const Chain c;
        return c;
    }

    // the reduced decay matrix with a relative change eps of parameter p (its decay entries)
    Eigen::SparseMatrix<double> changed_matrix(const L::ReducedProblem& problem, int p, double eps){
        std::vector<Eigen::Triplet<double>> triplets;
        for(const auto& e: problem.parameters[p].decay){
            triplets.emplace_back(e.parent, e.daughter, eps*e.value);
        }
        Eigen::SparseMatrix<double> change(problem.size, problem.size);
        change.setFromTriplets(triplets.begin(), triplets.end());
        return Eigen::SparseMatrix<double>(problem.decay_mat + change);
    }

    // the derivative of the inventory after the steps for each parameter, from central differences
    Eigen::MatrixXd finite_differences(const L::ReducedProblem& problem, const std::vector<double>& dts){
        const int n_params = static_cast<int>(problem.parameters.size());
        Eigen::MatrixXd dn(problem.size, n_params);
        const double eps = 1e-5;
        for(int p = 0; p < n_params; ++p){
            Eigen::VectorXd up = problem.n0, down = problem.n0;
            for(const double dt: dts){
                up = core::cram48::solve<double>(changed_matrix(problem, p, eps), up, dt);
                down = core::cram48::solve<double>(changed_matrix(problem, p, -eps), down, dt);
            }
            dn.col(p) = (up - down)/(2*eps);
        }
        return dn;
    }

    // the forward derivatives of the steps, with forward_step (no clean)
    Eigen::MatrixXd forward_derivatives(const L::ReducedProblem& problem, const std::vector<double>& dts,
                                        Eigen::VectorXd* inventory = nullptr){
        D::ThreadPool pool(1);
        std::vector<L::WorkerBuffers> buffers(1);
        Eigen::VectorXd n = problem.n0;
        Eigen::MatrixXd dn = Eigen::MatrixXd::Zero(problem.size, static_cast<int>(problem.parameters.size()));
        for(const double dt: dts){
            n = L::forward_step(problem, n, dn, dt, 0.0, pool, buffers);
        }
        if(inventory != nullptr){
            *inventory = n;
        }
        return dn;
    }
}

// ---- the problem in the reduced indices ----

TEST_CASE("linear reduced_positions", "[linear]"){
    const auto position = L::reduced_positions({5, 2}, 8);
    CHECK(position == std::vector<int>{-1, -1, 1, -1, -1, 0, -1, -1});
    CHECK(L::reduced_positions({}, 3) == std::vector<int>{-1, -1, -1});
    CHECK_THROWS_AS(L::reduced_positions({3}, 3), std::out_of_range);
}

TEST_CASE("linear reduce_entries", "[linear]"){
    const std::vector<int> position = {-1, 0, 1, -1};
    // (parent, daughter, value)
    const D::Triplets triplets = {{1, 2, 0.5}, {2, 2, -3.0}, {0, 1, 7.0}, {2, 3, 9.0}};
    const auto entries = L::reduce_entries(triplets, position);
    REQUIRE(entries.size() == 2);
    CHECK(entries[0].daughter == 1);
    CHECK(entries[0].parent == 0);
    CHECK(entries[0].value == 0.5);
    CHECK(entries[1].daughter == 1);
    CHECK(entries[1].parent == 1);
    CHECK(entries[1].value == -3.0);
    CHECK(L::reduce_entries({}, position).empty());
}

TEST_CASE("linear subtract_entries", "[linear]"){
    Eigen::VectorXcd rhs = Eigen::VectorXcd::Constant(2, L::Complex(1.0, 1.0));
    Eigen::VectorXcd x(2);
    x << L::Complex(2.0, 0.0), L::Complex(0.0, 3.0);
    L::subtract_entries(rhs, {{0, 1, 2.0}, {1, 0, 1.0}, {1, 1, -1.0}}, 0.5, x);
    // rhs(0) -= 2*0.5*3i, rhs(1) -= 1*0.5*2 - 1*0.5*3i
    CHECK(rhs(0) == L::Complex(1.0, -2.0));
    CHECK(rhs(1) == L::Complex(0.0, 2.5));
}

TEST_CASE("linear reduce_parameter and reduce_yield_set", "[linear]"){
    const std::vector<int> position = {-1, 0, 1};
    D::Effect effect;
    effect.decay = {{1, 2, 4.0}, {0, 1, 1.0}};
    effect.reaction = {{2, 1, 5.0}};
    effect.yield_set = 3;
    effect.yield_coefficient = 0.25;
    effect.index = 2;
    const auto p = L::reduce_parameter(effect, position);
    REQUIRE(p.decay.size() == 1);
    CHECK(p.decay[0].daughter == 1);
    CHECK(p.decay[0].parent == 0);
    REQUIRE(p.reaction.size() == 1);
    CHECK(p.reaction[0].value == 5.0);
    CHECK(p.yield_set == 3);
    CHECK(p.yield_coefficient == 0.25);
    CHECK(p.index == 1);
    effect.index = -1;
    CHECK(L::reduce_parameter(effect, position).index == -1);
    // a nuclide that is not in the reduced indices
    effect.index = 0;
    CHECK(L::reduce_parameter(effect, position).index == -1);

    D::YieldSet set;
    set.reaction = true;
    set.production = {{1, 2, 0.5}, {0, 2, 1.0}};
    const auto reduced = L::reduce_yield_set(set, position);
    CHECK(reduced.reaction);
    REQUIRE(reduced.production.size() == 1);
    CHECK(reduced.production[0].value == 0.5);
}

TEST_CASE("linear reduced_problem", "[linear]"){
    const auto& c = chain();
    const auto& problem = c.problem;
    CHECK(problem.size == static_cast<int>(c.setup.relevant.size()));
    const int sr90 = c.reduced("Sr90");
    const int y90 = c.reduced("Y90");
    REQUIRE(sr90 >= 0);
    REQUIRE(y90 >= 0);
    CHECK(c.reduced("Zr90") >= 0);
    CHECK(c.reduced("Co60") == -1);
    CHECK(problem.n0(sr90) == 1e20);
    CHECK(problem.n0(y90) == 0.0);
    CHECK_THAT(problem.lambda(sr90), WithinRel(std::log(2.0)/9.085e8, 1e-12));
    CHECK(problem.light_particle(y90) == 9.33e5);
    CHECK(problem.electromagnetic(y90) == 1e2);
    CHECK(problem.heavy_particle(y90) == 0.0);
    CHECK(problem.parameters.size() == c.setup.parameters.size());
    CHECK(problem.yield_sets.empty());
    CHECK(problem.decay_mat.rows() == problem.size);
    // no reactions: an empty matrix of the same size
    CHECK(problem.reaction_mat.rows() == problem.size);
    CHECK(problem.reaction_mat.nonZeros() == 0);
}

TEST_CASE("linear reduced_problem with a yield set", "[linear]"){
    const auto& c = chain();
    D::Setup setup = c.setup;
    D::YieldSet set;
    set.reaction = true;
    // from Sr90 to Y90, and to a nuclide that atoms do not get to
    set.production = {{index_of("Sr90"), index_of("Y90"), 0.5}, {index_of("Sr90"), index_of("Co60"), 1.0}};
    setup.yield_sets.push_back(set);
    const auto problem = L::reduced_problem(setup, c.model);
    REQUIRE(problem.yield_sets.size() == 1);
    CHECK(problem.yield_sets[0].reaction);
    REQUIRE(problem.yield_sets[0].production.size() == 1);
    CHECK(problem.yield_sets[0].production[0].daughter == c.reduced("Y90"));
    CHECK(problem.yield_sets[0].production[0].parent == c.reduced("Sr90"));
}

TEST_CASE("linear step_matrix", "[linear]"){
    L::ReducedProblem problem;
    problem.size = 2;
    problem.decay_mat = Eigen::SparseMatrix<double>(2, 2);
    problem.decay_mat.insert(0, 0) = -1.0;
    problem.reaction_mat = Eigen::SparseMatrix<double>(2, 2);
    problem.reaction_mat.insert(0, 1) = 3.0;
    CHECK(Eigen::MatrixXd(L::step_matrix(problem, 0.0)).isApprox(Eigen::MatrixXd(problem.decay_mat)));
    const Eigen::MatrixXd scaled = Eigen::MatrixXd(L::step_matrix(problem, 2.0));
    CHECK(scaled(0, 0) == -1.0);
    CHECK(scaled(0, 1) == 6.0);
    CHECK(scaled(1, 0) == 0.0);
}

TEST_CASE("linear cleaned_indices and clear_indices", "[linear]"){
    const std::vector<int> relevant = {0, 1, 2, 3, data::SINK_INDEX};
    Eigen::VectorXd n(5);
    n << 1.0, 0.0, -1e-3, std::numeric_limits<double>::quiet_NaN(), 5.0;
    const auto cleaned = L::cleaned_indices(relevant, n);
    // zero, negative, not a number, and the sink
    CHECK(cleaned == std::vector<int>{1, 2, 3, 4});

    Eigen::MatrixXd dn = Eigen::MatrixXd::Ones(5, 2);
    L::clear_indices(cleaned, n, &dn);
    CHECK(n(0) == 1.0);
    CHECK(n.tail(4).isZero(0.0));
    CHECK(dn.row(0).isOnes());
    CHECK(dn.bottomRows(4).isZero(0.0));

    Eigen::VectorXd m = Eigen::VectorXd::Ones(3);
    L::clear_indices({2}, m);
    CHECK(m(2) == 0.0);
    CHECK(m(1) == 1.0);
}

// ---- the results of a step ----

TEST_CASE("linear block_variances and total", "[linear]"){
    Eigen::MatrixXd correlated(2, 2);
    correlated << 0.1, 0.0,
                  0.2, 0.3;
    const std::vector<D::Block> blocks = {block("a", {0, 1}, correlated), block("b", {2}, one(0.5))};
    const auto variances = L::block_variances(row({1.0, 2.0, 3.0}), blocks);
    REQUIRE(variances.size() == 2);
    // s L for (1, 2): (0.1 + 0.4, 0.6)
    CHECK_THAT(variances[0], WithinRel(0.25 + 0.36, 1e-14));
    CHECK_THAT(variances[1], WithinRel(2.25, 1e-14));
    CHECK_THAT(L::total(variances), WithinRel(2.86, 1e-14));
    CHECK(L::total({}) == 0.0);
    CHECK(L::block_variances(row({1.0}), {}).empty());
}

TEST_CASE("linear budget", "[linear]"){
    const std::vector<D::Block> blocks = {block("a", {0}, one(1)), block("b", {1}, one(1)), block("c", {2}, one(1)),
                                          block("d", {3}, one(1)), block("e", {4}, one(1))};
    const auto budget = L::budget({1.0, 3.0, 0.0, 1.0, std::numeric_limits<double>::quiet_NaN()}, blocks, 10);
    // the largest first, blocks with the same variance in their order, no 0 or not a number
    REQUIRE(budget.size() == 3);
    CHECK(budget[0].name == "b");
    CHECK(budget[1].name == "a");
    CHECK(budget[2].name == "d");
    CHECK(budget[0].variance == 3.0);
    CHECK(budget[0].fraction == 0.0);

    // NaNs anywhere in the vector must still satisfy strict weak ordering
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const auto with_nans = L::budget({nan, 1.0, nan, 3.0, 1.0}, blocks, 10);
    REQUIRE(with_nans.size() == 3);
    CHECK(with_nans[0].name == "d");
    CHECK(with_nans[1].name == "b");
    CHECK(with_nans[2].name == "e");

    const auto fractions = L::budget({1.0, 3.0}, {blocks[0], blocks[1]}, 10);
    CHECK(fractions[0].fraction == 0.75);
    CHECK(fractions[1].fraction == 0.25);
    CHECK(L::budget({1.0, 3.0}, {blocks[0], blocks[1]}, 1).size() == 1);
    CHECK(L::budget({1.0, 3.0}, {blocks[0], blocks[1]}, 0).empty());
    CHECK(L::budget({0.0, 0.0}, {blocks[0], blocks[1]}, 10).empty());
    CHECK(L::budget({}, {}, 10).empty());
}

TEST_CASE("linear estimate", "[linear]"){
    const auto e = L::estimate(5.0, 4.0);
    CHECK(e.value == 5.0);
    CHECK(e.mean == 5.0);
    CHECK(e.std == 2.0);
    CHECK(std::isnan(e.lower));
    CHECK(std::isnan(e.upper));
    // a negative variance from rounding
    CHECK(L::estimate(1.0, -1e-30).std == 0.0);
}

TEST_CASE("linear weights", "[linear]"){
    L::ReducedProblem problem;
    problem.lambda = Eigen::Vector2d(2.0, 3.0);
    problem.light_particle = Eigen::Vector2d(10.0, 0.0);
    problem.electromagnetic = Eigen::Vector2d(0.0, 20.0);
    problem.heavy_particle = Eigen::Vector2d(1.0, 1.0);
    const auto w = L::weights(problem);
    const double e = physics::EV_TO_J;
    CHECK(w.activity == problem.lambda);
    CHECK(w.light_particle.isApprox(Eigen::Vector2d(20.0*e, 0.0)));
    CHECK(w.electromagnetic.isApprox(Eigen::Vector2d(0.0, 60.0*e)));
    CHECK(w.heavy_particle.isApprox(Eigen::Vector2d(2.0*e, 3.0*e)));
}

TEST_CASE("linear budget_positions", "[linear]"){
    const auto position = L::reduced_positions({index_of("Co60"), index_of("Ni60")}, data::ZAI_SIZE);
    const auto positions = L::budget_positions(position, {"Ni60", "Co60", "Fe56"});
    CHECK(positions == std::map<std::string, int>{{"Co60", 0}, {"Ni60", 1}, {"Fe56", -1}});
    CHECK(L::budget_positions(position, {}).empty());
}

TEST_CASE("linear add_direct_effects", "[linear]"){
    L::ReducedProblem problem;
    problem.size = 1;
    problem.lambda = Eigen::VectorXd::Constant(1, 2.0);
    problem.light_particle = Eigen::VectorXd::Constant(1, 10.0);
    problem.electromagnetic = Eigen::VectorXd::Constant(1, 20.0);
    problem.heavy_particle = Eigen::VectorXd::Constant(1, 30.0);
    problem.parameters.resize(2);
    problem.parameters[0].index = 0;
    std::vector<D::Parameter> parameters(2);
    parameters[0].effect.decay_constant = -2.0;
    parameters[0].effect.light_particle = 5.0;
    // the second parameter changes no decay data: no direct effect
    parameters[1].effect.decay_constant = 100.0;

    L::Sensitivities s{row({0.0, 1.0}), row({0.0, 1.0}), row({0.0, 1.0}), row({0.0, 1.0}), {}};
    L::add_direct_effects(s, parameters, problem, Eigen::VectorXd::Constant(1, 3.0));
    const double e = physics::EV_TO_J;
    // d(lambda n) = -6, d(lambda E n) = -6 E + lambda dE n
    CHECK(s.activity(0) == -6.0);
    CHECK_THAT(s.light_particle(0), WithinRel((-60.0 + 30.0)*e, 1e-14));
    CHECK_THAT(s.electromagnetic(0), WithinRel(-120.0*e, 1e-14));
    CHECK_THAT(s.heavy_particle(0), WithinRel(-180.0*e, 1e-14));
    CHECK(s.activity(1) == 1.0);
    CHECK(s.heavy_particle(1) == 1.0);
}

TEST_CASE("linear set_totals", "[linear]"){
    const std::vector<D::Block> blocks = {block("b", {0}, one(0.1))};
    const L::Sensitivities s{row({10.0}), row({20.0}), row({0.0}), row({-40.0}), {}};
    const L::Weights w{Eigen::VectorXd::Constant(1, 2.0), Eigen::VectorXd::Constant(1, 3.0),
                       Eigen::VectorXd::Constant(1, 4.0), Eigen::VectorXd::Constant(1, 5.0)};
    uncertainty::StepUncertainty step;
    L::set_totals(step, s, w, Eigen::VectorXd::Constant(1, 1.0), blocks, 10);
    CHECK(step.activity.value == 2.0);
    CHECK_THAT(step.activity.std, WithinRel(1.0, 1e-14));
    CHECK(step.heat.value == 12.0);
    // the parts of the heat are added before the variance
    CHECK_THAT(step.heat.std, WithinRel(2.0, 1e-14));
    CHECK_THAT(step.heat_light_particle.std, WithinRel(2.0, 1e-14));
    CHECK(step.heat_electromagnetic.std == 0.0);
    CHECK_THAT(step.heat_heavy_particle.std, WithinRel(4.0, 1e-14));
    REQUIRE(step.activity_budget.size() == 1);
    CHECK(step.activity_budget[0].name == "b");
    CHECK(step.activity_budget[0].fraction == 1.0);
    REQUIRE(step.heat_budget.size() == 1);
    L::set_totals(step, s, w, Eigen::VectorXd::Constant(1, 1.0), blocks, 0);
    CHECK(step.activity_budget.empty());
}

TEST_CASE("linear nuclide_estimates", "[linear]"){
    const std::vector<int> relevant = {index_of("Co60"), index_of("Ni60"), index_of("Fe56")};
    const Eigen::Vector3d n(5.0, 0.0, 1.0);
    const auto with_variance = L::nuclide_estimates(n, Eigen::VectorXd(Eigen::Vector3d(4.0, 1.0, 1.0)), relevant, 0.0);
    REQUIRE(with_variance.size() == 2);
    CHECK(with_variance.at("Co60").value == 5.0);
    CHECK(with_variance.at("Co60").std == 2.0);
    CHECK(with_variance.at("Fe56").std == 1.0);
    // the threshold
    const auto above = L::nuclide_estimates(n, std::nullopt, relevant, 2.0);
    REQUIRE(above.size() == 1);
    CHECK(std::isnan(above.at("Co60").std));
    CHECK(L::nuclide_estimates(n, std::nullopt, relevant, 5.0).size() == 1);
}

TEST_CASE("linear nuclide_budgets and set_budget_nuclide_std", "[linear]"){
    const std::vector<int> relevant = {index_of("Co60")};
    const std::vector<D::Block> blocks = {block("b", {0}, one(1.0))};
    L::Sensitivities s;
    s.nuclides[0] = row({3.0});
    const std::map<std::string, int> positions = {{"Co60", 0}, {"Ni60", -1}};
    const auto budgets = L::nuclide_budgets(s, positions, blocks, 10);
    REQUIRE(budgets.size() == 2);
    REQUIRE(budgets.at("Co60").size() == 1);
    CHECK(budgets.at("Co60")[0].variance == 9.0);
    CHECK(budgets.at("Ni60").empty());

    std::map<std::string, uncertainty::Estimate> nuclides = {{"Co60", L::estimate(1.0, 0.0)}};
    nuclides["Co60"].std = std::numeric_limits<double>::quiet_NaN();
    L::set_budget_nuclide_std(nuclides, s, positions, relevant, blocks);
    CHECK(nuclides.at("Co60").std == 3.0);
    // a budget nuclide that is not in the results is not added
    std::map<std::string, uncertainty::Estimate> none;
    L::set_budget_nuclide_std(none, s, positions, relevant, blocks);
    CHECK(none.empty());
}

TEST_CASE("linear step_result", "[linear]"){
    const auto& c = chain();
    const int m = c.problem.size;
    const int n_params = static_cast<int>(c.problem.parameters.size());
    Eigen::VectorXd n = Eigen::VectorXd::Zero(m);
    n(c.reduced("Sr90")) = 1e20;
    n(c.reduced("Y90")) = 1e16;
    L::Sensitivities zero{Eigen::RowVectorXd::Zero(n_params), Eigen::RowVectorXd::Zero(n_params),
                          Eigen::RowVectorXd::Zero(n_params), Eigen::RowVectorXd::Zero(n_params), {}};
    zero.nuclides[c.reduced("Y90")] = Eigen::RowVectorXd::Zero(n_params);
    // with no change through the inventory, only the direct change of the decay data is left
    const auto step = L::step_result(c.setup, c.problem, n, zero, std::nullopt, c.options);
    CHECK_THAT(step.activity.value, WithinRel(L::weights(c.problem).activity.dot(n), 1e-14));
    CHECK(step.activity.std > 0.0);
    CHECK(step.heat.std > 0.0);
    CHECK(std::isnan(step.nuclides.at("Sr90").std));
    // a budget nuclide has its std (here 0)
    CHECK(step.nuclides.at("Y90").std == 0.0);
    CHECK(step.nuclide_budgets.at("Y90").empty());
    CHECK(step.nuclide_budgets.at("Co60").empty());

    const auto forward = L::step_result(c.setup, c.problem, n, zero, Eigen::VectorXd(Eigen::VectorXd::Ones(m)), c.options);
    CHECK(forward.nuclides.at("Sr90").std == 1.0);
    CHECK(forward.activity.std == step.activity.std);
}

// ---- the forward derivatives ----

TEST_CASE("linear forward_sensitivities and nuclide_variances", "[linear]"){
    Eigen::MatrixXd dn(2, 2);
    dn << 1.0, 2.0,
          3.0, 4.0;
    const L::Weights w{Eigen::Vector2d(1.0, 2.0), Eigen::Vector2d(0.0, 1.0), Eigen::Vector2d(1.0, 0.0),
                       Eigen::Vector2d(0.0, 0.0)};
    const auto s = L::forward_sensitivities(w, dn, {{"A", 1}, {"B", -1}});
    CHECK(s.activity == row({7.0, 10.0}));
    CHECK(s.light_particle == row({3.0, 4.0}));
    CHECK(s.electromagnetic == row({1.0, 2.0}));
    CHECK(s.heavy_particle == row({0.0, 0.0}));
    REQUIRE(s.nuclides.size() == 1);
    CHECK(s.nuclides.at(1) == row({3.0, 4.0}));

    const auto variances = L::nuclide_variances(dn, {block("a", {0}, one(2.0)), block("b", {1}, one(1.0))});
    CHECK(variances.isApprox(Eigen::Vector2d(8.0, 52.0)));
    CHECK(L::nuclide_variances(dn, {}).isZero(0.0));
}

TEST_CASE("linear yield_changes and subtract_parameter_change", "[linear]"){
    L::ReducedProblem problem;
    problem.size = 2;
    problem.yield_sets = {{false, {{1, 0, 0.5}}}, {true, {{0, 1, 2.0}}}};
    Eigen::VectorXcd x(2);
    x << 1.0, 2.0;
    const auto changes = L::yield_changes(problem, x, 10.0, 3.0);
    REQUIRE(changes.size() == 2);
    // the decay set uses dt, the reaction set reaction_dt
    CHECK(changes[0] == Eigen::Vector2cd(0.0, 5.0));
    CHECK(changes[1] == Eigen::Vector2cd(12.0, 0.0));
    problem.yield_sets.clear();
    CHECK(L::yield_changes(problem, x, 10.0, 3.0).empty());

    L::ReducedParameter parameter;
    parameter.decay = {{0, 0, 1.0}};
    parameter.reaction = {{1, 0, 1.0}};
    parameter.yield_set = 0;
    parameter.yield_coefficient = 2.0;
    const std::vector<Eigen::VectorXcd> yield_x = {Eigen::Vector2cd(1.0, 1.0)};
    Eigen::VectorXcd rhs = Eigen::VectorXcd::Zero(2);
    // a cooling step: no reaction change
    L::subtract_parameter_change(rhs, parameter, 10.0, 0.0, x, yield_x);
    CHECK(rhs == Eigen::Vector2cd(-12.0, -2.0));
    rhs.setZero();
    L::subtract_parameter_change(rhs, parameter, 10.0, 3.0, x, yield_x);
    CHECK(rhs == Eigen::Vector2cd(-12.0, -5.0));
    // no yield set
    parameter.yield_set = -1;
    rhs.setZero();
    L::subtract_parameter_change(rhs, parameter, 10.0, 0.0, x, {});
    CHECK(rhs == Eigen::Vector2cd(-10.0, 0.0));
}

TEST_CASE("linear forward_step gives the derivative of the CRAM solve", "[linear]"){
    const auto& problem = chain().problem;
    const std::vector<double> dts = {1e5, 3e5};
    Eigen::VectorXd n;
    const Eigen::MatrixXd dn = forward_derivatives(problem, dts, &n);
    const Eigen::MatrixXd expected = finite_differences(problem, dts);
    REQUIRE(dn.cols() == expected.cols());
    CHECK((dn - expected).cwiseAbs().maxCoeff() <= 1e-6*expected.cwiseAbs().maxCoeff());
    CHECK(dn.cwiseAbs().maxCoeff() > 0.0);
    // the inventory is the CRAM solve
    Eigen::VectorXd solve = problem.n0;
    for(const double dt: dts){
        solve = core::cram48::solve<double>(problem.decay_mat, solve, dt);
    }
    CHECK(n.isApprox(solve, 1e-14));

    SECTION("more threads give the same derivatives"){
        D::ThreadPool pool(3);
        std::vector<L::WorkerBuffers> buffers(3);
        Eigen::VectorXd m = problem.n0;
        Eigen::MatrixXd dm = Eigen::MatrixXd::Zero(problem.size, dn.cols());
        for(const double dt: dts){
            m = L::forward_step(problem, m, dm, dt, 0.0, pool, buffers);
        }
        CHECK(dm.isApprox(dn, 1e-14));
    }
    SECTION("an empty problem"){
        L::ReducedProblem empty;
        D::ThreadPool pool(1);
        std::vector<L::WorkerBuffers> buffers(1);
        Eigen::MatrixXd none(0, 2);
        CHECK(L::forward_step(empty, Eigen::VectorXd(), none, 1.0, 0.0, pool, buffers).size() == 0);
    }
}

TEST_CASE("linear forward", "[linear]"){
    const auto& c = chain();
    const auto result = L::forward(c.setup, c.problem, c.model, c.options);
    REQUIRE(result.steps.size() == 2);
    const Eigen::MatrixXd dn = forward_derivatives(c.problem, {1e5, 3e5});
    const auto variances = L::nuclide_variances(dn, c.setup.blocks);
    const auto& y90 = result.steps[1].nuclides.at("Y90");
    CHECK_THAT(y90.std, WithinRel(std::sqrt(variances(c.reduced("Y90"))), 1e-12));
    CHECK(result.steps[1].nuclide_budgets.count("Y90") == 1);
    CHECK(result.steps[1].heat.std > 0.0);
}

// ---- the adjoint derivatives ----

TEST_CASE("linear entry_gradient", "[linear]"){
    L::PoleVectors alpha_z = L::PoleVectors::Zero(2, core::cram48::N_COEFF);
    L::PoleVectors y = L::PoleVectors::Zero(2, core::cram48::N_COEFF);
    alpha_z(1, 0) = L::Complex(1.0, 1.0);
    alpha_z(1, 5) = L::Complex(0.0, 2.0);
    y(0, 0) = L::Complex(2.0, 0.0);
    y(0, 5) = L::Complex(1.0, 0.0);
    // -2*0.5*Re(3*((1 + i)*2 + 2i*1))
    CHECK(L::entry_gradient({{1, 0, 3.0}}, 0.5, alpha_z, y) == -6.0);
    CHECK(L::entry_gradient({}, 0.5, alpha_z, y) == 0.0);
    CHECK(L::entry_gradient({{0, 1, 3.0}}, 0.5, alpha_z, y) == 0.0);
}

TEST_CASE("linear adjoint_history", "[linear]"){
    const auto& c = chain();
    const auto history = L::adjoint_history(c.setup, c.problem, c.model);
    REQUIRE(history.steps.size() == 2);
    REQUIRE(history.inventories.size() == 2);
    CHECK(history.steps[0].dt == 1e5);
    CHECK(history.steps[1].dt == 3e5);
    CHECK(history.steps[0].reaction_dt == 0.0);
    REQUIRE(history.steps[0].factors != nullptr);
    Eigen::VectorXd n = c.problem.n0;
    for(int k = 0; k < 2; ++k){
        n = core::cram48::solve<double>(c.problem.decay_mat, n, history.steps[k].dt);
        CHECK(history.steps[k].cleaned == L::cleaned_indices(c.setup.relevant, n));
        L::clear_indices(history.steps[k].cleaned, n);
        CHECK(history.inventories[k].isApprox(n, 1e-12));
    }
}

TEST_CASE("linear adjoint_sensitivity is the same as the forward derivatives", "[linear]"){
    const auto& c = chain();
    const auto history = L::adjoint_history(c.setup, c.problem, c.model);
    const L::Weights w = L::weights(c.problem);
    const std::vector<double> dts = {1e5, 3e5};
    for(int last = 0; last < 2; ++last){
        const Eigen::MatrixXd dn = forward_derivatives(c.problem, {dts.begin(), dts.begin() + last + 1});
        for(const Eigen::VectorXd& weight: {w.activity, w.light_particle,
                                            Eigen::VectorXd(Eigen::VectorXd::Unit(c.problem.size, c.reduced("Y90")))}){
            const Eigen::RowVectorXd forward = weight.transpose()*dn;
            const Eigen::RowVectorXd adjoint = L::adjoint_sensitivity(c.problem, history.steps, last, weight);
            CHECK((adjoint - forward).cwiseAbs().maxCoeff() <= 1e-9*forward.cwiseAbs().maxCoeff());
        }
    }
}

TEST_CASE("linear adjoint_sensitivity stops when the weights are 0", "[linear]"){
    L::ReducedProblem problem;
    problem.size = 1;
    problem.parameters.resize(2);
    // the steps have no factors: they must not be used
    std::vector<L::AdjointStep> steps(2);
    CHECK(L::adjoint_sensitivity(problem, steps, 1, Eigen::VectorXd::Zero(1)).isZero(0.0));
    steps[1].cleaned = {0};
    CHECK(L::adjoint_sensitivity(problem, steps, 1, Eigen::VectorXd::Ones(1)).isZero(0.0));
    // an empty problem
    L::ReducedProblem empty;
    empty.parameters.resize(3);
    CHECK(L::adjoint_sensitivity(empty, {}, 0, Eigen::VectorXd()).size() == 3);
}

TEST_CASE("linear add_step_gradient", "[linear]"){
    L::ReducedProblem problem;
    problem.size = 2;
    problem.yield_sets = {{false, {{1, 0, 1.0}}}, {true, {{1, 0, 1.0}}}};
    problem.parameters.resize(3);
    problem.parameters[0].decay = {{1, 0, 1.0}};
    problem.parameters[1].reaction = {{1, 0, 1.0}};
    problem.parameters[2].yield_set = 1;
    problem.parameters[2].yield_coefficient = 0.5;
    L::AdjointStep step;
    step.dt = 2.0;
    step.reaction_dt = 4.0;
    step.y = L::PoleVectors::Zero(2, core::cram48::N_COEFF);
    step.y(0, 0) = 1.0;
    L::PoleVectors alpha_z = L::PoleVectors::Zero(2, core::cram48::N_COEFF);
    alpha_z(1, 0) = 1.0;
    Eigen::RowVectorXd s = Eigen::RowVectorXd::Ones(3);
    L::add_step_gradient(s, problem, step, alpha_z);
    // -2*dt, -2*reaction_dt, and 0.5 times the reaction yield set
    CHECK(s == row({1.0 - 4.0, 1.0 - 8.0, 1.0 - 4.0}));
    // a cooling step has no reaction change
    step.reaction_dt = 0.0;
    s.setZero();
    L::add_step_gradient(s, problem, step, alpha_z);
    CHECK(s == row({-4.0, 0.0, 0.0}));
}

TEST_CASE("linear adjoint_sensitivities and adjoint", "[linear]"){
    const auto& c = chain();
    const auto history = L::adjoint_history(c.setup, c.problem, c.model);
    const auto positions = L::budget_positions(c.problem.position, c.options.budget_nuclides);
    const auto s = L::adjoint_sensitivities(c.problem, history.steps, 1, L::weights(c.problem), positions);
    REQUIRE(s.nuclides.size() == 1);
    CHECK(s.nuclides.count(c.reduced("Y90")) == 1);
    CHECK(s.activity.size() == static_cast<int>(c.problem.parameters.size()));

    const auto adjoint = L::adjoint(c.setup, c.problem, c.model, c.options);
    const auto forward = L::forward(c.setup, c.problem, c.model, c.options);
    REQUIRE(adjoint.steps.size() == 2);
    for(int k = 0; k < 2; ++k){
        CHECK_THAT(adjoint.steps[k].activity.std, WithinRel(forward.steps[k].activity.std, 1e-8));
        CHECK_THAT(adjoint.steps[k].heat.std, WithinRel(forward.steps[k].heat.std, 1e-8));
        CHECK_THAT(adjoint.steps[k].nuclides.at("Y90").std, WithinRel(forward.steps[k].nuclides.at("Y90").std, 1e-8));
        CHECK(std::isnan(adjoint.steps[k].nuclides.at("Sr90").std));
    }
}

TEST_CASE("linear check_derivatives", "[linear]"){
    CHECK_NOTHROW(L::check_derivatives("forward"));
    CHECK_NOTHROW(L::check_derivatives("adjoint"));
    CHECK_THROWS_WITH(L::check_derivatives("backward"), "derivatives must be forward or adjoint, not backward");
    CHECK_THROWS_AS(L::check_derivatives(""), std::invalid_argument);
}

TEST_CASE("propagate_linear", "[linear]"){
    const auto& c = chain();
    const uncertainty::NuclearData nuclear_data{&c.decay};
    const auto result = uncertainty::propagate_linear(c.model, nuclear_data, c.options);
    CHECK(result.method == "linear");
    CHECK(result.samples == 0);
    CHECK_FALSE(result.seed.has_value());
    CHECK(result.parameters.size() == c.setup.parameters.size());
    CHECK(result.warnings == c.setup.warnings);
    REQUIRE(result.steps.size() == 2);
    const auto forward = L::forward(c.setup, c.problem, c.model, c.options);
    CHECK(result.steps[1].heat.std == forward.steps[1].heat.std);

    auto options = c.options;
    options.derivatives = "adjoint";
    const auto adjoint = uncertainty::propagate_linear(c.model, nuclear_data, options);
    CHECK(adjoint.method == "linear");
    CHECK(std::isnan(adjoint.steps[1].nuclides.at("Sr90").std));
    CHECK_THAT(adjoint.steps[1].heat.std, WithinRel(forward.steps[1].heat.std, 1e-8));

    options.derivatives = "reverse";
    CHECK_THROWS_WITH(uncertainty::propagate_linear(c.model, nuclear_data, options),
                      "derivatives must be forward or adjoint, not reverse");
}
