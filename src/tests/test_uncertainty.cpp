// The uncertainty propagation (nis/uncertainty): the exact answer for one decay, Monte Carlo against the exact
// lognormal moments, the inverse normal distribution, and the uncertainties of the ENDF decay data.
// The Python tests (src/tests/python/uncertaintytests.py) compare the derivatives with a 60 digit matrix exponential.

#include <algorithm>
#include <atomic>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <mutex>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <limits>
#include "nis/data/fission_yields.hpp"
#include "nis/endf/decay.hpp"
#include "nis/io/input.hpp"
#include "nis/uncertainty/parallel.hpp"
#include "nis/uncertainty/uncertainty.hpp"
#include "nis/zai.hpp"

using namespace nis;
using Catch::Matchers::WithinRel;
using Catch::Matchers::WithinAbs;

namespace {
    constexpr double HALF_LIFE = 3.888e8;

    data::DecayData tritium(double relative_uncertainty){
        data::DecayNuclide h3;
        h3.half_life = HALF_LIFE;
        h3.half_life_uncertainty = relative_uncertainty*HALF_LIFE;
        h3.modes = {data::DecayMode{1.0, 1.0, 0}};
        h3.light_particle = 5700.0;
        return {{zai::get_from_name("H3"), h3}};
    }

    core::BasicModel<double> tritium_model(double dt){
        core::BasicModel<double> model;
        model.nuclides = {{"H3", 1e20}};
        model.steps = {core::TimeStep<double>{dt, std::nullopt}};
        return model;
    }
}

TEST_CASE("linear: one decay is exact", "[uncertainty]"){
    const data::DecayData decay = tritium(0.05);
    const auto model = tritium_model(2*HALF_LIFE);
    const uncertainty::NuclearData nuclear_data{&decay};
    const auto result = uncertainty::propagate_linear(model, nuclear_data, uncertainty::Options());
    REQUIRE(result.parameters.size() == 1);
    REQUIRE(result.parameters[0].name == "H3 half-life");
    const auto& h3 = result.steps.at(0).nuclides.at("H3");
    // N = N0 exp(-ln2 t/T), dN/d(eps) = N ln2 t/T for T(1+eps)
    REQUIRE_THAT(h3.value, WithinRel(0.25e20, 1e-12));
    REQUIRE_THAT(h3.std, WithinRel(0.25e20*std::log(2.0)*2*0.05, 1e-10));
    // A = ln2/T N: d ln A/d(eps) = -1 + ln2 t/T
    const auto& activity = result.steps.at(0).activity;
    REQUIRE_THAT(activity.std/activity.value, WithinRel((2*std::log(2.0) - 1)*0.05, 1e-10));
    REQUIRE(result.steps.at(0).activity_budget.size() == 1);
    REQUIRE_THAT(result.steps.at(0).activity_budget[0].fraction, WithinRel(1.0, 1e-12));
}

TEST_CASE("linear: the adjoint gives the same totals", "[uncertainty]"){
    const data::DecayData decay = tritium(0.05);
    auto model = tritium_model(2*HALF_LIFE);
    model.steps.push_back(core::TimeStep<double>{HALF_LIFE, std::nullopt});
    const uncertainty::NuclearData nuclear_data{&decay};
    uncertainty::Options options;
    const auto forward = uncertainty::propagate_linear(model, nuclear_data, options);
    options.derivatives = "adjoint";
    const auto adjoint = uncertainty::propagate_linear(model, nuclear_data, options);
    REQUIRE(adjoint.steps.size() == 2);
    for(std::size_t k = 0; k < 2; ++k){
        REQUIRE_THAT(adjoint.steps[k].activity.std, WithinRel(forward.steps[k].activity.std, 1e-10));
        REQUIRE_THAT(adjoint.steps[k].heat.std, WithinRel(forward.steps[k].heat.std, 1e-10));
        // the nuclides have the values only
        REQUIRE_THAT(adjoint.steps[k].nuclides.at("H3").value, WithinRel(forward.steps[k].nuclides.at("H3").value, 1e-12));
        REQUIRE(std::isnan(adjoint.steps[k].nuclides.at("H3").std));
    }
    options.derivatives = "reverse";
    REQUIRE_THROWS_AS(uncertainty::propagate_linear(model, nuclear_data, options), std::invalid_argument);
}

TEST_CASE("monte carlo: lognormal half-life", "[uncertainty]"){
    const double relative = 0.2;
    const data::DecayData decay = tritium(relative);
    const auto model = tritium_model(4*HALF_LIFE);
    const uncertainty::NuclearData nuclear_data{&decay};
    uncertainty::Options options;
    options.samples = 4000;
    // a fixed seed, so the test always has the same samples
    options.seed = 1;
    const auto result = uncertainty::propagate_monte_carlo(model, nuclear_data, options);
    REQUIRE(result.seed == 1ULL);
    const auto& h3 = result.steps.at(0).nuclides.at("H3");
    // the exact moments: N0 exp(-4 ln2/f), log f normal with variance s2 and mean -s2/2 (Gauss-Hermite)
    const double s2 = std::log1p(relative*relative);
    double m1 = 0.0, m2 = 0.0, weights = 0.0;
    for(int i = -400; i <= 400; ++i){
        const double z = i*0.02;
        const double w = std::exp(-z*z/2);
        const double n = 1e20*std::exp(-4*std::log(2.0)/std::exp(std::sqrt(s2)*z - s2/2));
        m1 += w*n;
        m2 += w*n*n;
        weights += w;
    }
    m1 /= weights;
    const double std = std::sqrt(m2/weights - m1*m1);
    REQUIRE(std::abs(h3.std - std) < 4*h3.std_error);
    REQUIRE(std::abs(h3.mean - m1) < 4*h3.std/std::sqrt(options.samples));
    REQUIRE(h3.lower < h3.value);
    REQUIRE(h3.upper > h3.value);
}

TEST_CASE("normal quantile", "[uncertainty]"){
    REQUIRE_THAT(uncertainty::normal_quantile(0.5), WithinAbs(0.0, 1e-15));
    REQUIRE_THAT(uncertainty::normal_quantile(0.975), WithinRel(1.959963984540054, 1e-14));
    REQUIRE_THAT(uncertainty::normal_quantile(1e-10), WithinRel(-6.361340902404056, 1e-13));
    REQUIRE_THAT(uncertainty::normal_quantile(1.0 - 1e-6), WithinRel(4.753424308822899, 1e-10));
    REQUIRE_THROWS(uncertainty::normal_quantile(0.0));
}

TEST_CASE("decay data uncertainties from ENDF", "[uncertainty]"){
    const auto decay = endf::read_decay_data_from_file(std::string(NIS_TEST_RESOURCES_DIR) + "/mini/decay.dec");
    const auto& co60 = decay.at(zai::get_from_name("Co60"));
    // JEFF-3.1.1: 1.66337e8 +- 3.15569e4 s
    REQUIRE_THAT(co60.half_life_uncertainty, WithinRel(3.15569e4, 1e-12));
    REQUIRE_THAT(co60.light_particle_uncertainty, WithinRel(242.251, 1e-12));
    REQUIRE_THAT(co60.electromagnetic_uncertainty, WithinRel(352.186, 1e-12));
}

TEST_CASE("reaction uncertainty file", "[uncertainty]"){
    const auto read = [](const std::string& text){
        std::istringstream input(text);
        return uncertainty::read_reaction_uncertainties(input, "test.csv");
    };
    SECTION("a correct file"){
        const auto data = read("target,mt,relative_uncertainty\n# comment\n\nCo59,102,0.05\nFe56, 5, 0.2, Mn54\r\n");
        REQUIRE(data.size() == 2);
        REQUIRE(data[0].first == uncertainty::ReactionKey{zai::get_from_name("Co59"), 102, 0});
        REQUIRE(data[1].first == uncertainty::ReactionKey{zai::get_from_name("Fe56"), 5, zai::get_from_name("Mn54")});
        REQUIRE_THAT(data[1].relative_covariance(0, 0), WithinRel(0.04, 1e-15));
    }
    SECTION("errors give the source and the line"){
        using Catch::Matchers::ContainsSubstring;
        REQUIRE_THROWS_WITH(read("Co59,102,0.1\nCo59,102,1e-1x\n"), ContainsSubstring("test.csv line 2: ") && ContainsSubstring("number"));
        REQUIRE_THROWS_WITH(read("Co59,102,0.1\nCo59,16,0.1\nCo59,102,0.2\n"), ContainsSubstring("line 3") && ContainsSubstring("also on line 1"));
        REQUIRE_THROWS_WITH(read("Co59,5,0.1\n"), ContainsSubstring("line 1") && ContainsSubstring("need the product"));
        REQUIRE_THROWS_WITH(read("Co59,102,0.1,Co60\n"), ContainsSubstring("only MT=4 and MT=5"));
        REQUIRE_THROWS_WITH(read("Co59,4,0.1,Co60\n"), ContainsSubstring("isomer"));
        REQUIRE_THROWS_WITH(read("Co59,999,0.1\n"), ContainsSubstring("not a reaction"));
        REQUIRE_THROWS_WITH(read("Co59x,102,0.1\n"), ContainsSubstring("unknown target"));
        REQUIRE_THROWS_WITH(read("Co59,102,-0.1\n"), ContainsSubstring("negative"));
        REQUIRE_THROWS_WITH(read("Co59,102,inf\n"), ContainsSubstring("number"));
        REQUIRE_THROWS_AS(read("Co59,102\n"), std::invalid_argument);
    }
    SECTION("the reaction lines of the input deck have the same checks"){
        using Catch::Matchers::ContainsSubstring;
        const std::vector<core::ReactionUncertaintyLine> lines = {{12, {"Co59", "102", "0.05"}},
                                                                  {13, {"Fe56", "5", "0.2", "Mn54"}}};
        const auto data = uncertainty::reaction_uncertainties(lines);
        REQUIRE(data.size() == 2);
        REQUIRE(data[1].first == uncertainty::ReactionKey{zai::get_from_name("Fe56"), 5, zai::get_from_name("Mn54")});
        REQUIRE_THROWS_WITH(uncertainty::reaction_uncertainties({{12, {"Co59", "102", "0.05"}}, {14, {"Co59", "102", "0.1"}}}),
                            ContainsSubstring("input line 14: ") && ContainsSubstring("also on line 12"));
        REQUIRE_THROWS_WITH(uncertainty::reaction_uncertainties({{3, {"Co59", "102"}}}),
                            ContainsSubstring("input line 3: give reaction <target> <mt> <relative_uncertainty> [product]"));
    }
}

TEST_CASE("the thread pool", "[uncertainty]"){
    using nis::uncertainty::detail::ThreadPool;
    ThreadPool pool(4);
    REQUIRE(pool.size() == 4);
    // many loops on the same threads, each part done one time
    for(int loop = 0; loop < 200; ++loop){
        std::vector<int> done(1000, 0);
        std::atomic<bool> bad_worker{false};
        pool.run(1000, 7, [&](int worker, int first, int last){
            if((worker < 0) || (worker >= pool.size())){
                bad_worker = true;
            }
            for(int i = first; i < last; ++i){
                ++done[i];
            }
        });
        REQUIRE_FALSE(bad_worker);
        REQUIRE(std::all_of(done.begin(), done.end(), [](int d){ return d == 1; }));
    }
    // an error is thrown again, and the pool still works after it
    REQUIRE_THROWS_WITH(pool.run(100, 1, [](int, int first, int){
        if(first == 50){
            throw std::runtime_error("part 50");
        }
    }), "part 50");
    int sum = 0;
    std::mutex mutex;
    pool.run(10, 1, [&](int, int first, int){
        std::lock_guard<std::mutex> lock(mutex);
        sum += first;
    });
    REQUIRE(sum == 45);
    // only one loop at a time: a loop from inside a loop is an error, and the pool still works after it
    REQUIRE_THROWS_AS(pool.run(10, 1, [&](int, int, int){
        pool.run(1, 1, [](int, int, int){});
    }), std::logic_error);
    sum = 0;
    pool.run(10, 1, [&](int, int first, int){
        std::lock_guard<std::mutex> lock(mutex);
        sum += first;
    });
    REQUIRE(sum == 45);
    // more threads than the cores that the process can use are not used
    const int cores = nis::uncertainty::detail::available_cores();
    REQUIRE(cores >= 1);
    const int machine = static_cast<int>(std::thread::hardware_concurrency());
    if(machine > 0){
        REQUIRE(cores <= machine);
    }
    REQUIRE(nis::uncertainty::detail::number_of_threads(100000) == cores);
    REQUIRE(nis::uncertainty::detail::number_of_threads(0) == cores);
    REQUIRE(nis::uncertainty::detail::number_of_threads(1) == 1);
}

#ifdef __linux__
TEST_CASE("the quota of a cgroup", "[uncertainty]"){
    using nis::uncertainty::detail::cgroup_quota_cpus;
    const std::filesystem::path directory = std::filesystem::temp_directory_path()
        / ("nis_cgroup_test_" + std::to_string(std::random_device{}()));
    std::filesystem::create_directories(directory);
    const auto write = [&](const std::string& name, const std::string& text){
        std::ofstream(directory / name) << text;
    };
    // no files: no quota
    REQUIRE(cgroup_quota_cpus(directory.string(), true) == 0);
    REQUIRE(cgroup_quota_cpus(directory.string(), false) == 0);
    // v2: 2.5 CPUs is 3 threads, max is no quota
    write("cpu.max", "250000 100000\n");
    REQUIRE(cgroup_quota_cpus(directory.string(), true) == 3);
    write("cpu.max", "max 100000\n");
    REQUIRE(cgroup_quota_cpus(directory.string(), true) == 0);
    // v1: -1 is no quota
    write("cpu.cfs_quota_us", "200000\n");
    write("cpu.cfs_period_us", "100000\n");
    REQUIRE(cgroup_quota_cpus(directory.string(), false) == 2);
    write("cpu.cfs_quota_us", "-1\n");
    REQUIRE(cgroup_quota_cpus(directory.string(), false) == 0);
    std::filesystem::remove_all(directory);
    // the quota of this process is a limit of the cores
    const int quota = nis::uncertainty::detail::cgroup_cpus();
    if(quota > 0){
        REQUIRE(nis::uncertainty::detail::available_cores() <= quota);
    }
}
#endif

TEST_CASE("fission_yields group_energy_weights rejects empty energies", "[uncertainty]"){
    data::FissionYields empty;
    REQUIRE_THROWS_AS(data::group_energy_weights(empty, {0.0, 1.0}, {0.0}), std::invalid_argument);
}

TEST_CASE("uncertainty validation and edge cases", "[uncertainty]"){
    using Catch::Matchers::ContainsSubstring;
    const auto decay_data = tritium(0.05);
    const auto model = tritium_model(HALF_LIFE);

    SECTION("negative or non-finite uncertainty options are rejected"){
        const uncertainty::NuclearData data{&decay_data, nullptr, nullptr, nullptr, nullptr};
        for(const double bad: {-0.1, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}){
            uncertainty::Options o1;
            o1.default_reaction_uncertainty = bad;
            REQUIRE_THROWS_AS(uncertainty::propagate_linear(model, data, o1), std::invalid_argument);
            uncertainty::Options o2;
            o2.flux_uncertainty = bad;
            REQUIRE_THROWS_AS(uncertainty::propagate_linear(model, data, o2), std::invalid_argument);
        }
    }

    SECTION("non-finite normal_samples are rejected in Monte Carlo"){
        const uncertainty::NuclearData data{&decay_data, nullptr, nullptr, nullptr, nullptr};
        uncertainty::Options options;
        Eigen::MatrixXd z(2, 1);
        z << 0.0, std::numeric_limits<double>::quiet_NaN();
        REQUIRE_THROWS_WITH(uncertainty::propagate_monte_carlo(model, data, options, z),
                            ContainsSubstring("must be finite"));
    }

    SECTION("MT=4 self-isomer and directory read are rejected"){
        std::istringstream ss("Co60m,4,0.1,Co60m\n");
        REQUIRE_THROWS_WITH(uncertainty::read_reaction_uncertainties(ss, "test.csv"),
                            ContainsSubstring("must be an isomer of the target"));
#ifdef __linux__
        REQUIRE_THROWS_AS(uncertainty::read_reaction_uncertainties_from_file(std::filesystem::temp_directory_path().string()),
                          std::invalid_argument);
#endif
    }

    SECTION("reaction covariance validation, collapsed variance, duplicate warning, and negative lognormal correlation"){
        const int co59 = zai::get_from_name("Co59");
        const int co60 = zai::get_from_name("Co60");
        const int co58 = zai::get_from_name("Co58");
        data::DecayData decay;
        data::DecayNuclide nuclide;
        nuclide.half_life = 1e6;
        nuclide.modes = {data::DecayMode{1.0, 1.0, 0}};
        decay[co60] = nuclide;
        decay[co58] = nuclide;

        data::ReactionData reactions;
        data::CrossSection xs1;
        xs1.parent_zai = co59;
        xs1.mt_number = 102;
        xs1.energies = {1e-5, 1e6, 2e7};
        xs1.values = {10.0, 2.0, 0.0};
        reactions.push_back(xs1);

        data::CrossSection xs2;
        xs2.parent_zai = co59;
        xs2.mt_number = 16;
        xs2.energies = {1e-5, 1e6, 2e7};
        xs2.values = {0.0, 5.0, 0.0};
        reactions.push_back(xs2);

        core::BasicModel<double> m;
        m.dt = 100.0;
        m.steps = {core::TimeStep<double>{100.0, 1e14}};
        m.nuclides = {{"Co59", 1e20}};
        m.spectrum = std::make_shared<core::Spectrum<double>>(std::vector<double>{1e-5, 1e6, 2e7},
                                                             std::vector<double>{1.0, 1.0});

        const uncertainty::ReactionKey k1{co59, 102, 0};
        const uncertainty::ReactionKey k2{co59, 16, 0};
        const uncertainty::Options opt;

        // empty 0x0 matrix
        uncertainty::ReactionCovarianceData empty_cov = {{k1, k1, {}, Eigen::MatrixXd()}};
        REQUIRE_THROWS_WITH(uncertainty::propagate_linear(m, {&decay, &reactions, nullptr, nullptr, &empty_cov}, opt),
                            ContainsSubstring("must not be empty"));

        // single energy bound
        uncertainty::ReactionCovarianceData one_e = {{k1, k1, {1.0}, Eigen::MatrixXd::Constant(1, 1, 0.01)}};
        REQUIRE_THROWS_WITH(uncertainty::propagate_linear(m, {&decay, &reactions, nullptr, nullptr, &one_e}, opt),
                            ContainsSubstring("at least two group bounds"));

        // indefinite group covariance collapsing to negative self-variance
        Eigen::Matrix2d bad_group;
        bad_group << 0.01, -0.05, -0.05, 0.01;
        uncertainty::ReactionCovarianceData neg_collapsed = {{k1, k1, {1e-5, 1e6, 2e7}, bad_group}};
        REQUIRE_THROWS_WITH(uncertainty::propagate_linear(m, {&decay, &reactions, nullptr, nullptr, &neg_collapsed}, opt),
                            ContainsSubstring("not positive semi-definite"));

        // unused cross-covariance warning is emitted only once
        uncertainty::ReactionCovarianceData unused_cross = {
            uncertainty::relative_uncertainty(k1, 0.1),
            {k1, k2, {}, Eigen::MatrixXd::Constant(1, 1, 0.005)}
        };
        const auto res_warn = uncertainty::propagate_linear(m, {&decay, &reactions, nullptr, nullptr, &unused_cross}, opt);
        int count = 0;
        for(const auto& w: res_warn.warnings){
            if(w.find("is not used: one of them has no uncertainty") != std::string::npos){
                ++count;
            }
        }
        REQUIRE(count == 1);

        // valid PSD covariance with rho = -1.0 succeeds in Monte Carlo (projects S = log(1 + C) with a warning)
        uncertainty::ReactionCovarianceData neg_corr = {
            uncertainty::relative_uncertainty(k1, 0.1),
            uncertainty::relative_uncertainty(k2, 0.1),
            {k1, k2, {}, Eigen::MatrixXd::Constant(1, 1, -0.01)}
        };
        uncertainty::Options mc_opt;
        mc_opt.samples = 8;
        mc_opt.seed = 42;
        const auto mc = uncertainty::propagate_monte_carlo(m, {&decay, &reactions, nullptr, nullptr, &neg_corr}, mc_opt);
        REQUIRE(mc.steps.size() == 1);
        REQUIRE(std::isfinite(mc.steps[0].activity.std));
        bool has_projection_warning = false;
        for(const auto& w: mc.warnings){
            if(w.find("projected to the nearest positive semi-definite matrix") != std::string::npos){
                has_projection_warning = true;
            }
        }
        REQUIRE(has_projection_warning);
    }
}
