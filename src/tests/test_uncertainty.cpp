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

#include "nis/endf/decay.hpp"
#include "nis/io/input.hpp"
#include "nis/uncertainty/parallel.hpp"
#include "nis/uncertainty/uncertainty.hpp"
#include "nis/zai.hpp"
#include "tools/nis/fallback.hpp"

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

TEST_CASE("the nis program: the fallback with no uncertainty section", "[uncertainty]"){
    using Catch::Matchers::ContainsSubstring;
    using nis::tools::run_with_fallback;
    std::ostringstream warnings;
    const auto data_error = [](){ throw std::invalid_argument("The variance of X is negative\n"); };
    // no section: an error in the data gives a warning, and the values only
    REQUIRE_FALSE(run_with_fallback(false, data_error, warnings));
    REQUIRE_THAT(warnings.str(), ContainsSubstring("warning: no uncertainty, because of an error in the data: "
                                                   "The variance of X is negative\nwarning: the results are the values only"));
    // with a section it is an error
    REQUIRE_THROWS_AS(run_with_fallback(true, data_error, warnings), std::invalid_argument);
    // other errors (i.e. a bug) are not hidden
    REQUIRE_THROWS_AS(run_with_fallback(false, [](){ throw std::out_of_range("bug"); }, warnings), std::out_of_range);
    // no error: no warning
    std::ostringstream none;
    bool done = false;
    REQUIRE(run_with_fallback(false, [&](){ done = true; }, none));
    REQUIRE(done);
    REQUIRE(none.str().empty());
}

TEST_CASE("the nis program: the uncertainty run of a deck", "[uncertainty]"){
    using nis::tools::uncertainty_with_fallback;
    const auto read = [](const std::string& section){
        using namespace nis::io::input;
        std::istringstream is("dt 10\n\nnuclides\n    H3 1e+10\n" + section);
        core::BasicModel<double> model;
        is >> model;
        return model.uncertainty;
    };
    const auto data_error = [](){ throw std::invalid_argument("The variance of X is negative"); };
    std::ostringstream warnings;
    // no section: a warning, and the values only
    REQUIRE_FALSE(uncertainty_with_fallback(read(""), data_error, warnings));
    REQUIRE_FALSE(warnings.str().empty());
    // a section: an error, also with only the method
    REQUIRE_THROWS_AS(uncertainty_with_fallback(read("\nuncertainty\n    method linear\n"), data_error, warnings),
                      std::invalid_argument);
    REQUIRE_THROWS_AS(uncertainty_with_fallback(read("\nuncertainty\n    flux 0.1\n"), data_error, warnings),
                      std::invalid_argument);
    // method none: no run
    bool called = false;
    REQUIRE_FALSE(uncertainty_with_fallback(read("\nuncertainty\n    method none\n"), [&](){ called = true; }, warnings));
    REQUIRE_FALSE(called);
    REQUIRE(uncertainty_with_fallback(read(""), [&](){ called = true; }, warnings));
    REQUIRE(called);
}
