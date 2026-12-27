// Unit tests of the text input reader and writer (nis/io/input.hpp), and of the uncertainty section of the
// JSON input (nis/io/json.hpp).

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <cmath>
#include <cstdlib>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "nis/model.hpp"
#include "nis/io/input.hpp"
#include "nis/io/json.hpp"

using namespace nis;
using namespace nis::io::input;
using Catch::Matchers::ContainsSubstring;
namespace detail = nis::io::input::detail;

namespace {

    core::BasicModel<double> read_text(const std::string& text){
        std::istringstream is(text);
        core::BasicModel<double> model;
        is >> model;
        return model;
    }

    std::string write_text(const core::BasicModel<double>& model){
        std::ostringstream os;
        os.precision(std::numeric_limits<double>::max_digits10);
        os << model;
        return os.str();
    }

    // reads one line of the uncertainty section into a new input
    core::UncertaintyInput<double> read_line(const std::string& line){
        core::UncertaintyInput<double> input;
        std::set<std::string> given;
        detail::read_uncertainty_line(input, given, line, 7);
        return input;
    }

    const std::string DECK = "dt 3600 1e14\ndt 60 0\n\nnuclides\n    Co59 1e22\n\n";

    // an input with each setting of the uncertainty section
    core::UncertaintyInput<double> all_settings(){
        core::UncertaintyInput<double> u;
        u.given = true;
        u.method = "monte-carlo";
        u.flux = 0.1;
        u.default_reaction = 1.0/3.0;
        u.reactions = {{0, {"Co59", "102", "0.05"}}, {0, {"Co59", "16", "0.2", "Co58m"}}};
        u.budget = 12;
        u.derivatives = "adjoint";
        u.samples = 64;
        u.seed = 18446744073709551615ULL;
        u.sampling = "random";
        u.threads = 3;
        return u;
    }

    void check_same(const core::UncertaintyInput<double>& a, const core::UncertaintyInput<double>& b){
        CHECK(a.given == b.given);
        CHECK(a.method == b.method);
        CHECK(a.flux == b.flux);
        CHECK(a.default_reaction == b.default_reaction);
        REQUIRE(a.reactions.size() == b.reactions.size());
        for(std::size_t i = 0; i < a.reactions.size(); ++i){
            CHECK(a.reactions[i].fields == b.reactions[i].fields);
        }
        CHECK(a.budget == b.budget);
        CHECK(a.derivatives == b.derivatives);
        CHECK(a.samples == b.samples);
        CHECK(a.seed == b.seed);
        CHECK(a.sampling == b.sampling);
        CHECK(a.threads == b.threads);
    }
}

TEST_CASE("input detail::number", "[input]"){
    CHECK(detail::number("0.05", "w: ", "flux") == 0.05);
    CHECK(detail::number("0", "w: ", "flux") == 0.0);
    CHECK(detail::number("1e-3", "w: ", "flux") == 1e-3);
    CHECK(detail::number("2", "w: ", "flux") == 2.0);
    for(const std::string bad: {"", "-0.1", "abc", "0.1x", "nan", "inf", "1e999", "0.1 "}){
        INFO(bad);
        CHECK_THROWS_WITH(detail::number(bad, "w: ", "flux"),
                          ContainsSubstring("w: flux must be a number that is not negative, not " + bad));
    }
}

TEST_CASE("input detail::whole_number", "[input]"){
    CHECK(detail::whole_number("0", "w: ", "budget", 0, 10) == 0);
    CHECK(detail::whole_number("10", "w: ", "budget", 0, 10) == 10);
    CHECK(detail::whole_number("007", "w: ", "budget", 0, 10) == 7);
    CHECK(detail::whole_number("18446744073709551615", "w: ", "seed", 0,
                               std::numeric_limits<unsigned long long>::max()) == 18446744073709551615ULL);
    for(const std::string bad: {"", "11", "-1", "+1", "1.0", "1e2", " 1", "x"}){
        INFO(bad);
        CHECK_THROWS_WITH(detail::whole_number(bad, "w: ", "budget", 0, 10),
                          ContainsSubstring("w: budget must be a whole number from 0 to 10, not " + bad));
    }
    CHECK_THROWS_AS(detail::whole_number("1", "w: ", "samples", 2, 10), std::invalid_argument);
    // one more than the largest 64 bit number, and more than 20 digits
    CHECK_THROWS_AS(detail::whole_number("18446744073709551616", "w: ", "seed", 0,
                                         std::numeric_limits<unsigned long long>::max()), std::invalid_argument);
    CHECK_THROWS_AS(detail::whole_number("000000000000000000001", "w: ", "seed", 0,
                                         std::numeric_limits<unsigned long long>::max()), std::invalid_argument);
}

TEST_CASE("input detail::choice", "[input]"){
    CHECK(detail::choice("adjoint", "w: ", "derivatives", {"forward", "adjoint"}) == "adjoint");
    CHECK_THROWS_WITH(detail::choice("Adjoint", "w: ", "derivatives", {"forward", "adjoint"}),
                      "w: derivatives must be one of forward, adjoint, not Adjoint");
}

TEST_CASE("input detail::exact_number gives the same value when it is read again", "[input]"){
    CHECK(detail::exact_number(0.1) == "0.1");
    CHECK(detail::exact_number(0.0) == "0");
    CHECK(detail::exact_number(5.0) == "5");
    for(const double v: {1.0/3.0, 0.1 + 0.2, 1e-310, std::numeric_limits<double>::max(),
                         std::numeric_limits<double>::min(), std::nextafter(1.0, 2.0)}){
        const std::string text = detail::exact_number(v);
        INFO(text);
        CHECK(std::strtod(text.c_str(), nullptr) == v);
        CHECK(text.size() <= 24);
    }
}

TEST_CASE("input detail::read_uncertainty_line reads each setting", "[input]"){
    CHECK(read_line("    method monte-carlo").method == "monte-carlo");
    CHECK(read_line("method none").method == "none");
    CHECK(read_line("flux 0.05").flux == 0.05);
    CHECK(read_line("default_reaction 0.2").default_reaction == 0.2);
    CHECK(read_line("budget 5").budget == 5);
    CHECK(read_line("derivatives adjoint").derivatives == "adjoint");
    CHECK(read_line("samples 100").samples == 100);
    CHECK(read_line("seed 42").seed == 42ULL);
    CHECK(read_line("sampling random").sampling == "random");
    CHECK(read_line("threads 0").threads == 0);
    // tabs and many spaces between the words
    CHECK(read_line("\tflux\t\t0.5   ").flux == 0.5);
    // an empty line changes nothing
    const auto empty = read_line("   ");
    CHECK(empty.method == "linear");
    CHECK_FALSE(empty.budget.has_value());

    const auto reaction = read_line("reaction Co59 102 0.05 Co60");
    REQUIRE(reaction.reactions.size() == 1);
    CHECK(reaction.reactions[0].line == 7);
    CHECK(reaction.reactions[0].where == "input line 7: ");
    CHECK(reaction.reactions[0].fields == std::vector<std::string>{"Co59", "102", "0.05", "Co60"});
}

TEST_CASE("input detail::read_uncertainty_line errors", "[input]"){
    CHECK_THROWS_WITH(read_line("fluxx 0.1"), ContainsSubstring("input line 7: unknown uncertainty setting fluxx"));
    CHECK_THROWS_WITH(read_line("flux"), "input line 7: flux needs one value");
    CHECK_THROWS_WITH(read_line("flux 0.1 0.2"), "input line 7: flux needs one value");
    CHECK_THROWS_WITH(read_line("method mc"), ContainsSubstring("input line 7: method must be one of"));
    CHECK_THROWS_WITH(read_line("samples 1"), ContainsSubstring("input line 7: samples must be a whole number from 2"));
    CHECK_THROWS_WITH(read_line("sampling sobol"), ContainsSubstring("sampling must be one of lhs, random"));
    CHECK_THROWS_WITH(read_line("flux -0.1"), ContainsSubstring("flux must be a number that is not negative"));

    core::UncertaintyInput<double> input;
    std::set<std::string> given;
    detail::read_uncertainty_line(input, given, "flux 0.1", 3);
    CHECK_THROWS_WITH(detail::read_uncertainty_line(input, given, "flux 0.2", 4), "input line 4: flux is given two times");
    CHECK(input.flux == 0.1);
    // a reaction can be given more than once here (the reaction reader checks the reactions)
    detail::read_uncertainty_line(input, given, "reaction Co59 102 0.1", 5);
    detail::read_uncertainty_line(input, given, "reaction Co59 102 0.1", 6);
    CHECK(input.reactions.size() == 2);
}

TEST_CASE("input detail::has_uncertainty", "[input]"){
    core::UncertaintyInput<double> u;
    CHECK_FALSE(detail::has_uncertainty(u));
    u.given = true;
    CHECK(detail::has_uncertainty(u));
    u = {};
    u.flux = 0.1;
    CHECK(detail::has_uncertainty(u));
    u = {};
    u.seed = 0;
    CHECK(detail::has_uncertainty(u));
}

TEST_CASE("input detail::write_uncertainty", "[input]"){
    std::ostringstream none;
    detail::write_uncertainty(none, core::UncertaintyInput<double>());
    CHECK(none.str().empty());

    core::UncertaintyInput<double> u;
    u.given = true;
    std::ostringstream only_method;
    detail::write_uncertainty(only_method, u);
    CHECK(only_method.str() == "\nuncertainty\n    method linear\n");

    std::ostringstream all;
    detail::write_uncertainty(all, all_settings());
    CHECK(all.str() == "\nuncertainty\n    method monte-carlo\n    flux 0.1\n    default_reaction 0.3333333333333333\n"
                       "    reaction Co59 102 0.05\n    reaction Co59 16 0.2 Co58m\n    budget 12\n"
                       "    derivatives adjoint\n    samples 64\n    seed 18446744073709551615\n"
                       "    sampling random\n    threads 3\n");
}

TEST_CASE("input: the uncertainty section of a deck", "[input]"){
    SECTION("no section"){
        const auto model = read_text(DECK);
        CHECK_FALSE(model.uncertainty.given);
        CHECK(model.uncertainty.method == "linear");
    }
    SECTION("a section with comments, it ends at an empty line"){
        const auto model = read_text(DECK + "uncertainty\n    # a comment\n    method monte-carlo\n#\n"
                                            "    reaction Co59 102 0.1\n   \n");
        CHECK(model.uncertainty.given);
        CHECK(model.uncertainty.method == "monte-carlo");
        REQUIRE(model.uncertainty.reactions.size() == 1);
        CHECK(model.uncertainty.reactions[0].line == 11);
    }
    SECTION("a comment after a setting is not part of the setting"){
        const auto model = read_text(DECK + "uncertainty\n    method linear   # the default\n"
                                            "    reaction Co59 102 0.1 # (n,g)\n    budget 3#no space\n");
        CHECK(model.uncertainty.method == "linear");
        REQUIRE(model.uncertainty.reactions.size() == 1);
        CHECK(model.uncertainty.reactions[0].fields == std::vector<std::string>{"Co59", "102", "0.1"});
        CHECK(model.uncertainty.budget == 3);
    }
    SECTION("a setting after the empty line is not in the section, so it is an error"){
        CHECK_THROWS_WITH(read_text(DECK + "uncertainty\n    method monte-carlo\n\n    flux 0.5\n"),
                          ContainsSubstring("The input line \"flux 0.5\" is not valid"));
    }
    SECTION("an empty section is given"){
        const auto model = read_text(DECK + "uncertainty\n\n");
        CHECK(model.uncertainty.given);
        CHECK(model.uncertainty.method == "linear");
    }
    SECTION("the error has the line of the input"){
        CHECK_THROWS_WITH(read_text(DECK + "uncertainty\n    flux x\n"),
                          ContainsSubstring("input line 8: flux must be a number"));
    }
    SECTION("two sections"){
        CHECK_THROWS_WITH(read_text(DECK + "uncertainty\n    flux 0.1\n\nuncertainty\n    budget 3\n"),
                          "input line 10: the uncertainty section is given two times");
    }
}

TEST_CASE("input: write then read gives the same model", "[input]"){
    auto model = read_text(DECK);
    model.uncertainty = all_settings();
    const auto again = read_text(write_text(model));
    check_same(model.uncertainty, again.uncertainty);
    CHECK(again.nuclides == model.nuclides);
    REQUIRE(again.steps.size() == 2);
    CHECK(again.steps[0].dt == 3600.0);
    CHECK(again.steps[0].flux == 1e14);
    // and a second write is the same text
    CHECK(write_text(again) == write_text(model));

    // no section stays no section
    const auto plain = read_text(write_text(read_text(DECK)));
    CHECK_FALSE(plain.uncertainty.given);
}

TEST_CASE("json: the uncertainty section", "[input][json]"){
    const std::string base = R"({"nuclides": {"Co59": 1e22}, "steps": [{"dt": 3600, "flux": 1e14}])";

    SECTION("no section"){
        const auto input = io::json::input_from_string(base + "}");
        CHECK_FALSE(input.model.uncertainty.given);
        std::ostringstream os;
        io::json::write_input(os, input.model);
        CHECK(os.str().find("uncertainty") == std::string::npos);
    }
    SECTION("each setting, numbers or strings"){
        const auto input = io::json::input_from_string(base + R"(, "uncertainty": {
            "method": "monte-carlo", "flux": 0.05, "default_reaction": "0.2",
            "reaction": [["Co59", 102, 0.1], ["Co59", "16", "0.2", "Co58m"]],
            "budget": 4, "derivatives": "adjoint", "samples": 32, "seed": "18446744073709551615",
            "sampling": "lhs", "threads": 2}})");
        const auto& u = input.model.uncertainty;
        CHECK(u.given);
        CHECK(u.method == "monte-carlo");
        CHECK(u.flux == 0.05);
        CHECK(u.default_reaction == 0.2);
        REQUIRE(u.reactions.size() == 2);
        CHECK(u.reactions[0].fields == std::vector<std::string>{"Co59", "102", "0.1"});
        CHECK(u.reactions[1].fields == std::vector<std::string>{"Co59", "16", "0.2", "Co58m"});
        CHECK(u.reactions[1].line == 2);
        CHECK(u.reactions[1].where == "JSON input: uncertainty reaction 2: ");
        CHECK(u.budget == 4);
        CHECK(u.derivatives == "adjoint");
        CHECK(u.samples == 32);
        CHECK(u.seed == 18446744073709551615ULL);
        CHECK(u.sampling == "lhs");
        CHECK(u.threads == 2);
    }
    SECTION("a whole number is read as its digits"){
        // exact_number writes 1e+15, which is not a whole number for the seed
        for(const unsigned long long seed: {999999999999999ULL, 1000000000000000ULL, 9000000000000000ULL,
                                            9007199254740992ULL}){
            const auto input = io::json::input_from_string(base + R"(, "uncertainty": {"seed": )"
                                                           + std::to_string(seed) + "}}");
            CHECK(input.model.uncertainty.seed == seed);
            // and the JSON that is written is read as the same seed
            std::ostringstream os;
            io::json::write_input(os, input.model);
            CHECK(io::json::input_from_string(os.str()).model.uncertainty.seed == seed);
        }
        // a number that is not whole is as before
        const auto input = io::json::input_from_string(base + R"(, "uncertainty": {"flux": 0.05, "budget": 2}})");
        CHECK(input.model.uncertainty.flux == 0.05);
        CHECK(input.model.uncertainty.budget == 2);
    }
    SECTION("an empty object is a section"){
        const auto input = io::json::input_from_string(base + R"(, "uncertainty": {}})");
        CHECK(input.model.uncertainty.given);
        CHECK(input.model.uncertainty.method == "linear");
    }
    SECTION("the same checks as the text format"){
        const auto error = [&base](const std::string& section){
            try{
                io::json::input_from_string(base + ", \"uncertainty\": " + section + "}");
            }
            catch(const std::invalid_argument& e){
                return std::string(e.what());
            }
            return std::string("no error");
        };
        CHECK_THAT(error("[]"), ContainsSubstring("\"uncertainty\" must be an object"));
        CHECK_THAT(error(R"({"fluxx": 0.1})"), ContainsSubstring("JSON input: uncertainty unknown uncertainty setting fluxx"));
        CHECK_THAT(error(R"({"flux": -0.1})"), ContainsSubstring("JSON input: uncertainty flux must be a number that is not negative"));
        CHECK_THAT(error(R"({"flux": ""})"), ContainsSubstring("flux must be a number that is not negative, not "));
        CHECK_THAT(error(R"({"flux": true})"), ContainsSubstring("JSON input: uncertainty flux must be a number or a string"));
        CHECK_THAT(error(R"({"samples": 2.5})"), ContainsSubstring("samples must be a whole number"));
        CHECK_THAT(error(R"({"method": "mc"})"), ContainsSubstring("method must be one of"));
        CHECK_THAT(error(R"({"flux": 0.1, "flux": 0.2})"), ContainsSubstring("flux is given two times"));
        CHECK_THAT(error(R"({"reaction": ["Co59", 102, 0.1]})"),
                   ContainsSubstring("JSON input: uncertainty reaction 1: must be a list"));
        CHECK_THAT(error(R"({"reaction": {}})"), ContainsSubstring("\"reaction\" must be a list"));
    }
    SECTION("write then read gives the same section"){
        core::BasicModel<double> model = io::json::input_from_string(base + "}").model;
        model.uncertainty = all_settings();
        std::ostringstream os;
        io::json::write_input(os, model, std::optional<double>(1e10));
        const auto again = io::json::input_from_string(os.str());
        check_same(model.uncertainty, again.model.uncertainty);
        CHECK(again.threshold == 1e10);
        // a seed that a double holds exactly is a number
        model.uncertainty.seed = 42;
        std::ostringstream small;
        io::json::write_input(small, model);
        CHECK(small.str().find("\"seed\": 42") != std::string::npos);
        CHECK(io::json::input_from_string(small.str()).model.uncertainty.seed == 42ULL);
    }
    SECTION("text to JSON to text keeps the section"){
        const auto model = read_text(DECK + "uncertainty\n    method monte-carlo\n    flux 0.05\n    reaction Co59 102 0.1\n");
        std::ostringstream os;
        io::json::write_input(os, model);
        const auto from_json = io::json::input_from_string(os.str()).model;
        check_same(model.uncertainty, from_json.uncertainty);
        CHECK(write_text(from_json) == write_text(model));
    }
}
