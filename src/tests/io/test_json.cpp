// Unit tests of the small JSON reader and writer (nis/io/json.hpp): each value type, each error,
// and each check of the input.

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <cmath>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "nis/model.hpp"
#include "nis/io/json.hpp"

using namespace nis;
using namespace nis::io;

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::Equals;

namespace {
    using Type = json::Value::Type;

    // the input with these keys added to a good input
    std::string input_with(const std::string& more){
        return R"({"nuclides": {"H3": 1}, "steps": [{"dt": 1}])" + more + "}";
    }

    std::string written_number(double v){
        std::ostringstream os;
        json::write_number(os, v);
        return os.str();
    }

    std::string written_string(const std::string& s){
        std::ostringstream os;
        json::write_string(os, s);
        return os.str();
    }
}

TEST_CASE( "json::parse of each value type", "[json]" ) {
    REQUIRE( json::parse("null").type == Type::Null );

    const auto t = json::parse(" true ");
    REQUIRE( t.type == Type::Bool );
    REQUIRE( t.boolean );
    const auto f = json::parse("false");
    REQUIRE( f.type == Type::Bool );
    REQUIRE_FALSE( f.boolean );

    const auto n = json::parse("-1.5e3");
    REQUIRE( n.type == Type::Number );
    REQUIRE( n.number == -1500.0 );

    const auto s = json::parse(R"("Co60")");
    REQUIRE( s.type == Type::String );
    REQUIRE( s.string == "Co60" );

    const auto a = json::parse("[1, [], {}, \"x\"]");
    REQUIRE( a.type == Type::Array );
    REQUIRE( a.array.size() == 4 );
    REQUIRE( a.array[0].number == 1.0 );
    REQUIRE( a.array[1].type == Type::Array );
    REQUIRE( a.array[1].array.empty() );
    REQUIRE( a.array[2].type == Type::Object );
    REQUIRE( a.array[2].object.empty() );
    REQUIRE( a.array[3].string == "x" );
}

TEST_CASE( "json::parse keeps the order of the keys, and find gives a key", "[json]" ) {
    const auto o = json::parse(R"({"b": 1, "a": 2})");
    REQUIRE( o.type == Type::Object );
    REQUIRE( o.object.size() == 2 );
    REQUIRE( o.object[0].first == "b" );
    REQUIRE( o.object[1].first == "a" );
    REQUIRE( o.find("b")->number == 1.0 );
    REQUIRE( o.find("a")->number == 2.0 );
    REQUIRE( o.find("c") == nullptr );
    // find of a value that is not an object
    REQUIRE( json::parse("1").find("a") == nullptr );
}

TEST_CASE( "json::parse gives an error for a repeated key", "[json]" ) {
    REQUIRE_THROWS_AS( json::parse(R"({"steps": [1], "steps": [2]})"), std::invalid_argument );
    REQUIRE_THROWS_AS( json::parse(R"({"nuclides": {"H3": 1, "H3": 2}})"), std::invalid_argument );
    // the same key in two objects is correct
    REQUIRE_NOTHROW( json::parse(R"([{"dt": 1}, {"dt": 1}])") );
}

TEST_CASE( "json::parse of the escapes of a string", "[json]" ) {
    REQUIRE( json::parse(R"("a\"b\\c\/d")").string == "a\"b\\c/d" );
    REQUIRE( json::parse(R"("\b\f\n\r\t")").string == "\b\f\n\r\t" );
    // a code point below 128 is kept, the others are '?'
    REQUIRE( json::parse(R"("\u0041\u00e9")").string == "A?" );
}

TEST_CASE( "json::parse errors give the line, the column and the reason", "[json]" ) {
    REQUIRE_THROWS_WITH( json::parse(""), Equals("JSON input, line 1, column 1: unexpected end of the JSON\n") );
    REQUIRE_THROWS_WITH( json::parse("1 2"), Equals("JSON input, line 1, column 3: unexpected text after the end of the JSON\n") );
    REQUIRE_THROWS_WITH( json::parse("{1: 2}"), ContainsSubstring("expected a key in quotes") );
    REQUIRE_THROWS_WITH( json::parse(R"({"a" 2})"), ContainsSubstring("expected ':'") );
    REQUIRE_THROWS_WITH( json::parse(R"({"a": 1 "b": 2})"), ContainsSubstring("expected ',' or '}'") );
    REQUIRE_THROWS_WITH( json::parse("[1 2]"), ContainsSubstring("expected ',' or ']'") );
    REQUIRE_THROWS_WITH( json::parse("[1,"), ContainsSubstring("unexpected end of the JSON") );
    REQUIRE_THROWS_WITH( json::parse("nope"), ContainsSubstring("expected a value") );
    REQUIRE_THROWS_WITH( json::parse(R"("abc)"), ContainsSubstring("a string has no end quote") );
    REQUIRE_THROWS_WITH( json::parse(R"("abc\)"), ContainsSubstring("a string has no end quote") );
    REQUIRE_THROWS_WITH( json::parse(R"("\q")"), ContainsSubstring("bad escape in a string") );
    REQUIRE_THROWS_WITH( json::parse(R"("\u00)"), ContainsSubstring("bad \\u escape") );
    // the line and the column after new lines
    REQUIRE_THROWS_WITH( json::parse("[\n1,\n  x]"), Equals("JSON input, line 3, column 3: expected a value\n") );
}

TEST_CASE( "json::number_of and numbers_of", "[json]" ) {
    REQUIRE( json::number_of(json::parse("4"), "x") == 4.0 );
    REQUIRE_THROWS_WITH( json::number_of(json::parse("\"4\""), "the dt"), Equals("JSON input: the dt must be a number.\n") );

    const auto list = json::parse("[1, 2]");
    REQUIRE( json::numbers_of(&list, "v") == std::vector<double>{1.0, 2.0} );
    REQUIRE_THROWS_WITH( json::numbers_of(nullptr, "v"), Equals("JSON input: v must be a list of numbers.\n") );
    const auto not_a_list = json::parse("1");
    REQUIRE_THROWS_AS( json::numbers_of(&not_a_list, "v"), std::invalid_argument );
    // the error gives the index of the bad value
    const auto bad = json::parse("[1, null]");
    REQUIRE_THROWS_WITH( json::numbers_of(&bad, "v"), Equals("JSON input: v[1] must be a number.\n") );
}

TEST_CASE( "json::input_from_value checks each part of the input", "[json]" ) {
    const auto from = [](const std::string& text){ return json::input_from_string<double>(text); };

    REQUIRE_THROWS_WITH( from("[]"), ContainsSubstring("the input must be an object") );
    REQUIRE_THROWS_WITH( from(input_with(R"(, "extra": 1)")), ContainsSubstring("unknown key \"extra\"") );
    REQUIRE_THROWS_WITH( from(R"({"steps": [{"dt": 1}]})"), ContainsSubstring("\"nuclides\" must be an object") );
    REQUIRE_THROWS_WITH( from(R"({"nuclides": [], "steps": [{"dt": 1}]})"), ContainsSubstring("\"nuclides\" must be an object") );
    REQUIRE_THROWS_WITH( from(R"({"nuclides": {"H3": true}, "steps": [{"dt": 1}]})"), ContainsSubstring("the atoms of H3 must be a number") );
    REQUIRE_THROWS_WITH( from(R"({"nuclides": {}, "steps": {"dt": 1}})"), ContainsSubstring("\"steps\" must be a list") );
    REQUIRE_THROWS_WITH( from(R"({"nuclides": {}, "steps": [1]})"), ContainsSubstring("step 1 must be an object") );
    REQUIRE_THROWS_WITH( from(R"({"nuclides": {}, "steps": [{"dt": 1}, {"flux": 1}]})"), ContainsSubstring("step 2 has no \"dt\"") );
    REQUIRE_THROWS_WITH( from(R"({"nuclides": {}, "steps": [{"dt": "1"}]})"), ContainsSubstring("step 1 dt must be a number") );
    REQUIRE_THROWS_WITH( from(R"({"nuclides": {}, "steps": [{"dt": 1, "flux": "high"}]})"), ContainsSubstring("step 1 flux must be a number") );
    REQUIRE_THROWS_WITH( from(input_with(R"(, "spectrum": [1, 2])")), ContainsSubstring("\"spectrum\" must be an object") );
    REQUIRE_THROWS_WITH( from(input_with(R"(, "spectrum": {"values": [1]})")), ContainsSubstring("spectrum energies must be a list") );
    REQUIRE_THROWS_WITH( from(input_with(R"(, "spectrum": {"energies": [1, 2]})")), ContainsSubstring("spectrum values must be a list") );
    REQUIRE_THROWS_WITH( from(input_with(R"(, "spectrum": {"energies": [1, 2, 3], "values": [1]})")),
                         ContainsSubstring("it has 3 energies and 1 values") );
    REQUIRE_THROWS_WITH( from(input_with(R"(, "threshold": "1")")), ContainsSubstring("threshold must be a number") );
}

TEST_CASE( "json::input_from_value: null is the same as no value", "[json]" ) {
    const auto input = json::input_from_string<double>(R"({"nuclides": {"H3": 1}, "steps": [{"dt": 2, "flux": null}],
                                                           "spectrum": null, "threshold": null})");
    REQUIRE( input.model.dt == 2.0 );
    REQUIRE_FALSE( input.model.steps[0].flux.has_value() );
    REQUIRE( input.model.spectrum == nullptr );
    REQUIRE_FALSE( input.threshold.has_value() );
}

TEST_CASE( "json::input_from_stream reads all the stream", "[json]" ) {
    std::istringstream is("\n  " + input_with(""));
    const auto input = json::input_from_stream<double>(is);
    REQUIRE( input.model.nuclides.at("H3") == 1.0 );
}

TEST_CASE( "json::write_number: full precision, and null for nan and inf", "[json]" ) {
    REQUIRE( written_number(1.0) == "1" );
    REQUIRE( written_number(0.1) == "0.10000000000000001" );
    REQUIRE( std::stod(written_number(1.0/3.0)) == 1.0/3.0 );
    REQUIRE( written_number(std::nan("")) == "null" );
    REQUIRE( written_number(std::numeric_limits<double>::infinity()) == "null" );
    REQUIRE( written_number(-std::numeric_limits<double>::infinity()) == "null" );
}

TEST_CASE( "json::write_string escapes quotes and backslashes", "[json]" ) {
    REQUIRE( written_string("Co60") == "\"Co60\"" );
    REQUIRE( written_string("a\"b\\c") == "\"a\\\"b\\\\c\"" );
    // a control character is a space
    REQUIRE( written_string("a\nb\tc") == "\"a b c\"" );
    // and it can be read again
    REQUIRE( json::parse(written_string("a\"b\\c")).string == "a\"b\\c" );
}

TEST_CASE( "json::write_input of a model with no steps, no spectrum and no threshold", "[json]" ) {
    core::BasicModel<double> model;
    model.dt = 60.0;
    std::ostringstream os;
    json::write_input<double>(os, model);
    REQUIRE( os.str() == "{\n  \"nuclides\": {\n  },\n  \"steps\": [\n    {\"dt\": 60}\n  ]\n}\n" );

    // two nuclides and a spectrum, then read again
    model.nuclides = {{"H3", 1.0}, {"He3", 2.0}};
    model.spectrum = std::make_shared<core::Spectrum<double>>(std::vector<double>{1.0, 2.0, 3.0}, std::vector<double>{4.0, 5.0});
    std::ostringstream os2;
    json::write_input<double>(os2, model, 7.0);
    const auto again = json::input_from_string<double>(os2.str());
    REQUIRE( again.model.dt == 60.0 );
    REQUIRE( again.model.steps.size() == 1 );
    REQUIRE_FALSE( again.model.steps[0].flux.has_value() );
    REQUIRE( again.model.nuclides == model.nuclides );
    REQUIRE( again.model.spectrum->x() == model.spectrum->x() );
    REQUIRE( again.model.spectrum->y() == model.spectrum->y() );
    REQUIRE( again.threshold == 7.0 );
}

TEST_CASE( "json::looks_like_json and the stream is not moved", "[json]" ) {
    std::istringstream json_text(" \n\t{\"a\": 1}");
    REQUIRE( json::looks_like_json(json_text) );
    // the stream is back at the start
    REQUIRE( json_text.tellg() == 0 );

    std::istringstream text("dt 10\n");
    REQUIRE_FALSE( json::looks_like_json(text) );
    std::string word;
    text >> word;
    REQUIRE( word == "dt" );

    // all spaces, or nothing
    std::istringstream spaces("   ");
    REQUIRE_FALSE( json::looks_like_json(spaces) );
    std::istringstream empty("");
    REQUIRE_FALSE( json::looks_like_json(empty) );

    // from the place of the stream, not from its start
    std::istringstream later("dt 1\n{");
    std::getline(later, word);
    REQUIRE( json::looks_like_json(later) );
    REQUIRE( later.get() == '{' );
}
