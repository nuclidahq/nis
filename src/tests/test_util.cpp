#include <catch2/catch_test_macros.hpp>

#include <list>
#include <sstream>
#include <string>
#include <vector>

#include "nis/util.hpp"

using namespace nis::util;

TEST_CASE( "Map from array", "[make_map_index_lookup]" ) {
    constexpr std::array<int, 3> arr = {9,3,7};
    const auto res = make_map_index_lookup(arr);

    REQUIRE( res.size() == 3 );
    REQUIRE( res.at(9) == 0 );
    REQUIRE( res.at(3) == 1 );
    REQUIRE( res.at(7) == 2 );
}

TEST_CASE( "Reverse map from another (swap key-values)", "[invert_map]" ) {
    const std::map<int, std::string> m = {
        {1, "abc"},
        {4, "Jub"},
        {3, "KL"},
        {7, "abcd"},
        // repeated value
        {10, "abc"},
    };
    const auto m_rev = invert_map<int, std::string>(m);

    REQUIRE( m_rev.size() == 4 );
    // takes the first if repeated
    REQUIRE( m_rev.at("abc") == 1 );
    REQUIRE( m_rev.at("Jub") == 4 );
    REQUIRE( m_rev.at("KL") == 3 );
    REQUIRE( m_rev.at("abcd") == 7 );
}

TEST_CASE( "Break up an integer into separate digits", "[get_digits]" ){

    REQUIRE( get_digits<int>(0) == std::list<int>{0} );
    REQUIRE( get_digits<int>(101) == std::list<int>{1,0,1} );
    REQUIRE( get_digits<int>(-5102) == std::list<int>{5,1,0,2} );
    REQUIRE( get_digits<int>(10102000) == std::list<int>{1,0,1,0,2,0,0,0} );
    REQUIRE( get_digits<long long>(12345678901239810) == std::list<int>{1,2,3,4,5,6,7,8,9,0,1,2,3,9,8,1,0} );
    REQUIRE( get_digits<unsigned int>(782111271) == std::list<int>{7,8,2,1,1,1,2,7,1} );
}

TEST_CASE( "Lower string", "[string_lower]" ){

    REQUIRE( string_lower("") == "" );
    REQUIRE( string_lower("sadas") == "sadas" );
    REQUIRE( string_lower("Adsadasdsa") == "adsadasdsa" );
    REQUIRE( string_lower("123JKSDhdkjsaASKDL23798dsa") == "123jksdhdkjsaaskdl23798dsa" );
    REQUIRE( string_lower("ThIs i$ A T3$t ! ") == "this i$ a t3$t ! " );
}

TEST_CASE( "Rtrim string", "[string_rtrim]" ){

    REQUIRE( string_rtrim("") == "" );
    REQUIRE( string_rtrim("dhask    ") == "dhask" );
    REQUIRE( string_rtrim("dhask    a") == "dhask    a" );
    REQUIRE( string_rtrim("    dhask    a") == "    dhask    a" );
    REQUIRE( string_rtrim("   A  space     ") == "   A  space" );
}
TEST_CASE( "CompileTimeMap gives the value of a key, or the default", "[CompileTimeMap]" ){
    constexpr CompileTimeMap<int, int, 3> m{{{{1, 10}, {2, 20}, {5, 50}}}};

    REQUIRE( m[2] == 20 );
    REQUIRE( m[1] == 10 );
    REQUIRE( m[5] == 50 );
    // a key that is not in the map gives the default value
    REQUIRE( m[3] == 0 );
}

TEST_CASE( "Map from an empty array", "[make_map_index_lookup]" ){
    constexpr std::array<int, 0> arr = {};
    REQUIRE( make_map_index_lookup(arr).empty() );
}

TEST_CASE( "Split a line of a stream", "[string_split]" ){
    std::istringstream ss("  1.0  2e3 abc\nnext line");
    std::vector<std::string> tokens;
    string_split<' '>(ss, tokens);
    // the empty tokens between the spaces are left out
    REQUIRE( tokens == std::vector<std::string>{"1.0", "2e3", "abc"} );

    // only one line is read each time
    std::vector<std::string> next;
    string_split<' '>(ss, next);
    REQUIRE( next == std::vector<std::string>{"next", "line"} );

    // another delimiter, and a list
    std::istringstream csv("a,b,,c");
    std::list<std::string> parts;
    string_split<','>(csv, parts);
    REQUIRE( parts == std::list<std::string>{"a", "b", "c"} );

    // an empty stream gives nothing
    std::istringstream empty("");
    std::vector<std::string> none;
    string_split<' '>(empty, none);
    REQUIRE( none.empty() );
}

TEST_CASE( "Rtrim of other whitespace", "[string_rtrim]" ){
    REQUIRE( string_rtrim("abc\t\r\n") == "abc" );
    REQUIRE( string_rtrim(" \t\r\n") == "" );
}
