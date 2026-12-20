#include <catch2/catch_test_macros.hpp>

#include "ki_cas_printer.h"

#include "ki_cas_node_binary.h"
#include "ki_cas_node_floats.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_nary.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_rationals.h"
#include "ki_cas_node_symbol.h"
#include "ki_cas_node_unary.h"

using namespace KiCAS2;
using namespace KiCAS2::Node;

constexpr const Metadata* const _1 = &Integer::getStaticMemoisedPositive(1).metadata;
constexpr const Metadata* const _2 = &Integer::getStaticMemoisedPositive(2).metadata;
constexpr const Metadata* const neg_1 = &Integer::getStaticMemoisedNegative(1).metadata;
constexpr const Metadata* const neg_2 = &Integer::getStaticMemoisedNegative(2).metadata;
constexpr const Metadata* const _1_2 = &Rational::getStaticMemoisedPositive(1, 2);
constexpr const Metadata* const _1_3 = &Rational::getStaticMemoisedPositive(1, 3);
constexpr const Metadata* const _2_3 = &Rational::getStaticMemoisedPositive(2, 3);
constexpr const Metadata* const neg_1_2 = &Rational::getStaticMemoisedNegative(1, 2);
constexpr std::string_view str_x("x");
constexpr std::string_view str_y("y");
constexpr std::string_view str_z("z");

TEST_CASE( "Basic" ) {
    std::string out = "My node is: ";

    SECTION("e"){ appendStringTypeset(out, E); REQUIRE(out == "My node is: e"); }
    SECTION("False"){ appendStringTypeset(out, FALSE); REQUIRE(out == "My node is: False"); }
    SECTION("True"){ appendStringTypeset(out, TRUE); REQUIRE(out == "My node is: True"); }
    SECTION("Pi"){ appendStringTypeset(out, PI); REQUIRE(out == "My node is: π"); }

    SECTION("0"){
        appendStringTypeset(out, Integer::getStaticMemoisedPositive(0));
        REQUIRE(out == "My node is: 0");
    }

    SECTION("42"){
        appendStringTypeset(out, Integer::getStaticMemoisedPositive(42));
        REQUIRE(out == "My node is: 42");
    }

    SECTION("-42"){
        appendStringTypeset(out, Integer::getStaticMemoisedNegative(42));
        REQUIRE(out == "My node is: -42");
    }

    SECTION("-42 (big)"){
        NodePool pool;
        mpz_t big_int;
        mpz_init_set_si(big_int, -42);
        appendStringTypeset(out, Integer::createIntWithOwnership(*big_int, pool));
        REQUIRE(out == "My node is: -42");
    }

    SECTION("1/2"){
        appendStringTypeset(out, Rational::getStaticMemoisedPositive(1,2));
        REQUIRE(out == "My node is: ⁜frac⏴1⏵⏴2⏵");
    }

    SECTION("-1/2"){
        appendStringTypeset(out, Rational::getStaticMemoisedNegative(1,2));
        REQUIRE(out == "My node is: -⁜frac⏴1⏵⏴2⏵");
    }

    SECTION("-1/2 (big)"){
        NodePool pool;
        mpq_t big_rat;
        mpz_init_set_si(mpq_numref(big_rat), -1);
        mpz_init_set_ui(mpq_denref(big_rat), 2);
        appendStringTypeset(out, Rational::createRatWithOwnership(*big_rat, pool));
        REQUIRE(out == "My node is: -⁜frac⏴1⏵⏴2⏵");
    }
}

TEST_CASE( "Multiplication sign handling" ){
    std::string out;
    NodePool pool;

    #ifndef NDEBUG
    SECTION("1π"){
        const Metadata* mul_data[] = {_1, &PI};
        const NaryNode& n = Nary::createNary<TypeScalarMul>(mul_data, pool);
        REQUIRE_THROWS( appendStringTypeset(out, n) );
    }
    #endif

    SECTION("2π"){
        const Metadata* mul_data[] = {_2, &PI};
        const NaryNode& n = Nary::createNary<TypeScalarMul>(mul_data, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "2π");
    }

    SECTION("-π"){
        const Metadata* mul_data[] = {neg_1, &PI};
        const NaryNode& n = Nary::createNary<TypeScalarMul>(mul_data, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "-π");
    }

    SECTION("-2π"){
        const Metadata* mul_data[] = {neg_2, &PI};
        const NaryNode& n = Nary::createNary<TypeScalarMul>(mul_data, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "-2π");
    }

    SECTION("-(1/2)π"){
        const Metadata* mul_data[] = {neg_1_2, &PI};
        const NaryNode& n = Nary::createNary<TypeScalarMul>(mul_data, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "-⁜frac⏴1⏵⏴2⏵π");
    }

    SECTION("πe"){
        const Metadata* mul_data[] = {&PI, &E};
        const NaryNode& n = Nary::createNary<TypeScalarMul>(mul_data, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "πe");
    }

    SECTION("-πe"){
        const Metadata* mul_data[] = {neg_1, &PI, &E};
        const NaryNode& n = Nary::createNary<TypeScalarMul>(mul_data, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "-πe");
    }

    SECTION("-2πe"){
        const Metadata* mul_data[] = {neg_2, &PI, &E};
        const NaryNode& n = Nary::createNary<TypeScalarMul>(mul_data, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "-2πe");
    }
}

TEST_CASE( "Multiplication precedence" ){
    std::string out;
    NodePool pool;

    SECTION("2(1 + π)"){
        const Metadata* add_data[] = {_1, &PI};
        const NaryNode& add = Nary::createNary<TypeScalarAdd>(add_data, pool);
        const Metadata* mul_data[] = {_2, &add.metadata};
        const NaryNode& n = Nary::createNary<TypeScalarMul>(mul_data, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "2(1 + π)");
    }
}

TEST_CASE( "Addition term sign handling" ) {
    std::string out;
    NodePool pool;

    SECTION("-1 + π"){
        const Metadata* data[] = {neg_1, &PI};
        const NaryNode& n = Nary::createNary<TypeScalarAdd>(data, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "-1 + π");
    }

    SECTION("π - 1"){
        const Metadata* data[] = {&PI, neg_1};
        const NaryNode& n = Nary::createNary<TypeScalarAdd>(data, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "π - 1");
    }

    SECTION("1 - π"){
        const Metadata* mul_data[] = {neg_1, &PI};
        const NaryNode& mul = Nary::createNary<TypeScalarMul>(mul_data, pool);
        const Metadata* add_data[] = {_1, &mul.metadata};
        const NaryNode& n = Nary::createNary<TypeScalarAdd>(add_data, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "1 - π");
    }

    SECTION("1 - 2π"){
        const Metadata* mul_data[] = {neg_2, &PI};
        const NaryNode& mul = Nary::createNary<TypeScalarMul>(mul_data, pool);
        const Metadata* add_data[] = {_1, &mul.metadata};
        const NaryNode& n = Nary::createNary<TypeScalarAdd>(add_data, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "1 - 2π");
    }

    SECTION("1 - πe"){
        const Metadata* mul_data[] = {neg_1, &PI, &E};
        const NaryNode& mul = Nary::createNary<TypeScalarMul>(mul_data, pool);
        const Metadata* add_data[] = {_1, &mul.metadata};
        const NaryNode& n = Nary::createNary<TypeScalarAdd>(add_data, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "1 - πe");
    }

    SECTION("-1/2 + π"){
        const Metadata* data[] = {neg_1_2, &PI};
        const NaryNode& n = Nary::createNary<TypeScalarAdd>(data, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "-⁜frac⏴1⏵⏴2⏵ + π");
    }

    SECTION("π - 1/2"){
        const Metadata* data[] = {&PI, neg_1_2};
        const NaryNode& n = Nary::createNary<TypeScalarAdd>(data, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "π - ⁜frac⏴1⏵⏴2⏵");
    }

    SECTION("1 - π/2"){
        const Metadata* mul_data[] = {neg_1_2, &PI};
        const NaryNode& mul = Nary::createNary<TypeScalarMul>(mul_data, pool);
        const Metadata* add_data[] = {_1, &mul.metadata};
        const NaryNode& n = Nary::createNary<TypeScalarAdd>(add_data, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "1 - ⁜frac⏴1⏵⏴2⏵π");
    }

    SECTION("0.123 + π"){
        set_float_string_precision(3);
        const FloatNode& val = Float::createFloat(0.123, pool);
        const Metadata* data[] = {&val.metadata, &PI};
        const NaryNode& n = Nary::createNary<TypeScalarAdd>(data, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "0.123 + π");
    }

    SECTION("π - 0.123"){
        set_float_string_precision(4);
        const FloatNode& val = Float::createFloat(-0.123, pool);
        const Metadata* data[] = {&PI, &val.metadata};
        const NaryNode& n = Nary::createNary<TypeScalarAdd>(data, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "π - 0.123");
    }

    SECTION("1 - π*0.123"){
        set_float_string_precision(5);
        const FloatNode& val = Float::createFloat(-0.123, pool);
        const Metadata* mul_data[] = {&val.metadata, &PI};
        const NaryNode& mul = Nary::createNary<TypeScalarMul>(mul_data, pool);
        const Metadata* add_data[] = {_1, &mul.metadata};
        const NaryNode& n = Nary::createNary<TypeScalarAdd>(add_data, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "1 - 0.123π");
    }
}

TEST_CASE( "Power" ) {
    std::string out;
    NodePool pool;

    SECTION("π²"){
        const BinaryNode& n = Binary::createBinary<TypeScalarPower>(PI, *_2, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "π⁜^⏴2⏵");
    }

    SECTION("√π"){
        const BinaryNode& n = Binary::createBinary<TypeScalarPower>(PI, *_1_2, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "⁜sqrt⏴π⏵");
    }

    SECTION("∛π"){
        const BinaryNode& n = Binary::createBinary<TypeScalarPower>(PI, *_1_3, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "⁜nrt⏴3⏵⏴π⏵");
    }

    SECTION("1/√π"){
        const BinaryNode& n = Binary::createBinary<TypeScalarPower>(PI, *neg_1_2, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "⁜frac⏴1⏵⏴⁜sqrt⏴π⏵⏵");
    }

    // EVENTUALLY: should this be a path?
    // SECTION("ᵉ√2"){
    //     const BinaryNode& exponent = Binary::createBinary<TypeScalarPower>(E, *neg_1, pool);
    //     const BinaryNode& n = Binary::createBinary<TypeScalarPower>(*_2, exponent, pool);
    //     appendString(out, n);
    //     REQUIRE(out == "⁜nrt⏴e⏵⏴2⏵");
    // }
}

TEST_CASE( "Power precedence" ){
    std::string out;
    NodePool pool;

    SECTION("(2π)²"){
        const Metadata* mul_data[] = {_2, &PI};
        const NaryNode& mul = Nary::createNary<TypeScalarMul>(mul_data, pool);
        const BinaryNode& n = Binary::createBinary<TypeScalarPower>(mul, *_2, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "(2π)⁜^⏴2⏵");
    }

    SECTION("√(2π)"){
        const Metadata* mul_data[] = {_2, &PI};
        const NaryNode& mul = Nary::createNary<TypeScalarMul>(mul_data, pool);
        const BinaryNode& n = Binary::createBinary<TypeScalarPower>(mul, *_1_2, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "⁜sqrt⏴2π⏵");
    }

    SECTION("(2π)²⸍³"){
        const Metadata* mul_data[] = {_2, &PI};
        const NaryNode& mul = Nary::createNary<TypeScalarMul>(mul_data, pool);
        const BinaryNode& n = Binary::createBinary<TypeScalarPower>(mul, *_2_3, pool);
        appendStringTypeset(out, n);
        REQUIRE(out == "(2π)⁜^⏴⁜frac⏴2⏵⏴3⏵⏵");
    }
}
