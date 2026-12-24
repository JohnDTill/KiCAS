#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "ki_cas_big_num_wrapper.h"
#include "ki_cas_calculus.h"
#include "ki_cas_integer_functions.h"
#include "ki_cas_node_floats.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_rationals.h"
#include "ki_cas_node_symbol.h"
#include "ki_cas_printer.h"
#include "ki_cas_scalar_algebra.h"
#include "ki_cas_sign.h"

#include <cmath>
#include <string>

using namespace KiCAS2;
using namespace KiCAS2::Node;

namespace {

const Metadata& intFromStr(const char* s, NodePool& pool) {
    mpz_t z;
    mpz_init_set_str(z, s, 10);
    return Integer::memoiseIntWithOwnership(*z, pool);
}

}  // namespace

TEST_CASE("Integer Functions - Factorial, Binomial, Ceil, Floor, Mod") {
    {
        NodePool pool;
        NodeStack stack;

        const Metadata& _0 = Integer::getStaticMemoisedPositive(0);
        const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
        const Metadata& _N1 = Integer::getStaticMemoisedNegative(1);
        const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
        const Metadata& _3 = Integer::getStaticMemoisedPositive(3);
        const Metadata& _4 = Integer::getStaticMemoisedPositive(4);
        const Metadata& _5 = Integer::getStaticMemoisedPositive(5);
        const Metadata& _6 = Integer::getStaticMemoisedPositive(6);
        const Metadata& _10 = Integer::memoiseIntPositive(10, pool);
        const Metadata& _20 = Integer::memoiseIntPositive(20, pool);
        const Metadata& _30 = Integer::memoiseIntPositive(30, pool);
        const Metadata& half = Rational::getStaticMemoisedPositive(1, 2);
        const Metadata& neg_half = Rational::getStaticMemoisedNegative(1, 2);
        const Metadata& x = Symbol::createSymbol("x", pool);

        // Factorial
        REQUIRE(scalarFactorial(_0, pool) == _1);
        REQUIRE(scalarFactorial(_1, pool) == _1);
        REQUIRE(scalarFactorial(_2, pool) == _2);
        REQUIRE(scalarFactorial(_3, pool) == _6);
        REQUIRE(scalarFactorial(_10, pool) == Integer::memoiseIntPositive(3628800, pool));
        REQUIRE(scalarFactorial(_20, pool) == intFromStr("2432902008176640000", pool));
        REQUIRE(scalarFactorial(_30, pool) == intFromStr("265252859812191058636308480000000", pool));
        REQUIRE(scalarReplace(scalarFactorial(x, pool), x, _5, stack, pool) == Integer::memoiseIntPositive(120, pool));
        REQUIRE(scalarSgn(scalarFactorial(x, pool), stack, pool) == _1);

        // Binomial coefficient
        REQUIRE(scalarBinomial(_5, _2, pool) == _10);
        REQUIRE(scalarBinomial(_3, _5, pool) == _0);
        REQUIRE(scalarBinomial(_0, _2, pool) == _0);
        REQUIRE(scalarBinomial(_5, _N1, pool) == _0);
        REQUIRE(scalarBinomial(Integer::memoiseIntPositive(80, pool), Integer::memoiseIntPositive(40, pool), pool) ==
                intFromStr("107507208733336176461620", pool));
        REQUIRE(scalarBinomial(x, _0, pool) == _1);
        REQUIRE(scalarBinomial(x, x, pool) == _1);
        REQUIRE(scalarBinomial(x, _1, pool) == x);
        // Huge factorial / binomial stay safely symbolic instead of OOMing
        REQUIRE(scalarFactorial(Integer::memoiseIntPositive(100000, pool), pool).type == TypeFactorial);
        REQUIRE(scalarBinomial(Integer::memoiseIntPositive(100000, pool), Integer::memoiseIntPositive(50000, pool), pool).type == TypeBinomial);

        // Ceil & Floor
        const Metadata& two_to_64 = intFromStr("18446744073709551616", pool);
        const Metadata& big_rat = scalarDiv(two_to_64, _3, stack, pool);
        REQUIRE(big_rat.type == TypeRatBig);

        REQUIRE(scalarCeil(_2, pool) == _2);
        REQUIRE(scalarCeil(_N1, pool) == _N1);
        REQUIRE(scalarCeil(two_to_64, pool) == two_to_64);
        REQUIRE(scalarCeil(half, pool) == _1);
        REQUIRE(scalarCeil(neg_half, pool) == _0);
        REQUIRE(scalarCeil(big_rat, pool) == intFromStr("6148914691236517206", pool));
        REQUIRE(scalarCeil(E, pool) == _3);
        REQUIRE(scalarCeil(PI, pool) == _4);
        REQUIRE(scalarCeil(scalarCeil(x, pool), pool) == scalarCeil(x, pool));
        REQUIRE(scalarCeil(scalarFloor(x, pool), pool) == scalarFloor(x, pool));

        REQUIRE(scalarFloor(_2, pool) == _2);
        REQUIRE(scalarFloor(_N1, pool) == _N1);
        REQUIRE(scalarFloor(two_to_64, pool) == two_to_64);
        REQUIRE(scalarFloor(half, pool) == _0);
        REQUIRE(scalarFloor(neg_half, pool) == _N1);
        REQUIRE(scalarFloor(big_rat, pool) == intFromStr("6148914691236517205", pool));
        REQUIRE(scalarFloor(E, pool) == _2);
        REQUIRE(scalarFloor(PI, pool) == _3);
        REQUIRE(scalarFloor(scalarFloor(x, pool), pool) == scalarFloor(x, pool));
        REQUIRE(scalarFloor(scalarCeil(x, pool), pool) == scalarCeil(x, pool));

        // Modulus (native ints, big ints, rationals, symbolic)
        REQUIRE(scalarMod(_0, x, pool) == _0);
        REQUIRE(scalarMod(x, x, pool) == _0);
        REQUIRE(scalarMod(_2, _5, pool) == _2);
        REQUIRE(scalarMod(_5, _3, pool) == _2);
        REQUIRE(scalarMod(_6, _3, pool) == _0);
        REQUIRE(scalarMod(_2, two_to_64, pool) == _2);
        REQUIRE(scalarMod(two_to_64, _3, pool) == _1);
        REQUIRE(scalarMod(scalarDiv(_5, _2, stack, pool), _1, pool) == half);

        // Printing
        std::string out;
        appendStringTypeset(out, scalarFactorial(x, pool));
        REQUIRE(out == "x!");
        out.clear();
        appendStringTypeset(out, scalarBinomial(x, _2, pool));
        REQUIRE(out == "(x|2)");
        out.clear();
        appendStringTypeset(out, scalarCeil(x, pool));
        REQUIRE(out == "⌈x⌉");
        out.clear();
        appendStringTypeset(out, scalarFloor(x, pool));
        REQUIRE(out == "⌊x⌋");
        out.clear();
        appendStringTypeset(out, scalarMod(x, _3, pool));
        REQUIRE(out == "x%3");
        out.clear();
        appendStringTypeset(out, scalarSgn(x, stack, pool));
        REQUIRE(out == "sgn(x)");
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE("Sign & Abs - Symbolic Identities and Floating-Point Evaluation") {
    {
        NodePool pool;
        NodeStack stack;

        const Metadata& _0 = Integer::getStaticMemoisedPositive(0);
        const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
        const Metadata& _N1 = Integer::getStaticMemoisedNegative(1);
        const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
        const Metadata& _3 = Integer::getStaticMemoisedPositive(3);
        const Metadata& _4 = Integer::getStaticMemoisedPositive(4);
        const Metadata& x = Symbol::createSymbol("x", pool);
        const Metadata& y = Symbol::createSymbol("y", pool);

        // Exact values & constants
        REQUIRE(scalarSgn(_0, stack, pool) == _0);
        REQUIRE(scalarSgn(_3, stack, pool) == _1);
        REQUIRE(scalarSgn(_N1, stack, pool) == _N1);
        REQUIRE(scalarSgn(PI, stack, pool) == _1);
        REQUIRE(scalarSgn(E, stack, pool) == _1);
        REQUIRE(scalarSgn(scalarPow(E, x, stack, pool), stack, pool) == _1);

        // Idempotence, multiplicativity, powers, and absorption of sgn(x)^2
        const Metadata& sx = scalarSgn(x, stack, pool);
        REQUIRE(scalarSgn(sx, stack, pool) == sx);
        REQUIRE(scalarSgn(scalarNeg(x, stack, pool), stack, pool) == scalarNeg(sx, stack, pool));
        REQUIRE(scalarSgn(scalarMul(x, y, stack, pool), stack, pool) ==
                scalarMul(sx, scalarSgn(y, stack, pool), stack, pool));
        REQUIRE(scalarPow(sx, _3, stack, pool) == sx);
        REQUIRE(scalarPow(sx, _4, stack, pool) == scalarPow(sx, _2, stack, pool));
        REQUIRE(scalarMul(x, scalarPow(sx, _2, stack, pool), stack, pool) == x);
        REQUIRE(scalarAbs(scalarAbs(x, stack, pool), stack, pool) == scalarAbs(x, stack, pool));

        // Floating-point evaluation for sgn, abs, factorial, ceil, floor, mod
        const Metadata& f_pos = Float::memoiseFloat(2.5, pool);
        const Metadata& f_neg = Float::memoiseFloat(-2.5, pool);
        const Metadata& f_zero = Float::memoiseFloat(0.0, pool);

        auto floatVal = [](const Metadata& n) -> double {
            REQUIRE(n.type == TypeFloat);
            return FloatNode::downcast(n).payload;
        };

        REQUIRE(scalarSgn(f_pos, stack, pool) == _1);
        REQUIRE(scalarSgn(f_neg, stack, pool) == _N1);
        REQUIRE(scalarSgn(f_zero, stack, pool) == _0);
        REQUIRE(floatVal(scalarAbs(f_neg, stack, pool)) == Catch::Approx(2.5));
        REQUIRE(floatVal(scalarCeil(f_pos, pool)) == Catch::Approx(3.0));
        REQUIRE(floatVal(scalarCeil(f_neg, pool)) == Catch::Approx(-2.0));
        REQUIRE(floatVal(scalarFloor(f_pos, pool)) == Catch::Approx(2.0));
        REQUIRE(floatVal(scalarFloor(f_neg, pool)) == Catch::Approx(-3.0));
        REQUIRE(floatVal(scalarFactorial(f_pos, pool)) == Catch::Approx(std::tgamma(3.5)));
        REQUIRE(floatVal(scalarBinomial(Float::memoiseFloat(5.0, pool), _2, pool)) == Catch::Approx(10.0));
        REQUIRE(floatVal(scalarMod(f_pos, _2, pool)) == Catch::Approx(0.5));
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}
