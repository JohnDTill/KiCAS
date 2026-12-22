#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "ki_cas_big_num_wrapper.h"
#include "ki_cas_node_floats.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_rationals.h"
#include "ki_cas_node_symbol.h"
#include "ki_cas_printer.h"
#include "ki_cas_scalar_algebra.h"
#include "ki_cas_static_compound_nodes.h"
#include "ki_cas_trigonometry.h"

#include <cmath>
#include <initializer_list>
#include <string>

using namespace KiCAS2;
using namespace KiCAS2::Node;

namespace {

const Metadata& addAll(NodeStack& stack, NodePool& pool, std::initializer_list<const Metadata*> args) {
    auto f = stack.frame();
    for(const Metadata* a : args) f.push(*a);
    return scalarAdd(f, stack, pool);
}

const Metadata& mulAll(NodeStack& stack, NodePool& pool, std::initializer_list<const Metadata*> args) {
    auto f = stack.frame();
    for(const Metadata* a : args) f.push(*a);
    return scalarMul(f, stack, pool);
}

}  // namespace

TEST_CASE("Trigonometry - Exact Results") {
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
        const Metadata& _12 = Integer::memoiseIntPositive(12, pool);
        const Metadata& half = Rational::getStaticMemoisedPositive(1, 2);
        const Metadata& neg_half = Rational::getStaticMemoisedNegative(1, 2);

        REQUIRE(scalarCos(_0, stack, pool) == _1);
        REQUIRE(scalarCos(PI, stack, pool) == _N1);
        REQUIRE(scalarCos(scalarDiv(PI, _2, stack, pool), stack, pool) == _0);
        REQUIRE(scalarCos(scalarMul(PI, neg_half, stack, pool), stack, pool) == _0);

        // π/3 around the unit circle
        REQUIRE(scalarCos(scalarMul(PI, scalarDiv(_1, _3, stack, pool), stack, pool), stack, pool) == half);
        REQUIRE(scalarCos(scalarMul(PI, scalarDiv(_2, _3, stack, pool), stack, pool), stack, pool) == neg_half);
        REQUIRE(scalarCos(scalarMul(PI, scalarDiv(_4, _3, stack, pool), stack, pool), stack, pool) == neg_half);
        REQUIRE(scalarCos(scalarMul(PI, scalarDiv(_5, _3, stack, pool), stack, pool), stack, pool) == half);

        // π/3 around the unit circle plus 1 period
        REQUIRE(scalarCos(scalarMul(PI, scalarAdd(_2, scalarDiv(_1, _3, stack, pool), stack, pool), stack, pool), stack, pool) == half);
        REQUIRE(scalarCos(scalarMul(PI, scalarAdd(_2, scalarDiv(_2, _3, stack, pool), stack, pool), stack, pool), stack, pool) == neg_half);
        REQUIRE(scalarCos(scalarMul(PI, scalarAdd(_2, scalarDiv(_4, _3, stack, pool), stack, pool), stack, pool), stack, pool) == neg_half);
        REQUIRE(scalarCos(scalarMul(PI, scalarAdd(_2, scalarDiv(_5, _3, stack, pool), stack, pool), stack, pool), stack, pool) == half);

        // π/3 around the unit circle backwards
        REQUIRE(scalarCos(mulAll(stack, pool, {&_N1, &PI, &scalarDiv(_1, _3, stack, pool)}), stack, pool) == half);
        REQUIRE(scalarCos(mulAll(stack, pool, {&_N1, &PI, &scalarDiv(_2, _3, stack, pool)}), stack, pool) == neg_half);
        REQUIRE(scalarCos(mulAll(stack, pool, {&_N1, &PI, &scalarDiv(_4, _3, stack, pool)}), stack, pool) == neg_half);
        REQUIRE(scalarCos(mulAll(stack, pool, {&_N1, &PI, &scalarDiv(_5, _3, stack, pool)}), stack, pool) == half);

        // π/3 around the unit circle backwards with 1 period
        REQUIRE(scalarCos(mulAll(stack, pool, {&_N1, &PI, &scalarAdd(_2, scalarDiv(_1, _3, stack, pool), stack, pool)}), stack, pool) == half);
        REQUIRE(scalarCos(mulAll(stack, pool, {&_N1, &PI, &scalarAdd(_2, scalarDiv(_2, _3, stack, pool), stack, pool)}), stack, pool) == neg_half);
        REQUIRE(scalarCos(mulAll(stack, pool, {&_N1, &PI, &scalarAdd(_2, scalarDiv(_4, _3, stack, pool), stack, pool)}), stack, pool) == neg_half);
        REQUIRE(scalarCos(mulAll(stack, pool, {&_N1, &PI, &scalarAdd(_2, scalarDiv(_5, _3, stack, pool), stack, pool)}), stack, pool) == half);

        // π/4 around the unit circle
        const Metadata& inv_sqrt2 = scalarPow(_2, neg_half, stack, pool);
        REQUIRE(scalarCos(scalarMul(PI, scalarDiv(_1, _4, stack, pool), stack, pool), stack, pool) == inv_sqrt2);
        REQUIRE(scalarCos(scalarMul(PI, scalarDiv(_3, _4, stack, pool), stack, pool), stack, pool) == scalarNeg(inv_sqrt2, stack, pool));
        REQUIRE(scalarCos(scalarMul(PI, scalarDiv(_5, _4, stack, pool), stack, pool), stack, pool) == scalarNeg(inv_sqrt2, stack, pool));
        REQUIRE(scalarCos(mulAll(stack, pool, {&_N1, &PI, &scalarDiv(_1, _4, stack, pool)}), stack, pool) == inv_sqrt2);

        // π/6, integer multiples of π, and SIN
        REQUIRE(scalarCos(scalarDiv(PI, _6, stack, pool), stack, pool) == scalarDiv(scalarPow(_3, half, stack, pool), _2, stack, pool));
        REQUIRE(scalarSin(_0, stack, pool) == _0);
        REQUIRE(scalarSin(PI, stack, pool) == _0);
        REQUIRE(scalarSin(scalarDiv(PI, _6, stack, pool), stack, pool) == half);
        REQUIRE(scalarCos(scalarMul(PI, Integer::memoiseIntPositive(10, pool), stack, pool), stack, pool) == _1);
        REQUIRE(scalarCos(scalarMul(PI, Integer::memoiseIntPositive(11, pool), stack, pool), stack, pool) == _N1);
        REQUIRE(scalarCos(scalarMul(PI, Integer::memoiseIntNegative(10, pool), stack, pool), stack, pool) == _1);
        REQUIRE(scalarCos(scalarMul(PI, Integer::memoiseIntNegative(11, pool), stack, pool), stack, pool) == _N1);

        // Exact unnested angles: π/12, 5π/12, π/5, 2π/5
        const Metadata& c_pi12 = scalarCos(scalarDiv(PI, _12, stack, pool), stack, pool);
        const Metadata& s_pi12 = scalarSin(scalarDiv(PI, _12, stack, pool), stack, pool);
        REQUIRE(scalarAdd(scalarPow(c_pi12, _2, stack, pool), scalarPow(s_pi12, _2, stack, pool), stack, pool) == _1);
        REQUIRE(scalarMul(_2, scalarMul(c_pi12, s_pi12, stack, pool), stack, pool) == half);  // sin(π/6) = 1/2

        const Metadata& c_pi5 = scalarCos(scalarDiv(PI, _5, stack, pool), stack, pool);
        const Metadata& c_2pi5 = scalarCos(scalarMul(PI, scalarDiv(_2, _5, stack, pool), stack, pool), stack, pool);
        REQUIRE(scalarSub(c_pi5, c_2pi5, stack, pool) == half);
        REQUIRE(scalarMul(c_pi5, c_2pi5, stack, pool) == Rational::getStaticMemoisedPositive(1, 4));
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE("Trigonometry - Canonical Argument Sign and Phase Shift") {
    {
        NodePool pool;
        NodeStack stack;

        const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
        const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
        const Metadata& _4 = Integer::getStaticMemoisedPositive(4);
        const Metadata& _5 = Integer::getStaticMemoisedPositive(5);
        const Metadata& half = Rational::getStaticMemoisedPositive(1, 2);
        const Metadata& neg_half = Rational::getStaticMemoisedNegative(1, 2);
        const Metadata& x = Symbol::createSymbol("x", pool);
        const Metadata& y = Symbol::createSymbol("y", pool);

        // Argument sign
        REQUIRE(scalarCos(x, stack, pool) == scalarCos(scalarNeg(x, stack, pool), stack, pool));
        REQUIRE(scalarCos(scalarSub(x, y, stack, pool), stack, pool) == scalarCos(scalarSub(y, x, stack, pool), stack, pool));

        // Phase shift
        REQUIRE(scalarCos(x, stack, pool) == scalarCos(scalarAdd(x, scalarMul(_2, PI, stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarCos(x, stack, pool) == scalarSin(scalarAdd(x, scalarMul(PI, half, stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarSin(x, stack, pool) == scalarCos(scalarSub(x, scalarMul(PI, half, stack, pool), stack, pool), stack, pool));

        REQUIRE(
            scalarCos(scalarAdd(x, scalarMul(PI, half, stack, pool), stack, pool), stack, pool) ==
            scalarCos(scalarAdd(x, scalarMul(PI, scalarDiv(_5, _2, stack, pool), stack, pool), stack, pool), stack, pool));
        REQUIRE(
            scalarCos(scalarAdd(x, scalarMul(PI, half, stack, pool), stack, pool), stack, pool) ==
            scalarCos(scalarSub(scalarMul(PI, neg_half, stack, pool), x, stack, pool), stack, pool));
        REQUIRE(
            scalarNeg(scalarCos(scalarAdd(x, scalarMul(PI, scalarDiv(_1, _4, stack, pool), stack, pool), stack, pool), stack, pool), stack, pool) ==
            scalarCos(scalarAdd(x, scalarMul(PI, scalarDiv(_5, _4, stack, pool), stack, pool), stack, pool), stack, pool));

        // Big integer & big rational phase reduction (zero GMP leaks)
        mpz_t big_even, big_odd;
        mpz_init_set_str(big_even, "1000000000000000000000000000000000000000", 10);
        mpz_init_set_str(big_odd, "1000000000000000000000000000000000000001", 10);
        const Metadata& be = Integer::memoiseIntWithOwnership(*big_even, pool);
        const Metadata& bo = Integer::memoiseIntWithOwnership(*big_odd, pool);
        REQUIRE(scalarCos(scalarMul(be, PI, stack, pool), stack, pool) == _1);
        REQUIRE(scalarCos(scalarMul(bo, PI, stack, pool), stack, pool) == Integer::getStaticMemoisedNegative(1));
        REQUIRE(scalarCos(scalarAdd(x, scalarMul(be, PI, stack, pool), stack, pool), stack, pool) == scalarCos(x, stack, pool));
        REQUIRE(scalarCos(scalarAdd(x, scalarMul(bo, PI, stack, pool), stack, pool), stack, pool) == scalarNeg(scalarCos(x, stack, pool), stack, pool));

        mpq_t big_rat_pos, big_rat_neg;
        mpq_init(big_rat_pos);
        mpq_init(big_rat_neg);
        mpz_set_str(mpq_numref(big_rat_pos), "2000000000000000000000000000000000000001", 10);
        mpz_set_str(mpq_denref(big_rat_pos), "1000000000000000000000000000000000000000", 10);
        mpq_canonicalize(big_rat_pos);
        mpq_neg(big_rat_neg, big_rat_pos);
        const Metadata& brp = Rational::memoiseRatWithOwnership(*big_rat_pos, pool);
        const Metadata& brn = Rational::memoiseRatWithOwnership(*big_rat_neg, pool);
        // cos(x + (2 + 1/10^39)*π) = cos(x + π/10^39) and cos(x - (2 + 1/10^39)*π) = cos(x - π/10^39)
        REQUIRE(scalarCos(scalarMul(brp, PI, stack, pool), stack, pool) == scalarCos(scalarMul(brn, PI, stack, pool), stack, pool));
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE("Trigonometry - Identities") {
    {
        NodePool pool;
        NodeStack stack;

        const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
        const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
        const Metadata& _3 = Integer::getStaticMemoisedPositive(3);
        const Metadata& _4 = Integer::getStaticMemoisedPositive(4);
        const Metadata& x = Symbol::createSymbol("x", pool);
        const Metadata& y = Symbol::createSymbol("y", pool);
        const Metadata& z = Symbol::createSymbol("z", pool);

        REQUIRE(scalarAdd(scalarPow(scalarCos(x, stack, pool), _2, stack, pool),
                          scalarPow(scalarSin(x, stack, pool), _2, stack, pool), stack, pool) == _1);
        REQUIRE(scalarAdd(scalarPow(scalarCos(scalarNeg(x, stack, pool), stack, pool), _2, stack, pool),
                          scalarPow(scalarSin(x, stack, pool), _2, stack, pool), stack, pool) == _1);

        const Metadata& q1_4 = Rational::getStaticMemoisedPositive(1, 4);
        const Metadata& qn1_4 = Rational::getStaticMemoisedNegative(1, 4);
        const Metadata& q5_4 = Rational::memoiseRationalPositiveAlreadyReduced(NativeRational(5, 4), pool);
        const Metadata& q1_8 = Rational::getStaticMemoisedPositive(1, 8);
        const Metadata& q37_8 = Rational::memoiseRationalPositiveAlreadyReduced(NativeRational(37, 8), pool);

        REQUIRE(scalarAdd(
            scalarPow(scalarCos(scalarAdd(x, scalarMul(PI, q1_4, stack, pool), stack, pool), stack, pool), _2, stack, pool),
            scalarPow(scalarCos(scalarAdd(x, scalarMul(PI, qn1_4, stack, pool), stack, pool), stack, pool), _2, stack, pool),
            stack, pool) == _1);
        REQUIRE(scalarAdd(
            scalarPow(scalarCos(scalarAdd(x, scalarMul(PI, q1_8, stack, pool), stack, pool), stack, pool), _2, stack, pool),
            scalarPow(scalarCos(scalarAdd(x, scalarMul(PI, q37_8, stack, pool), stack, pool), stack, pool), _2, stack, pool),
            stack, pool) == _1);
        REQUIRE(scalarAdd(
            scalarPow(scalarCos(scalarAdd(x, scalarMul(PI, q1_4, stack, pool), stack, pool), stack, pool), _2, stack, pool),
            scalarPow(scalarCos(scalarAdd(x, scalarMul(PI, q5_4, stack, pool), stack, pool), stack, pool), _2, stack, pool),
            stack, pool) != _1);

        REQUIRE(scalarAdd(
            scalarMul(_3, scalarPow(scalarCos(x, stack, pool), _2, stack, pool), stack, pool),
            scalarMul(_3, scalarPow(scalarSin(x, stack, pool), _2, stack, pool), stack, pool),
            stack, pool) == _3);

        REQUIRE(
            mulAll(stack, pool, {&_2, &x, &scalarPow(scalarCos(y, stack, pool), _2, stack, pool)}) ==
            scalarAdd(
                mulAll(stack, pool, {&_2, &x, &scalarPow(scalarCos(y, stack, pool), _2, stack, pool), &scalarPow(scalarCos(z, stack, pool), _2, stack, pool)}),
                mulAll(stack, pool, {&_2, &x, &scalarPow(scalarCos(y, stack, pool), _2, stack, pool), &scalarPow(scalarSin(z, stack, pool), _2, stack, pool)}),
                stack, pool));

        // sin(2x) = 2*sin(x)*cos(x)
        REQUIRE(scalarSin(scalarMul(_2, x, stack, pool), stack, pool) ==
                mulAll(stack, pool, {&_2, &scalarSin(x, stack, pool), &scalarCos(x, stack, pool)}));

        // cos(2x) = cos²(x) - sin²(x) = 2*cos²(x) - 1
        REQUIRE(scalarCos(scalarMul(_2, x, stack, pool), stack, pool) ==
                scalarSub(scalarPow(scalarCos(x, stack, pool), _2, stack, pool),
                          scalarPow(scalarSin(x, stack, pool), _2, stack, pool), stack, pool));
        REQUIRE(scalarCos(scalarMul(_2, x, stack, pool), stack, pool) ==
                scalarSub(scalarMul(_2, scalarPow(scalarCos(x, stack, pool), _2, stack, pool), stack, pool), _1, stack, pool));

        // cos(3x) = 4*cos³(x) - 3*cos(x) = 4*cos(x)*cos(π/3 - x)*cos(π/3 + x)
        REQUIRE(scalarCos(scalarMul(_3, x, stack, pool), stack, pool) ==
                scalarSub(scalarMul(_4, scalarPow(scalarCos(x, stack, pool), _3, stack, pool), stack, pool),
                          scalarMul(_3, scalarCos(x, stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarCos(scalarMul(_3, x, stack, pool), stack, pool) ==
                mulAll(stack, pool, {
                    &_4,
                    &scalarCos(x, stack, pool),
                    &scalarCos(scalarSub(scalarDiv(PI, _3, stack, pool), x, stack, pool), stack, pool),
                    &scalarCos(scalarAdd(scalarDiv(PI, _3, stack, pool), x, stack, pool), stack, pool)
                }));

        // cos(x ± y) and sin(x ± y)
        REQUIRE(scalarCos(scalarAdd(x, y, stack, pool), stack, pool) ==
                scalarSub(scalarMul(scalarCos(x, stack, pool), scalarCos(y, stack, pool), stack, pool),
                          scalarMul(scalarSin(x, stack, pool), scalarSin(y, stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarCos(scalarSub(x, y, stack, pool), stack, pool) ==
                scalarAdd(scalarMul(scalarCos(x, stack, pool), scalarCos(y, stack, pool), stack, pool),
                          scalarMul(scalarSin(x, stack, pool), scalarSin(y, stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarSin(scalarAdd(x, y, stack, pool), stack, pool) ==
                scalarAdd(scalarMul(scalarSin(x, stack, pool), scalarCos(y, stack, pool), stack, pool),
                          scalarMul(scalarCos(x, stack, pool), scalarSin(y, stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarSin(scalarSub(x, y, stack, pool), stack, pool) ==
                scalarSub(scalarMul(scalarSin(x, stack, pool), scalarCos(y, stack, pool), stack, pool),
                          scalarMul(scalarCos(x, stack, pool), scalarSin(y, stack, pool), stack, pool), stack, pool));

        // Iterative identity: cos²(x)cos²(y) + cos²(x)sin²(y) + sin²(x)cos²(y) + sin²(x)sin²(y) == 1
        REQUIRE(addAll(stack, pool, {&_1, &scalarPow(scalarCos(x, stack, pool), _2, stack, pool), &scalarPow(scalarSin(x, stack, pool), _2, stack, pool)}) == _2);
        const Metadata& c2x = scalarPow(scalarCos(x, stack, pool), _2, stack, pool);
        const Metadata& s2x = scalarPow(scalarSin(x, stack, pool), _2, stack, pool);
        const Metadata& c2y = scalarPow(scalarCos(y, stack, pool), _2, stack, pool);
        const Metadata& s2y = scalarPow(scalarSin(y, stack, pool), _2, stack, pool);
        REQUIRE(addAll(stack, pool, {
            &scalarMul(c2x, c2y, stack, pool),
            &scalarMul(c2x, s2y, stack, pool),
            &scalarMul(s2x, c2y, stack, pool),
            &scalarMul(s2x, s2y, stack, pool)
        }) == _1);

        // Higher cosine power reduction: cos⁴(x) + 2*cos²(x)*sin²(x) + sin⁴(x) == 1
        REQUIRE(addAll(stack, pool, {
            &scalarPow(scalarCos(x, stack, pool), _4, stack, pool),
            &mulAll(stack, pool, {&_2, &c2x, &s2x}),
            &scalarPow(scalarSin(x, stack, pool), _4, stack, pool)
        }) == _1);
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE("Trigonometry - Complementary Exact Angles") {
    {
        NodePool pool;
        NodeStack stack;

        const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
        const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
        const Metadata& r1_42 = Rational::memoiseRationalPositive(NativeRational(1, 42), pool);
        const Metadata& r41_42 = Rational::memoiseRationalPositive(NativeRational(41, 42), pool);
        const Metadata& r22_42 = Rational::memoiseRationalPositive(NativeRational(22, 42), pool);
        const Metadata& r20_42 = Rational::memoiseRationalPositive(NativeRational(20, 42), pool);

        REQUIRE(scalarCos(scalarMul(PI, r1_42, stack, pool), stack, pool).type == TypeCos);

        // Exact angles wrap to [0, π/2]
        REQUIRE(scalarNeg(scalarCos(scalarMul(PI, r1_42, stack, pool), stack, pool), stack, pool) ==
                scalarCos(scalarMul(PI, r41_42, stack, pool), stack, pool));

        // Complementary & supplementary angles
        REQUIRE(scalarAdd(
            scalarPow(scalarCos(scalarMul(PI, r1_42, stack, pool), stack, pool), _2, stack, pool),
            scalarPow(scalarCos(scalarMul(PI, r22_42, stack, pool), stack, pool), _2, stack, pool),
            stack, pool) == _1);
        REQUIRE(scalarAdd(
            scalarPow(scalarCos(scalarMul(PI, r1_42, stack, pool), stack, pool), _2, stack, pool),
            scalarPow(scalarCos(scalarMul(PI, r20_42, stack, pool), stack, pool), _2, stack, pool),
            stack, pool) == _1);
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE("Trigonometry - Other Forward Functions") {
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

        REQUIRE(scalarTan(scalarNeg(x, stack, pool), stack, pool) == scalarNeg(scalarTan(x, stack, pool), stack, pool));
        REQUIRE(scalarCsc(scalarNeg(x, stack, pool), stack, pool) == scalarNeg(scalarCsc(x, stack, pool), stack, pool));
        REQUIRE(scalarSec(scalarNeg(x, stack, pool), stack, pool) == scalarSec(x, stack, pool));
        REQUIRE(scalarCot(scalarNeg(x, stack, pool), stack, pool) == scalarNeg(scalarCot(x, stack, pool), stack, pool));

        REQUIRE(scalarTan(_0, stack, pool) == _0);
        REQUIRE(scalarTan(scalarDiv(PI, _4, stack, pool), stack, pool) == _1);
        REQUIRE(scalarTan(scalarMul(PI, scalarDiv(_3, _4, stack, pool), stack, pool), stack, pool) == _N1);
        REQUIRE(scalarTan(PI, stack, pool) == _0);
        REQUIRE(scalarCot(scalarDiv(PI, _2, stack, pool), stack, pool) == _0);

        REQUIRE(scalarTan(x, stack, pool) == scalarDiv(scalarSin(x, stack, pool), scalarCos(x, stack, pool), stack, pool));
        REQUIRE(scalarCot(x, stack, pool) == scalarDiv(scalarCos(x, stack, pool), scalarSin(x, stack, pool), stack, pool));
        REQUIRE(scalarCsc(x, stack, pool) == scalarReciprocal(scalarSin(x, stack, pool), stack, pool));
        REQUIRE(scalarSec(x, stack, pool) == scalarReciprocal(scalarCos(x, stack, pool), stack, pool));
        REQUIRE(scalarCot(x, stack, pool) == scalarTan(scalarSub(scalarDiv(PI, _2, stack, pool), x, stack, pool), stack, pool));

        REQUIRE(scalarSub(scalarPow(scalarSec(x, stack, pool), _2, stack, pool),
                          scalarPow(scalarTan(x, stack, pool), _2, stack, pool), stack, pool) == _1);
        REQUIRE(scalarSub(scalarPow(scalarCsc(x, stack, pool), _2, stack, pool),
                          scalarPow(scalarCot(x, stack, pool), _2, stack, pool), stack, pool) == _1);
        REQUIRE(scalarAdd(scalarPow(scalarSec(x, stack, pool), _2, stack, pool),
                          scalarPow(scalarCsc(x, stack, pool), _2, stack, pool), stack, pool) ==
                scalarMul(scalarPow(scalarSec(x, stack, pool), _2, stack, pool),
                          scalarPow(scalarCsc(x, stack, pool), _2, stack, pool), stack, pool));
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE("Trigonometry - Inverse Functions and Printing") {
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
        const Metadata& half = Rational::getStaticMemoisedPositive(1, 2);
        const Metadata& neg_half = Rational::getStaticMemoisedNegative(1, 2);
        const Metadata& x = Symbol::createSymbol("x", pool);

        REQUIRE(scalarCos(scalarArccos(x, stack, pool), stack, pool) == x);
        REQUIRE(scalarCos(scalarAdd(scalarArccos(x, stack, pool), scalarMul(_2, PI, stack, pool), stack, pool), stack, pool) == x);
        REQUIRE(scalarCos(scalarAdd(scalarNeg(scalarArccos(x, stack, pool), stack, pool), scalarMul(_2, PI, stack, pool), stack, pool), stack, pool) == x);

        REQUIRE(scalarArccos(scalarCos(x, stack, pool), stack, pool) == x);
        REQUIRE(scalarArccos(scalarNeg(scalarCos(x, stack, pool), stack, pool), stack, pool) == scalarSub(PI, x, stack, pool));

        REQUIRE(scalarArctan(_0, stack, pool) == _0);
        REQUIRE(scalarArctan(_1, stack, pool) == scalarDiv(PI, _4, stack, pool));
        REQUIRE(scalarArctan(_N1, stack, pool) == scalarNeg(scalarDiv(PI, _4, stack, pool), stack, pool));
        REQUIRE(scalarArctan(scalarSqrt(_3, stack, pool), stack, pool) == scalarDiv(PI, _3, stack, pool));
        REQUIRE(scalarArctan(scalarReciprocal(scalarSqrt(_3, stack, pool), stack, pool), stack, pool) == scalarDiv(PI, _6, stack, pool));
        REQUIRE(scalarArctan(scalarNeg(x, stack, pool), stack, pool) == scalarNeg(scalarArctan(x, stack, pool), stack, pool));
        REQUIRE(scalarArccot(_0, stack, pool) == scalarDiv(PI, _2, stack, pool));

        REQUIRE(scalarSin(scalarArcsin(x, stack, pool), stack, pool) == x);
        REQUIRE(scalarArcsin(scalarSin(x, stack, pool), stack, pool) == x);
        REQUIRE(scalarTan(scalarArctan(x, stack, pool), stack, pool) == x);
        REQUIRE(scalarArctan(scalarTan(x, stack, pool), stack, pool) == x);
        REQUIRE(scalarSec(scalarArcsec(x, stack, pool), stack, pool) == x);
        REQUIRE(scalarArcsec(scalarSec(x, stack, pool), stack, pool) == x);
        REQUIRE(scalarCsc(scalarArccsc(x, stack, pool), stack, pool) == x);
        REQUIRE(scalarArccsc(scalarCsc(x, stack, pool), stack, pool) == x);
        REQUIRE(scalarCot(scalarArccot(x, stack, pool), stack, pool) == x);
        REQUIRE(scalarArccot(scalarCot(x, stack, pool), stack, pool) == x);

        REQUIRE(scalarCos(scalarArcsin(x, stack, pool), stack, pool) ==
                scalarSqrt(scalarSub(_1, scalarPow(x, _2, stack, pool), stack, pool), stack, pool));

        REQUIRE(scalarArccos(scalarSin(x, stack, pool), stack, pool) == scalarSub(scalarDiv(PI, _2, stack, pool), x, stack, pool));
        REQUIRE(scalarArcsin(scalarCos(x, stack, pool), stack, pool) == scalarSub(scalarDiv(PI, _2, stack, pool), x, stack, pool));
        REQUIRE(scalarAdd(scalarArcsin(x, stack, pool), scalarArccos(x, stack, pool), stack, pool) == scalarDiv(PI, _2, stack, pool));

        REQUIRE(scalarArccos(_0, stack, pool) == scalarDiv(PI, _2, stack, pool));
        REQUIRE(scalarArccos(_1, stack, pool) == _0);
        REQUIRE(scalarArccos(_N1, stack, pool) == PI);
        REQUIRE(scalarArccos(half, stack, pool) == scalarDiv(PI, _3, stack, pool));
        REQUIRE(scalarArccos(neg_half, stack, pool) == scalarMul(PI, scalarDiv(_2, _3, stack, pool), stack, pool));

        const Metadata& half_sqrt2 = scalarDiv(scalarSqrt(_2, stack, pool), _2, stack, pool);
        const Metadata& half_sqrt3 = scalarDiv(scalarSqrt(_3, stack, pool), _2, stack, pool);
        REQUIRE(scalarArccos(half_sqrt2, stack, pool) == scalarDiv(PI, _4, stack, pool));
        REQUIRE(scalarArccos(half_sqrt3, stack, pool) == scalarDiv(PI, _6, stack, pool));
        REQUIRE(scalarArccos(scalarNeg(half_sqrt2, stack, pool), stack, pool) == scalarMul(PI, scalarDiv(_3, _4, stack, pool), stack, pool));
        REQUIRE(scalarArccos(scalarNeg(half_sqrt3, stack, pool), stack, pool) == scalarMul(PI, scalarDiv(_5, _6, stack, pool), stack, pool));

        // Exact arccos inversion for π/5, 2π/5, π/12, 5π/12 (and their negations)
        REQUIRE(scalarArccos(COS_PI_OVER_5, stack, pool) == PI_OVER_5);
        REQUIRE(scalarArccos(COS_TWO_PI_OVER_5, stack, pool) == TWO_PI_OVER_5);
        REQUIRE(scalarArccos(COS_PI_OVER_12, stack, pool) == PI_OVER_12);
        REQUIRE(scalarArccos(COS_FIVE_PI_OVER_12, stack, pool) == FIVE_PI_OVER_12);
        REQUIRE(scalarArccos(NEG_COS_PI_OVER_5, stack, pool) == scalarSub(PI, PI_OVER_5, stack, pool));
        REQUIRE(scalarArccos(NEG_COS_TWO_PI_OVER_5, stack, pool) == scalarSub(PI, TWO_PI_OVER_5, stack, pool));
        REQUIRE(scalarArccos(NEG_COS_PI_OVER_12, stack, pool) == scalarSub(PI, PI_OVER_12, stack, pool));
        REQUIRE(scalarArccos(NEG_COS_FIVE_PI_OVER_12, stack, pool) == scalarSub(PI, FIVE_PI_OVER_12, stack, pool));

        // Printer smoke tests
        std::string out;
        appendStringTypeset(out, scalarCos(x, stack, pool));
        REQUIRE(out == "cos(x)");
        out.clear();
        appendStringTypeset(out, scalarArccos(x, stack, pool));
        REQUIRE(out == "arccos(x)");
        out.clear();
        appendStringTypeset(out, scalarArctan(x, stack, pool));
        REQUIRE(out == "arctan(x)");
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE("Trigonometry - Pre-Memoised Static Compound Nodes") {
    {
        NodePool pool;
        NodeStack stack;
        const uint32_t initial_nodes = pool.num_nodes;

        const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
        const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
        const Metadata& _3 = Integer::getStaticMemoisedPositive(3);
        const Metadata& _4 = Integer::getStaticMemoisedPositive(4);
        const Metadata& _5 = Integer::getStaticMemoisedPositive(5);
        const Metadata& _6 = Integer::getStaticMemoisedPositive(6);
        const Metadata& _12 = Integer::getStaticMemoisedPositive(12);

        // Dynamic construction must hit the pre-built static NodeSet tables with zero new nodes
        REQUIRE(&scalarDiv(PI, _2, stack, pool) == &PI_OVER_2.metadata);
        REQUIRE(&scalarNeg(PI_OVER_2, stack, pool) == &NEG_PI_OVER_2.metadata);
        REQUIRE(&scalarDiv(PI, _3, stack, pool) == &PI_OVER_3.metadata);
        REQUIRE(&scalarDiv(PI, _4, stack, pool) == &PI_OVER_4.metadata);
        REQUIRE(&scalarDiv(PI, _5, stack, pool) == &PI_OVER_5.metadata);
        REQUIRE(&scalarDiv(PI, _6, stack, pool) == &PI_OVER_6.metadata);
        REQUIRE(&scalarDiv(PI, _12, stack, pool) == &PI_OVER_12.metadata);

        REQUIRE(&scalarSqrt(Rational::getStaticMemoisedPositive(1, 2), stack, pool) == &SQRT_1_2.metadata);
        REQUIRE(&scalarSqrt(Rational::getStaticMemoisedPositive(3, 4), stack, pool) == &SQRT_3_4.metadata);
        REQUIRE(&scalarSqrt(_3, stack, pool) == &SQRT_3.metadata);
        REQUIRE(&scalarSqrt(Rational::getStaticMemoisedPositive(1, 3), stack, pool) == &SQRT_1_3.metadata);

        REQUIRE(&scalarCos(PI_OVER_4, stack, pool) == &SQRT_1_2.metadata);
        REQUIRE(&scalarCos(PI_OVER_5, stack, pool) == &COS_PI_OVER_5.metadata);
        REQUIRE(&scalarCos(TWO_PI_OVER_5, stack, pool) == &COS_TWO_PI_OVER_5.metadata);
        REQUIRE(&scalarCos(PI_OVER_6, stack, pool) == &SQRT_3_4.metadata);
        REQUIRE(&scalarCos(PI_OVER_12, stack, pool) == &COS_PI_OVER_12.metadata);
        REQUIRE(&scalarCos(FIVE_PI_OVER_12, stack, pool) == &COS_FIVE_PI_OVER_12.metadata);

        // Exact dynamic sums match the pre-memoised cosine nodes
        REQUIRE(&scalarAdd(Rational::getStaticMemoisedPositive(1, 4), SQRT_5_16, stack, pool) == &COS_PI_OVER_5.metadata);
        REQUIRE(&scalarSub(SQRT_3_8, SQRT_1_8, stack, pool) == &COS_FIVE_PI_OVER_12.metadata);
        REQUIRE(&scalarNeg(COS_PI_OVER_12, stack, pool) == &NEG_COS_PI_OVER_12.metadata);
        REQUIRE(&scalarArccos(COS_PI_OVER_12, stack, pool) == &PI_OVER_12.metadata);
        REQUIRE(&scalarArctan(SQRT_3, stack, pool) == &PI_OVER_3.metadata);
        REQUIRE(&scalarArctan(SQRT_1_3, stack, pool) == &PI_OVER_6.metadata);
        REQUIRE(&scalarArctan(_1, stack, pool) == &PI_OVER_4.metadata);

        // Zero dynamic nodes should have been allocated in the pool!
        REQUIRE(pool.num_nodes == initial_nodes);
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE("Trigonometry - Floating Point Evaluation and Sign Symmetry") {
    {
        NodePool pool;
        NodeStack stack;

        const Metadata& f05 = Float::memoiseFloat(0.5, pool);
        const Metadata& fn05 = Float::memoiseFloat(-0.5, pool);
        const Metadata& f2 = Float::memoiseFloat(2.0, pool);
        const Metadata& x = Symbol::createSymbol("x", pool);

        auto floatVal = [](const Metadata& n) -> double {
            REQUIRE(n.type == TypeFloat);
            return FloatNode::downcast(n).payload;
        };

        REQUIRE(floatVal(scalarCos(f05, stack, pool)) == Catch::Approx(std::cos(0.5)));
        REQUIRE(floatVal(scalarSin(f05, stack, pool)) == Catch::Approx(std::sin(0.5)));
        REQUIRE(floatVal(scalarTan(f05, stack, pool)) == Catch::Approx(std::tan(0.5)));
        REQUIRE(floatVal(scalarSec(f05, stack, pool)) == Catch::Approx(1.0 / std::cos(0.5)));
        REQUIRE(floatVal(scalarCsc(f05, stack, pool)) == Catch::Approx(1.0 / std::sin(0.5)));
        REQUIRE(floatVal(scalarCot(f05, stack, pool)) == Catch::Approx(1.0 / std::tan(0.5)));

        REQUIRE(floatVal(scalarArccos(f05, stack, pool)) == Catch::Approx(std::acos(0.5)));
        REQUIRE(floatVal(scalarArcsin(f05, stack, pool)) == Catch::Approx(std::asin(0.5)));
        REQUIRE(floatVal(scalarArctan(f05, stack, pool)) == Catch::Approx(std::atan(0.5)));
        REQUIRE(floatVal(scalarArccot(f05, stack, pool)) == Catch::Approx(1.5707963267948966 - std::atan(0.5)));
        REQUIRE(floatVal(scalarArcsec(f2, stack, pool)) == Catch::Approx(std::acos(0.5)));
        REQUIRE(floatVal(scalarArccsc(f2, stack, pool)) == Catch::Approx(std::asin(0.5)));

        // Even/odd sign canonicalisation with negative float coefficients
        // (Floats are not pointer-deduplicated, so compare printed canonical form.)
        std::string s_neg, s_pos;
        appendStringTypeset(s_neg, scalarCos(scalarMul(fn05, x, stack, pool), stack, pool));
        appendStringTypeset(s_pos, scalarCos(scalarMul(f05, x, stack, pool), stack, pool));
        REQUIRE(s_neg == s_pos);

        s_neg.clear();
        s_pos.clear();
        appendStringTypeset(s_neg, scalarSin(scalarMul(fn05, x, stack, pool), stack, pool));
        appendStringTypeset(s_pos, scalarNeg(scalarSin(scalarMul(f05, x, stack, pool), stack, pool), stack, pool));
        REQUIRE(s_neg == s_pos);
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}
