#include <catch2/catch_test_macros.hpp>

#include "ki_cas_big_num_wrapper.h"
#include "ki_cas_node_floats.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_nary.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_rationals.h"
#include "ki_cas_node_symbol.h"
#include "ki_cas_printer.h"
#include "ki_cas_scalar_algebra.h"

#include <cmath>
#include <initializer_list>
#include <limits>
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

TEST_CASE("Scalar Algebra - MUL") {
    NodePool pool;
    NodeStack stack;

    const Metadata& _0 = Integer::getStaticMemoisedPositive(0);
    const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
    const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
    const Metadata& _3 = Integer::getStaticMemoisedPositive(3);
    const Metadata& _4 = Integer::getStaticMemoisedPositive(4);
    const Metadata& x = Symbol::createSymbol("x", pool);
    const Metadata& y = Symbol::createSymbol("y", pool);

    REQUIRE(scalarMul(_1, _2, stack, pool) == _2);
    REQUIRE(mulAll(stack, pool, {&_2, &_1, &_1}) == _2);
    REQUIRE(scalarMul(_2, _0, stack, pool) == _0);
    REQUIRE(scalarMul(x, _0, stack, pool) == _0);
    REQUIRE(scalarMul(x, _1, stack, pool) == x);
    REQUIRE(mulAll(stack, pool, {}) == _1);
    REQUIRE(mulAll(stack, pool, {&x}) == x);

    // Collecting like bases
    REQUIRE(scalarMul(x, x, stack, pool) == scalarPow(x, _2, stack, pool));
    REQUIRE(mulAll(stack, pool, {&x, &x, &x}) == scalarPow(x, _3, stack, pool));
    REQUIRE(scalarMul(x, scalarMul(x, x, stack, pool), stack, pool) == scalarPow(x, _3, stack, pool));
    REQUIRE(scalarMul(scalarMul(x, x, stack, pool), scalarMul(x, x, stack, pool), stack, pool) ==
            scalarPow(x, _4, stack, pool));

    // Commutativity and numeric folding
    REQUIRE(scalarMul(x, y, stack, pool) == scalarMul(y, x, stack, pool));
    REQUIRE(mulAll(stack, pool, {&_2, &x, &_3, &y}) ==
            mulAll(stack, pool, {&Integer::getStaticMemoisedPositive(6).metadata, &x, &y}));

    // Base exponent cancellation: 2^x * 2^(1 - x) == 2
    const Metadata& p1 = scalarPow(_2, x, stack, pool);
    const Metadata& p2 = scalarPow(_2, scalarSub(_1, x, stack, pool), stack, pool);
    REQUIRE(scalarMul(p1, p2, stack, pool) == _2);

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE("Scalar Algebra - ADD and Distribution") {
    NodePool pool;
    NodeStack stack;

    const Metadata& _0 = Integer::getStaticMemoisedPositive(0);
    const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
    const Metadata& _N1 = Integer::getStaticMemoisedNegative(1);
    const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
    const Metadata& _3 = Integer::getStaticMemoisedPositive(3);
    const Metadata& x = Symbol::createSymbol("x", pool);
    const Metadata& y = Symbol::createSymbol("y", pool);
    const Metadata& z = Symbol::createSymbol("z", pool);

    REQUIRE(scalarAdd(_1, _1, stack, pool) == _2);
    REQUIRE(addAll(stack, pool, {&_1, &_1, &_1}) == _3);
    REQUIRE(scalarAdd(_1, _N1, stack, pool) == _0);
    REQUIRE(scalarAdd(x, _0, stack, pool) == x);
    REQUIRE(addAll(stack, pool, {&_1, &x, &_N1}) == x);
    REQUIRE(addAll(stack, pool, {}) == _0);
    REQUIRE(addAll(stack, pool, {&x}) == x);

    // Like terms
    REQUIRE(scalarAdd(x, x, stack, pool) == scalarMul(_2, x, stack, pool));
    REQUIRE(addAll(stack, pool, {&x, &x, &x}) == scalarMul(_3, x, stack, pool));
    REQUIRE(scalarAdd(x, scalarAdd(x, x, stack, pool), stack, pool) == scalarMul(_3, x, stack, pool));
    REQUIRE(scalarSub(x, x, stack, pool) == _0);

    const Metadata& xy = scalarMul(x, y, stack, pool);
    REQUIRE(scalarAdd(xy, xy, stack, pool) == scalarMul(_2, xy, stack, pool));

    // Rational coefficients: (1/2)x + (1/3)x == (5/6)x
    const Metadata& half_x = scalarMul(Rational::getStaticMemoisedPositive(1, 2), x, stack, pool);
    const Metadata& third_x = scalarMul(Rational::getStaticMemoisedPositive(1, 3), x, stack, pool);
    const Metadata& five_sixth_x = scalarMul(Rational::getStaticMemoisedPositive(5, 6), x, stack, pool);
    REQUIRE(scalarAdd(half_x, third_x, stack, pool) == five_sixth_x);

    // Distribution: 2*(x + y) == 2x + 2y
    REQUIRE(scalarAdd(scalarMul(_2, x, stack, pool), scalarMul(_2, y, stack, pool), stack, pool) ==
            scalarMul(_2, scalarAdd(x, y, stack, pool), stack, pool));

    // (x + y)^2 == x^2 + 2xy + y^2
    const Metadata& x2 = scalarPow(x, _2, stack, pool);
    const Metadata& y2 = scalarPow(y, _2, stack, pool);
    const Metadata& z2 = scalarPow(z, _2, stack, pool);
    const Metadata& xpy = scalarAdd(x, y, stack, pool);
    REQUIRE(addAll(stack, pool, {&x2, &mulAll(stack, pool, {&_2, &x, &y}), &y2}) ==
            scalarMul(xpy, xpy, stack, pool));
    REQUIRE(scalarPow(xpy, _2, stack, pool) == scalarMul(xpy, xpy, stack, pool));

    // (x + z)(x + y) == x^2 + xy + xz + yz
    REQUIRE(addAll(stack, pool, {
                &x2, &scalarMul(x, y, stack, pool), &scalarMul(x, z, stack, pool), &scalarMul(y, z, stack, pool)
            }) ==
            scalarMul(scalarAdd(x, z, stack, pool), scalarAdd(x, y, stack, pool), stack, pool));

    // (x + y + z)^2
    const Metadata& xpypz = addAll(stack, pool, {&x, &y, &z});
    REQUIRE(addAll(stack, pool, {
                &x2, &y2, &z2,
                &mulAll(stack, pool, {&_2, &x, &y}),
                &mulAll(stack, pool, {&_2, &x, &z}),
                &mulAll(stack, pool, {&_2, &y, &z}),
            }) ==
            scalarMul(xpypz, xpypz, stack, pool));

    // (x + y)(x + z)(y + z)
    REQUIRE(addAll(stack, pool, {
                &scalarMul(x2, y, stack, pool), &scalarMul(x2, z, stack, pool),
                &scalarMul(x, y2, stack, pool), &scalarMul(x, z2, stack, pool),
                &scalarMul(y2, z, stack, pool), &scalarMul(y, z2, stack, pool),
                &mulAll(stack, pool, {&_2, &x, &y, &z}),
            }) ==
            mulAll(stack, pool, {
                &scalarAdd(x, y, stack, pool),
                &scalarAdd(x, z, stack, pool),
                &scalarAdd(y, z, stack, pool),
            }));

    // Difference of squares: (x + 1)(x - 1) == x^2 - 1
    REQUIRE(scalarSub(x2, _1, stack, pool) ==
            scalarMul(scalarAdd(x, _1, stack, pool), scalarSub(x, _1, stack, pool), stack, pool));

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE("Scalar Algebra - Binomial & Trinomial Expansion") {
    NodePool pool;
    NodeStack stack;

    const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
    const Metadata& _3 = Integer::getStaticMemoisedPositive(3);
    const Metadata& _4 = Integer::getStaticMemoisedPositive(4);
    const Metadata& _6 = Integer::getStaticMemoisedPositive(6);
    const Metadata& _9 = Integer::getStaticMemoisedPositive(9);
    const Metadata& _12 = Integer::getStaticMemoisedPositive(12);
    const Metadata& a = Symbol::createSymbol("a", pool);
    const Metadata& b = Symbol::createSymbol("b", pool);
    const Metadata& c = Symbol::createSymbol("c", pool);

    // (2a + 3b)^2 == 4a^2 + 12ab + 9b^2
    REQUIRE(addAll(stack, pool, {
                &scalarMul(_4, scalarPow(a, _2, stack, pool), stack, pool),
                &mulAll(stack, pool, {&_12, &a, &b}),
                &scalarMul(_9, scalarPow(b, _2, stack, pool), stack, pool),
            }) ==
            scalarPow(scalarAdd(scalarMul(_2, a, stack, pool), scalarMul(_3, b, stack, pool), stack, pool), _2, stack, pool));

    // (a + b + c)^3
    REQUIRE(addAll(stack, pool, {
                &scalarPow(a, _3, stack, pool), &scalarPow(b, _3, stack, pool), &scalarPow(c, _3, stack, pool),
                &mulAll(stack, pool, {&_3, &scalarPow(a, _2, stack, pool), &b}),
                &mulAll(stack, pool, {&_3, &scalarPow(a, _2, stack, pool), &c}),
                &mulAll(stack, pool, {&_3, &a, &scalarPow(b, _2, stack, pool)}),
                &mulAll(stack, pool, {&_3, &a, &scalarPow(c, _2, stack, pool)}),
                &mulAll(stack, pool, {&_3, &scalarPow(b, _2, stack, pool), &c}),
                &mulAll(stack, pool, {&_3, &b, &scalarPow(c, _2, stack, pool)}),
                &mulAll(stack, pool, {&_6, &a, &b, &c}),
            }) ==
            scalarPow(addAll(stack, pool, {&a, &b, &c}), _3, stack, pool));

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE("Scalar Algebra - Fractions, Division, and Cross-Multiplication") {
    NodePool pool;
    NodeStack stack;

    const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
    const Metadata& _N1 = Integer::getStaticMemoisedNegative(1);
    const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
    const Metadata& _N2 = Integer::getStaticMemoisedNegative(2);
    const Metadata& _3 = Integer::getStaticMemoisedPositive(3);
    const Metadata& _4 = Integer::getStaticMemoisedPositive(4);
    const Metadata& a = Symbol::createSymbol("a", pool);
    const Metadata& b = Symbol::createSymbol("b", pool);
    const Metadata& c = Symbol::createSymbol("c", pool);
    const Metadata& d = Symbol::createSymbol("d", pool);
    const Metadata& x = Symbol::createSymbol("x", pool);
    const Metadata& y = Symbol::createSymbol("y", pool);
    const Metadata& z = Symbol::createSymbol("z", pool);

    // Cross-multiplication: a/c + b/d == (ad + bc)/(cd)
    REQUIRE(scalarAdd(scalarDiv(a, c, stack, pool), scalarDiv(b, d, stack, pool), stack, pool) ==
            scalarDiv(scalarAdd(scalarMul(a, d, stack, pool), scalarMul(b, c, stack, pool), stack, pool),
                      scalarMul(c, d, stack, pool), stack, pool));

    // Shared denominator: a/c + b/c == (a + b)/c
    REQUIRE(scalarAdd(scalarDiv(a, c, stack, pool), scalarDiv(b, c, stack, pool), stack, pool) ==
            scalarDiv(scalarAdd(a, b, stack, pool), c, stack, pool));

    // Nested fractions: (a/b) / (c/d) == (ad)/(bc)
    REQUIRE(scalarDiv(scalarDiv(a, b, stack, pool), scalarDiv(c, d, stack, pool), stack, pool) ==
            scalarDiv(scalarMul(a, d, stack, pool), scalarMul(b, c, stack, pool), stack, pool));

    // Sign & numeric scaling canonicalisation
    REQUIRE(scalarDiv(_1, scalarNeg(x, stack, pool), stack, pool) == scalarDiv(_N1, x, stack, pool));
    REQUIRE(scalarDiv(_2, scalarMul(_4, x, stack, pool), stack, pool) ==
            scalarDiv(Rational::getStaticMemoisedPositive(1, 2), x, stack, pool));

    // Monomial cancellation
    REQUIRE(scalarDiv(x, x, stack, pool) == _1);
    REQUIRE(scalarDiv(scalarPow(x, _2, stack, pool), x, stack, pool) == x);
    REQUIRE(scalarDiv(scalarMul(x, y, stack, pool), scalarMul(x, z, stack, pool), stack, pool) ==
            scalarDiv(y, z, stack, pool));
    REQUIRE(scalarDiv(x, scalarPow(x, _3, stack, pool), stack, pool) ==
            scalarReciprocal(scalarPow(x, _2, stack, pool), stack, pool));

    // Denominator FOIL: (x + 1)^(-1) * (x - 1)^(-1) == 1 / (x^2 - 1)
    const Metadata& x2 = scalarPow(x, _2, stack, pool);
    REQUIRE(scalarReciprocal(scalarSub(x2, _1, stack, pool), stack, pool) ==
            scalarMul(scalarReciprocal(scalarAdd(x, _1, stack, pool), stack, pool),
                      scalarReciprocal(scalarSub(x, _1, stack, pool), stack, pool), stack, pool));

    // (x + 1)^(-2) == 1 / (x^2 + 2x + 1)
    REQUIRE(scalarReciprocal(addAll(stack, pool, {&x2, &scalarMul(_2, x, stack, pool), &_1}), stack, pool) ==
            scalarPow(scalarAdd(x, _1, stack, pool), _N2, stack, pool));

    // Printing a symbolic fraction
    std::string frac_str;
    appendStringTypeset(frac_str, scalarDiv(a, b, stack, pool));
    REQUIRE(frac_str == "⁜frac⏴a⏵⏴b⏵");

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE("Scalar Algebra - Exact Roots, Irrational Folding, and Power Product Law") {
    {
        NodePool pool;
        NodeStack stack;

        const Metadata& _0 = Integer::getStaticMemoisedPositive(0);
        const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
        const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
        const Metadata& _4 = Integer::getStaticMemoisedPositive(4);
        const Metadata& _8 = Integer::getStaticMemoisedPositive(8);
        const Metadata& _9 = Integer::getStaticMemoisedPositive(9);
        const Metadata& _27 = Integer::getStaticMemoisedPositive(27);
        const Metadata& _72 = Integer::getStaticMemoisedPositive(72);
        const Metadata& half = Rational::getStaticMemoisedPositive(1, 2);
        const Metadata& third = Rational::getStaticMemoisedPositive(1, 3);
        const Metadata& quarter = Rational::getStaticMemoisedPositive(1, 4);
        const Metadata& sixth = Rational::getStaticMemoisedPositive(1, 6);
        const Metadata& x = Symbol::createSymbol("x", pool);
        const Metadata& y = Symbol::createSymbol("y", pool);

        // Exact roots
        REQUIRE(scalarSqrt(_4, stack, pool) == _2);
        REQUIRE(scalarSqrt(Rational::getStaticMemoisedPositive(4, 9), stack, pool) ==
                Rational::getStaticMemoisedPositive(2, 3));
        REQUIRE(scalarPow(_27, Rational::getStaticMemoisedPositive(2, 3), stack, pool) == _9);
        REQUIRE(scalarPow(_8, Rational::getStaticMemoisedNegative(1, 3), stack, pool) == half);

        // Root degree reduction via factorU64
        REQUIRE(scalarPow(_4, quarter, stack, pool) == scalarSqrt(_2, stack, pool));
        REQUIRE(scalarPow(_8, sixth, stack, pool) == scalarSqrt(_2, stack, pool));

        // Irrational folding: √2 * √2 == 2, 2^(1/2) * 3^(1/3) == 72^(1/6), √2 + √2 == √8, √2 + √2 + √8 == √32
        const Metadata& sqrt2 = scalarSqrt(_2, stack, pool);
        const Metadata& sqrt8 = scalarSqrt(_8, stack, pool);
        const Metadata& sqrt32 = scalarSqrt(Integer::getStaticMemoisedPositive(32), stack, pool);
        REQUIRE(scalarMul(sqrt2, sqrt2, stack, pool) == _2);
        REQUIRE(scalarMul(sqrt2, scalarPow(Integer::getStaticMemoisedPositive(3), third, stack, pool), stack, pool) ==
                scalarPow(_72, sixth, stack, pool));
        REQUIRE(scalarAdd(sqrt2, sqrt2, stack, pool) == sqrt8);
        REQUIRE(addAll(stack, pool, {&sqrt2, &sqrt2, &sqrt8}) == sqrt32);
        REQUIRE(scalarSub(sqrt8, scalarMul(_2, sqrt2, stack, pool), stack, pool) == _0);

        // Odd roots of negative numbers and large integer powers
        const Metadata& _N8 = Integer::getStaticMemoisedNegative(8);
        const Metadata& _N27 = Integer::getStaticMemoisedNegative(27);
        REQUIRE(scalarPow(_N8, third, stack, pool) == Integer::getStaticMemoisedNegative(2));
        REQUIRE(scalarPow(_N27, Rational::getStaticMemoisedPositive(2, 3), stack, pool) == _9);
        REQUIRE(scalarPow(_N8, Rational::getStaticMemoisedNegative(1, 3), stack, pool) ==
                Rational::getStaticMemoisedNegative(1, 2));
        const Metadata& pow2_65 = scalarPow(_2, Integer::getStaticMemoisedPositive(65), stack, pool);
        REQUIRE(pow2_65.type == TypeIntBig);

        // Product law for numbers: a^(m + n) = a^m * a^n
        REQUIRE(scalarPow(_2, scalarAdd(_1, x, stack, pool), stack, pool) ==
                scalarMul(_2, scalarPow(_2, x, stack, pool), stack, pool));
        REQUIRE(scalarPow(_2, scalarAdd(x, _2, stack, pool), stack, pool) ==
                scalarMul(_4, scalarPow(_2, x, stack, pool), stack, pool));
        REQUIRE(scalarPow(_2, addAll(stack, pool, {&x, &_2, &y}), stack, pool) ==
                scalarMul(_4, scalarPow(_2, scalarAdd(x, y, stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarPow(_4, scalarAdd(half, x, stack, pool), stack, pool) ==
                scalarMul(_2, scalarPow(_4, x, stack, pool), stack, pool));
    }

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE("Polynomial Factorisation - Fraction Reduction (FLINT)") {
    NodePool pool;
    NodeStack stack;

    const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
    const Metadata& _N1 = Integer::getStaticMemoisedNegative(1);
    const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
    const Metadata& half = Rational::getStaticMemoisedPositive(1, 2);
    const Metadata& x = Symbol::createSymbol("x", pool);
    const Metadata& y = Symbol::createSymbol("y", pool);

    // (1 + π) / (1 + π) == 1
    REQUIRE(scalarDiv(scalarAdd(_1, PI, stack, pool), scalarAdd(_1, PI, stack, pool), stack, pool) == _1);

    // 1/(1 + π) + π/(1 + π) == 1
    REQUIRE(scalarAdd(scalarDiv(_1, scalarAdd(_1, PI, stack, pool), stack, pool),
                      scalarDiv(PI, scalarAdd(_1, PI, stack, pool), stack, pool), stack, pool) == _1);

    // (2 + 2π) / (1 + π) == 2
    REQUIRE(scalarDiv(scalarAdd(_2, scalarMul(_2, PI, stack, pool), stack, pool),
                      scalarAdd(_1, PI, stack, pool), stack, pool) == _2);

    // (1 + π) / (1 + π)^2 == 1 / (1 + π)
    const Metadata& one_plus_pi = scalarAdd(_1, PI, stack, pool);
    REQUIRE(scalarDiv(one_plus_pi, scalarPow(one_plus_pi, _2, stack, pool), stack, pool) ==
            scalarReciprocal(one_plus_pi, stack, pool));

    // (π + 1) / (π^2 - 1) == 1 / (π - 1)
    const Metadata& pi2_m1 = scalarSub(scalarPow(PI, _2, stack, pool), _1, stack, pool);
    REQUIRE(scalarDiv(one_plus_pi, pi2_m1, stack, pool) ==
            scalarReciprocal(scalarSub(PI, _1, stack, pool), stack, pool));

    // 1/(π - 1) - 1/(π^2 - 1) == π / (π^2 - 1)
    REQUIRE(scalarSub(scalarReciprocal(scalarSub(PI, _1, stack, pool), stack, pool),
                      scalarReciprocal(pi2_m1, stack, pool), stack, pool) ==
            scalarDiv(PI, pi2_m1, stack, pool));

    // 1 / (-1 - π) == -1 / (1 + π)
    REQUIRE(scalarDiv(_1, scalarSub(_N1, PI, stack, pool), stack, pool) ==
            scalarDiv(_N1, one_plus_pi, stack, pool));

    // (2x + 2y)^(-1) == (1/2) * (x + y)^(-1)
    REQUIRE(scalarReciprocal(scalarAdd(scalarMul(_2, x, stack, pool), scalarMul(_2, y, stack, pool), stack, pool), stack, pool) ==
            scalarMul(half, scalarReciprocal(scalarAdd(x, y, stack, pool), stack, pool), stack, pool));

    // (x^2 + x√(x^2 - 1)) / (x + √(x^2 - 1)) == x
    const Metadata& s = scalarSqrt(scalarSub(scalarPow(x, _2, stack, pool), _1, stack, pool), stack, pool);
    REQUIRE(scalarDiv(scalarAdd(scalarPow(x, _2, stack, pool), scalarMul(x, s, stack, pool), stack, pool),
                      scalarAdd(x, s, stack, pool), stack, pool) == x);

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE("Polynomial Factorisation - Exact Polynomial Roots (FLINT)") {
    NodePool pool;
    NodeStack stack;

    const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
    const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
    const Metadata& _3 = Integer::getStaticMemoisedPositive(3);
    const Metadata& _N2 = Integer::getStaticMemoisedNegative(2);
    const Metadata& third = Rational::getStaticMemoisedPositive(1, 3);
    const Metadata& neg_half = Rational::getStaticMemoisedNegative(1, 2);
    const Metadata& x = Symbol::createSymbol("x", pool);
    const Metadata& y = Symbol::createSymbol("y", pool);
    const Metadata& a = Symbol::createSymbol("a", pool);

    // √(x^2 + 2xy + y^2) == x + y
    const Metadata& xpy = scalarAdd(x, y, stack, pool);
    REQUIRE(scalarSqrt(scalarPow(xpy, _2, stack, pool), stack, pool) == xpy);
    REQUIRE(scalarPow(scalarPow(xpy, _2, stack, pool), neg_half, stack, pool) ==
            scalarReciprocal(xpy, stack, pool));

    // (x^3 + 3x^2y + 3xy^2 + y^3)^(1/3) == x + y
    REQUIRE(scalarPow(scalarPow(xpy, _3, stack, pool), third, stack, pool) == xpy);

    // Negative exponents: √(1 + 2x^-1 + x^-2) == 1 + x^-1, √(x^2 + 2 + x^-2) == x + x^-1
    const Metadata& one_plus_invx = scalarAdd(_1, scalarReciprocal(x, stack, pool), stack, pool);
    REQUIRE(scalarSqrt(scalarPow(one_plus_invx, _2, stack, pool), stack, pool) == one_plus_invx);
    const Metadata& x_plus_invx = scalarAdd(x, scalarReciprocal(x, stack, pool), stack, pool);
    REQUIRE(scalarSqrt(addAll(stack, pool, {&scalarPow(x, _2, stack, pool), &_2, &scalarPow(x, _N2, stack, pool)}), stack, pool) ==
            x_plus_invx);

    // Multiplied exponents: √(1 + 2x^a + x^(2a)) == 1 + x^a
    const Metadata& xa = scalarPow(x, a, stack, pool);
    REQUIRE(scalarSqrt(addAll(stack, pool, {&_1, &scalarMul(_2, xa, stack, pool), &scalarPow(x, scalarMul(_2, a, stack, pool), stack, pool)}), stack, pool) ==
            scalarAdd(_1, xa, stack, pool));

    // Rational exponents: √(1 + 2√x + x) == 1 + √x, √(x + y + 2√(xy)) == √x + √y
    const Metadata& sqx = scalarSqrt(x, stack, pool);
    const Metadata& sqy = scalarSqrt(y, stack, pool);
    REQUIRE(scalarSqrt(addAll(stack, pool, {&_1, &scalarMul(_2, sqx, stack, pool), &x}), stack, pool) ==
            scalarAdd(_1, sqx, stack, pool));
    REQUIRE(scalarSqrt(addAll(stack, pool, {&x, &y, &scalarMul(_2, scalarSqrt(scalarMul(x, y, stack, pool), stack, pool), stack, pool)}), stack, pool) ==
            scalarAdd(sqx, sqy, stack, pool));

    // Nested radical substitution: √(2 + x + 2√(x + 1)) == 1 + √(x + 1)
    const Metadata& sq_xp1 = scalarSqrt(scalarAdd(_1, x, stack, pool), stack, pool);
    REQUIRE(scalarSqrt(addAll(stack, pool, {&_2, &x, &scalarMul(_2, sq_xp1, stack, pool)}), stack, pool) ==
            scalarAdd(_1, sq_xp1, stack, pool));

    // Even root of negative-semidefinite polynomial stays unevaluated (no (-1)^(1/2))
    const Metadata& neg_sq = scalarNeg(scalarPow(scalarAdd(x, _1, stack, pool), _2, stack, pool), stack, pool);
    REQUIRE(scalarSqrt(neg_sq, stack, pool).type == TypeScalarPower);

    // KNOWN SOUNDNESS LIMITATION (principal even roots):
    // Currently `attemptPolynomialRoot` and `scalarPow` use branch-free algebraic simplification
    // (`sqrt(P^2) -> P` rather than `|P|`). For `(x - y)^2 == (y - x)^2`, FLINT picks the sign
    // whose leading term is positive in `ORD_LEX` (which depends on variable index order), and
    // for `x < 1`, `sqrt((x - 1)^2) == 1 - x != x - 1`.
    // Uncomment once principal-branch even roots (`|P|`) are implemented:
    //
    // const Metadata& xm1 = scalarSub(x, _1, stack, pool);
    // const Metadata& onemx = scalarSub(_1, x, stack, pool);
    // REQUIRE(scalarSqrt(scalarPow(xm1, _2, stack, pool), stack, pool) != xm1);
    // REQUIRE(scalarSqrt(scalarPow(onemx, _2, stack, pool), stack, pool) ==
    //         scalarSqrt(scalarPow(xm1, _2, stack, pool), stack, pool));  // both should be |x - 1|
    // REQUIRE(scalarSqrt(scalarPow(x, _2, stack, pool), stack, pool) != x);  // should be |x|

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE("Scalar Algebra - Floating-Point Folding") {
    NodePool pool;
    NodeStack stack;

    const Metadata& _0 = Integer::getStaticMemoisedPositive(0);
    const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
    const Metadata& half = Rational::getStaticMemoisedPositive(1, 2);
    const Metadata& x = Symbol::createSymbol("x", pool);
    const Metadata& f1_5 = Float::memoiseFloat(static_cast<FloatingPoint>(1.5), pool);
    const Metadata& f2_5 = Float::memoiseFloat(static_cast<FloatingPoint>(2.5), pool);
    const Metadata& f2_0 = Float::memoiseFloat(static_cast<FloatingPoint>(2.0), pool);
    const Metadata& f4_0 = Float::memoiseFloat(static_cast<FloatingPoint>(4.0), pool);
    const Metadata& finf = Float::memoiseFloat(std::numeric_limits<FloatingPoint>::infinity(), pool);

    // Numeric folding: Float absorbs Int / Rat and stays sticky at 0.0
    const Metadata& sum1 = scalarAdd(f1_5, half, stack, pool);
    REQUIRE(sum1.type == TypeFloat);
    REQUIRE(FloatNode::downcast(sum1).payload == static_cast<FloatingPoint>(2.0));

    const Metadata& diff0 = scalarSub(f1_5, f1_5, stack, pool);
    REQUIRE(diff0.type == TypeFloat);
    REQUIRE(FloatNode::downcast(diff0).payload == static_cast<FloatingPoint>(0.0));

    // Zero * finite Float -> exact Zero; Zero * Inf -> Float(NaN)
    REQUIRE(scalarMul(_0, f2_5, stack, pool) == _0);
    REQUIRE(scalarMul(f2_5, _0, stack, pool) == _0);
    const Metadata& z_inf = scalarMul(_0, finf, stack, pool);
    REQUIRE(z_inf.type == TypeFloat);
    REQUIRE(std::isnan(FloatNode::downcast(z_inf).payload));

    // Like-term collection with floating-point coefficients
    const Metadata& t1 = scalarMul(f2_5, x, stack, pool);
    const Metadata& t2 = scalarMul(f1_5, x, stack, pool);
    const Metadata& tsum = scalarAdd(t1, t2, stack, pool);
    REQUIRE(tsum.type == TypeScalarMul);
    REQUIRE(NaryNode::downcast(tsum).front().type == TypeFloat);
    REQUIRE(FloatNode::downcast(NaryNode::downcast(tsum).front()).payload == static_cast<FloatingPoint>(4.0));

    // Sticky float zero when float-coefficient terms cancel: 1.5x - 1.5x -> 0.0
    const Metadata& tcancel = scalarSub(t2, t2, stack, pool);
    REQUIRE(tcancel.type == TypeFloat);
    REQUIRE(FloatNode::downcast(tcancel).payload == static_cast<FloatingPoint>(0.0));

    // Division by float: x / 2.0 -> 0.5 * x
    const Metadata& div_f = scalarDiv(x, f2_0, stack, pool);
    REQUIRE(div_f.type == TypeScalarMul);
    REQUIRE(NaryNode::downcast(div_f).front().type == TypeFloat);
    REQUIRE(FloatNode::downcast(NaryNode::downcast(div_f).front()).payload == static_cast<FloatingPoint>(0.5));

    // Powers with float base or exponent: 2.5^2 -> 6.25, 4.0^(1/2) -> 2.0
    const Metadata& p1 = scalarPow(f2_5, _2, stack, pool);
    REQUIRE(p1.type == TypeFloat);
    REQUIRE(FloatNode::downcast(p1).payload == static_cast<FloatingPoint>(6.25));

    const Metadata& p2 = scalarPow(f4_0, half, stack, pool);
    REQUIRE(p2.type == TypeFloat);
    REQUIRE(FloatNode::downcast(p2).payload == static_cast<FloatingPoint>(2.0));

    // Fractions & roots containing floats safely bypass FLINT polynomial factoring over Q
    const Metadata& float_sum = scalarAdd(scalarMul(f1_5, x, stack, pool), f2_5, stack, pool);
    const Metadata& xp1 = scalarAdd(x, Integer::getStaticMemoisedPositive(1), stack, pool);
    REQUIRE(scalarDiv(float_sum, xp1, stack, pool).type == TypeScalarFrac);
    REQUIRE(scalarSqrt(scalarAdd(scalarPow(x, _2, stack, pool), float_sum, stack, pool), stack, pool).type == TypeScalarPower);

    // Denominator sign normalisation ignores float constant terms: 1 / (2.0 - x) normalises -x to +x
    const Metadata& two_minus_x = scalarSub(f2_0, x, stack, pool);
    const Metadata& inv_tmx = scalarReciprocal(two_minus_x, stack, pool);
    REQUIRE(inv_tmx.type == TypeScalarFrac);
    REQUIRE(BinaryNode::downcast(inv_tmx).lhs == &Integer::getStaticMemoisedNegative(1).metadata);

    // Negative BigInt exponent on symbolic base hoists into a cancelling fraction: x^(-B) * x^B == 1
    {
        NodePool big_pool;
        NodeStack big_stack;
        const Metadata& bx = Symbol::createSymbol("x", big_pool);
        mpz_t big_z;
        mpz_init_set_ui(big_z, 1);
        mpz_mul_2exp(big_z, big_z, 80);
        const Metadata& big_pos = Integer::memoiseIntWithOwnership(*big_z, big_pool);
        const Metadata& big_neg = scalarNeg(big_pos, big_stack, big_pool);
        REQUIRE(scalarPow(bx, big_neg, big_stack, big_pool).type == TypeScalarFrac);
        REQUIRE(scalarMul(scalarPow(bx, big_neg, big_stack, big_pool), scalarPow(bx, big_pos, big_stack, big_pool), big_stack, big_pool) ==
                Integer::getStaticMemoisedPositive(1));
    }

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}
