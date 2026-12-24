#include <catch2/catch_test_macros.hpp>

#include "ki_cas.h"

#include <string>
#include <vector>

using namespace KiCAS2;
using namespace KiCAS2::Node;

TEST_CASE("Sign and Absolute Value") {
    {
        NodePool pool;
        NodeStack stack;

        const Metadata& _0 = Integer::getStaticMemoisedPositive(0);
        const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
        const Metadata& _N1 = Integer::getStaticMemoisedNegative(1);
        const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
        const Metadata& _N2 = Integer::getStaticMemoisedNegative(2);
        const Metadata& _3 = Integer::getStaticMemoisedPositive(3);
        const Metadata& _N3 = Integer::getStaticMemoisedNegative(3);
        const Metadata& _N5 = Integer::getStaticMemoisedNegative(5);
        const Metadata& _17 = Integer::memoiseIntPositive(17, pool);
        const Metadata& _99 = Integer::memoiseIntPositive(99, pool);
        const Metadata& half = Rational::getStaticMemoisedPositive(1, 2);
        const Metadata& neg_half = Rational::getStaticMemoisedNegative(1, 2);
        const Metadata& third = Rational::getStaticMemoisedPositive(1, 3);
        const Metadata& x = Symbol::createSymbol("x", pool);
        const Metadata& y = Symbol::createSymbol("y", pool);

        // Exact numbers
        REQUIRE(scalarSgn(_0, stack, pool) == _0);
        REQUIRE(scalarSgn(_2, stack, pool) == _1);
        REQUIRE(scalarSgn(_N1, stack, pool) == _N1);
        REQUIRE(scalarSgn(half, stack, pool) == _1);
        REQUIRE(scalarSgn(neg_half, stack, pool) == _N1);
        REQUIRE(scalarSgn(scalarPow(_2, _99, stack, pool), stack, pool) == _1);
        REQUIRE(scalarSgn(scalarPow(_N2, _99, stack, pool), stack, pool) == _N1);
        REQUIRE(scalarSgn(scalarPow(half, _99, stack, pool), stack, pool) == _1);
        REQUIRE(scalarSgn(scalarPow(neg_half, _99, stack, pool), stack, pool) == _N1);
        REQUIRE(scalarSgn(scalarSqrt(_2, stack, pool), stack, pool) == _1);
        REQUIRE(scalarSgn(scalarPow(_N2, third, stack, pool), stack, pool) == _N1);
        REQUIRE(scalarSgn(scalarExp(x, stack, pool), stack, pool) == _1);

        // Powers & idempotence
        REQUIRE(scalarPow(scalarSgn(x, stack, pool), _17, stack, pool) == scalarSgn(x, stack, pool));
        REQUIRE(scalarPow(scalarSgn(x, stack, pool), _N5, stack, pool) == scalarSgn(x, stack, pool));
        REQUIRE(scalarReciprocal(scalarSgn(x, stack, pool), stack, pool) == scalarSgn(x, stack, pool));
        REQUIRE(scalarSgn(scalarSgn(scalarSgn(x, stack, pool), stack, pool), stack, pool) == scalarSgn(x, stack, pool));

        // Multiplicativity & absorption
        REQUIRE(scalarSgn(PI, stack, pool) == _1);
        REQUIRE(scalarSgn(scalarMul(_2, PI, stack, pool), stack, pool) == _1);
        REQUIRE(scalarSgn(scalarMul(_N2, PI, stack, pool), stack, pool) == _N1);
        REQUIRE(scalarMul(scalarAbs(x, stack, pool), scalarSgn(x, stack, pool), stack, pool) == x);
        REQUIRE(scalarMul(x, scalarPow(scalarSgn(x, stack, pool), _2, stack, pool), stack, pool) == x);
        REQUIRE(scalarMul(scalarCos(x, stack, pool), scalarPow(scalarSgn(x, stack, pool), _2, stack, pool), stack, pool) != scalarCos(x, stack, pool));
        REQUIRE(scalarSgn(scalarPow(x, _3, stack, pool), stack, pool) == scalarSgn(x, stack, pool));
        REQUIRE(scalarSgn(scalarPow(x, _N3, stack, pool), stack, pool) == scalarSgn(x, stack, pool));

        // Absolute value
        REQUIRE(scalarAbs(_2, stack, pool) == _2);
        REQUIRE(scalarAbs(_N1, stack, pool) == _1);
        REQUIRE(scalarAbs(x, stack, pool) == scalarMul(x, scalarSgn(x, stack, pool), stack, pool));
        REQUIRE(scalarAbs(scalarAbs(x, stack, pool), stack, pool) == scalarAbs(x, stack, pool));
        REQUIRE(scalarAbs(scalarAbs(scalarAbs(x, stack, pool), stack, pool), stack, pool) == scalarAbs(x, stack, pool));
        REQUIRE(scalarAbs(scalarMul(x, y, stack, pool), stack, pool) == scalarMul(scalarAbs(x, stack, pool), scalarAbs(y, stack, pool), stack, pool));
        REQUIRE(scalarAbs(scalarPow(x, _3, stack, pool), stack, pool) == scalarMul(scalarPow(x, _2, stack, pool), scalarAbs(x, stack, pool), stack, pool));

        std::string out;
        appendStringTypeset(out, scalarSgn(x, stack, pool));
        REQUIRE(out == "sgn(x)");
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE("Calculus - Derivatives") {
    {
        NodePool pool;
        NodeStack stack;

        const Metadata& _0 = Integer::getStaticMemoisedPositive(0);
        const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
        const Metadata& _N1 = Integer::getStaticMemoisedNegative(1);
        const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
        const Metadata& _N2 = Integer::getStaticMemoisedNegative(2);
        const Metadata& _3 = Integer::getStaticMemoisedPositive(3);
        const Metadata& half = Rational::getStaticMemoisedPositive(1, 2);
        const Metadata& neg_half = Rational::getStaticMemoisedNegative(1, 2);
        const Metadata& x = Symbol::createSymbol("x", pool);
        const Metadata& y = Symbol::createSymbol("y", pool);

        // Algebraic
        REQUIRE(scalarDerive(_1, x, stack, pool) == _0);
        REQUIRE(scalarDerive(x, x, stack, pool) == _1);
        REQUIRE(scalarDerive(y, x, stack, pool) == _0);
        REQUIRE(scalarDerive(scalarAdd(x, y, stack, pool), x, stack, pool) == _1);
        REQUIRE(scalarDerive(scalarMul(x, y, stack, pool), x, stack, pool) == y);
        REQUIRE(scalarDerive(scalarPow(x, y, stack, pool), x, stack, pool) ==
                scalarMul(y, scalarPow(x, scalarSub(y, _1, stack, pool), stack, pool), stack, pool));

        // Trigonometric
        REQUIRE(scalarDerive(scalarAdd(x, scalarMul(PI, half, stack, pool), stack, pool), x, stack, pool) == _1);
        REQUIRE(scalarDerive(scalarSin(x, stack, pool), x, stack, pool) == scalarCos(x, stack, pool));
        REQUIRE(scalarDerive(scalarCos(x, stack, pool), x, stack, pool) == scalarNeg(scalarSin(x, stack, pool), stack, pool));
        REQUIRE(scalarDerive(scalarSin(scalarMul(_3, x, stack, pool), stack, pool), x, stack, pool) ==
                scalarMul(_3, scalarCos(scalarMul(_3, x, stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarDerive(scalarPow(scalarSin(x, stack, pool), _2, stack, pool), x, stack, pool) ==
                scalarMul(_2, scalarMul(scalarCos(x, stack, pool), scalarSin(x, stack, pool), stack, pool), stack, pool));

        REQUIRE(scalarDerive(scalarTan(x, stack, pool), x, stack, pool) == scalarPow(scalarSec(x, stack, pool), _2, stack, pool));
        REQUIRE(scalarDerive(scalarCot(x, stack, pool), x, stack, pool) == scalarNeg(scalarPow(scalarCsc(x, stack, pool), _2, stack, pool), stack, pool));
        REQUIRE(scalarDerive(scalarSec(x, stack, pool), x, stack, pool) == scalarMul(scalarSec(x, stack, pool), scalarTan(x, stack, pool), stack, pool));
        REQUIRE(scalarDerive(scalarCsc(x, stack, pool), x, stack, pool) == scalarNeg(scalarMul(scalarCsc(x, stack, pool), scalarCot(x, stack, pool), stack, pool), stack, pool));

        // Inverse trig (including arctan & arccot!)
        REQUIRE(scalarDerive(scalarArccos(x, stack, pool), x, stack, pool) ==
                scalarDiv(_N1, scalarSqrt(scalarSub(_1, scalarPow(x, _2, stack, pool), stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarDerive(scalarArcsin(x, stack, pool), x, stack, pool) ==
                scalarDiv(_1, scalarSqrt(scalarSub(_1, scalarPow(x, _2, stack, pool), stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarDerive(scalarArctan(x, stack, pool), x, stack, pool) ==
                scalarReciprocal(scalarAdd(scalarPow(x, _2, stack, pool), _1, stack, pool), stack, pool));
        REQUIRE(scalarDerive(scalarArccot(x, stack, pool), x, stack, pool) ==
                scalarNeg(scalarReciprocal(scalarAdd(scalarPow(x, _2, stack, pool), _1, stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarDerive(scalarArcsec(x, stack, pool), x, stack, pool) ==
                scalarReciprocal(scalarMul(x, scalarSqrt(scalarSub(scalarPow(x, _2, stack, pool), _1, stack, pool), stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarDerive(scalarArccsc(x, stack, pool), x, stack, pool) ==
                scalarNeg(scalarReciprocal(scalarMul(x, scalarSqrt(scalarSub(scalarPow(x, _2, stack, pool), _1, stack, pool), stack, pool), stack, pool), stack, pool), stack, pool));

        // Logarithmic & exponential
        REQUIRE(scalarDerive(scalarExp(x, stack, pool), x, stack, pool) == scalarExp(x, stack, pool));
        REQUIRE(scalarDerive(scalarExp(scalarMul(_3, x, stack, pool), stack, pool), x, stack, pool) ==
                scalarMul(_3, scalarExp(scalarMul(_3, x, stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarDerive(scalarLn(x, stack, pool), x, stack, pool) == scalarReciprocal(x, stack, pool));
        REQUIRE(scalarDerive(scalarLn(scalarPow(x, _2, stack, pool), stack, pool), x, stack, pool) ==
                scalarMul(_2, scalarReciprocal(x, stack, pool), stack, pool));
        REQUIRE(scalarDerive(scalarLog(x, _2, stack, pool), x, stack, pool) ==
                scalarReciprocal(scalarMul(x, scalarLn(_2, stack, pool), stack, pool), stack, pool));

        // Misc
        REQUIRE(scalarDerive(scalarAbs(x, stack, pool), x, stack, pool) == scalarSgn(x, stack, pool));
        REQUIRE(scalarDerive(scalarPow(x, x, stack, pool), x, stack, pool) ==
                scalarMul(scalarPow(x, x, stack, pool), scalarAdd(_1, scalarLn(x, stack, pool), stack, pool), stack, pool));

        // Hyperbolic
        REQUIRE(scalarDerive(scalarSinh(x, stack, pool), x, stack, pool) == scalarCosh(x, stack, pool));
        REQUIRE(scalarDerive(scalarCosh(x, stack, pool), x, stack, pool) == scalarSinh(x, stack, pool));
        REQUIRE(scalarDerive(scalarTanh(x, stack, pool), x, stack, pool) == scalarSub(_1, scalarPow(scalarTanh(x, stack, pool), _2, stack, pool), stack, pool));
        REQUIRE(scalarDerive(scalarTanh(x, stack, pool), x, stack, pool) == scalarPow(scalarCosh(x, stack, pool), _N2, stack, pool));
        REQUIRE(scalarDerive(scalarSech(x, stack, pool), x, stack, pool) ==
                scalarNeg(scalarMul(scalarTanh(x, stack, pool), scalarSech(x, stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarDerive(scalarCsch(x, stack, pool), x, stack, pool) ==
                scalarNeg(scalarMul(scalarCoth(x, stack, pool), scalarCsch(x, stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarDerive(scalarArccosh(x, stack, pool), x, stack, pool) ==
                scalarPow(scalarSub(scalarPow(x, _2, stack, pool), _1, stack, pool), neg_half, stack, pool));
        REQUIRE(scalarDerive(scalarArcsinh(x, stack, pool), x, stack, pool) ==
                scalarPow(scalarAdd(scalarPow(x, _2, stack, pool), _1, stack, pool), neg_half, stack, pool));
        REQUIRE(scalarDerive(scalarArctanh(x, stack, pool), x, stack, pool) ==
                scalarReciprocal(scalarSub(_1, scalarPow(x, _2, stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarDerive(scalarArccoth(x, stack, pool), x, stack, pool) ==
                scalarReciprocal(scalarSub(_1, scalarPow(x, _2, stack, pool), stack, pool), stack, pool));

        // Symbolic functions & Schwarz's theorem for mixed partials
        const Metadata& t = Symbol::createSymbol("t", pool);
        const Metadata& s = Symbol::createSymbol("s", pool);
        const Metadata& ft = createFunction("f", {&t}, stack, pool);
        const Metadata& gt = createFunction("g", {&t}, stack, pool);
        const Metadata& ps = createFunction("p", {&s}, stack, pool);
        const Metadata& ft_d = scalarDerive(ft, t, stack, pool);

        REQUIRE(ft != gt);
        REQUIRE(scalarDerive(scalarExp(ft, stack, pool), t, stack, pool) == scalarMul(ft_d, scalarExp(ft, stack, pool), stack, pool));
        REQUIRE(scalarDerive(scalarSin(ft, stack, pool), t, stack, pool) == scalarMul(ft_d, scalarCos(ft, stack, pool), stack, pool));
        REQUIRE(scalarDerive(scalarPow(ft, _3, stack, pool), t, stack, pool) ==
                scalarMul(_3, scalarMul(ft_d, scalarPow(ft, _2, stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarDerive(scalarExp(ft, stack, pool), ft, stack, pool) == scalarExp(ft, stack, pool));
        REQUIRE(scalarDerive(ft, gt, stack, pool) != _0);
        REQUIRE(scalarDerive(ft, s, stack, pool) == _0);
        REQUIRE(scalarDerive(ft, ps, stack, pool) == _0);

        const Metadata& fts = createFunction("h", {&t, &s}, stack, pool);
        REQUIRE(scalarDerive(scalarDerive(fts, s, stack, pool), t, stack, pool) != _0);
        REQUIRE(scalarDerive(scalarDerive(fts, s, stack, pool), t, stack, pool) ==
                scalarDerive(scalarDerive(fts, t, stack, pool), s, stack, pool));
        REQUIRE(scalarDerive(ft_d, t, stack, pool) != _0);
        REQUIRE(scalarDerive(ft_d, s, stack, pool) == _0);

        std::string out;
        appendStringTypeset(out, fts);
        REQUIRE(out == "h(t, s)");
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE("Calculus - Substitution and Integration") {
    {
        NodePool pool;
        NodeStack stack;

        const Metadata& _0 = Integer::getStaticMemoisedPositive(0);
        const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
        const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
        const Metadata& _3 = Integer::getStaticMemoisedPositive(3);
        const Metadata& _4 = Integer::getStaticMemoisedPositive(4);
        const Metadata& _10 = Integer::memoiseIntPositive(10, pool);
        const Metadata& half = Rational::getStaticMemoisedPositive(1, 2);
        const Metadata& x = Symbol::createSymbol("x", pool);
        const Metadata& a = Symbol::createSymbol("a", pool);

        // Substitution (including DAG sharing)
        REQUIRE(scalarReplace(scalarLn(x, stack, pool), x, E, stack, pool) == _1);
        REQUIRE(scalarReplace(scalarCos(x, stack, pool), x, PI, stack, pool) == Integer::getStaticMemoisedNegative(1));
        const Metadata& expr = scalarAdd(scalarPow(x, _2, stack, pool), scalarMul(_2, x, stack, pool), stack, pool);
        REQUIRE(scalarReplace(expr, x, _3, stack, pool) == Integer::memoiseIntPositive(15, pool));

        // Basic integration
        REQUIRE(scalarIntegrate(_1, x, stack, pool) == x);
        REQUIRE(scalarIntegrate(x, x, stack, pool) == scalarMul(half, scalarPow(x, _2, stack, pool), stack, pool));
        REQUIRE(scalarIntegrate(scalarMul(_3, scalarPow(x, _2, stack, pool), stack, pool), x, stack, pool) == scalarPow(x, _3, stack, pool));
        REQUIRE(scalarIntegrate(scalarExp(x, stack, pool), x, stack, pool) == scalarExp(x, stack, pool));
        REQUIRE(scalarIntegrate(scalarAdd(_1, x, stack, pool), x, stack, pool) ==
                scalarAdd(x, scalarMul(half, scalarPow(x, _2, stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarIntegrate(scalarReciprocal(x, stack, pool), x, stack, pool) == scalarLn(x, stack, pool));

        // Logarithms (including log_10!)
        REQUIRE(scalarIntegrate(scalarLn(x, stack, pool), x, stack, pool) ==
                scalarSub(scalarMul(x, scalarLn(x, stack, pool), stack, pool), x, stack, pool));
        REQUIRE(scalarIntegrate(scalarLog(x, a, stack, pool), x, stack, pool) ==
                scalarSub(scalarMul(x, scalarLog(x, a, stack, pool), stack, pool), scalarDiv(x, scalarLn(a, stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarIntegrate(scalarLog(x, _2, stack, pool), x, stack, pool) ==
                scalarSub(scalarMul(x, scalarLog(x, _2, stack, pool), stack, pool), scalarDiv(x, scalarLn(_2, stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarIntegrate(scalarLog(x, _10, stack, pool), x, stack, pool) ==
                scalarSub(scalarMul(x, scalarLog(x, _10, stack, pool), stack, pool), scalarDiv(x, scalarLn(_10, stack, pool), stack, pool), stack, pool));

        // Trig integration
        REQUIRE(scalarIntegrate(scalarCos(x, stack, pool), x, stack, pool) == scalarSin(x, stack, pool));
        REQUIRE(scalarIntegrate(scalarCos(scalarMul(_2, x, stack, pool), stack, pool), x, stack, pool) ==
                scalarMul(half, scalarSin(scalarMul(_2, x, stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarIntegrate(scalarMul(_2, scalarCos(scalarMul(_2, x, stack, pool), stack, pool), stack, pool), x, stack, pool) ==
                scalarSin(scalarMul(_2, x, stack, pool), stack, pool));
        REQUIRE(scalarIntegrate(scalarSin(x, stack, pool), x, stack, pool) == scalarNeg(scalarCos(x, stack, pool), stack, pool));
        REQUIRE(scalarIntegrate(scalarNeg(scalarSin(x, stack, pool), stack, pool), x, stack, pool) == scalarCos(x, stack, pool));
        REQUIRE(scalarIntegrate(scalarNeg(scalarSin(scalarMul(_2, x, stack, pool), stack, pool), stack, pool), x, stack, pool) ==
                scalarMul(half, scalarCos(scalarMul(_2, x, stack, pool), stack, pool), stack, pool));

        // Logarithmic derivative u-substitution: tan(x), tanh(x)
        REQUIRE(scalarIntegrate(scalarTan(x, stack, pool), x, stack, pool) == scalarNeg(scalarLn(scalarCos(x, stack, pool), stack, pool), stack, pool));
        const Metadata& int_tanh = scalarIntegrate(scalarTanh(x, stack, pool), x, stack, pool);
        REQUIRE(scalarDerive(int_tanh, x, stack, pool) == scalarTanh(x, stack, pool));
        REQUIRE(scalarSub(int_tanh, scalarLn(scalarCosh(x, stack, pool), stack, pool), stack, pool) == scalarLn(_2, stack, pool));

        // sin²(x), cos²(x), and cosⁿ(x) reduction formula for n = 2..8
        REQUIRE(scalarIntegrate(scalarPow(scalarSin(x, stack, pool), _2, stack, pool), x, stack, pool) ==
                scalarSub(scalarDiv(x, _2, stack, pool), scalarDiv(scalarSin(scalarMul(_2, x, stack, pool), stack, pool), _4, stack, pool), stack, pool));
        REQUIRE(scalarIntegrate(scalarPow(scalarCos(x, stack, pool), _2, stack, pool), x, stack, pool) ==
                scalarAdd(scalarDiv(x, _2, stack, pool), scalarDiv(scalarSin(scalarMul(_2, x, stack, pool), stack, pool), _4, stack, pool), stack, pool));
        for(uint64_t i = 2; i <= 8; ++i){
            const Metadata& n = Integer::memoiseIntPositive(i, pool);
            const Metadata& lhs = scalarAdd(
                scalarMul(scalarPow(scalarCos(x, stack, pool), scalarSub(n, _1, stack, pool), stack, pool),
                          scalarDiv(scalarSin(x, stack, pool), n, stack, pool), stack, pool),
                scalarMul(scalarDiv(scalarSub(n, _1, stack, pool), n, stack, pool),
                          scalarIntegrate(scalarPow(scalarCos(x, stack, pool), scalarSub(n, _2, stack, pool), stack, pool), x, stack, pool), stack, pool),
                stack, pool);
            REQUIRE(lhs == scalarIntegrate(scalarPow(scalarCos(x, stack, pool), n, stack, pool), x, stack, pool));
        }

        // Inverse trig & hyperbolic integration
        REQUIRE(scalarIntegrate(scalarArccos(x, stack, pool), x, stack, pool) ==
                scalarSub(scalarMul(x, scalarArccos(x, stack, pool), stack, pool),
                          scalarSqrt(scalarSub(_1, scalarPow(x, _2, stack, pool), stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarIntegrate(scalarArcsin(x, stack, pool), x, stack, pool) ==
                scalarAdd(scalarMul(x, scalarArcsin(x, stack, pool), stack, pool),
                          scalarSqrt(scalarSub(_1, scalarPow(x, _2, stack, pool), stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarIntegrate(scalarArctan(x, stack, pool), x, stack, pool) ==
                scalarSub(scalarMul(x, scalarArctan(x, stack, pool), stack, pool),
                          scalarMul(half, scalarLn(scalarAdd(_1, scalarPow(x, _2, stack, pool), stack, pool), stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarIntegrate(scalarSinh(x, stack, pool), x, stack, pool) == scalarCosh(x, stack, pool));
        REQUIRE(scalarIntegrate(scalarCosh(x, stack, pool), x, stack, pool) == scalarSinh(x, stack, pool));

        // Fundamental Theorem of Calculus
        const Metadata& t = Symbol::createSymbol("t", pool);
        const Metadata& ft = createFunction("f", {&t}, stack, pool);
        REQUIRE(scalarDerive(scalarIntegrate(ft, t, stack, pool), t, stack, pool) == ft);
        REQUIRE(scalarIntegrate(scalarDerive(ft, t, stack, pool), t, stack, pool) == ft);

        // Definite integrals
        REQUIRE(scalarDefiniteIntegral(x, x, _0, _1, stack, pool) == half);
        REQUIRE(scalarDefiniteIntegral(scalarCos(x, stack, pool), x, _0, scalarMul(_2, PI, stack, pool), stack, pool) == _0);
        REQUIRE(scalarDefiniteIntegral(scalarCos(x, stack, pool), x, _0, scalarDiv(PI, _2, stack, pool), stack, pool) == _1);
        REQUIRE(scalarDefiniteIntegral(scalarSin(x, stack, pool), x, a, a, stack, pool) == _0);
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE("Adversarial Edge Cases, Round-Trips, and Diamond-DAG Stress") {
    {
        NodePool pool;
        NodeStack stack;

        const Metadata& _0 = Integer::getStaticMemoisedPositive(0);
        const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
        const Metadata& _N1 = Integer::getStaticMemoisedNegative(1);
        const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
        const Metadata& _3 = Integer::getStaticMemoisedPositive(3);
        const Metadata& _5 = Integer::getStaticMemoisedPositive(5);
        const Metadata& _100 = Integer::memoiseIntPositive(100, pool);
        const Metadata& x = Symbol::createSymbol("x", pool);
        const Metadata& y = Symbol::createSymbol("y", pool);
        const Metadata& A = Symbol::createSymbol("A", pool);
        const Metadata& B = Symbol::createSymbol("B", pool);
        const Metadata& P = Symbol::createSymbol("P", pool);
        const Metadata& Q = Symbol::createSymbol("Q", pool);

        // 1. Round-trip property: d/dx (∫ f dx) == f across elementary families
        const std::vector<const Metadata*> integrands = {
            &_1,
            &scalarPow(x, _5, stack, pool),
            &scalarReciprocal(x, stack, pool),
            &scalarReciprocal(scalarAdd(scalarMul(_2, x, stack, pool), _3, stack, pool), stack, pool),
            &scalarExp(scalarAdd(scalarMul(_3, x, stack, pool), _1, stack, pool), stack, pool),
            &scalarPow(_2, x, stack, pool),
            &scalarCos(scalarAdd(scalarMul(_3, x, stack, pool), _1, stack, pool), stack, pool),
            &scalarSin(scalarMul(_2, x, stack, pool), stack, pool),
            &scalarPow(scalarCos(x, stack, pool), _3, stack, pool),
            &scalarTan(x, stack, pool),
            &scalarTanh(x, stack, pool),
            &scalarLn(x, stack, pool),
            &scalarArccos(x, stack, pool),
            &scalarArctan(x, stack, pool),
            &scalarReciprocal(scalarAdd(_1, scalarPow(x, _2, stack, pool), stack, pool), stack, pool),
            &scalarReciprocal(scalarSqrt(scalarSub(_1, scalarPow(x, _2, stack, pool), stack, pool), stack, pool), stack, pool),
        };
        for(const Metadata* f : integrands){
            const Metadata& F = scalarIntegrate(*f, x, stack, pool);
            REQUIRE(scalarDerive(F, x, stack, pool) == *f);
        }

        // 2. Matrix calculus & nested similarity trace invariance
        REQUIRE(scalarDerive(MATRIXIDENTITY, x, stack, pool) == MATRIXZERO);
        REQUIRE(scalarDerive(MATRIXZERO, x, stack, pool) == MATRIXZERO);
        REQUIRE(scalarDerive(matrixScalarMul(x, A, stack, pool), x, stack, pool) == A);

        const Metadata& M1 = createMatrix({{&x, &_1}, {&_0, &x}}, pool);
        const Metadata& M2 = createMatrix({{&scalarPow(x, _2, stack, pool), &_0}, {&x, &_1}}, pool);
        REQUIRE(scalarDerive(matrixMul(M1, M2, stack, pool), x, stack, pool) ==
                matrixAdd(
                    matrixMul(scalarDerive(M1, x, stack, pool), M2, stack, pool),
                    matrixMul(M1, scalarDerive(M2, x, stack, pool), stack, pool),
                    stack, pool));
        REQUIRE(scalarDerive(matrixTrace(M1, stack, pool), x, stack, pool) == _2);
        REQUIRE(scalarDerive(matrixTranspose(M1, stack, pool), x, stack, pool) ==
                matrixTranspose(scalarDerive(M1, x, stack, pool), stack, pool));

        {
            auto sim = stack.frame();
            sim.push(P);
            sim.push(Q);
            sim.push(B);
            sim.push(matrixInv(Q, stack, pool));
            sim.push(matrixInv(P, stack, pool));
            REQUIRE(matrixTrace(matrixMul(sim, stack, pool), stack, pool) == matrixTrace(B, stack, pool));
        }

        // 3. Determinism & boundary edge cases
        REQUIRE(scalarExp(scalarMul(scalarLn(x, stack, pool), scalarLn(y, stack, pool), stack, pool), stack, pool) ==
                scalarExp(scalarMul(scalarLn(y, stack, pool), scalarLn(x, stack, pool), stack, pool), stack, pool));
        REQUIRE(scalarPow(_0, _N1, stack, pool) != _0);
        REQUIRE(scalarLn(_0, stack, pool).type == TypeLn);
        REQUIRE(scalarLn(Integer::getStaticMemoisedNegative(2), stack, pool).type == TypeLn);
        REQUIRE(scalarFactorial(Integer::getStaticMemoisedNegative(5), pool).type == TypeFactorial);
        REQUIRE(scalarMod(x, _0, pool).type == TypeMod);
        REQUIRE(scalarPow(scalarCos(x, stack, pool), _100, stack, pool).type == TypeScalarPower);

        // 4. Diamond-DAG substitution & differentiation stress test (2^30 paths, >30 compound nodes spilling SmallPtrMap/SmallPtrSet)
        const Metadata* dag = &x;
        for(int i = 0; i < 30; ++i)
            dag = &scalarAdd(scalarCos(*dag, stack, pool), scalarSin(*dag, stack, pool), stack, pool);
        const Metadata& sub_dag = scalarReplace(*dag, x, y, stack, pool);
        REQUIRE(scalarDependsOn(sub_dag, y));
        REQUIRE(!scalarDependsOn(sub_dag, x));
        // Without DAG memoisation in scalarDerive, differentiating a 2^30-path DAG w.r.t. y would hang.
        REQUIRE(scalarDerive(*dag, y, stack, pool) == _0);

        // 5. Higher-order derivatives: substitution, FTC integration, independent non-func derivatives, and Float(-1.0) exponent
        const Metadata& fxy = createFunction("f", {&x, &y}, stack, pool);
        const Metadata& d2_fxy = scalarDerive(scalarDerive(fxy, x, stack, pool), y, stack, pool);
        const Metadata& d2_fxx = scalarDerive(scalarDerive(fxy, x, stack, pool), x, stack, pool);
        REQUIRE(scalarReplace(d2_fxy, fxy, scalarMul(x, y, stack, pool), stack, pool) == _1);
        REQUIRE(scalarReplace(d2_fxx, fxy, scalarPow(x, _3, stack, pool), stack, pool) == scalarMul(Integer::memoiseIntPositive(6, pool), x, stack, pool));
        REQUIRE(scalarIntegrate(d2_fxy, x, stack, pool) == scalarDerive(fxy, y, stack, pool));
        REQUIRE(scalarIntegrate(d2_fxx, x, stack, pool) == scalarDerive(fxy, x, stack, pool));
        REQUIRE(scalarDerive(scalarDerive(scalarFactorial(y, pool), y, stack, pool), x, stack, pool) == _0);
        const Metadata& f_neg1 = Float::memoiseFloat(-1.0, pool);
        const Metadata& f_pos1 = Float::memoiseFloat(1.0, pool);
        REQUIRE(scalarIntegrate(scalarPow(x, f_neg1, stack, pool), x, stack, pool) == scalarLn(x, stack, pool));
        REQUIRE(scalarIntegrate(scalarDiv(_1, scalarPow(x, f_pos1, stack, pool), stack, pool), x, stack, pool) == scalarLn(x, stack, pool));

        // 6. Derivatives of independent expressions, matrix powers/inverses, and Leibniz integral rule
        REQUIRE(scalarDerive(scalarFactorial(y, pool), x, stack, pool) == _0);
        REQUIRE(scalarDerive(scalarBinomial(y, _2, pool), x, stack, pool) == _0);
        REQUIRE(scalarDerive(scalarMod(y, _3, pool), x, stack, pool) == _0);
        REQUIRE(scalarDerive(scalarCeil(y, pool), x, stack, pool) == _0);
        REQUIRE(scalarDerive(scalarFloor(y, pool), x, stack, pool) == _0);
        REQUIRE(scalarDerive(matrixDet(B, stack, pool), x, stack, pool) == _0);
        REQUIRE(scalarDerive(matrixPow(B, _2, stack, pool), x, stack, pool) == MATRIXZERO);
        REQUIRE(scalarDerive(matrixPseudoInverse(B, stack, pool), x, stack, pool) == MATRIXZERO);

        // d/dx (M1(x)⁻¹) = -M1⁻¹ * M1' * M1⁻¹
        const Metadata& inv_M1 = matrixInv(M1, stack, pool);
        const Metadata& dM1 = scalarDerive(M1, x, stack, pool);
        const Metadata* inv_deriv_factors[3] = {&inv_M1, &dM1, &inv_M1};
        REQUIRE(scalarDerive(inv_M1, x, stack, pool) ==
                matrixNeg(matrixMul(std::span<const Metadata* const>(inv_deriv_factors, 3), stack, pool), stack, pool));

        // Leibniz rule under indefinite integral: d/dy (∫ y * f(x) dx) = ∫ f(x) dx
        const Metadata& fx = createFunction("f", {&x}, stack, pool);
        REQUIRE(scalarDerive(scalarIntegrate(scalarMul(y, fx, stack, pool), x, stack, pool), y, stack, pool) ==
                scalarIntegrate(fx, x, stack, pool));
        REQUIRE(scalarDerive(scalarIntegrate(fx, x, stack, pool), y, stack, pool) == _0);

        // Real-domain arctanh substitution & definite integral of 1/(1 + x) (verifies no phantom ln(-1))
        const Metadata& half = Rational::getStaticMemoisedPositive(1, 2);
        REQUIRE(scalarReplace(scalarArctanh(x, stack, pool), x, _0, stack, pool) == _0);
        REQUIRE(scalarReplace(scalarArctanh(x, stack, pool), x, half, stack, pool) == scalarArctanh(half, stack, pool));
        REQUIRE(scalarDefiniteIntegral(scalarReciprocal(scalarAdd(_1, x, stack, pool), stack, pool), x, _0, _1, stack, pool) ==
                scalarLn(_2, stack, pool));
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}
