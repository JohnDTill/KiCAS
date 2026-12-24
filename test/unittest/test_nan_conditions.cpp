#include <catch2/catch_test_macros.hpp>

#include "ki_cas.h"

#include <string>

using namespace KiCAS2;
using namespace KiCAS2::Node;

TEST_CASE("NaN Conditions - Predicates and Static Folding") {
    {
        NodePool pool;
        NodeStack stack;

        const Metadata& _0 = Integer::getStaticMemoisedPositive(0);
        const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
        const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
        const Metadata& _3 = Integer::getStaticMemoisedPositive(3);
        const Metadata& _N2 = Integer::getStaticMemoisedNegative(2);
        const Metadata& x = Symbol::createSymbol("x", pool);
        const Metadata& y = Symbol::createSymbol("y", pool);

        // Constants
        REQUIRE(predIsZero(_0, stack, pool) == TRUE);
        REQUIRE(predIsZero(_2, stack, pool) == FALSE);
        REQUIRE(predIsZero(_N2, stack, pool) == FALSE);
        REQUIRE(predIsZero(PI, stack, pool) == FALSE);
        REQUIRE(predIsZero(E, stack, pool) == FALSE);
        REQUIRE(predIsZero(Float::memoiseFloat(0.0, pool), stack, pool) == TRUE);
        REQUIRE(predIsZero(Float::memoiseFloat(1.5, pool), stack, pool) == FALSE);

        REQUIRE(predIsNonPositive(_0, stack, pool) == TRUE);
        REQUIRE(predIsNonPositive(_N2, stack, pool) == TRUE);
        REQUIRE(predIsNonPositive(_2, stack, pool) == FALSE);
        REQUIRE(predIsNonPositive(PI, stack, pool) == FALSE);
        REQUIRE(predIsNonPositive(E, stack, pool) == FALSE);

        // Positive symbolic forms
        REQUIRE(predIsZero(scalarExp(x, stack, pool), stack, pool) == FALSE);
        REQUIRE(predIsNonPositive(scalarExp(x, stack, pool), stack, pool) == FALSE);
        REQUIRE(predIsZero(scalarFactorial(x, pool), stack, pool) == FALSE);
        REQUIRE(predIsNonPositive(scalarFactorial(x, pool), stack, pool) == FALSE);

        // Structural simplifications
        const Metadata& x_eq_0 = predIsZero(x, stack, pool);
        const Metadata& y_eq_0 = predIsZero(y, stack, pool);
        const Metadata& x_le_0 = predIsNonPositive(x, stack, pool);

        REQUIRE(predIsZero(scalarMul(_2, x, stack, pool), stack, pool) == x_eq_0);
        REQUIRE(predIsZero(scalarMul(x, y, stack, pool), stack, pool) == logicalOr(x_eq_0, y_eq_0, pool));
        REQUIRE(predIsZero(scalarPow(x, _2, stack, pool), stack, pool) == x_eq_0);
        REQUIRE(predIsNonPositive(scalarPow(x, _2, stack, pool), stack, pool) == x_eq_0);
        REQUIRE(predIsNonPositive(scalarPow(x, _3, stack, pool), stack, pool) == x_le_0);
        REQUIRE(predIsNonPositive(scalarMul(_2, x, stack, pool), stack, pool) == x_le_0);

        // Derived predicates
        REQUIRE(predIsNonZero(_2, stack, pool) == TRUE);
        REQUIRE(predIsNonZero(_0, stack, pool) == FALSE);
        REQUIRE(predIsPositive(_2, stack, pool) == TRUE);
        REQUIRE(predIsPositive(_0, stack, pool) == FALSE);
        REQUIRE(predIsNegative(_N2, stack, pool) == TRUE);
        REQUIRE(predIsNegative(_0, stack, pool) == FALSE);
        REQUIRE(predIsNegative(_2, stack, pool) == FALSE);

        // Substitution into predicate & BDD nodes
        REQUIRE(scalarReplace(x_eq_0, x, _0, stack, pool) == TRUE);
        REQUIRE(scalarReplace(x_eq_0, x, _2, stack, pool) == FALSE);
        const Metadata& bdd = logicalAnd(x_eq_0, predIsNonPositive(y, stack, pool), pool);
        REQUIRE(scalarReplace(bdd, x, _0, stack, pool) == predIsNonPositive(y, stack, pool));
        REQUIRE(scalarReplace(bdd, y, _2, stack, pool) == FALSE);
        REQUIRE(scalarReplace(scalarReplace(bdd, x, _0, stack, pool), y, _N2, stack, pool) == TRUE);

        // Printer
        std::string out;
        appendStringTypeset(out, x_eq_0);
        REQUIRE(out == "x = 0");
        out.clear();
        appendStringTypeset(out, x_le_0);
        REQUIRE(out == "x ≤ 0");
        out.clear();
        appendStringTypeset(out, logicalNot(x_eq_0, pool));
        REQUIRE(out == "¬(x = 0)");
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE("NaN Conditions - Scalar Algebra & FLINT") {
    {
        NodePool pool;
        NodeStack stack;

        const Metadata& _0 = Integer::getStaticMemoisedPositive(0);
        const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
        const Metadata& _N1 = Integer::getStaticMemoisedNegative(1);
        const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
        const Metadata& _3 = Integer::getStaticMemoisedPositive(3);
        const Metadata& x = Symbol::createSymbol("x", pool);
        const Metadata& a = Symbol::createSymbol("a", pool);
        const Metadata& b = Symbol::createSymbol("b", pool);

        const Metadata& x_eq_0 = predIsZero(x, stack, pool);
        const Metadata& a_le_0 = predIsNonPositive(a, stack, pool);
        const Metadata& b_le_0 = predIsNonPositive(b, stack, pool);

        // No NaN on safe simplifications
        REQUIRE(scalarMul(x, x, stack, pool) == scalarPow(x, _2, stack, pool));
        REQUIRE(finaliseNanConditions(stack, pool) == FALSE);

        REQUIRE(scalarPow(_2, _0, stack, pool) == _1);
        REQUIRE(finaliseNanConditions(stack, pool) == FALSE);

        REQUIRE(scalarPow(_0, _2, stack, pool) == _0);
        REQUIRE(finaliseNanConditions(stack, pool) == FALSE);

        REQUIRE(scalarPow(scalarPow(x, _2, stack, pool), _3, stack, pool) == scalarPow(x, Integer::memoiseIntPositive(6, pool), stack, pool));
        REQUIRE(finaliseNanConditions(stack, pool) == FALSE);

        REQUIRE(scalarDiv(scalarExp(x, stack, pool), scalarExp(x, stack, pool), stack, pool) == _1);
        REQUIRE(finaliseNanConditions(stack, pool) == FALSE);

        // x⁻¹ * x² ⇒ x (NaN when x = 0)
        REQUIRE(scalarMul(scalarReciprocal(x, stack, pool), scalarPow(x, _2, stack, pool), stack, pool) == x);
        REQUIRE(nanConditionsForReason(NanReason::DivisionByZero, stack, pool) == x_eq_0);
        REQUIRE(finaliseNanConditions(stack, pool) == x_eq_0);
        REQUIRE(!stack.hasNanConditions());

        // x / x ⇒ 1 (NaN when x = 0)
        REQUIRE(scalarDiv(x, x, stack, pool) == _1);
        REQUIRE(finaliseNanConditions(stack, pool) == x_eq_0);

        // (2x) / (2x) ⇒ 1 (NaN when x = 0)
        REQUIRE(scalarDiv(scalarMul(_2, x, stack, pool), scalarMul(_2, x, stack, pool), stack, pool) == _1);
        REQUIRE(finaliseNanConditions(stack, pool) == x_eq_0);

        // 0 / x ⇒ 0 and 0 * (1/x) ⇒ 0 (NaN when x = 0)
        REQUIRE(scalarDiv(_0, x, stack, pool) == _0);
        REQUIRE(finaliseNanConditions(stack, pool) == x_eq_0);

        REQUIRE(scalarMul(_0, scalarReciprocal(x, stack, pool), stack, pool) == _0);
        REQUIRE(finaliseNanConditions(stack, pool) == x_eq_0);

        // FLINT polynomial GCD reduction: (x² - 1) / (x - 1) ⇒ x + 1 (NaN when x - 1 = 0)
        const Metadata& x_minus_1 = scalarSub(x, _1, stack, pool);
        const Metadata& x2_minus_1 = scalarSub(scalarPow(x, _2, stack, pool), _1, stack, pool);
        REQUIRE(scalarDiv(x2_minus_1, x_minus_1, stack, pool) == scalarAdd(x, _1, stack, pool));
        REQUIRE(finaliseNanConditions(stack, pool) == predIsZero(x_minus_1, stack, pool));

        // x^0 ⇒ 1 (NaN when x = 0)
        REQUIRE(scalarPow(x, _0, stack, pool) == _1);
        REQUIRE(nanConditionsForReason(NanReason::ZeroToNonPositivePower, stack, pool) == x_eq_0);
        REQUIRE(finaliseNanConditions(stack, pool) == x_eq_0);

        // 0^0 ⇒ 1 (always NaN), 0^(-1) stays symbolic (always NaN), 0^a ⇒ 0 (NaN when a <= 0)
        REQUIRE(scalarPow(_0, _0, stack, pool) == _1);
        REQUIRE(finaliseNanConditions(stack, pool) == TRUE);

        REQUIRE(scalarPow(_0, _N1, stack, pool).type == TypeScalarPower);
        REQUIRE(finaliseNanConditions(stack, pool) == TRUE);

        REQUIRE(scalarPow(_0, a, stack, pool) == _0);
        REQUIRE(finaliseNanConditions(stack, pool) == a_le_0);

        // (x^a)^b ⇒ x^(ab) (NaN when x = 0 and (a <= 0 or b <= 0))
        REQUIRE(scalarPow(scalarPow(x, a, stack, pool), b, stack, pool) == scalarPow(x, scalarMul(a, b, stack, pool), stack, pool));
        REQUIRE(finaliseNanConditions(stack, pool) == logicalAnd(x_eq_0, logicalOr(a_le_0, b_le_0, pool), pool));
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE("NaN Conditions - Exponential, Mod, Matrix, Calculus, Provenance & Scopes") {
    {
        NodePool pool;
        NodeStack stack;

        const Metadata& _0 = Integer::getStaticMemoisedPositive(0);
        const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
        const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
        const Metadata& _N2 = Integer::getStaticMemoisedNegative(2);
        const Metadata& x = Symbol::createSymbol("x", pool);
        const Metadata& y = Symbol::createSymbol("y", pool);
        const Metadata& A = Symbol::createSymbol("A", pool);

        // Logarithms: ln(0), ln(-2) stay symbolic & register TRUE
        REQUIRE(scalarLn(_0, stack, pool).type == TypeLn);
        REQUIRE(nanConditionsForReason(NanReason::NonPositiveLogarithm, stack, pool) == TRUE);
        REQUIRE(finaliseNanConditions(stack, pool) == TRUE);

        REQUIRE(scalarLn(_N2, stack, pool).type == TypeLn);
        REQUIRE(finaliseNanConditions(stack, pool) == TRUE);

        REQUIRE(scalarLn(_2, stack, pool).type == TypeLn);
        REQUIRE(finaliseNanConditions(stack, pool) == FALSE);

        // Modulo
        REQUIRE(scalarMod(x, _0, stack, pool).type == TypeMod);
        REQUIRE(nanConditionsForReason(NanReason::ModuloByZero, stack, pool) == TRUE);
        REQUIRE(finaliseNanConditions(stack, pool) == TRUE);

        REQUIRE(scalarMod(_0, x, stack, pool) == _0);
        REQUIRE(finaliseNanConditions(stack, pool) == predIsZero(x, stack, pool));

        REQUIRE(scalarMod(x, x, stack, pool) == _0);
        REQUIRE(finaliseNanConditions(stack, pool) == predIsZero(x, stack, pool));

        // Matrix singularities
        REQUIRE(matrixMul(A, matrixInv(A, stack, pool), stack, pool) == MATRIXIDENTITY);
        REQUIRE(nanConditionsForReason(NanReason::SingularMatrix, stack, pool) == predMatrixSingular(A, stack, pool));
        REQUIRE(finaliseNanConditions(stack, pool) == predMatrixSingular(A, stack, pool));

        REQUIRE(matrixPow(A, _0, stack, pool) == MATRIXIDENTITY);
        REQUIRE(finaliseNanConditions(stack, pool) == predMatrixSingular(A, stack, pool));

        REQUIRE(matrixInv(MATRIXZERO, stack, pool).type == TypeMatrixPower);
        REQUIRE(finaliseNanConditions(stack, pool) == TRUE);

        REQUIRE(matrixMul(A, A, stack, pool) == matrixPow(A, _2, stack, pool));
        REQUIRE(finaliseNanConditions(stack, pool) == FALSE);

        // Calculus: d/dx sgn(x) = 0 with NaN at x = 0
        REQUIRE(scalarDerive(scalarSgn(x, stack, pool), x, stack, pool) == _0);
        REQUIRE(nanConditionsForReason(NanReason::DerivativeAtDiscontinuity, stack, pool) == predIsZero(x, stack, pool));
        REQUIRE(finaliseNanConditions(stack, pool) == predIsZero(x, stack, pool));

        // Mixed reasons & consolidated BDD + NanScope rollback + >8 inline buffer spill
        (void)scalarDiv(x, x, stack, pool);
        (void)scalarPow(y, _0, stack, pool);
        {
            auto scope = stack.nanScope();
            (void)scalarLn(_0, stack, pool);
            REQUIRE(peekNanConditions(stack, pool) == TRUE);
            // Discarded on scope exit (not committed)
        }
        REQUIRE(nanConditionsForReason(NanReason::DivisionByZero, stack, pool) == predIsZero(x, stack, pool));
        REQUIRE(nanConditionsForReason(NanReason::ZeroToNonPositivePower, stack, pool) == predIsZero(y, stack, pool));
        REQUIRE(nanConditionsForReason(NanReason::NonPositiveLogarithm, stack, pool) == FALSE);
        REQUIRE(finaliseNanConditions(stack, pool) == logicalOr(predIsZero(x, stack, pool), predIsZero(y, stack, pool), pool));

        // Spill inline NaN buffer (>8 entries)
        for(int i = 0; i < 12; ++i){
            const Metadata& s = Symbol::createSymbol("v" + std::to_string(i), pool);
            (void)scalarDiv(s, s, stack, pool);
        }
        REQUIRE(stack.nanConditions().size() == 12);
        REQUIRE(finaliseNanConditions(stack, pool) != FALSE);
        REQUIRE(!stack.hasNanConditions());
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}
