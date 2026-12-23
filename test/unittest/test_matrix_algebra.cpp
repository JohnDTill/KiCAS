#include <catch2/catch_test_macros.hpp>

#include "ki_cas_big_num_wrapper.h"
#include "ki_cas_matrix_algebra.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_symbol.h"
#include "ki_cas_printer.h"
#include "ki_cas_scalar_algebra.h"

#include <initializer_list>
#include <string>

using namespace KiCAS2;
using namespace KiCAS2::Node;

namespace {

const Metadata& matAddAll(NodeStack& stack, NodePool& pool, std::initializer_list<const Metadata*> args) {
    auto f = stack.frame();
    for(const Metadata* a : args) f.push(*a);
    return matrixAdd(f, stack, pool);
}

const Metadata& matMulAll(NodeStack& stack, NodePool& pool, std::initializer_list<const Metadata*> args) {
    auto f = stack.frame();
    for(const Metadata* a : args) f.push(*a);
    return matrixMul(f, stack, pool);
}

}  // namespace

TEST_CASE("Matrices - Creation, Add, Mul, Pow") {
    {
        NodePool pool;
        NodeStack stack;

        const Metadata& _0 = Integer::getStaticMemoisedPositive(0);
        const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
        const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
        const Metadata& _3 = Integer::getStaticMemoisedPositive(3);
        const Metadata& _4 = Integer::getStaticMemoisedPositive(4);
        const Metadata& _5 = Integer::getStaticMemoisedPositive(5);
        const Metadata& _6 = Integer::getStaticMemoisedPositive(6);
        const Metadata& _8 = Integer::getStaticMemoisedPositive(8);
        const Metadata& _N2 = Integer::getStaticMemoisedNegative(2);
        const Metadata& a = Symbol::createSymbol("a", pool);
        const Metadata& b = Symbol::createSymbol("b", pool);
        const Metadata& c = Symbol::createSymbol("c", pool);
        const Metadata& d = Symbol::createSymbol("d", pool);
        const Metadata& A = Symbol::createSymbol("A", pool);
        const Metadata& B = Symbol::createSymbol("B", pool);
        const Metadata& C = Symbol::createSymbol("C", pool);
        const Metadata& D = Symbol::createSymbol("D", pool);
        const Metadata& n = Symbol::createSymbol("n", pool);

        // Creation
        REQUIRE(createMatrix({{&_0, &_0}, {&_0, &_0}}, pool) == MATRIXZERO);
        REQUIRE(createMatrix({{&_1, &_0}, {&_0, &_1}}, pool) == MATRIXIDENTITY);
        REQUIRE(createMatrix({{&_1, &_0, &_0}, {&_0, &_1, &_0}}, pool) != MATRIXIDENTITY);

        // Addition
        const Metadata& M1 = createMatrix({{&_1, &_2, &_3}, {&_0, &_0, &_0}}, pool);
        const Metadata& M2 = createMatrix({{&_1, &_2, &_3}, {&_1, &_2, &_3}}, pool);
        REQUIRE(matrixAdd(M1, M2, stack, pool) == createMatrix({{&_2, &_4, &_6}, {&_1, &_2, &_3}}, pool));
        REQUIRE(matrixAdd(A, B, stack, pool) == matrixAdd(B, A, stack, pool));
        REQUIRE(matrixAdd(A, A, stack, pool) == matrixScalarMul(_2, A, stack, pool));
        REQUIRE(matrixAdd(A, matrixScalarMul(_2, A, stack, pool), stack, pool) == matrixScalarMul(_3, A, stack, pool));
        REQUIRE(matrixSub(A, A, stack, pool) == MATRIXZERO);
        REQUIRE(matrixAdd(A, MATRIXZERO, stack, pool) == A);
        REQUIRE(matrixSub(M1, M1, stack, pool) == MATRIXZERO);

        // Multiplication (dense numeric & symbolic, anticommutative, distribution, inverses)
        REQUIRE(matrixMul(createMatrix({{&_1, &_2}}, pool), createMatrix({{&_1}, {&_2}}, pool), stack, pool) ==
                createMatrix({{&_5}}, pool));
        REQUIRE(matrixMul(createMatrix({{&_1}, {&_2}}, pool), createMatrix({{&_1, &_2}}, pool), stack, pool) ==
                createMatrix({{&_1, &_2}, {&_2, &_4}}, pool));
        REQUIRE(matrixMul(createMatrix({{&a, &b}}, pool), createMatrix({{&c}, {&d}}, pool), stack, pool) ==
                createMatrix({{&scalarAdd(scalarMul(a, c, stack, pool), scalarMul(b, d, stack, pool), stack, pool)}}, pool));
        REQUIRE(matrixMul(createMatrix({{&a, &_0}, {&_0, &a}}, pool),
                          createMatrix({{&scalarReciprocal(a, stack, pool), &_0}, {&_0, &scalarReciprocal(a, stack, pool)}}, pool),
                          stack, pool) == MATRIXIDENTITY);

        REQUIRE(matrixMul(A, B, stack, pool) != matrixMul(B, A, stack, pool));
        REQUIRE(matrixMul(A, A, stack, pool) == matrixPow(A, _2, stack, pool));
        REQUIRE(matrixMul(A, matrixPow(A, _2, stack, pool), stack, pool) == matrixPow(A, _3, stack, pool));
        REQUIRE(matrixMul(A, matrixAdd(B, C, stack, pool), stack, pool) ==
                matrixAdd(matrixMul(A, B, stack, pool), matrixMul(A, C, stack, pool), stack, pool));
        REQUIRE(matrixMul(matrixAdd(B, C, stack, pool), D, stack, pool) ==
                matrixAdd(matrixMul(B, D, stack, pool), matrixMul(C, D, stack, pool), stack, pool));

        REQUIRE(matrixMul(A, matrixInv(A, stack, pool), stack, pool) == MATRIXIDENTITY);
        REQUIRE(matMulAll(stack, pool, {&A, &B, &matrixInv(B, stack, pool), &matrixInv(A, stack, pool)}) == MATRIXIDENTITY);
        REQUIRE(matrixMul(A, MATRIXZERO, stack, pool) == MATRIXZERO);
        REQUIRE(matMulAll(stack, pool, {&MATRIXIDENTITY, &A, &MATRIXIDENTITY}) == A);
        REQUIRE(matrixScalarMul(_0, A, stack, pool) == MATRIXZERO);
        REQUIRE(matrixScalarMul(_1, A, stack, pool) == A);
        REQUIRE(matrixScalarMul(c, MATRIXZERO, stack, pool) == MATRIXZERO);

        // Powers
        REQUIRE(matrixPow(matrixMul(A, B, stack, pool), _2, stack, pool) == matMulAll(stack, pool, {&A, &B, &A, &B}));
        REQUIRE(matrixPow(matrixMul(A, B, stack, pool), _N2, stack, pool) == matrixInv(matMulAll(stack, pool, {&A, &B, &A, &B}), stack, pool));

        const Metadata& diag2 = createMatrix({{&_2, &_0}, {&_0, &_2}}, pool);
        REQUIRE(matrixPow(diag2, _1, stack, pool) == diag2);
        REQUIRE(matrixPow(diag2, _2, stack, pool) == createMatrix({{&_4, &_0}, {&_0, &_4}}, pool));
        REQUIRE(matrixPow(diag2, _3, stack, pool) == createMatrix({{&_8, &_0}, {&_0, &_8}}, pool));
        const Metadata& _256 = Integer::memoiseIntPositive(256, pool);
        REQUIRE(matrixPow(diag2, _8, stack, pool) == createMatrix({{&_256, &_0}, {&_0, &_256}}, pool));

        const Metadata& abcd = createMatrix({{&a, &b}, {&c, &d}}, pool);
        REQUIRE(matrixPow(abcd, _2, stack, pool) == createMatrix({
            {&scalarAdd(scalarMul(a, a, stack, pool), scalarMul(b, c, stack, pool), stack, pool),
             &scalarAdd(scalarMul(a, b, stack, pool), scalarMul(b, d, stack, pool), stack, pool)},
            {&scalarAdd(scalarMul(c, a, stack, pool), scalarMul(d, c, stack, pool), stack, pool),
             &scalarAdd(scalarMul(c, b, stack, pool), scalarMul(d, d, stack, pool), stack, pool)}
        }, pool));

        REQUIRE(matrixPow(A, _0, stack, pool) == MATRIXIDENTITY);
        REQUIRE(matrixPow(A, _1, stack, pool) == A);
        REQUIRE(matrixPow(MATRIXIDENTITY, n, stack, pool) == MATRIXIDENTITY);
        REQUIRE(matrixPow(MATRIXZERO, n, stack, pool) == MATRIXZERO);
        REQUIRE(matrixPow(matrixPow(A, _2, stack, pool), _3, stack, pool) == matrixPow(A, _6, stack, pool));
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE("Matrices - Transpose, Determinant, Trace, Pseudo-Inverse, Printing") {
    {
        NodePool pool;
        NodeStack stack;

        const Metadata& _0 = Integer::getStaticMemoisedPositive(0);
        const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
        const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
        const Metadata& _3 = Integer::getStaticMemoisedPositive(3);
        const Metadata& _4 = Integer::getStaticMemoisedPositive(4);
        const Metadata& a = Symbol::createSymbol("a", pool);
        const Metadata& b = Symbol::createSymbol("b", pool);
        const Metadata& c = Symbol::createSymbol("c", pool);
        const Metadata& d = Symbol::createSymbol("d", pool);
        const Metadata& A = Symbol::createSymbol("A", pool);
        const Metadata& B = Symbol::createSymbol("B", pool);
        const Metadata& C = Symbol::createSymbol("C", pool);

        // Transpose
        REQUIRE(matrixTranspose(matrixTranspose(A, stack, pool), stack, pool) == A);
        REQUIRE(matrixTranspose(createMatrix({{&_1}, {&_2}, {&_3}}, pool), stack, pool) ==
                createMatrix({{&_1, &_2, &_3}}, pool));
        REQUIRE(matrixTranspose(MATRIXZERO, stack, pool) == MATRIXZERO);
        REQUIRE(matrixTranspose(MATRIXIDENTITY, stack, pool) == MATRIXIDENTITY);
        REQUIRE(matrixTranspose(matAddAll(stack, pool, {&A, &B, &C}), stack, pool) ==
                matAddAll(stack, pool, {&matrixTranspose(A, stack, pool), &matrixTranspose(B, stack, pool), &matrixTranspose(C, stack, pool)}));
        REQUIRE(matrixTranspose(matMulAll(stack, pool, {&A, &B, &C}), stack, pool) ==
                matMulAll(stack, pool, {&matrixTranspose(C, stack, pool), &matrixTranspose(B, stack, pool), &matrixTranspose(A, stack, pool)}));
        REQUIRE(matrixInv(matrixTranspose(A, stack, pool), stack, pool) ==
                matrixTranspose(matrixInv(A, stack, pool), stack, pool));
        REQUIRE(matrixMul(matrixTranspose(A, stack, pool), matrixInv(matrixTranspose(A, stack, pool), stack, pool), stack, pool) == MATRIXIDENTITY);
        REQUIRE(matrixMul(matrixTranspose(A, stack, pool), matrixTranspose(matrixInv(A, stack, pool), stack, pool), stack, pool) == MATRIXIDENTITY);
        REQUIRE(matrixMul(matrixTranspose(matrixPow(A, _2, stack, pool), stack, pool),
                          matrixTranspose(matrixPow(A, _3, stack, pool), stack, pool), stack, pool) ==
                matrixTranspose(matrixPow(A, Integer::memoiseIntPositive(5, pool), stack, pool), stack, pool));
        REQUIRE(matrixTrace(matMulAll(stack, pool, {&matrixTranspose(A, stack, pool), &B, &matrixTranspose(matrixInv(A, stack, pool), stack, pool)}), stack, pool) ==
                matrixTrace(B, stack, pool));

        // Determinant (1x1, 2x2, 4x4 diagonal, symbolic identities)
        const Metadata& M = createMatrix({{&a, &b}, {&c, &d}}, pool);
        REQUIRE(matrixDet(createMatrix({{&a}}, pool), stack, pool) == a);
        REQUIRE(matrixDet(M, stack, pool) == scalarSub(scalarMul(a, d, stack, pool), scalarMul(b, c, stack, pool), stack, pool));
        const Metadata& M4 = createMatrix({
            {&a, &_0, &_0, &_0},
            {&_0, &b, &_0, &_0},
            {&_0, &_0, &c, &_0},
            {&_0, &_0, &_0, &d}
        }, pool);
        REQUIRE(matrixDet(M4, stack, pool) == scalarMul(scalarMul(a, b, stack, pool), scalarMul(c, d, stack, pool), stack, pool));
        REQUIRE(matrixDet(MATRIXIDENTITY, stack, pool) == _1);
        REQUIRE(matrixDet(MATRIXZERO, stack, pool) == _0);
        REQUIRE(matrixDet(matrixTranspose(A, stack, pool), stack, pool) == matrixDet(A, stack, pool));
        REQUIRE(matrixDet(matrixInv(A, stack, pool), stack, pool) == scalarReciprocal(matrixDet(A, stack, pool), stack, pool));
        REQUIRE(matrixDet(matrixMul(A, B, stack, pool), stack, pool) ==
                scalarMul(matrixDet(A, stack, pool), matrixDet(B, stack, pool), stack, pool));
        REQUIRE(matrixDet(matrixScalarMul(_2, M, stack, pool), stack, pool) ==
                scalarMul(_4, matrixDet(M, stack, pool), stack, pool));

        // Trace (cyclic invariance, NOT permutation invariance!)
        REQUIRE(matrixTrace(createMatrix({{&a}}, pool), stack, pool) == a);
        REQUIRE(matrixTrace(M, stack, pool) == scalarAdd(a, d, stack, pool));
        REQUIRE(matrixTrace(matrixTranspose(A, stack, pool), stack, pool) == matrixTrace(A, stack, pool));
        REQUIRE(matrixTrace(matrixMul(A, B, stack, pool), stack, pool) == matrixTrace(matrixMul(B, A, stack, pool), stack, pool));
        REQUIRE(matrixTrace(matMulAll(stack, pool, {&A, &B, &A, &B}), stack, pool) ==
                matrixTrace(matMulAll(stack, pool, {&B, &A, &B, &A}), stack, pool));
        REQUIRE(matrixTrace(matMulAll(stack, pool, {&A, &B, &A}), stack, pool) ==
                matrixTrace(matMulAll(stack, pool, {&A, &A, &B}), stack, pool));
        REQUIRE(matrixTrace(matMulAll(stack, pool, {&A, &B, &C}), stack, pool) ==
                matrixTrace(matMulAll(stack, pool, {&B, &C, &A}), stack, pool));
        REQUIRE(matrixTrace(matMulAll(stack, pool, {&A, &B, &C}), stack, pool) !=
                matrixTrace(matMulAll(stack, pool, {&A, &C, &B}), stack, pool));
        // Similarity invariance of trace: tr(P * B * P⁻¹) == tr(B)
        REQUIRE(matrixTrace(matMulAll(stack, pool, {&A, &B, &matrixInv(A, stack, pool)}), stack, pool) ==
                matrixTrace(B, stack, pool));
        // Arbitrary large & symbolic exponent cyclic trace invariance (no k <= 16 cutoff)
        const Metadata& _100 = Integer::memoiseIntPositive(100, pool);
        const Metadata& _200 = Integer::memoiseIntPositive(200, pool);
        REQUIRE(matrixTrace(matMulAll(stack, pool, {&matrixPow(A, _100, stack, pool), &B, &matrixPow(A, _100, stack, pool)}), stack, pool) ==
                matrixTrace(matrixMul(B, matrixPow(A, _200, stack, pool), stack, pool), stack, pool));
        REQUIRE(matrixTrace(matMulAll(stack, pool, {&matrixPow(A, a, stack, pool), &B, &matrixPow(A, b, stack, pool)}), stack, pool) ==
                matrixTrace(matrixMul(B, matrixPow(A, scalarAdd(a, b, stack, pool), stack, pool), stack, pool), stack, pool));

        // Matrix substitution & elementwise differentiation (re-enabled when calculus is ported)
        // const Metadata& diag_a = createMatrix({{&a, &_0}, {&_0, &a}}, pool);
        // REQUIRE(scalarReplace(diag_a, a, _1, stack, pool) == MATRIXIDENTITY);
        // const Metadata& M_a = createMatrix({{&scalarPow(a, _2, stack, pool), &a}, {&_1, &_0}}, pool);
        // REQUIRE(scalarDerive(M_a, a, stack, pool) == createMatrix({{&scalarMul(_2, a, stack, pool), &_1}, {&_0, &_0}}, pool));

        // Pseudo-inverse
        REQUIRE(matrixPseudoInverse(matrixTranspose(A, stack, pool), stack, pool) ==
                matrixTranspose(matrixPseudoInverse(A, stack, pool), stack, pool));
        REQUIRE(matrixPseudoInverse(matrixScalarMul(_2, A, stack, pool), stack, pool) ==
                matrixScalarMul(scalarReciprocal(_2, stack, pool), matrixPseudoInverse(A, stack, pool), stack, pool));

        // Printer smoke tests
        std::string out;
        appendStringTypeset(out, M);
        REQUIRE(out == "[a, b; c, d]");
        out.clear();
        appendStringTypeset(out, matrixTranspose(A, stack, pool));
        REQUIRE(out == "Aᵀ");
        out.clear();
        appendStringTypeset(out, matrixDet(A, stack, pool));
        REQUIRE(out == "|A|");
        out.clear();
        appendStringTypeset(out, matrixTrace(A, stack, pool));
        REQUIRE(out == "tr(A)");
        out.clear();
        appendStringTypeset(out, matrixNeg(A, stack, pool));
        REQUIRE(out == "-A");
        out.clear();
        appendStringTypeset(out, matrixSub(A, B, stack, pool));
        REQUIRE((out == "A - B" || out == "-B + A"));
        out.clear();
        appendStringTypeset(out, matrixSub(A, matrixScalarMul(_2, B, stack, pool), stack, pool));
        REQUIRE((out == "A - 2*B" || out == "-2*B + A"));
        out.clear();
        appendStringTypeset(out, matrixPow(matrixTranspose(A, stack, pool), _2, stack, pool));
        REQUIRE(out == "(Aᵀ)⁜^⏴2⏵");
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}
