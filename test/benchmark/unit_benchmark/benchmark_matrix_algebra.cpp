#include <catch2/benchmark/catch_benchmark.hpp>
#include <catch2/catch_test_macros.hpp>

#include "ki_cas_matrix_algebra.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_symbol.h"

using namespace KiCAS2;
using namespace KiCAS2::Node;

TEST_CASE("Matrix Algebra benchmarks", "[!benchmark][Matrix]") {
    NodePool pool;
    NodeStack stack;

    const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
    const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
    const Metadata& _3 = Integer::getStaticMemoisedPositive(3);
    const Metadata& a = Symbol::createSymbol("a", pool);
    const Metadata& b = Symbol::createSymbol("b", pool);
    const Metadata& c = Symbol::createSymbol("c", pool);
    const Metadata& d = Symbol::createSymbol("d", pool);
    const Metadata& A = Symbol::createSymbol("A", pool);
    const Metadata& B = Symbol::createSymbol("B", pool);
    const Metadata& C = Symbol::createSymbol("C", pool);

    const Metadata& M = createMatrix({{&a, &b}, {&c, &d}}, pool);
    const Metadata& M3 = createMatrix({
        {&a, &b, &_1},
        {&c, &d, &_2},
        {&_1, &_2, &_3}
    }, pool);

    BENCHMARK("2x2 symbolic matrix square M²") {
        const Metadata& res = matrixPow(M, _2, stack, pool);
        return &res;
    };

    BENCHMARK("3x3 symbolic determinant") {
        const Metadata& res = matrixDet(M3, stack, pool);
        return &res;
    };

    const Metadata& prod_abc = matrixMul(matrixMul(A, B, stack, pool), C, stack, pool);
    BENCHMARK("tr(A*B*C) cyclic canonicalisation") {
        const Metadata& res = matrixTrace(prod_abc, stack, pool);
        return &res;
    };

    BENCHMARK("A * B * B⁻¹ * A⁻¹ ⇒ 𝕀") {
        auto f = stack.frame();
        f.push(A);
        f.push(B);
        f.push(matrixInv(B, stack, pool));
        f.push(matrixInv(A, stack, pool));
        const Metadata& res = matrixMul(f, stack, pool);
        return &res;
    };
}
