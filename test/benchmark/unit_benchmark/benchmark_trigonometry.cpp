#include <catch2/benchmark/catch_benchmark.hpp>
#include <catch2/catch_test_macros.hpp>

#include "ki_cas_node_integers.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_rationals.h"
#include "ki_cas_node_symbol.h"
#include "ki_cas_scalar_algebra.h"
#include "ki_cas_static_compound_nodes.h"
#include "ki_cas_trigonometry.h"

using namespace KiCAS2;
using namespace KiCAS2::Node;

TEST_CASE("Trigonometry benchmarks", "[!benchmark][Trigonometry]") {
    NodePool pool;
    NodeStack stack;

    const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
    const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
    const Metadata& _3 = Integer::getStaticMemoisedPositive(3);
    const Metadata& _4 = Integer::getStaticMemoisedPositive(4);
    const Metadata& x = Symbol::createSymbol("x", pool);
    const Metadata& y = Symbol::createSymbol("y", pool);

    BENCHMARK("sin²(x) + cos²(x) ⇒ 1") {
        const Metadata& res = scalarAdd(
            scalarPow(scalarSin(x, stack, pool), _2, stack, pool),
            scalarPow(scalarCos(x, stack, pool), _2, stack, pool),
            stack, pool);
        return &res;
    };

    BENCHMARK("sin²(x)sin²(y) + cos²(x)sin²(y) + sin²(x)cos²(y) + cos²(x)cos²(y) ⇒ 1") {
        auto sum = stack.frame();
        sum.push(scalarMul(
            scalarPow(scalarSin(x, stack, pool), _2, stack, pool),
            scalarPow(scalarSin(y, stack, pool), _2, stack, pool),
            stack, pool));
        sum.push(scalarMul(
            scalarPow(scalarCos(x, stack, pool), _2, stack, pool),
            scalarPow(scalarSin(y, stack, pool), _2, stack, pool),
            stack, pool));
        sum.push(scalarMul(
            scalarPow(scalarSin(x, stack, pool), _2, stack, pool),
            scalarPow(scalarCos(y, stack, pool), _2, stack, pool),
            stack, pool));
        sum.push(scalarMul(
            scalarPow(scalarCos(x, stack, pool), _2, stack, pool),
            scalarPow(scalarCos(y, stack, pool), _2, stack, pool),
            stack, pool));
        const Metadata& res = scalarAdd(sum, stack, pool);
        return &res;
    };

    BENCHMARK("sec²(x) - tan²(x) ⇒ 1") {
        const Metadata& res = scalarSub(
            scalarPow(scalarSec(x, stack, pool), _2, stack, pool),
            scalarPow(scalarTan(x, stack, pool), _2, stack, pool),
            stack, pool);
        return &res;
    };

    BENCHMARK("4*cos³(x) - 3*cos(x) ⇒ cos(3x)") {
        const Metadata& res = scalarSub(
            scalarMul(_4, scalarPow(scalarCos(x, stack, pool), _3, stack, pool), stack, pool),
            scalarMul(_3, scalarCos(x, stack, pool), stack, pool),
            stack, pool);
        return &res;
    };

    const Metadata& angle = scalarMul(PI, Rational::memoiseRationalPositiveAlreadyReduced(NativeRational(7, 3), pool), stack, pool);
    BENCHMARK("cos(7π/3) exact angle ⇒ 1/2") {
        const Metadata& res = scalarCos(angle, stack, pool);
        return &res;
    };

    BENCHMARK("cos(π/12) exact angle ⇒ √(3/8) + √(1/8)") {
        const Metadata& res = scalarCos(PI_OVER_12, stack, pool);
        return &res;
    };

    BENCHMARK("arccos(cos(π/12)) exact inverse ⇒ π/12") {
        const Metadata& res = scalarArccos(COS_PI_OVER_12, stack, pool);
        return &res;
    };

    (void)_1;
}
