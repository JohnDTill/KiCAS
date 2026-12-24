#include <catch2/benchmark/catch_benchmark.hpp>
#include <catch2/catch_test_macros.hpp>

#include "ki_cas_calculus.h"
#include "ki_cas_exponential.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_symbol.h"
#include "ki_cas_scalar_algebra.h"
#include "ki_cas_trigonometry.h"

using namespace KiCAS2;
using namespace KiCAS2::Node;

TEST_CASE("Calculus benchmarks", "[!benchmark][Calculus]") {
    NodePool pool;
    NodeStack stack;

    const Metadata& _0 = Integer::getStaticMemoisedPositive(0);
    const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
    const Metadata& _3 = Integer::getStaticMemoisedPositive(3);
    const Metadata& _4 = Integer::getStaticMemoisedPositive(4);
    const Metadata& x = Symbol::createSymbol("x", pool);

    const Metadata& tan_x = scalarTan(x, stack, pool);
    BENCHMARK("d/dx tan(x) ⇒ sec²(x)") {
        const Metadata& res = scalarDerive(tan_x, x, stack, pool);
        return &res;
    };

    const Metadata& xx = scalarPow(x, x, stack, pool);
    BENCHMARK("d/dx x^x ⇒ x^x*(1 + ln(x))") {
        const Metadata& res = scalarDerive(xx, x, stack, pool);
        return &res;
    };

    const Metadata& cos4 = scalarPow(scalarCos(x, stack, pool), _4, stack, pool);
    BENCHMARK("∫ cos⁴(x) dx") {
        const Metadata& res = scalarIntegrate(cos4, x, stack, pool);
        return &res;
    };

    BENCHMARK("∫₀^(π/2) cos(x) dx ⇒ 1") {
        const Metadata& res = scalarDefiniteIntegral(
            scalarCos(x, stack, pool), x, _0, scalarDiv(PI, _2, stack, pool), stack, pool);
        return &res;
    };

    const Metadata& poly = scalarAdd(
        scalarPow(x, _3, stack, pool),
        scalarAdd(scalarMul(_2, scalarPow(x, _2, stack, pool), stack, pool), x, stack, pool),
        stack, pool);
    BENCHMARK("replace(x³ + 2x² + x, x -> 3)") {
        const Metadata& res = scalarReplace(poly, x, _3, stack, pool);
        return &res;
    };
}
