#include <catch2/benchmark/catch_benchmark.hpp>
#include <catch2/catch_test_macros.hpp>

#include "ki_cas_integer_functions.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_rationals.h"

using namespace KiCAS2;
using namespace KiCAS2::Node;

TEST_CASE("Integer Functions benchmarks", "[!benchmark][IntegerFunctions]") {
    NodePool pool;

    const Metadata& _20 = Integer::memoiseIntPositive(20, pool);
    const Metadata& _30 = Integer::memoiseIntPositive(30, pool);
    const Metadata& _40 = Integer::memoiseIntPositive(40, pool);
    const Metadata& _80 = Integer::memoiseIntPositive(80, pool);
    const Metadata& q7_3 = Rational::memoiseRationalPositiveAlreadyReduced(NativeRational(7, 3), pool);

    BENCHMARK("20! (native table)") {
        const Metadata& res = scalarFactorial(_20, pool);
        return &res;
    };

    BENCHMARK("30! (GMP)") {
        const Metadata& res = scalarFactorial(_30, pool);
        return &res;
    };

    BENCHMARK("C(80, 40) (GMP)") {
        const Metadata& res = scalarBinomial(_80, _40, pool);
        return &res;
    };

    BENCHMARK("ceil(7/3)") {
        const Metadata& res = scalarCeil(q7_3, pool);
        return &res;
    };
}
