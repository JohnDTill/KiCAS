#include <catch2/catch_test_macros.hpp>
#include <catch2/benchmark/catch_benchmark.hpp>

#include "ki_cas_node_integers.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_rationals.h"
#include "ki_cas_node_symbol.h"
#include "ki_cas_scalar_algebra.h"

using namespace KiCAS2;
using namespace KiCAS2::Node;

TEST_CASE("Scalar Algebra Benchmarks") {
    SECTION("Polynomial expansion: (x + y + z)^3") {
        BENCHMARK_ADVANCED("(x + y + z)^3 (warm pool)")(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            NodeStack stack;
            const Metadata& x = Symbol::createSymbol("x", pool);
            const Metadata& y = Symbol::createSymbol("y", pool);
            const Metadata& z = Symbol::createSymbol("z", pool);
            const Metadata& _3 = Integer::getStaticMemoisedPositive(3);
            const Metadata* terms[3] = {&x, &y, &z};
            const Metadata& sum = scalarAdd(terms, stack, pool);

            meter.measure([&]() {
                return &scalarPow(sum, _3, stack, pool);
            });
        };
    }

    SECTION("Collect like terms: 20 terms in 4 variables") {
        BENCHMARK_ADVANCED("scalarAdd 20 terms (4 unique vars)")(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            NodeStack stack;
            const Metadata* vars[4] = {
                &Symbol::createSymbol("a", pool).metadata,
                &Symbol::createSymbol("b", pool).metadata,
                &Symbol::createSymbol("c", pool).metadata,
                &Symbol::createSymbol("d", pool).metadata,
            };
            const Metadata* terms[20];
            for(int i = 0; i < 20; ++i)
                terms[i] = &scalarMul(Integer::getStaticMemoisedPositive(i + 1), *vars[i % 4], stack, pool);

            meter.measure([&]() {
                return &scalarAdd(terms, stack, pool);
            });
        };
    }

    SECTION("Distribution: (x + y)(x + z)(y + z)") {
        BENCHMARK_ADVANCED("(x + y)(x + z)(y + z) (warm pool)")(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            NodeStack stack;
            const Metadata& x = Symbol::createSymbol("x", pool);
            const Metadata& y = Symbol::createSymbol("y", pool);
            const Metadata& z = Symbol::createSymbol("z", pool);
            const Metadata& xy = scalarAdd(x, y, stack, pool);
            const Metadata& xz = scalarAdd(x, z, stack, pool);
            const Metadata& yz = scalarAdd(y, z, stack, pool);
            const Metadata* factors[3] = {&xy, &xz, &yz};

            meter.measure([&]() {
                return &scalarMul(factors, stack, pool);
            });
        };
    }

    SECTION("Fraction cross-multiplication: a/c + b/d") {
        BENCHMARK_ADVANCED("a/c + b/d (warm pool)")(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            NodeStack stack;
            const Metadata& a = Symbol::createSymbol("a", pool);
            const Metadata& b = Symbol::createSymbol("b", pool);
            const Metadata& c = Symbol::createSymbol("c", pool);
            const Metadata& d = Symbol::createSymbol("d", pool);
            const Metadata& ac = scalarDiv(a, c, stack, pool);
            const Metadata& bd = scalarDiv(b, d, stack, pool);

            meter.measure([&]() {
                return &scalarAdd(ac, bd, stack, pool);
            });
        };
    }

    SECTION("Exact root reduction: 8^(1/6) -> 2^(1/2)") {
        BENCHMARK_ADVANCED("8^(1/6) (warm pool)")(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            NodeStack stack;
            const Metadata& _8 = Integer::getStaticMemoisedPositive(8);
            const Metadata& sixth = Rational::getStaticMemoisedPositive(1, 6);

            meter.measure([&]() {
                return &scalarPow(_8, sixth, stack, pool);
            });
        };
    }

    SECTION("FLINT polynomial GCD: (x^2 - 1) / (x + 1)") {
        BENCHMARK_ADVANCED("(x^2 - 1) / (x + 1) (FLINT GCD)")(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            NodeStack stack;
            const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
            const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
            const Metadata& x = Symbol::createSymbol("x", pool);
            const Metadata& num = scalarSub(scalarPow(x, _2, stack, pool), _1, stack, pool);
            const Metadata& den = scalarAdd(x, _1, stack, pool);

            meter.measure([&]() {
                return &scalarDiv(num, den, stack, pool);
            });
        };
    }

    SECTION("FLINT polynomial sqrt: sqrt(x^2 + 2xy + y^2)") {
        BENCHMARK_ADVANCED("sqrt(x^2 + 2xy + y^2) (FLINT sqrt)")(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            NodeStack stack;
            const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
            const Metadata& x = Symbol::createSymbol("x", pool);
            const Metadata& y = Symbol::createSymbol("y", pool);
            const Metadata& poly = scalarPow(scalarAdd(x, y, stack, pool), _2, stack, pool);

            meter.measure([&]() {
                return &scalarSqrt(poly, stack, pool);
            });
        };
    }
}
