#include <catch2/catch_test_macros.hpp>
#include <catch2/benchmark/catch_benchmark.hpp>

#include "ki_cas_exact_real.h"
#include "ki_cas_integer_factor.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_rationals.h"

#include <vector>

using namespace KiCAS2;
using namespace KiCAS2::Node;

TEST_CASE("ExactReal Benchmarks") {
    SECTION("Fold 200 Int32 nodes (addNode)") {
        NodePool pool;
        std::vector<const Metadata*> nodes;
        for(uint64_t i = 1; i <= 200; ++i)
            nodes.push_back(&Integer::memoiseIntPositive(i, pool).metadata);

        BENCHMARK("addNode x200 Int32") {
            ExactReal acc(0);
            for(const Metadata* n : nodes) acc.addNode(*n);
            return acc.isZero();
        };
    }

    SECTION("Fold 100 Rat32 nodes (addNode & mulNode)") {
        NodePool pool;
        std::vector<const Metadata*> nodes;
        for(uint64_t i = 1; i <= 100; ++i)
            nodes.push_back(&Rational::memoiseRationalPositive(NativeRational(i, 6), pool));

        BENCHMARK("addNode x100 Rat32 (den=6)") {
            ExactReal acc(0);
            for(const Metadata* n : nodes) acc.addNode(*n);
            return acc.isZero();
        };

        std::vector<const Metadata*> mul_nodes;
        for(uint64_t i = 1; i <= 12; ++i)
            mul_nodes.push_back(&Rational::memoiseRationalPositive(NativeRational(i, i + 1), pool));

        BENCHMARK("mulNode x12 telescoping Rat32") {
            ExactReal acc(1);
            for(const Metadata* n : mul_nodes) acc.mulNode(*n);
            return acc.isZero();
        };
    }

    SECTION("64-bit and BigInt / BigRat widening") {
        NodePool pool;
        const Metadata& big64 = Integer::memoiseIntPositive(1000000000000ULL, pool);

        BENCHMARK("addNode x50 Int64") {
            ExactReal acc(0);
            for(int i = 0; i < 50; ++i) acc.addNode(big64);
            return acc.isZero();
        };

        std::vector<const Metadata*> rat64_nodes;
        for(uint64_t i = 1; i <= 50; ++i){
            const uint64_t num = 3000000000ULL + i * 2ULL;
            const uint64_t den = 3000000001ULL;
            rat64_nodes.push_back(&((i & 1)
                ? Rational::memoiseRationalPositive(NativeRational(num, den), pool)
                : Rational::memoiseRationalNegative(NativeRational(num, den), pool)));
        }

        BENCHMARK("addNode x50 Rat64 (alternating sign)") {
            ExactReal acc(0);
            for(const Metadata* n : rat64_nodes) acc.addNode(*n);
            return acc.isZero();
        };

        const Metadata& pos_i64 = Integer::memoiseIntPositive(2500000000ULL, pool);
        const Metadata& neg_i64 = Integer::memoiseIntNegative(2500000000ULL, pool);
        BENCHMARK("addNode x50 Rat64 + Int64 (alternating sign)") {
            ExactReal acc = ExactReal::fromRational(3000000000LL, 3000000001ULL);
            for(int i = 0; i < 50; ++i) acc.addNode((i & 1) ? neg_i64 : pos_i64);
            return acc.isZero();
        };

        BENCHMARK("Int64 -> BigInt -> BigRat widening") {
            ExactReal acc(INT64_MAX);
            acc *= ExactReal(INT64_MAX);
            acc += ExactReal::fromRational(1, 3);
            return acc.isZero();
        };
    }

    SECTION("Integer Factorisation") {
        std::vector<PrimePower> factors;
        factors.reserve(16);

        BENCHMARK("factorU64 n=1..255 (SPF table)") {
            size_t total = 0;
            for(uint64_t n = 2; n <= 255; ++n){
                factors.clear();
                factorU64(n, factors);
                total += factors.size();
            }
            return total;
        };

        BENCHMARK("factorU64 64-bit semiprime (FLINT n_factor)") {
            factors.clear();
            factorU64(1000000007ULL * 1000000009ULL, factors);
            return factors.size();
        };
    }
}
