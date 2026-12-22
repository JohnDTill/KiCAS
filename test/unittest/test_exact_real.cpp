#include <catch2/catch_test_macros.hpp>

#include "ki_cas_big_num_wrapper.h"
#include "ki_cas_exact_real.h"
#include "ki_cas_integer_factor.h"
#include "ki_cas_node_floats.h"
#include "ki_cas_node_integers.h"

#include <cmath>
#include "ki_cas_node_pool.h"
#include "ki_cas_node_rationals.h"
#include "ki_cas_printer.h"

#include <limits>
#include <string>
#include <vector>

using namespace KiCAS2;
using namespace KiCAS2::Node;

namespace {

bool isPrimeU64(uint64_t n) {
    if(n < 2) return false;
    if(n % 2 == 0) return n == 2;
    for(uint64_t d = 3; d * d <= n; d += 2)
        if(n % d == 0) return false;
    return true;
}

std::string nodeStr(const Metadata& n) {
    std::string out;
    appendStringTypeset(out, n);
    return out;
}

}  // namespace

TEST_CASE("Integer Factorisation") {
    std::vector<PrimePower> factors;

    SECTION("All integers 1..1000 (covers both 256-byte SPF table and FLINT n_factor)") {
        for(uint64_t n = 1; n <= 1000; ++n){
            factors.clear();
            factorU64(n, factors);
            uint64_t prod = 1;
            uint64_t prev_p = 0;
            for(const auto& [p, e] : factors){
                REQUIRE(p > prev_p);
                REQUIRE(isPrimeU64(p));
                REQUIRE(e >= 1);
                prev_p = p;
                for(uint32_t k = 0; k < e; ++k) prod *= p;
            }
            REQUIRE(prod == n);
        }
    }

    SECTION("Large 64-bit composites") {
        constexpr uint64_t p1 = 1000000007ULL;
        constexpr uint64_t p2 = 1000000009ULL;
        factors.clear();
        factorU64(p1 * p2, factors);
        REQUIRE(factors.size() == 2);
        REQUIRE(factors[0] == PrimePower{p1, 1});
        REQUIRE(factors[1] == PrimePower{p2, 1});
    }

    SECTION("Big integer factorisation via FLINT") {
        mpz_t big;
        mpz_init_set_ui(big, 1);
        mpz_mul_2exp(big, big, 70);  // 2^70
        mpz_mul_ui(big, big, 9);     // 2^70 * 3^2
        mpz_mul_ui(big, big, 5);     // 2^70 * 3^2 * 5

        factors.clear();
        REQUIRE(factorMpzIfU64Primes(*big, factors));
        REQUIRE(factors.size() == 3);
        REQUIRE(factors[0] == PrimePower{2, 70});
        REQUIRE(factors[1] == PrimePower{3, 2});
        REQUIRE(factors[2] == PrimePower{5, 1});

        mpz_clear(big);
        LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
    }
}

TEST_CASE("ExactReal - Widening Ladder and Arithmetic") {
    SECTION("Int32 -> Int64 -> BigInt widening and cancellation") {
        NodePool pool;

        ExactReal x(static_cast<int64_t>(UINT32_MAX));
        REQUIRE(x.getTag() == ExactReal::Tag::Int32Pos);

        x += ExactReal(1);
        REQUIRE(x.getTag() == ExactReal::Tag::Int64Pos);
        REQUIRE(nodeStr(x.memoise(pool)) == "4294967296");

        x -= ExactReal(1);
        REQUIRE(x.getTag() == ExactReal::Tag::Int32Pos);
        REQUIRE(nodeStr(x.memoise(pool)) == "4294967295");

        ExactReal big = ExactReal::fromNode(Integer::memoiseIntPositive(UINT64_MAX, pool));
        REQUIRE(big.getTag() == ExactReal::Tag::Int64Pos);
        big += ExactReal(1);
        REQUIRE(big.getTag() == ExactReal::Tag::BigInt);
        REQUIRE(nodeStr(big.memoise(pool)) == "18446744073709551616");

        // 64x64 -> 128-bit -> BigInt
        ExactReal prod(INT64_MAX);
        prod *= ExactReal(INT64_MAX);
        REQUIRE(prod.getTag() == ExactReal::Tag::BigInt);
        REQUIRE(nodeStr(prod.memoise(pool)) == "85070591730234615847396907784232501249");
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());

    SECTION("Rat32 overflow-free 64-bit arithmetic and boundary widening") {
        NodePool pool;

        ExactReal a = ExactReal::fromRational(1, 2);
        ExactReal b = ExactReal::fromRational(1, 3);
        REQUIRE(a.getTag() == ExactReal::Tag::Rat32Pos);
        a += b;
        REQUIRE(a.getTag() == ExactReal::Tag::Rat32Pos);
        REQUIRE(a.memoise(pool) == Rational::getStaticMemoisedPositive(5, 6));

        // Rat32 + Rat32 -> 1 (delayed normalisation: isOne() is true immediately, reduce() demotes to Int32Pos)
        a += ExactReal::fromRational(1, 6);
        REQUIRE(a.isOne());
        REQUIRE(a.isInteger());
        a.reduce();
        REQUIRE(a.getTag() == ExactReal::Tag::Int32Pos);
        REQUIRE(a.isOne());

        // Rat32 + Int32 (coprime fast path)
        ExactReal c = ExactReal::fromRational(2, 5);
        c += ExactReal(3);
        REQUIRE(c.getTag() == ExactReal::Tag::Rat32Pos);
        REQUIRE(c.memoise(pool) == Rational::getStaticMemoisedPositive(17, 5));

        // Rat32 boundary: (2^31 - 1)/(2^31 - 2) + (2^31 - 1)/(2^31 - 3)
        constexpr int32_t m = INT32_MAX;
        ExactReal r1 = ExactReal::fromRational(m, static_cast<uint64_t>(m - 1));
        ExactReal r2 = ExactReal::fromRational(m, static_cast<uint64_t>(m - 2));
        REQUIRE(r1.getTag() == ExactReal::Tag::Rat32Pos);
        REQUIRE(r2.getTag() == ExactReal::Tag::Rat32Pos);
        r1 += r2;
        REQUIRE(r1.getTag() == ExactReal::Tag::Rat64Pos);
        // Verify exactness against GMP
        mpq_t q1, q2;
        mpq_init(q1); mpq_init(q2);
        mpq_set_si(q1, m, static_cast<unsigned long>(m - 1));
        mpq_set_si(q2, m, static_cast<unsigned long>(m - 2));
        mpq_add(q1, q1, q2);
        const Metadata& expected = Rational::memoiseRatWithCopy(*q1, pool);
        mpq_clear(q1); mpq_clear(q2);
        REQUIRE(r1.memoise(pool) == expected);
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());

    SECTION("Rat64 -> BigRat promotion and BigInt + Rat32 in-place promotion") {
        NodePool pool;

        ExactReal big_int(INT64_MAX);
        big_int *= ExactReal(4);
        REQUIRE(big_int.getTag() == ExactReal::Tag::BigInt);

        // BigInt + Rat32 promotes in-place to BigRat
        big_int += ExactReal::fromRational(1, 3);
        REQUIRE(big_int.getTag() == ExactReal::Tag::BigRat);

        // Subtract back to 0 -> memoises to TypeZero!
        ExactReal big_copy(INT64_MAX);
        big_copy *= ExactReal(4);
        big_copy += ExactReal::fromRational(1, 3);
        big_int -= big_copy;
        REQUIRE(big_int.isZero());
        REQUIRE(big_int.memoise(pool) == Integer::getStaticMemoisedPositive(0));
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());

    SECTION("Division, inversion, and negation") {
        NodePool pool;

        ExactReal x(6);
        x /= ExactReal(4);
        REQUIRE(x.memoise(pool) == Rational::getStaticMemoisedPositive(3, 2));

        x.invert();
        REQUIRE(x.memoise(pool) == Rational::getStaticMemoisedPositive(2, 3));

        x.negate();
        REQUIRE(x.memoise(pool) == Rational::getStaticMemoisedNegative(2, 3));
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());

    SECTION("Direct node folding (addNode / mulNode)") {
        NodePool pool;

        const Metadata& n1 = Integer::getStaticMemoisedPositive(5);
        const Metadata& n2 = Integer::getStaticMemoisedNegative(2);
        const Metadata& r1 = Rational::getStaticMemoisedPositive(1, 3);
        const Metadata& r2 = Rational::getStaticMemoisedNegative(5, 6);

        ExactReal sum(0);
        sum.addNode(n1);
        sum.addNode(n2);
        sum.addNode(r1);
        sum.addNode(r2);
        // 5 - 2 + 1/3 - 5/6 = 3 - 1/2 = 5/2
        REQUIRE(sum.memoise(pool) == Rational::getStaticMemoisedPositive(5, 2));

        ExactReal prod(1);
        prod.mulNode(n1);
        prod.mulNode(n2);
        prod.mulNode(r1);
        prod.mulNode(r2);
        // 5 * (-2) * (1/3) * (-5/6) = 50/18 = 25/9
        REQUIRE(prod.memoise(pool) == Rational::getStaticMemoisedPositive(25, 9));
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());

    SECTION("Equal-denominator, shared-factor, and boundary rational addition paths") {
        NodePool pool;

        // Rat32 equal denominator: cancellation to 0, reduction to Int32, and > INT32_MAX numerator sum
        ExactReal eq32 = ExactReal::fromRational(5, 12);
        eq32 += ExactReal::fromRational(-5, 12);
        REQUIRE(eq32.isZero());

        ExactReal eq32_int = ExactReal::fromRational(5, 6);
        eq32_int += ExactReal::fromRational(7, 6);
        REQUIRE(eq32_int.memoise(pool) == Integer::getStaticMemoisedPositive(2));

        ExactReal eq32_wide = ExactReal::fromRational(static_cast<int64_t>(UINT32_MAX - 1), UINT32_MAX);
        eq32_wide += ExactReal::fromRational(static_cast<int64_t>(UINT32_MAX - 1), UINT32_MAX);
        REQUIRE(eq32_wide.getTag() == ExactReal::Tag::Rat64Pos);
        REQUIRE(eq32_wide.memoise(pool) ==
                Rational::memoiseRationalPositiveAlreadyReduced(
                    NativeRational(2ULL * (UINT32_MAX - 1), UINT32_MAX), pool));

        // Rat32 shared-factor g > 1 where |new_num| > UINT32_MAX
        // d1 = 2 * 1000003 = 2000006, d2 = 2 * 1000033 = 2000066 (g = 2)
        ExactReal sh32 = ExactReal::fromRational(1000001, 2000006);
        sh32 += ExactReal::fromRational(1000031, 2000066);
        mpq_t q_a, q_b;
        mpq_init(q_a); mpq_init(q_b);
        mpq_set_si(q_a, 1000001, 2000006);
        mpq_set_si(q_b, 1000031, 2000066);
        mpq_add(q_a, q_a, q_b);
        REQUIRE(sh32.memoise(pool) == Rational::memoiseRatWithCopy(*q_a, pool));
        mpq_clear(q_a); mpq_clear(q_b);

        // Rat64 equal denominator: same-sign sum > UINT64_MAX promoting to BigRat
        constexpr uint64_t prime_den64 = 4294967291ULL;  // 2^32 - 5 (prime)
        ExactReal eq64 = ExactReal::fromNode(
            Rational::memoiseRationalPositiveAlreadyReduced(NativeRational(UINT64_MAX - 1, prime_den64), pool));
        eq64 += ExactReal::fromNode(
            Rational::memoiseRationalPositiveAlreadyReduced(NativeRational(UINT64_MAX - 2, prime_den64), pool));
        REQUIRE(eq64.getTag() == ExactReal::Tag::BigRat);
        (void)eq64.memoise(pool);

        // Rat64 shared-factor g > 1
        ExactReal sh64_a = ExactReal::fromRational(1, 6000000002ULL);  // 2 * 3000000001
        ExactReal sh64_b = ExactReal::fromRational(1, 6000000038ULL);  // 2 * 3000000019
        sh64_a += sh64_b;
        REQUIRE(sh64_a.getTag() == ExactReal::Tag::Rat64Pos);
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());

    SECTION("FloatingPoint absorption, stickiness, and Zero*Float rules") {
        NodePool pool;

        // Float absorbs exact rational and stays sticky even at 0.0
        ExactReal f = ExactReal::fromRational(1, 2);
        f += ExactReal(static_cast<FloatingPoint>(1.5));
        REQUIRE(f.getTag() == ExactReal::Tag::Float);
        REQUIRE(FloatNode::downcast(f.memoise(pool)).payload == static_cast<FloatingPoint>(2.0));

        f -= ExactReal(2);
        REQUIRE(f.getTag() == ExactReal::Tag::Float);
        REQUIRE(f.isZero());
        REQUIRE(!f.isInteger());

        // Zero * finite Float -> exact Zero
        ExactReal z(0);
        z *= ExactReal(static_cast<FloatingPoint>(3.5));
        REQUIRE(z.getTag() == ExactReal::Tag::Zero);

        // finite Float * Zero -> exact Zero
        ExactReal f2(static_cast<FloatingPoint>(3.5));
        f2 *= ExactReal(0);
        REQUIRE(f2.getTag() == ExactReal::Tag::Zero);

        // Zero * Inf / NaN -> Float(NaN)
        ExactReal z_inf(0);
        z_inf *= ExactReal(std::numeric_limits<FloatingPoint>::infinity());
        REQUIRE(z_inf.getTag() == ExactReal::Tag::Float);
        REQUIRE(std::isnan(FloatNode::downcast(z_inf.memoise(pool)).payload));

        ExactReal inf_z(std::numeric_limits<FloatingPoint>::infinity());
        inf_z *= ExactReal(0);
        REQUIRE(inf_z.getTag() == ExactReal::Tag::Float);
        REQUIRE(std::isnan(FloatNode::downcast(inf_z.memoise(pool)).payload));

        // BigInt / BigRat + Float frees GMP cleanly
        ExactReal big(INT64_MAX);
        big *= ExactReal(INT64_MAX);
        REQUIRE(big.getTag() == ExactReal::Tag::BigInt);
        big.addNode(Float::memoiseFloat(static_cast<FloatingPoint>(1.0), pool));
        REQUIRE(big.getTag() == ExactReal::Tag::Float);

        // Direct node folding with FloatNode
        ExactReal nf(0);
        nf.addNode(Integer::getStaticMemoisedPositive(3));
        nf.addNode(Float::memoiseFloat(static_cast<FloatingPoint>(0.25), pool));
        nf.mulNode(Rational::getStaticMemoisedPositive(1, 2));
        REQUIRE(nf.getTag() == ExactReal::Tag::Float);
        REQUIRE(FloatNode::downcast(nf.memoise(pool)).payload == static_cast<FloatingPoint>(1.625));
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}
