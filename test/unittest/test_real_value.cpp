#include <catch2/catch_test_macros.hpp>

#include "ki_cas_real_value.h"

#include "ki_cas_big_num_wrapper.h"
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

TEST_CASE("RealValue - Widening Ladder and Arithmetic") {
    SECTION("Int32 -> Int64 -> BigInt widening and cancellation") {
        NodePool pool;

        RealValue x(static_cast<int64_t>(UINT32_MAX));
        REQUIRE(x.getTag() == RealValue::Tag::Int32Pos);

        x += RealValue(1);
        REQUIRE(x.getTag() == RealValue::Tag::Int64Pos);
        REQUIRE(nodeStr(x.memoise(pool)) == "4294967296");

        x -= RealValue(1);
        REQUIRE(x.getTag() == RealValue::Tag::Int32Pos);
        REQUIRE(nodeStr(x.memoise(pool)) == "4294967295");

        RealValue big = RealValue::fromNode(Integer::memoiseIntPositive(UINT64_MAX, pool));
        REQUIRE(big.getTag() == RealValue::Tag::Int64Pos);
        big += RealValue(1);
        REQUIRE(big.getTag() == RealValue::Tag::BigInt);
        REQUIRE(nodeStr(big.memoise(pool)) == "18446744073709551616");

        // 64x64 -> 128-bit -> BigInt
        RealValue prod(INT64_MAX);
        prod *= RealValue(INT64_MAX);
        REQUIRE(prod.getTag() == RealValue::Tag::BigInt);
        REQUIRE(nodeStr(prod.memoise(pool)) == "85070591730234615847396907784232501249");
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());

    SECTION("Rat32 overflow-free 64-bit arithmetic and boundary widening") {
        NodePool pool;

        RealValue a = RealValue::fromRational(1, 2);
        RealValue b = RealValue::fromRational(1, 3);
        REQUIRE(a.getTag() == RealValue::Tag::Rat32Pos);
        a += b;
        REQUIRE(a.getTag() == RealValue::Tag::Rat32Pos);
        REQUIRE(a.memoise(pool) == Rational::getStaticMemoisedPositive(5, 6));

        // Rat32 + Rat32 -> 1 (delayed normalisation: isOne() is true immediately, reduce() demotes to Int32Pos)
        a += RealValue::fromRational(1, 6);
        REQUIRE(a.isOne());
        REQUIRE(a.isInteger());
        a.reduce();
        REQUIRE(a.getTag() == RealValue::Tag::Int32Pos);
        REQUIRE(a.isOne());

        // Rat32 + Int32 (coprime fast path)
        RealValue c = RealValue::fromRational(2, 5);
        c += RealValue(3);
        REQUIRE(c.getTag() == RealValue::Tag::Rat32Pos);
        REQUIRE(c.memoise(pool) == Rational::getStaticMemoisedPositive(17, 5));

        // Rat32 boundary: (2^31 - 1)/(2^31 - 2) + (2^31 - 1)/(2^31 - 3)
        constexpr int32_t m = INT32_MAX;
        RealValue r1 = RealValue::fromRational(m, static_cast<uint64_t>(m - 1));
        RealValue r2 = RealValue::fromRational(m, static_cast<uint64_t>(m - 2));
        REQUIRE(r1.getTag() == RealValue::Tag::Rat32Pos);
        REQUIRE(r2.getTag() == RealValue::Tag::Rat32Pos);
        r1 += r2;
        REQUIRE(r1.getTag() == RealValue::Tag::Rat64Pos);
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

        RealValue big_int(INT64_MAX);
        big_int *= RealValue(4);
        REQUIRE(big_int.getTag() == RealValue::Tag::BigInt);

        // BigInt + Rat32 promotes in-place to BigRat
        big_int += RealValue::fromRational(1, 3);
        REQUIRE(big_int.getTag() == RealValue::Tag::BigRat);

        // Subtract back to 0 -> memoises to TypeZero!
        RealValue big_copy(INT64_MAX);
        big_copy *= RealValue(4);
        big_copy += RealValue::fromRational(1, 3);
        big_int -= big_copy;
        REQUIRE(big_int.isZero());
        REQUIRE(big_int.memoise(pool) == Integer::getStaticMemoisedPositive(0));
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());

    SECTION("Division, inversion, and negation") {
        NodePool pool;

        RealValue x(6);
        x /= RealValue(4);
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

        RealValue sum(0);
        sum.addNode(n1);
        sum.addNode(n2);
        sum.addNode(r1);
        sum.addNode(r2);
        // 5 - 2 + 1/3 - 5/6 = 3 - 1/2 = 5/2
        REQUIRE(sum.memoise(pool) == Rational::getStaticMemoisedPositive(5, 2));

        RealValue prod(1);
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
        RealValue eq32 = RealValue::fromRational(5, 12);
        eq32 += RealValue::fromRational(-5, 12);
        REQUIRE(eq32.isZero());

        RealValue eq32_int = RealValue::fromRational(5, 6);
        eq32_int += RealValue::fromRational(7, 6);
        REQUIRE(eq32_int.memoise(pool) == Integer::getStaticMemoisedPositive(2));

        RealValue eq32_wide = RealValue::fromRational(static_cast<int64_t>(UINT32_MAX - 1), UINT32_MAX);
        eq32_wide += RealValue::fromRational(static_cast<int64_t>(UINT32_MAX - 1), UINT32_MAX);
        REQUIRE(eq32_wide.getTag() == RealValue::Tag::Rat64Pos);
        REQUIRE(eq32_wide.memoise(pool) ==
                Rational::memoiseRationalPositiveAlreadyReduced(
                    NativeRational(2ULL * (UINT32_MAX - 1), UINT32_MAX), pool));

        // Rat32 shared-factor g > 1 where |new_num| > UINT32_MAX
        // d1 = 2 * 1000003 = 2000006, d2 = 2 * 1000033 = 2000066 (g = 2)
        RealValue sh32 = RealValue::fromRational(1000001, 2000006);
        sh32 += RealValue::fromRational(1000031, 2000066);
        mpq_t q_a, q_b;
        mpq_init(q_a); mpq_init(q_b);
        mpq_set_si(q_a, 1000001, 2000006);
        mpq_set_si(q_b, 1000031, 2000066);
        mpq_add(q_a, q_a, q_b);
        REQUIRE(sh32.memoise(pool) == Rational::memoiseRatWithCopy(*q_a, pool));
        mpq_clear(q_a); mpq_clear(q_b);

        // Rat64 equal denominator: same-sign sum > UINT64_MAX promoting to BigRat
        constexpr uint64_t prime_den64 = 4294967291ULL;  // 2^32 - 5 (prime)
        RealValue eq64 = RealValue::fromNode(
            Rational::memoiseRationalPositiveAlreadyReduced(NativeRational(UINT64_MAX - 1, prime_den64), pool));
        eq64 += RealValue::fromNode(
            Rational::memoiseRationalPositiveAlreadyReduced(NativeRational(UINT64_MAX - 2, prime_den64), pool));
        REQUIRE(eq64.getTag() == RealValue::Tag::BigRat);
        (void)eq64.memoise(pool);

        // Rat64 shared-factor g > 1
        RealValue sh64_a = RealValue::fromRational(1, 6000000002ULL);  // 2 * 3000000001
        RealValue sh64_b = RealValue::fromRational(1, 6000000038ULL);  // 2 * 3000000019
        sh64_a += sh64_b;
        REQUIRE(sh64_a.getTag() == RealValue::Tag::Rat64Pos);
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());

    SECTION("FloatingPoint absorption, stickiness, and Zero*Float rules") {
        NodePool pool;

        // Float absorbs exact rational and stays sticky even at 0.0
        RealValue f = RealValue::fromRational(1, 2);
        f += RealValue(static_cast<FloatingPoint>(1.5));
        REQUIRE(f.getTag() == RealValue::Tag::Float);
        REQUIRE(FloatNode::downcast(f.memoise(pool)).payload == static_cast<FloatingPoint>(2.0));

        f -= RealValue(2);
        REQUIRE(f.getTag() == RealValue::Tag::Float);
        REQUIRE(f.isZero());
        REQUIRE(!f.isInteger());

        // Zero * finite Float -> exact Zero
        RealValue z(0);
        z *= RealValue(static_cast<FloatingPoint>(3.5));
        REQUIRE(z.getTag() == RealValue::Tag::Zero);

        // finite Float * Zero -> exact Zero
        RealValue f2(static_cast<FloatingPoint>(3.5));
        f2 *= RealValue(0);
        REQUIRE(f2.getTag() == RealValue::Tag::Zero);

        // Zero * Inf / NaN -> Float(NaN)
        RealValue z_inf(0);
        z_inf *= RealValue(std::numeric_limits<FloatingPoint>::infinity());
        REQUIRE(z_inf.getTag() == RealValue::Tag::Float);
        REQUIRE(std::isnan(FloatNode::downcast(z_inf.memoise(pool)).payload));

        RealValue inf_z(std::numeric_limits<FloatingPoint>::infinity());
        inf_z *= RealValue(0);
        REQUIRE(inf_z.getTag() == RealValue::Tag::Float);
        REQUIRE(std::isnan(FloatNode::downcast(inf_z.memoise(pool)).payload));

        // BigInt / BigRat + Float frees GMP cleanly
        RealValue big(INT64_MAX);
        big *= RealValue(INT64_MAX);
        REQUIRE(big.getTag() == RealValue::Tag::BigInt);
        big.addNode(Float::memoiseFloat(static_cast<FloatingPoint>(1.0), pool));
        REQUIRE(big.getTag() == RealValue::Tag::Float);

        // Direct node folding with FloatNode
        RealValue nf(0);
        nf.addNode(Integer::getStaticMemoisedPositive(3));
        nf.addNode(Float::memoiseFloat(static_cast<FloatingPoint>(0.25), pool));
        nf.mulNode(Rational::getStaticMemoisedPositive(1, 2));
        REQUIRE(nf.getTag() == RealValue::Tag::Float);
        REQUIRE(FloatNode::downcast(nf.memoise(pool)).payload == static_cast<FloatingPoint>(1.625));

        // BigInt / BigRat cancellation to zero demotes immediately to Tag::Zero
        RealValue big_pos(INT64_MAX);
        big_pos *= RealValue(INT64_MAX);
        RealValue big_neg(INT64_MAX);
        big_neg *= RealValue(INT64_MAX);
        big_neg.negate();
        big_pos += big_neg;
        REQUIRE(big_pos.getTag() == RealValue::Tag::Zero);
        big_pos.mulNode(Float::memoiseFloat(static_cast<FloatingPoint>(2.0), pool));
        REQUIRE(big_pos.getTag() == RealValue::Tag::Zero);

        // Zero / Float(nonzero) stays exact Zero; Zero / 0.0 and Zero / NaN -> Float(NaN)
        RealValue zd(0);
        zd /= RealValue(static_cast<FloatingPoint>(2.0));
        REQUIRE(zd.getTag() == RealValue::Tag::Zero);

        RealValue zd0(0);
        zd0 /= RealValue(static_cast<FloatingPoint>(0.0));
        REQUIRE(zd0.getTag() == RealValue::Tag::Float);
        REQUIRE(std::isnan(FloatNode::downcast(zd0.memoise(pool)).payload));

        RealValue zdn(0);
        zdn /= RealValue(std::numeric_limits<FloatingPoint>::quiet_NaN());
        REQUIRE(zdn.getTag() == RealValue::Tag::Float);
        REQUIRE(std::isnan(FloatNode::downcast(zdn.memoise(pool)).payload));
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

#include "ki_cas_node_symbol.h"
#include "ki_cas_scalar_algebra.h"

TEST_CASE("RealValue and scalarAdd RationalPolicy modes") {
    {
        NodePool pool;
        NodeStack stack;

        const Metadata& r1 = Rational::getStaticMemoisedPositive(1, 2);
        const Metadata& r2 = Rational::getStaticMemoisedPositive(1, 3);
        const Metadata& r5_6 = Rational::getStaticMemoisedPositive(5, 6);

        // 1. Native rationals stay exact under ArbitraryPrecision & ConvertOnOverflow, convert under ConvertToFloat
        REQUIRE(&scalarAdd(r1, r2, stack, pool) == &r5_6);
        {
            NodeStack::ScopedRationalPolicy guard(stack, RationalPolicy::ConvertOnOverflow);
            REQUIRE(&scalarAdd(r1, r2, stack, pool) == &r5_6);
        }
        {
            NodeStack::ScopedRationalPolicy guard(stack, RationalPolicy::ConvertToFloat);
            const Metadata& f5_6 = scalarAdd(r1, r2, stack, pool);
            REQUIRE(f5_6.type == TypeFloat);
            REQUIRE(std::abs(FloatNode::downcast(f5_6).payload - (5.0 / 6.0)) < 1e-12);
        }

        // 2. 64-bit rational overflow: 1/p1 + 1/p2 where p1*p2 > UINT64_MAX
        const Metadata& p1_inv = Rational::memoiseRationalPositive(NativeRational(1, 4294967311ULL), pool);
        const Metadata& p2_inv = Rational::memoiseRationalPositive(NativeRational(1, 4294967357ULL), pool);
        const Metadata& exact_ovf = scalarAdd(p1_inv, p2_inv, stack, pool);
        REQUIRE(exact_ovf.type == TypeRatBig);

        {
            NodeStack::ScopedRationalPolicy guard(stack, RationalPolicy::ConvertOnOverflow);
            const Metadata& float_ovf = scalarAdd(p1_inv, p2_inv, stack, pool);
            REQUIRE(float_ovf.type == TypeFloat);
            const double expected_ovf = (1.0 / 4294967311.0) + (1.0 / 4294967357.0);
            REQUIRE(std::abs(FloatNode::downcast(float_ovf).payload - expected_ovf) < 1e-24);
        }

        // 3. Integers always widen to BigInt under ALL policies (never convert to Float)
        const Metadata& big_u64 = Integer::memoiseIntPositive(UINT64_MAX, pool);
        stack.setRationalPolicy(RationalPolicy::ConvertOnOverflow);
        const Metadata& int_ovf_coo = scalarAdd(big_u64, big_u64, stack, pool);
        stack.setRationalPolicy(RationalPolicy::ConvertToFloat);
        const Metadata& int_ovf_ctf = scalarAdd(big_u64, big_u64, stack, pool);
        stack.setRationalPolicy(RationalPolicy::ArbitraryPrecision);
        REQUIRE(int_ovf_coo.type == TypeIntBig);
        REQUIRE(&int_ovf_coo == &int_ovf_ctf);

        // 4. Rational cancellation back to BigInt stays exact integer under ConvertOnOverflow
        const uint64_t half_u64_plus1 = (1ULL << 63) + 1ULL;  // not divisible by 3 -> gcd(num, 3) == 1
        RealValue rv = RealValue::fromNode(
            Rational::memoiseRationalPositive(NativeRational(half_u64_plus1, 3ULL), pool),
            RationalPolicy::ConvertOnOverflow);
        rv.mulNode(Integer::memoiseIntPositive(6ULL, pool), RationalPolicy::ConvertOnOverflow);
        REQUIRE(rv.getTag() == RealValue::Tag::BigInt);
        const Metadata& exact_big_int = rv.memoise(pool, RationalPolicy::ConvertOnOverflow);
        REQUIRE(exact_big_int.type == TypeIntBig);

        // 5. BigInt + native rational under ConvertOnOverflow converts to Float
        {
            NodeStack::ScopedRationalPolicy guard(stack, RationalPolicy::ConvertOnOverflow);
            const Metadata& big_plus_rat = scalarAdd(int_ovf_coo, r1, stack, pool);
            REQUIRE(big_plus_rat.type == TypeFloat);
        }

        // 6. N-ary scalarAdd with symbolic variable: (1/p1)*x + (1/p2)*x under ConvertOnOverflow
        const Metadata& x = Symbol::createSymbol("x", pool);
        {
            NodeStack::ScopedRationalPolicy guard(stack, RationalPolicy::ConvertOnOverflow);
            const Metadata& t1 = scalarMul(p1_inv, x, stack, pool);
            const Metadata& t2 = scalarMul(p2_inv, x, stack, pool);
            const Metadata& sym_sum = scalarAdd(t1, t2, stack, pool);
            REQUIRE(sym_sum.type == TypeScalarMul);
            REQUIRE(NaryNode::downcast(sym_sum).front().type == TypeFloat);
        }

        // 7. Symbolic 1/2 + x under ConvertToFloat converts 1/2 to 0.5
        {
            NodeStack::ScopedRationalPolicy guard(stack, RationalPolicy::ConvertToFloat);
            const Metadata& half_plus_x = scalarAdd(r1, x, stack, pool);
            REQUIRE(half_plus_x.type == TypeScalarAdd);
            bool saw_float = false;
            for(const Metadata* kid : NaryNode::downcast(half_plus_x).kids()){
                if(kid->type == TypeFloat) saw_float = true;
            }
            REQUIRE(saw_float);
        }
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE("RealValue: Rat32 promoted to Rat64 does not infinitely recurse after reduce()", "[real_value][overflow]") {
    {
        NodePool pool;
        const uint64_t big_num = 0x000332999e769a93ULL;
        const uint64_t big_den = 0x00005afa0cad2e40ULL;  // > 2^46 so den * 1000000 overflows u64
        const uint64_t big_int = (1ULL << 62) + 3ULL;

        const Metadata& r32_pos = Rational::memoiseRationalPositive(NativeRational(1ULL, 1000000ULL), pool);
        const Metadata& r32_neg = Rational::memoiseRationalNegative(NativeRational(1ULL, 1000000ULL), pool);
        const Metadata& r64_pos = Rational::memoiseRationalPositive(NativeRational(big_num, big_den), pool);
        const Metadata& r64_neg = Rational::memoiseRationalNegative(NativeRational(big_num, big_den), pool);
        const Metadata& i64_pos = Integer::memoiseIntPositive(big_int, pool);
        const Metadata& i64_neg = Integer::memoiseIntNegative(big_int, pool);

        auto approxEq = [](double a, double b) {
            return std::abs(a - b) <= 1e-12 * std::max(1.0, std::abs(b));
        };

        for(RationalPolicy policy : {RationalPolicy::ArbitraryPrecision, RationalPolicy::ConvertOnOverflow}){
            // addRat64: same-sign and opposite-sign
            RealValue a1 = RealValue::fromNode(r32_pos, policy);
            a1.addNode(r64_pos, policy);
            REQUIRE(approxEq(static_cast<double>(a1.toFloat()), 1e-6 + static_cast<double>(big_num) / static_cast<double>(big_den)));

            RealValue a2 = RealValue::fromNode(r32_pos, policy);
            a2.addNode(r64_neg, policy);
            REQUIRE(approxEq(static_cast<double>(a2.toFloat()), 1e-6 - static_cast<double>(big_num) / static_cast<double>(big_den)));

            RealValue a3 = RealValue::fromNode(r32_neg, policy);
            a3.addNode(r64_pos, policy);
            REQUIRE(approxEq(static_cast<double>(a3.toFloat()), -1e-6 + static_cast<double>(big_num) / static_cast<double>(big_den)));

            // mulU64Mag: same-sign and opposite-sign (use a Rat32 whose num * big_int overflows u64)
            const Metadata& r32_big_num = Rational::memoiseRationalPositive(NativeRational(7ULL, 3ULL), pool);
            RealValue m1 = RealValue::fromNode(r32_big_num, policy);
            m1.mulNode(i64_pos, policy);
            REQUIRE(approxEq(static_cast<double>(m1.toFloat()), (7.0 / 3.0) * static_cast<double>(big_int)));

            RealValue m2 = RealValue::fromNode(r32_big_num, policy);
            m2.mulNode(i64_neg, policy);
            REQUIRE(approxEq(static_cast<double>(m2.toFloat()), -(7.0 / 3.0) * static_cast<double>(big_int)));

            // mulRat64: same-sign and opposite-sign
            RealValue m3 = RealValue::fromNode(r32_pos, policy);
            m3.mulNode(r64_pos, policy);
            REQUIRE(approxEq(static_cast<double>(m3.toFloat()), 1e-6 * (static_cast<double>(big_num) / static_cast<double>(big_den))));

            RealValue m4 = RealValue::fromNode(r32_pos, policy);
            m4.mulNode(r64_neg, policy);
            REQUIRE(approxEq(static_cast<double>(m4.toFloat()), -1e-6 * (static_cast<double>(big_num) / static_cast<double>(big_den))));
        }
    }
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}
