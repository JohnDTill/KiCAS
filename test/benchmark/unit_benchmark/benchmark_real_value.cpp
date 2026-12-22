#include <catch2/catch_test_macros.hpp>
#include <catch2/benchmark/catch_benchmark.hpp>

#include "ki_cas_real_value.h"

#include "ki_cas_big_num_wrapper.h"
#include "ki_cas_integer_factor.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_rationals.h"

#include <flint/fmpq.h>
#include <limits>
#include <vector>

using namespace KiCAS2;
using namespace KiCAS2::Node;

namespace {

inline void setFmpzFromU64(fmpz_t out, uint64_t val, bool neg) {
    if(val <= static_cast<uint64_t>(std::numeric_limits<slong>::max())){
        fmpz_set_si(out, neg ? -static_cast<slong>(val) : static_cast<slong>(val));
    }else if(val <= static_cast<uint64_t>(std::numeric_limits<ulong>::max())){
        fmpz_set_ui(out, static_cast<ulong>(val));
        if(neg) fmpz_neg(out, out);
    }else{
        mpz_t z;
        mpz_init_set_u64(z, val);
        if(neg) mpz_neg_inplace(z);
        fmpz_set_mpz(out, z);
        mpz_clear(z);
    }
}

void fmpqAddNode(fmpq_t acc, const Metadata& node) {
    switch(node.type){
        case TypeZero:
            break;
        case TypeIntNativePos: {
            const uint64_t v = NativeIntegerNode::downcast(node).payload;
            if(v <= static_cast<uint64_t>(std::numeric_limits<slong>::max())){
                fmpq_add_si(acc, acc, static_cast<slong>(v));
            }else{
                fmpz_t tmp;
                fmpz_init(tmp);
                setFmpzFromU64(tmp, v, false);
                fmpq_add_fmpz(acc, acc, tmp);
                fmpz_clear(tmp);
            }
            break;
        }
        case TypeIntNativeNeg: {
            const uint64_t v = NativeIntegerNode::downcast(node).payload;
            if(v <= static_cast<uint64_t>(std::numeric_limits<slong>::max())){
                fmpq_add_si(acc, acc, -static_cast<slong>(v));
            }else{
                fmpz_t tmp;
                fmpz_init(tmp);
                setFmpzFromU64(tmp, v, true);
                fmpq_add_fmpz(acc, acc, tmp);
                fmpz_clear(tmp);
            }
            break;
        }
        case TypeRatNativePos:
        case TypeRatNativeNeg: {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            fmpq_t tmp;
            fmpq_init(tmp);
            setFmpzFromU64(fmpq_numref(tmp), p.num, node.type == TypeRatNativeNeg);
            setFmpzFromU64(fmpq_denref(tmp), p.den, false);
            fmpq_add(acc, acc, tmp);
            fmpq_clear(tmp);
            break;
        }
        case TypeIntBig: {
            fmpz_t tmp;
            fmpz_init(tmp);
            fmpz_set_mpz(tmp, &BigIntegerNode::downcast(node).payload);
            fmpq_add_fmpz(acc, acc, tmp);
            fmpz_clear(tmp);
            break;
        }
        case TypeRatBig: {
            fmpq_t tmp;
            fmpq_init(tmp);
            fmpq_set_mpq(tmp, &BigRationalNode::downcast(node).payload);
            fmpq_add(acc, acc, tmp);
            fmpq_clear(tmp);
            break;
        }
        default:
            ASSERT(false);
            break;
    }
}

void fmpqMulNode(fmpq_t acc, const Metadata& node) {
    switch(node.type){
        case TypeZero:
            fmpq_zero(acc);
            break;
        case TypeIntNativePos:
        case TypeIntNativeNeg: {
            fmpz_t tmp;
            fmpz_init(tmp);
            setFmpzFromU64(tmp, NativeIntegerNode::downcast(node).payload, node.type == TypeIntNativeNeg);
            fmpq_mul_fmpz(acc, acc, tmp);
            fmpz_clear(tmp);
            break;
        }
        case TypeRatNativePos:
        case TypeRatNativeNeg: {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            fmpq_t tmp;
            fmpq_init(tmp);
            setFmpzFromU64(fmpq_numref(tmp), p.num, node.type == TypeRatNativeNeg);
            setFmpzFromU64(fmpq_denref(tmp), p.den, false);
            fmpq_mul(acc, acc, tmp);
            fmpq_clear(tmp);
            break;
        }
        case TypeIntBig: {
            fmpz_t tmp;
            fmpz_init(tmp);
            fmpz_set_mpz(tmp, &BigIntegerNode::downcast(node).payload);
            fmpq_mul_fmpz(acc, acc, tmp);
            fmpz_clear(tmp);
            break;
        }
        case TypeRatBig: {
            fmpq_t tmp;
            fmpq_init(tmp);
            fmpq_set_mpq(tmp, &BigRationalNode::downcast(node).payload);
            fmpq_mul(acc, acc, tmp);
            fmpq_clear(tmp);
            break;
        }
        default:
            ASSERT(false);
            break;
    }
}

}  // namespace

TEST_CASE("RealValue Benchmarks") {
    SECTION("Fold 200 Int32 nodes (addNode)") {
        NodePool pool;
        std::vector<const Metadata*> nodes;
        for(uint64_t i = 1; i <= 200; ++i)
            nodes.push_back(&Integer::memoiseIntPositive(i, pool).metadata);

        BENCHMARK("RealValue: addNode x200 Int32") {
            RealValue acc(0);
            for(const Metadata* n : nodes) acc.addNode(*n);
            return acc.isZero();
        };

        BENCHMARK("fmpq_t: addNode x200 Int32") {
            fmpq_t acc;
            fmpq_init(acc);
            for(const Metadata* n : nodes) fmpqAddNode(acc, *n);
            const bool z = fmpq_is_zero(acc);
            fmpq_clear(acc);
            return z;
        };
    }

    SECTION("Fold 100 Rat32 nodes (addNode & mulNode)") {
        NodePool pool;
        std::vector<const Metadata*> nodes;
        for(uint64_t i = 1; i <= 100; ++i)
            nodes.push_back(&Rational::memoiseRationalPositive(NativeRational(i, 6), pool));

        BENCHMARK("RealValue: addNode x100 Rat32 (den=6)") {
            RealValue acc(0);
            for(const Metadata* n : nodes) acc.addNode(*n);
            acc.reduce();
            return acc.isZero();
        };

        BENCHMARK("fmpq_t: addNode x100 Rat32 (den=6)") {
            fmpq_t acc;
            fmpq_init(acc);
            for(const Metadata* n : nodes) fmpqAddNode(acc, *n);
            const bool z = fmpq_is_zero(acc);
            fmpq_clear(acc);
            return z;
        };

        constexpr uint64_t coprime_dens[8] = {2, 3, 5, 7, 11, 13, 17, 19};
        std::vector<const Metadata*> coprime_nodes;
        for(uint64_t d : coprime_dens)
            coprime_nodes.push_back(&Rational::memoiseRationalPositive(NativeRational(1, d), pool));

        BENCHMARK("RealValue: addNode x8 coprime Rat32 (1/2..1/19)") {
            RealValue acc(0);
            for(const Metadata* n : coprime_nodes) acc.addNode(*n);
            acc.reduce();
            return acc.isZero();
        };

        BENCHMARK("fmpq_t: addNode x8 coprime Rat32 (1/2..1/19)") {
            fmpq_t acc;
            fmpq_init(acc);
            for(const Metadata* n : coprime_nodes) fmpqAddNode(acc, *n);
            const bool z = fmpq_is_zero(acc);
            fmpq_clear(acc);
            return z;
        };

        std::vector<const Metadata*> mul_nodes;
        for(uint64_t i = 1; i <= 12; ++i)
            mul_nodes.push_back(&Rational::memoiseRationalPositive(NativeRational(i, i + 1), pool));

        BENCHMARK("RealValue: mulNode x12 telescoping Rat32") {
            RealValue acc(1);
            for(const Metadata* n : mul_nodes) acc.mulNode(*n);
            acc.reduce();
            return acc.isZero();
        };

        BENCHMARK("fmpq_t: mulNode x12 telescoping Rat32") {
            fmpq_t acc;
            fmpq_init(acc);
            fmpq_one(acc);
            for(const Metadata* n : mul_nodes) fmpqMulNode(acc, *n);
            const bool z = fmpq_is_zero(acc);
            fmpq_clear(acc);
            return z;
        };
    }

    SECTION("64-bit and BigInt / BigRat widening") {
        NodePool pool;
        const Metadata& big64 = Integer::memoiseIntPositive(1000000000000ULL, pool);

        BENCHMARK("RealValue: addNode x50 Int64") {
            RealValue acc(0);
            for(int i = 0; i < 50; ++i) acc.addNode(big64);
            return acc.isZero();
        };

        BENCHMARK("fmpq_t: addNode x50 Int64") {
            fmpq_t acc;
            fmpq_init(acc);
            for(int i = 0; i < 50; ++i) fmpqAddNode(acc, big64);
            const bool z = fmpq_is_zero(acc);
            fmpq_clear(acc);
            return z;
        };

        std::vector<const Metadata*> rat64_nodes;
        for(uint64_t i = 1; i <= 50; ++i){
            const uint64_t num = 4294967310ULL + i * 2ULL;
            const uint64_t den = 4294967311ULL;  // smallest prime > UINT32_MAX
            rat64_nodes.push_back(&((i & 1)
                ? Rational::memoiseRationalPositive(NativeRational(num, den), pool)
                : Rational::memoiseRationalNegative(NativeRational(num, den), pool)));
        }

        BENCHMARK("RealValue: addNode x50 Rat64 (alternating sign)") {
            RealValue acc(0);
            for(const Metadata* n : rat64_nodes) acc.addNode(*n);
            acc.reduce();
            return acc.isZero();
        };

        BENCHMARK("fmpq_t: addNode x50 Rat64 (alternating sign)") {
            fmpq_t acc;
            fmpq_init(acc);
            for(const Metadata* n : rat64_nodes) fmpqAddNode(acc, *n);
            const bool z = fmpq_is_zero(acc);
            fmpq_clear(acc);
            return z;
        };

        const Metadata& pos_i64 = Integer::memoiseIntPositive(1500000000ULL, pool);
        const Metadata& neg_i64 = Integer::memoiseIntNegative(1500000000ULL, pool);
        BENCHMARK("RealValue: addNode x50 Rat64 + Int64 (alternating sign)") {
            RealValue acc = RealValue::fromRational(5000000000LL, 5000000001ULL);
            for(int i = 0; i < 50; ++i) acc.addNode((i & 1) ? neg_i64 : pos_i64);
            acc.reduce();
            return acc.isZero();
        };

        BENCHMARK("fmpq_t: addNode x50 Rat64 + Int64 (alternating sign)") {
            fmpq_t acc;
            fmpq_init(acc);
            setFmpzFromU64(fmpq_numref(acc), 5000000000ULL, false);
            setFmpzFromU64(fmpq_denref(acc), 5000000001ULL, false);
            for(int i = 0; i < 50; ++i) fmpqAddNode(acc, (i & 1) ? neg_i64 : pos_i64);
            const bool z = fmpq_is_zero(acc);
            fmpq_clear(acc);
            return z;
        };

        BENCHMARK("RealValue: Int64 -> BigInt -> BigRat widening") {
            RealValue acc(INT64_MAX);
            acc *= RealValue(INT64_MAX);
            acc += RealValue::fromRational(1, 3);
            return acc.isZero();
        };

        BENCHMARK("fmpq_t: Int64 -> BigInt -> BigRat widening") {
            fmpq_t acc, factor, third;
            fmpq_init(acc);
            fmpq_init(factor);
            fmpq_init(third);
            setFmpzFromU64(fmpq_numref(acc), static_cast<uint64_t>(INT64_MAX), false);
            setFmpzFromU64(fmpq_numref(factor), static_cast<uint64_t>(INT64_MAX), false);
            fmpq_set_si(third, 1, 3);
            fmpq_mul(acc, acc, factor);
            fmpq_add(acc, acc, third);
            const bool z = fmpq_is_zero(acc);
            fmpq_clear(third);
            fmpq_clear(factor);
            fmpq_clear(acc);
            return z;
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
