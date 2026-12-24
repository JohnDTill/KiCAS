#include "ki_cas_integer_functions.h"

#include "ki_cas_big_num_wrapper.h"
#include "ki_cas_nan_conditions.h"
#include "ki_cas_native_integer.h"
#include "ki_cas_node_binary.h"
#include "ki_cas_node_floats.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_rationals.h"
#include "ki_cas_node_unary.h"
#include "ki_cas_real_value.h"
#include "ki_cas_scalar_algebra.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>

namespace KiCAS2 {

namespace Node {

namespace {

constexpr std::array<uint64_t, 21> kFactorials = {
    1ULL,
    1ULL,
    2ULL,
    6ULL,
    24ULL,
    120ULL,
    720ULL,
    5040ULL,
    40320ULL,
    362880ULL,
    3628800ULL,
    39916800ULL,
    479001600ULL,
    6227020800ULL,
    87178291200ULL,
    1307674368000ULL,
    20922789888000ULL,
    355687428096000ULL,
    6402373705728000ULL,
    121645100408832000ULL,
    2432902008176640000ULL,
};

/// Compute C(n, k) in uint64_t, returning 0 on overflow (caller handles k == 0 or k > n).
uint64_t tryNativeBinomial(uint64_t n, uint64_t k) noexcept {
    k = std::min(k, n - k);
    uint64_t res = 1;
    for(uint64_t i = 1; i <= k; ++i){
        const uint64_t num = n - k + i;
        const uint64_t g = std::gcd(res, i);
        const uint64_t r_div = res / g;
        const uint64_t i_div = i / g;
        const uint64_t num_div = num / i_div;  // Exact because i | res * num
        if(ckd_mul(&res, r_div, num_div)) return 0;
    }
    return res;
}

void initMpqFromExactNumber(mpq_t out, const Metadata& node) {
    switch(node.type){
        case TypeZero:
            mpq_init(out);
            break;
        case TypeIntNativePos:
            mpz_init_set_u64(mpq_numref(out), NativeIntegerNode::downcast(node).payload);
            mpz_init_set_ui(mpq_denref(out), 1);
            break;
        case TypeIntNativeNeg:
            mpz_init_set_u64(mpq_numref(out), NativeIntegerNode::downcast(node).payload);
            mpz_neg_inplace(mpq_numref(out));
            mpz_init_set_ui(mpq_denref(out), 1);
            break;
        case TypeIntBig:
            mpz_init_set(mpq_numref(out), &BigIntegerNode::downcast(node).payload);
            mpz_init_set_ui(mpq_denref(out), 1);
            break;
        case TypeRatNativePos: {
            const NativeRational r = NativeRationalNode::downcast(node).payload;
            mpz_init_set_u64(mpq_numref(out), r.num);
            mpz_init_set_u64(mpq_denref(out), r.den);
            break;
        }
        case TypeRatNativeNeg: {
            const NativeRational r = NativeRationalNode::downcast(node).payload;
            mpz_init_set_u64(mpq_numref(out), r.num);
            mpz_neg_inplace(mpq_numref(out));
            mpz_init_set_u64(mpq_denref(out), r.den);
            break;
        }
        case TypeRatBig: {
            const __mpq_struct& q = BigRationalNode::downcast(node).payload;
            mpz_init_set(mpq_numref(out), &q._mp_num);
            mpz_init_set(mpq_denref(out), &q._mp_den);
            break;
        }
        default:
            ASSERT(false);
            mpq_init(out);
            break;
    }
}

}  // namespace

const Metadata& scalarFactorial(const Metadata& arg, NodePool& pool) {
    if(arg.type == TypeZero)
        return Integer::getStaticMemoisedPositive(1);
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(std::tgamma(FloatNode::downcast(arg).payload + static_cast<FloatingPoint>(1.0)), pool);

    if(arg.type == TypeIntNativePos){
        const uint64_t n = NativeIntegerNode::downcast(arg).payload;
        if(n < kFactorials.size())
            return Integer::memoiseIntPositive(kFactorials[n], pool);
        constexpr uint64_t kMaxExactFactorial = 10000ULL;
        if(n <= kMaxExactFactorial && n <= std::numeric_limits<unsigned long>::max()){
            mpz_t z;
            mpz_init(z);
            mpz_fac_ui(z, static_cast<unsigned long>(n));
            return Integer::memoiseIntWithOwnership(*z, pool);
        }
    }

    return Unary::memoiseUnary<TypeFactorial>(arg, pool);
}

const Metadata& scalarBinomial(const Metadata& n, const Metadata& k, NodePool& pool) {
    const Metadata& zero = Integer::getStaticMemoisedPositive(0);
    const Metadata& one = Integer::getStaticMemoisedPositive(1);

    if(isNumber(n.type) && isNumber(k.type) && (n.type == TypeFloat || k.type == TypeFloat)){
        const FloatingPoint nv = RealValue::fromNode(n).toFloat();
        const FloatingPoint kv = RealValue::fromNode(k).toFloat();
        return Float::memoiseFloat(
            std::exp(std::lgamma(nv + static_cast<FloatingPoint>(1.0))
                   - std::lgamma(kv + static_cast<FloatingPoint>(1.0))
                   - std::lgamma(nv - kv + static_cast<FloatingPoint>(1.0))),
            pool);
    }

    if(&k == &zero || &n == &k) return one;
    if(&k == &one) return n;

    // Non-negative integer n with k < 0 or (n == 0 && k > 0) ⇒ 0.
    const bool n_nonneg_int =
        n.type == TypeZero || n.type == TypeIntNativePos ||
        (n.type == TypeIntBig && mpz_sgn(&BigIntegerNode::downcast(n).payload) > 0);
    if(n_nonneg_int){
        if(k.type == TypeIntNativeNeg ||
           (k.type == TypeIntBig && mpz_sgn(&BigIntegerNode::downcast(k).payload) < 0))
            return zero;
        if(n.type == TypeZero &&
           (k.type == TypeIntNativePos ||
            (k.type == TypeIntBig && mpz_sgn(&BigIntegerNode::downcast(k).payload) > 0)))
            return zero;
    }

    constexpr uint64_t kMaxExactBinomialK = 10000ULL;

    if(n.type == TypeIntNativePos && k.type == TypeIntNativePos){
        const uint64_t nv = NativeIntegerNode::downcast(n).payload;
        const uint64_t kv = NativeIntegerNode::downcast(k).payload;
        if(kv > nv) return zero;
        const uint64_t k_min = std::min(kv, nv - kv);
        // C(68, 30) > 2^64: skip native trial loop when guaranteed to overflow uint64_t.
        if(!(nv >= 68ULL && k_min >= 30ULL)){
            if(const uint64_t exact = tryNativeBinomial(nv, k_min); exact != 0)
                return Integer::memoiseIntPositive(exact, pool);
        }

        if(k_min <= kMaxExactBinomialK){
            if(nv <= std::numeric_limits<unsigned long>::max()){
                mpz_t z;
                mpz_init(z);
                mpz_bin_uiui(z, static_cast<unsigned long>(nv), static_cast<unsigned long>(k_min));
                return Integer::memoiseIntWithOwnership(*z, pool);
            }
            if(k_min <= std::numeric_limits<unsigned long>::max()){
                mpz_t zn, res;
                mpz_init_set_u64(zn, nv);
                mpz_init(res);
                mpz_bin_ui(res, zn, static_cast<unsigned long>(k_min));
                mpz_clear(zn);
                return Integer::memoiseIntWithOwnership(*res, pool);
            }
        }
    }else if(n.type == TypeIntBig && k.type == TypeIntNativePos){
        const __mpz_struct& zn = BigIntegerNode::downcast(n).payload;
        const uint64_t kv = NativeIntegerNode::downcast(k).payload;
        if(mpz_sgn(&zn) > 0 && kv <= kMaxExactBinomialK && kv <= std::numeric_limits<unsigned long>::max()){
            mpz_t res;
            mpz_init(res);
            mpz_bin_ui(res, &zn, static_cast<unsigned long>(kv));
            return Integer::memoiseIntWithOwnership(*res, pool);
        }
    }

    return Binary::memoiseBinary<TypeBinomial>(n, k, pool);
}

const Metadata& scalarCeil(const Metadata& arg, NodePool& pool) {
    switch(arg.type){
        case TypeZero:
        case TypeIntNativePos:
        case TypeIntNativeNeg:
        case TypeIntBig:
        case TypeCeil:
        case TypeFloor:
            return arg;
        case TypeRatNativePos: {
            const NativeRational r = NativeRationalNode::downcast(arg).payload;
            return Integer::memoiseIntPositive(r.num / r.den + 1, pool);
        }
        case TypeRatNativeNeg: {
            const NativeRational r = NativeRationalNode::downcast(arg).payload;
            const uint64_t q = r.num / r.den;
            return (q == 0)
                ? Integer::getStaticMemoisedPositive(0).metadata
                : Integer::memoiseIntNegative(q, pool).metadata;
        }
        case TypeRatBig: {
            const __mpq_struct& q = BigRationalNode::downcast(arg).payload;
            mpz_t res;
            mpz_init(res);
            mpz_cdiv_q(res, &q._mp_num, &q._mp_den);
            return Integer::memoiseIntWithOwnership(*res, pool);
        }
        case TypeLiteralE:
            return Integer::getStaticMemoisedPositive(3);
        case TypeLiteralPi:
            return Integer::getStaticMemoisedPositive(4);
        case TypeFloat:
            return Float::memoiseFloat(std::ceil(FloatNode::downcast(arg).payload), pool);
        default:
            return Unary::memoiseUnary<TypeCeil>(arg, pool);
    }
}

const Metadata& scalarFloor(const Metadata& arg, NodePool& pool) {
    switch(arg.type){
        case TypeZero:
        case TypeIntNativePos:
        case TypeIntNativeNeg:
        case TypeIntBig:
        case TypeCeil:
        case TypeFloor:
            return arg;
        case TypeRatNativePos: {
            const NativeRational r = NativeRationalNode::downcast(arg).payload;
            return Integer::memoiseIntPositive(r.num / r.den, pool);
        }
        case TypeRatNativeNeg: {
            const NativeRational r = NativeRationalNode::downcast(arg).payload;
            return Integer::memoiseIntNegative(r.num / r.den + 1, pool);
        }
        case TypeRatBig: {
            const __mpq_struct& q = BigRationalNode::downcast(arg).payload;
            mpz_t res;
            mpz_init(res);
            mpz_fdiv_q(res, &q._mp_num, &q._mp_den);
            return Integer::memoiseIntWithOwnership(*res, pool);
        }
        case TypeLiteralE:
            return Integer::getStaticMemoisedPositive(2);
        case TypeLiteralPi:
            return Integer::getStaticMemoisedPositive(3);
        case TypeFloat:
            return Float::memoiseFloat(std::floor(FloatNode::downcast(arg).payload), pool);
        default:
            return Unary::memoiseUnary<TypeFloor>(arg, pool);
    }
}

const Metadata& scalarMod(const Metadata& lhs, const Metadata& rhs, NodePool& pool) {
    const Metadata& zero = Integer::getStaticMemoisedPositive(0);
    if(isNumber(lhs.type) && isNumber(rhs.type) && (lhs.type == TypeFloat || rhs.type == TypeFloat)){
        const FloatingPoint a = RealValue::fromNode(lhs).toFloat();
        const FloatingPoint b = RealValue::fromNode(rhs).toFloat();
        return Float::memoiseFloat(std::fmod(a, b), pool);
    }
    if(&rhs == &zero) return Binary::memoiseBinary<TypeMod>(lhs, rhs, pool);
    if(&lhs == &zero || &lhs == &rhs) return zero;

    // Fast path for native integers (C truncated division remainder: sign matches dividend).
    if((lhs.type == TypeIntNativePos || lhs.type == TypeIntNativeNeg) &&
       (rhs.type == TypeIntNativePos || rhs.type == TypeIntNativeNeg)){
        const uint64_t r = NativeIntegerNode::downcast(lhs).payload % NativeIntegerNode::downcast(rhs).payload;
        if(r == 0) return zero;
        return (lhs.type == TypeIntNativePos)
            ? Integer::memoiseIntPositive(r, pool).metadata
            : Integer::memoiseIntNegative(r, pool).metadata;
    }

    // Native integer mod BigInt: |lhs| < |rhs| always, so remainder is lhs.
    if((lhs.type == TypeIntNativePos || lhs.type == TypeIntNativeNeg) && rhs.type == TypeIntBig)
        return lhs;

    // BigInt mod NativeInt / BigInt: direct mpz truncated division (avoids mpq allocations).
    if(lhs.type == TypeIntBig){
        const __mpz_struct& lz = BigIntegerNode::downcast(lhs).payload;
        if(rhs.type == TypeIntNativePos || rhs.type == TypeIntNativeNeg){
            const uint64_t rv = NativeIntegerNode::downcast(rhs).payload;
            if(rv == 1) return zero;
            if(rv <= std::numeric_limits<unsigned long>::max()){
                const unsigned long rem = mpz_tdiv_ui(&lz, static_cast<unsigned long>(rv));
                if(rem == 0) return zero;
                return (mpz_sgn(&lz) >= 0)
                    ? Integer::memoiseIntPositive(static_cast<uint64_t>(rem), pool).metadata
                    : Integer::memoiseIntNegative(static_cast<uint64_t>(rem), pool).metadata;
            }
            mpz_t rz, rem;
            mpz_init_set_u64(rz, rv);
            mpz_init(rem);
            mpz_tdiv_r(rem, &lz, rz);
            mpz_clear(rz);
            return Integer::memoiseIntWithOwnership(*rem, pool);
        }
        if(rhs.type == TypeIntBig){
            mpz_t rem;
            mpz_init(rem);
            mpz_tdiv_r(rem, &lz, &BigIntegerNode::downcast(rhs).payload);
            return Integer::memoiseIntWithOwnership(*rem, pool);
        }
    }

    // General exact numeric path (NativeRat, BigRat): lhs - rhs * trunc(lhs / rhs).
    if(isExactNumber(lhs.type) && isExactNumber(rhs.type)){
        mpq_t qa, qb, ratio, prod, rem;
        initMpqFromExactNumber(qa, lhs);
        initMpqFromExactNumber(qb, rhs);
        mpq_init(ratio);
        mpq_div(ratio, qa, qb);

        mpz_t q_trunc;
        mpz_init(q_trunc);
        mpz_tdiv_q(q_trunc, mpq_numref(ratio), mpq_denref(ratio));
        mpq_clear(ratio);

        mpq_init(prod);
        mpz_set(mpq_numref(prod), q_trunc);
        mpz_clear(q_trunc);
        mpq_mul(prod, prod, qb);
        mpq_clear(qb);

        mpq_init(rem);
        mpq_sub(rem, qa, prod);
        mpq_clear(qa);
        mpq_clear(prod);

        return Rational::memoiseRatWithOwnership(*rem, pool);
    }

    return Binary::memoiseBinary<TypeMod>(lhs, rhs, pool);
}

const Metadata& scalarMod(const Metadata& lhs, const Metadata& rhs, NodeStack& stack, NodePool& pool) {
    const Metadata& zero = Integer::getStaticMemoisedPositive(0);
    if(rhs.type == TypeFloat && FloatNode::downcast(rhs).payload == 0.0){
        registerNanCondition(TRUE, NanReason::ModuloByZero, stack);
    }else if(&rhs == &zero){
        registerNanCondition(TRUE, NanReason::ModuloByZero, stack);
    }else if(&lhs == &zero || &lhs == &rhs){
        registerNanCondition(predIsZero(rhs, stack, pool), NanReason::ModuloByZero, stack);
    }
    return scalarMod(lhs, rhs, pool);
}

}  // namespace Node

}  // namespace KiCAS2
