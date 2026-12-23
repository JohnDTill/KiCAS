#include "ki_cas_real_value.h"

#include "ki_cas_big_num_wrapper.h"
#include "ki_cas_node_floats.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_rationals.h"

#include <cmath>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <utility>

#if defined(_MSC_VER) && (defined(_M_X64) || defined(_M_ARM64))
#include <intrin.h>
#endif

namespace KiCAS2 {

namespace {

#if defined(_MSC_VER)
#define KICAS_NOINLINE __declspec(noinline)
#define KICAS_FORCEINLINE __forceinline
#elif defined(__GNUC__) || defined(__clang__)
#define KICAS_NOINLINE __attribute__((noinline))
#define KICAS_FORCEINLINE __attribute__((always_inline)) inline
#else
#define KICAS_NOINLINE
#define KICAS_FORCEINLINE inline
#endif

struct U128 {
    uint64_t hi;
    uint64_t lo;
};

inline U128 mulU64(uint64_t a, uint64_t b) noexcept {
#if defined(__SIZEOF_INT128__)
    const __uint128_t p = static_cast<__uint128_t>(a) * b;
    return {static_cast<uint64_t>(p >> 64), static_cast<uint64_t>(p)};
#elif defined(_MSC_VER) && defined(_M_X64)
    uint64_t hi;
    const uint64_t lo = _umul128(a, b, &hi);
    return {hi, lo};
#elif defined(_MSC_VER) && defined(_M_ARM64)
    return {__umulh(a, b), a * b};
#else
    const uint64_t a_lo = static_cast<uint32_t>(a), a_hi = a >> 32;
    const uint64_t b_lo = static_cast<uint32_t>(b), b_hi = b >> 32;
    const uint64_t p0 = a_lo * b_lo;
    const uint64_t p1 = a_lo * b_hi;
    const uint64_t p2 = a_hi * b_lo;
    const uint64_t p3 = a_hi * b_hi;
    const uint64_t mid = (p0 >> 32) + static_cast<uint32_t>(p1) + static_cast<uint32_t>(p2);
    return {p3 + (p1 >> 32) + (p2 >> 32) + (mid >> 32), (p0 & 0xFFFFFFFFULL) | (mid << 32)};
#endif
}

struct U64Checked {
    uint64_t val;
    bool ok;
};

struct U64SignedChecked {
    uint64_t val;
    bool neg;
    bool ok;
};

/// Compute `a1 * b1 + a2 * b2` (all unsigned) and return `{val, true}` iff it fits in `uint64_t`.
inline U64Checked tryAddProductsU64(uint64_t a1, uint64_t b1, uint64_t a2, uint64_t b2) noexcept {
    const U128 p1 = mulU64(a1, b1);
    const U128 p2 = mulU64(a2, b2);
    if((p1.hi | p2.hi) != 0ULL) return {0, false};
    const uint64_t sum = p1.lo + p2.lo;
    if(sum < p1.lo) return {0, false};
    return {sum, true};
}

/// Compute `(a1 * b1) - (a2 * b2)` with sign `lhs_neg` on first term and `!lhs_neg` on second.
/// Returns `{|diff|, diff_neg, true}` iff `|diff|` fits in `uint64_t`.
inline U64SignedChecked trySubProductsU64(
    uint64_t a1, uint64_t b1, uint64_t a2, uint64_t b2, bool lhs_neg) noexcept {
#if defined(__SIZEOF_INT128__)
    const __uint128_t p1 = static_cast<__uint128_t>(a1) * b1;
    const __uint128_t p2 = static_cast<__uint128_t>(a2) * b2;
    if(p1 >= p2){
        const __uint128_t d = p1 - p2;
        if((d >> 64) != 0) return {0, false, false};
        return {static_cast<uint64_t>(d), lhs_neg && d != 0, true};
    }
    const __uint128_t d = p2 - p1;
    if((d >> 64) != 0) return {0, false, false};
    return {static_cast<uint64_t>(d), !lhs_neg, true};
#else
    const U128 p1 = mulU64(a1, b1);
    const U128 p2 = mulU64(a2, b2);
    const bool p1_ge_p2 = (p1.hi > p2.hi) || (p1.hi == p2.hi && p1.lo >= p2.lo);
    const U128 big = p1_ge_p2 ? p1 : p2;
    const U128 small = p1_ge_p2 ? p2 : p1;
    const uint64_t borrow = (big.lo < small.lo) ? 1ULL : 0ULL;
    const uint64_t hi = big.hi - small.hi - borrow;
    if(hi != 0ULL) return {0, false, false};
    const uint64_t lo = big.lo - small.lo;
    return {lo, (lo != 0ULL) && (p1_ge_p2 ? lhs_neg : !lhs_neg), true};
#endif
}

inline void mpzInitSetSignedU64(mpz_t rop, uint64_t mag, bool negative) {
    mpz_init_set_u64(rop, mag);
    if(negative && mag != 0) mpz_neg_inplace(rop);
}

inline void mpzInitSetSignedU128(mpz_t rop, uint64_t hi, uint64_t lo, bool negative) {
    ASSERT(hi != 0ULL);
#if GMP_NUMB_BITS == 64 && GMP_NAIL_BITS == 0
    mpz_init2(rop, 128);
    rop->_mp_d[0] = static_cast<mp_limb_t>(lo);
    rop->_mp_d[1] = static_cast<mp_limb_t>(hi);
    rop->_mp_size = negative ? -2 : 2;
#else
    mpz_init_set_u64(rop, hi);
    mpz_mul_2exp(rop, rop, 64);
    if(lo != 0){
        mpz_t tmp;
        mpz_init_set_u64(tmp, lo);
        mpz_add(rop, rop, tmp);
        mpz_clear(tmp);
    }
    if(negative) mpz_neg_inplace(rop);
#endif
}

inline void mpqInitSetRatU64(mpq_t rop, uint64_t num, uint64_t den, bool negative) {
    mpzInitSetSignedU64(mpq_numref(rop), num, negative);
    mpz_init_set_u64(mpq_denref(rop), den);
}

constexpr uint32_t tagPair(RealValue::Tag a, RealValue::Tag b) noexcept {
    return static_cast<uint32_t>(a) * 12U + static_cast<uint32_t>(b);
}

constexpr uint32_t nodePair(RealValue::Tag a, Node::Type b) noexcept {
    static_assert(Node::TypeIntNativePos == Node::TypeZero + 1 &&
                  Node::TypeIntNativeNeg == Node::TypeZero + 2 &&
                  Node::TypeIntBig       == Node::TypeZero + 3 &&
                  Node::TypeRatNativePos == Node::TypeZero + 4 &&
                  Node::TypeRatNativeNeg == Node::TypeZero + 5 &&
                  Node::TypeRatBig       == Node::TypeZero + 6 &&
                  Node::TypeFloat        == Node::TypeZero + 7);
    return (static_cast<uint32_t>(a) << 3) |
           (static_cast<uint32_t>(b) - static_cast<uint32_t>(Node::TypeZero));
}

}  // namespace

// ---------------------------------------------------------------------------
// Core setters & promotions (static sign templates)
// ---------------------------------------------------------------------------

template<bool Neg>
inline void RealValue::setU128NonZero(uint64_t hi, uint64_t lo) {
    ASSERT(tag != Tag::BigInt && tag != Tag::BigRat);
    if(hi == 0ULL){
        setU64NonZero<Neg>(lo);
    }else{
        mpzInitSetSignedU128(&s.z, hi, lo, Neg);
        tag = Tag::BigInt;
    }
}

KICAS_NOINLINE void RealValue::setRatU128(uint64_t hi, uint64_t lo, uint64_t den, bool negative) {
    ASSERT(tag != Tag::BigInt && tag != Tag::BigRat);
    ASSERT(den >= 1);
    if(hi == 0ULL){
        if(negative) setRatU64Unreduced<true>(lo, den);
        else setRatU64Unreduced<false>(lo, den);
        return;
    }
    mpzInitSetSignedU128(mpq_numref(&s.q), hi, lo, negative);
    mpz_init_set_u64(mpq_denref(&s.q), den);
    mpq_canonicalize(&s.q);
    tag = Tag::BigRat;
}

template<bool Neg>
inline void RealValue::setRatU64Unreduced(uint64_t num, uint64_t den) NOEXCEPT_IN_RELEASE {
    ASSERT(tag != Tag::BigInt && tag != Tag::BigRat);
    ASSERT(den >= 1);
    if(num == 0){
        setZero();
    }else if(den == 1){
        setU64NonZero<Neg>(num);
    }else if(((num | den) >> 32) == 0ULL){
        s.r32 = Rat32Data{static_cast<uint32_t>(num), static_cast<uint32_t>(den)};
        tag = Neg ? Tag::Rat32Neg : Tag::Rat32Pos;
    }else{
        s.r64 = Rat64Data{num, den};
        tag = Neg ? Tag::Rat64Neg : Tag::Rat64Pos;
    }
}

template<bool Neg>
void RealValue::setRatU64(uint64_t num, uint64_t den) NOEXCEPT_IN_RELEASE {
    ASSERT(tag != Tag::BigInt && tag != Tag::BigRat);
    ASSERT(den >= 1);
    if(num == 0){
        setZero();
        return;
    }
    if(den == 1){
        setU64NonZero<Neg>(num);
        return;
    }
    if(num != 1){
        if(((num | den) >> 32) == 0ULL){
            const uint32_t n32 = static_cast<uint32_t>(num);
            const uint32_t d32 = static_cast<uint32_t>(den);
            const uint32_t g = std::gcd(n32, d32);
            if(g != 1){
                num = n32 / g;
                den = d32 / g;
            }
        }else{
            const uint64_t g = std::gcd(num, den);
            if(g != 1){
                num /= g;
                den /= g;
            }
        }
    }
    setRatU64Unreduced<Neg>(num, den);
}

void RealValue::reduce() NOEXCEPT_IN_RELEASE {
    switch(tag){
        case Tag::Rat32Pos: setRatU64<false>(s.r32.num, s.r32.den); break;
        case Tag::Rat32Neg: setRatU64<true>(s.r32.num, s.r32.den); break;
        case Tag::Rat64Pos: setRatU64<false>(s.r64.num, s.r64.den); break;
        case Tag::Rat64Neg: setRatU64<true>(s.r64.num, s.r64.den); break;
        default: break;
    }
}

void RealValue::promoteToBigInt() {
    switch(tag){
        case Tag::Zero:
            mpz_init_set_ui(&s.z, 0);
            tag = Tag::BigInt;
            break;
        case Tag::Int32Pos: {
            const uint32_t v = s.u32;
            mpz_init_set_ui(&s.z, v);
            tag = Tag::BigInt;
            break;
        }
        case Tag::Int32Neg: {
            const uint32_t v = s.u32;
            mpz_init_set_ui(&s.z, v);
            mpz_neg_inplace(&s.z);
            tag = Tag::BigInt;
            break;
        }
        case Tag::Int64Pos: {
            const uint64_t v = s.u64;
            mpz_init_set_u64(&s.z, v);
            tag = Tag::BigInt;
            break;
        }
        case Tag::Int64Neg: {
            const uint64_t v = s.u64;
            mpzInitSetSignedU64(&s.z, v, true);
            tag = Tag::BigInt;
            break;
        }
        case Tag::BigInt:
            break;
        default:
            ASSERT(false);
            break;
    }
}

void RealValue::promoteToBigRat() {
    switch(tag){
        case Tag::Zero:
            mpq_init(&s.q);
            tag = Tag::BigRat;
            break;
        case Tag::Int32Pos:
        case Tag::Int32Neg: {
            const uint32_t v = s.u32;
            const bool neg = isNativeNeg(tag);
            mpz_init_set_ui(mpq_numref(&s.q), v);
            if(neg) mpz_neg_inplace(mpq_numref(&s.q));
            mpz_init_set_ui(mpq_denref(&s.q), 1);
            tag = Tag::BigRat;
            break;
        }
        case Tag::Int64Pos:
        case Tag::Int64Neg: {
            const uint64_t v = s.u64;
            const bool neg = isNativeNeg(tag);
            mpzInitSetSignedU64(mpq_numref(&s.q), v, neg);
            mpz_init_set_ui(mpq_denref(&s.q), 1);
            tag = Tag::BigRat;
            break;
        }
        case Tag::Rat32Pos:
        case Tag::Rat32Neg: {
            const Rat32Data r = s.r32;
            const bool neg = isNativeNeg(tag);
            mpz_init_set_ui(mpq_numref(&s.q), r.num);
            if(neg) mpz_neg_inplace(mpq_numref(&s.q));
            mpz_init_set_ui(mpq_denref(&s.q), r.den);
            mpq_canonicalize(&s.q);
            tag = Tag::BigRat;
            break;
        }
        case Tag::Rat64Pos:
        case Tag::Rat64Neg: {
            const Rat64Data r = s.r64;
            const bool neg = isNativeNeg(tag);
            mpqInitSetRatU64(&s.q, r.num, r.den, neg);
            mpq_canonicalize(&s.q);
            tag = Tag::BigRat;
            break;
        }
        case Tag::BigInt: {
            const __mpz_struct old_z = s.z;
            s.q._mp_num = old_z;
            mpz_init_set_ui(mpq_denref(&s.q), 1);
            tag = Tag::BigRat;
            break;
        }
        case Tag::BigRat:
            break;
        case Tag::Float:
            ASSERT(false);
            break;
    }
}

KICAS_NOINLINE FloatingPoint RealValue::convertBigToFloatAndClear() noexcept {
    if(tag == Tag::BigInt){
        const FloatingPoint v = static_cast<FloatingPoint>(mpz_get_d(&s.z));
        mpz_clear(&s.z);
        return v;
    }
    const FloatingPoint v = static_cast<FloatingPoint>(mpq_get_d(&s.q));
    mpq_clear(&s.q);
    return v;
}

FloatingPoint RealValue::toFloat() const noexcept {
    switch(tag){
        case Tag::Int32Pos: return static_cast<FloatingPoint>(s.u32);
        case Tag::Int32Neg: return -static_cast<FloatingPoint>(s.u32);
        case Tag::Rat32Pos: return static_cast<FloatingPoint>(s.r32.num) / static_cast<FloatingPoint>(s.r32.den);
        case Tag::Rat32Neg: return -static_cast<FloatingPoint>(s.r32.num) / static_cast<FloatingPoint>(s.r32.den);
        case Tag::Int64Pos: return static_cast<FloatingPoint>(s.u64);
        case Tag::Int64Neg: return -static_cast<FloatingPoint>(s.u64);
        case Tag::Rat64Pos: return static_cast<FloatingPoint>(s.r64.num) / static_cast<FloatingPoint>(s.r64.den);
        case Tag::Rat64Neg: return -static_cast<FloatingPoint>(s.r64.num) / static_cast<FloatingPoint>(s.r64.den);
        case Tag::Zero:     return static_cast<FloatingPoint>(0.0);
        case Tag::BigInt:   return static_cast<FloatingPoint>(mpz_get_d(&s.z));
        case Tag::BigRat:   return static_cast<FloatingPoint>(mpq_get_d(&s.q));
        case Tag::Float:    return s.fp;
    }
    return static_cast<FloatingPoint>(0.0);
}

FloatingPoint RealValue::toFloatAndDestroy() noexcept {
    switch(tag){
        case Tag::Int32Pos: return static_cast<FloatingPoint>(s.u32);
        case Tag::Int32Neg: return -static_cast<FloatingPoint>(s.u32);
        case Tag::Rat32Pos: return static_cast<FloatingPoint>(s.r32.num) / static_cast<FloatingPoint>(s.r32.den);
        case Tag::Rat32Neg: return -static_cast<FloatingPoint>(s.r32.num) / static_cast<FloatingPoint>(s.r32.den);
        case Tag::Int64Pos: return static_cast<FloatingPoint>(s.u64);
        case Tag::Int64Neg: return -static_cast<FloatingPoint>(s.u64);
        case Tag::Rat64Pos: return static_cast<FloatingPoint>(s.r64.num) / static_cast<FloatingPoint>(s.r64.den);
        case Tag::Rat64Neg: return -static_cast<FloatingPoint>(s.r64.num) / static_cast<FloatingPoint>(s.r64.den);
        case Tag::Zero:     return static_cast<FloatingPoint>(0.0);
        case Tag::BigInt:
        case Tag::BigRat:   return convertBigToFloatAndClear();
        case Tag::Float:    return s.fp;
    }
    return static_cast<FloatingPoint>(0.0);
}

// ---------------------------------------------------------------------------
// Factories & unary ops
// ---------------------------------------------------------------------------

RealValue RealValue::fromRational(int64_t num, uint64_t den) {
    ASSERT(den >= 1);
    RealValue r;
    if(num > 0){
        r.setRatU64<false>(static_cast<uint64_t>(num), den);
    }else if(num < 0){
        const uint64_t mag = static_cast<uint64_t>(-(num + 1)) + 1ULL;
        r.setRatU64<true>(mag, den);
    }
    return r;
}

RealValue RealValue::fromNode(const Node::Metadata& node) {
    using namespace Node;
    RealValue r;
    switch(node.type){
        case TypeZero:
            break;
        case TypeIntNativePos:
            r.setU64NonZero<false>(NativeIntegerNode::downcast(node).payload);
            break;
        case TypeIntNativeNeg:
            r.setU64NonZero<true>(NativeIntegerNode::downcast(node).payload);
            break;
        case TypeIntBig:
            mpz_init_set(&r.s.z, &BigIntegerNode::downcast(node).payload);
            r.tag = Tag::BigInt;
            break;
        case TypeRatNativePos: {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            r.setRatU64Unreduced<false>(p.num, p.den);
            break;
        }
        case TypeRatNativeNeg: {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            r.setRatU64Unreduced<true>(p.num, p.den);
            break;
        }
        case TypeRatBig:
            mpq_init(&r.s.q);
            mpq_set(&r.s.q, &BigRationalNode::downcast(node).payload);
            r.tag = Tag::BigRat;
            break;
        case TypeFloat:
            r.s.fp = FloatNode::downcast(node).payload;
            r.tag = Tag::Float;
            break;
        default:
            ASSERT(false);
            break;
    }
    return r;
}

void RealValue::negate() noexcept {
    if(tag < Tag::Zero){
        tag = flipNativeSign(tag);
    }else if(tag == Tag::Float){
        s.fp = -s.fp;
    }else if(tag == Tag::BigInt){
        mpz_neg_inplace(&s.z);
    }else if(tag == Tag::BigRat){
        mpq_neg(&s.q, &s.q);
    }
}

void RealValue::invert() {
    ASSERT(!isZero());
    switch(tag){
        case Tag::Int32Pos:
            if(s.u32 != 1){ s.r32 = Rat32Data{1U, s.u32}; tag = Tag::Rat32Pos; }
            break;
        case Tag::Int32Neg:
            if(s.u32 != 1){ s.r32 = Rat32Data{1U, s.u32}; tag = Tag::Rat32Neg; }
            break;
        case Tag::Int64Pos:
            s.r64 = Rat64Data{1ULL, s.u64};
            tag = Tag::Rat64Pos;
            break;
        case Tag::Int64Neg:
            s.r64 = Rat64Data{1ULL, s.u64};
            tag = Tag::Rat64Neg;
            break;
        case Tag::Rat32Pos:
            if(s.r32.num == 1) setU32NonZero<false>(s.r32.den);
            else s.r32 = Rat32Data{s.r32.den, s.r32.num};
            break;
        case Tag::Rat32Neg:
            if(s.r32.num == 1) setU32NonZero<true>(s.r32.den);
            else s.r32 = Rat32Data{s.r32.den, s.r32.num};
            break;
        case Tag::Rat64Pos:
            if(s.r64.num == 1) setU64NonZero<false>(s.r64.den);
            else s.r64 = Rat64Data{s.r64.den, s.r64.num};
            break;
        case Tag::Rat64Neg:
            if(s.r64.num == 1) setU64NonZero<true>(s.r64.den);
            else s.r64 = Rat64Data{s.r64.den, s.r64.num};
            break;
        case Tag::Zero:
            ASSERT(false);
            break;
        case Tag::BigInt:
            promoteToBigRat();
            mpq_inv(&s.q, &s.q);
            break;
        case Tag::BigRat:
            mpq_inv(&s.q, &s.q);
            break;
        case Tag::Float:
            s.fp = static_cast<FloatingPoint>(1.0) / s.fp;
            break;
    }
}

// ---------------------------------------------------------------------------
// Cold noinline GMP helpers (keeps hot double-dispatch switches frame-free)
// ---------------------------------------------------------------------------

KICAS_NOINLINE void RealValue::addU64ToBig(uint64_t mag, bool negative) {
    if(tag == Tag::BigInt){
        mpz_t tmp;
        mpzInitSetSignedU64(tmp, mag, negative);
        mpz_add(&s.z, &s.z, tmp);
        mpz_clear(tmp);
        normalizeBigIntZero();
        return;
    }
    promoteToBigRat();
    mpq_t tmp;
    mpzInitSetSignedU64(mpq_numref(tmp), mag, negative);
    mpz_init_set_ui(mpq_denref(tmp), 1);
    mpq_add(&s.q, &s.q, tmp);
    mpq_clear(tmp);
    normalizeBigRatZero();
}

KICAS_NOINLINE void RealValue::addRatU64ToBig(uint64_t num, uint64_t den, bool negative) {
    if(tag == Tag::BigInt){
        const __mpz_struct old_z = s.z;
        s.q._mp_num = old_z;
        if(den <= std::numeric_limits<unsigned long>::max()){
            mpz_mul_ui(mpq_numref(&s.q), mpq_numref(&s.q), static_cast<unsigned long>(den));
            mpz_init_set_ui(mpq_denref(&s.q), static_cast<unsigned long>(den));
        }else{
            mpz_init_set_u64(mpq_denref(&s.q), den);
            mpz_mul(mpq_numref(&s.q), mpq_numref(&s.q), mpq_denref(&s.q));
        }
        if(num <= std::numeric_limits<unsigned long>::max()){
            if(negative) mpz_sub_ui(mpq_numref(&s.q), mpq_numref(&s.q), static_cast<unsigned long>(num));
            else mpz_add_ui(mpq_numref(&s.q), mpq_numref(&s.q), static_cast<unsigned long>(num));
        }else{
            mpz_t tmp_n;
            mpz_init_set_u64(tmp_n, num);
            if(negative) mpz_sub(mpq_numref(&s.q), mpq_numref(&s.q), tmp_n);
            else mpz_add(mpq_numref(&s.q), mpq_numref(&s.q), tmp_n);
            mpz_clear(tmp_n);
        }
        tag = Tag::BigRat;
        if(num != 1ULL){
            mpq_canonicalize(&s.q);
            normalizeBigRatZero();
        }
        return;
    }
    promoteToBigRat();
    mpq_t tmp;
    mpqInitSetRatU64(tmp, num, den, negative);
    mpq_canonicalize(tmp);
    mpq_add(&s.q, &s.q, tmp);
    mpq_clear(tmp);
    normalizeBigRatZero();
}

KICAS_NOINLINE void RealValue::subBigIntFromRat(const __mpz_struct& rhs) {
    promoteToBigRat();
    mpq_t tmp;
    mpz_init_set(mpq_numref(tmp), &rhs);
    mpz_init_set_ui(mpq_denref(tmp), 1);
    mpq_sub(&s.q, &s.q, tmp);
    mpq_clear(tmp);
    normalizeBigRatZero();
}

KICAS_NOINLINE void RealValue::mulU64ToBig(uint64_t mag, bool negative) {
    if(tag == Tag::BigInt){
        mpz_t tmp;
        mpzInitSetSignedU64(tmp, mag, negative);
        mpz_mul(&s.z, &s.z, tmp);
        mpz_clear(tmp);
        return;
    }
    promoteToBigRat();
    mpq_t tmp;
    mpzInitSetSignedU64(mpq_numref(tmp), mag, negative);
    mpz_init_set_ui(mpq_denref(tmp), 1);
    mpq_mul(&s.q, &s.q, tmp);
    mpq_clear(tmp);
}

KICAS_NOINLINE void RealValue::mulRatU64ToBig(uint64_t num, uint64_t den, bool negative) {
    promoteToBigRat();
    mpq_t tmp;
    mpqInitSetRatU64(tmp, num, den, negative);
    mpq_canonicalize(tmp);
    mpq_mul(&s.q, &s.q, tmp);
    mpq_clear(tmp);
}

// ---------------------------------------------------------------------------
// Static-sign addition helpers
// ---------------------------------------------------------------------------

template<bool RhsNeg>
void RealValue::addU64(uint64_t mag) {
    ASSERT(mag != 0);
    constexpr Tag same_i64 = RhsNeg ? Tag::Int64Neg : Tag::Int64Pos;
    constexpr Tag same_r32 = RhsNeg ? Tag::Rat32Neg : Tag::Rat32Pos;
    constexpr Tag opp_r32  = RhsNeg ? Tag::Rat32Pos : Tag::Rat32Neg;
    constexpr Tag same_r64 = RhsNeg ? Tag::Rat64Neg : Tag::Rat64Pos;
    constexpr Tag opp_r64  = RhsNeg ? Tag::Rat64Pos : Tag::Rat64Neg;

    switch(tag){
        case Tag::Zero:
            setU64NonZero<RhsNeg>(mag);
            return;
        case (RhsNeg ? Tag::Int32Neg : Tag::Int32Pos): {
            const uint64_t sum = static_cast<uint64_t>(s.u32) + mag;
            if(sum >= mag) [[likely]] setU64NonZero<RhsNeg>(sum);
            else setU128NonZero<RhsNeg>(1ULL, sum);
            return;
        }
        case (RhsNeg ? Tag::Int32Pos : Tag::Int32Neg): {
            const uint64_t a = s.u32;
            if(a > mag) setU64NonZero<!RhsNeg>(a - mag);
            else if(a < mag) setU64NonZero<RhsNeg>(mag - a);
            else setZero();
            return;
        }
        case same_i64: {
            const uint64_t sum = s.u64 + mag;
            if(sum >= s.u64) [[likely]] s.u64 = sum;
            else setU128NonZero<RhsNeg>(1ULL, sum);
            return;
        }
        case (RhsNeg ? Tag::Int64Pos : Tag::Int64Neg): {
            const uint64_t a = s.u64;
            if(a > mag) setU64NonZero<!RhsNeg>(a - mag);
            else if(a < mag) setU64NonZero<RhsNeg>(mag - a);
            else setZero();
            return;
        }
        case same_r32:
            addRat32IntNodeSame<RhsNeg>(mag);
            return;
        case opp_r32:
            addRat32IntNodeOpp<!RhsNeg>(mag);
            return;
        case same_r64:
            addRat64IntNodeSame<RhsNeg>(mag);
            return;
        case opp_r64:
            addRat64IntNodeOpp<!RhsNeg>(mag);
            return;
        case Tag::BigInt:
        case Tag::BigRat:
            addU64ToBig(mag, RhsNeg);
            return;
        case Tag::Float:
            if constexpr(RhsNeg) s.fp -= static_cast<FloatingPoint>(mag);
            else s.fp += static_cast<FloatingPoint>(mag);
            return;
    }
}

template<bool RhsNeg>
void RealValue::addRat32(uint32_t num, uint32_t den) {
    ASSERT(num >= 1 && den >= 1);
    constexpr Tag same_i32 = RhsNeg ? Tag::Int32Neg : Tag::Int32Pos;
    constexpr Tag opp_i32  = RhsNeg ? Tag::Int32Pos : Tag::Int32Neg;
    constexpr Tag same_r32 = RhsNeg ? Tag::Rat32Neg : Tag::Rat32Pos;
    constexpr Tag opp_r32  = RhsNeg ? Tag::Rat32Pos : Tag::Rat32Neg;

    switch(tag){
        case Tag::Zero:
            s.r32 = Rat32Data{num, den};
            tag = same_r32;
            return;
        case same_i32: {
            const uint64_t p = static_cast<uint64_t>(s.u32) * static_cast<uint64_t>(den);
            const uint64_t n = p + num;
            if(n >= p) [[likely]] {
                if(n <= UINT32_MAX) [[likely]] { s.r32 = Rat32Data{static_cast<uint32_t>(n), den}; tag = same_r32; }
                else setRatU64<RhsNeg>(n, den);
            }else{
                setRatU128(1ULL, n, den, RhsNeg);
            }
            return;
        }
        case opp_i32: {
            const uint64_t p = static_cast<uint64_t>(s.u32) * static_cast<uint64_t>(den);
            if(p > num){
                const uint64_t d = p - num;
                if(d <= UINT32_MAX) [[likely]] { s.r32 = Rat32Data{static_cast<uint32_t>(d), den}; tag = opp_r32; }
                else setRatU64<!RhsNeg>(d, den);
            }else if(p < num){
                s.r32 = Rat32Data{static_cast<uint32_t>(num - p), den};
                tag = same_r32;
            }else{
                setZero();
            }
            return;
        }
        case same_r32: {
            const Rat32Data a = s.r32;
            if(a.den == den){
                const uint64_t sum = static_cast<uint64_t>(a.num) + num;
                if(sum <= UINT32_MAX) [[likely]] { s.r32.num = static_cast<uint32_t>(sum); return; }
                setRatU64<RhsNeg>(sum, den);
                return;
            }
            const uint64_t p1 = static_cast<uint64_t>(a.num) * static_cast<uint64_t>(den);
            const uint64_t p2 = static_cast<uint64_t>(num) * static_cast<uint64_t>(a.den);
            const uint64_t n = p1 + p2;
            const uint64_t d = static_cast<uint64_t>(a.den) * static_cast<uint64_t>(den);
            if(n >= p1) [[likely]] {
                if(((n | d) >> 32) == 0ULL) [[likely]] {
                    s.r32 = Rat32Data{static_cast<uint32_t>(n), static_cast<uint32_t>(d)};
                    return;
                }
                setRatU64<RhsNeg>(n, d);
                return;
            }
            setRatU128(1ULL, n, d, RhsNeg);
            return;
        }
        case opp_r32: {
            const Rat32Data a = s.r32;
            if(a.den == den){
                if(a.num > num){ s.r32.num = a.num - num; }
                else if(a.num < num){ s.r32.num = num - a.num; tag = same_r32; }
                else { setZero(); }
                return;
            }
            const uint64_t p1 = static_cast<uint64_t>(a.num) * static_cast<uint64_t>(den);
            const uint64_t p2 = static_cast<uint64_t>(num) * static_cast<uint64_t>(a.den);
            const uint64_t d = static_cast<uint64_t>(a.den) * static_cast<uint64_t>(den);
            if(p1 > p2){
                const uint64_t n = p1 - p2;
                if(((n | d) >> 32) == 0ULL) [[likely]] s.r32 = Rat32Data{static_cast<uint32_t>(n), static_cast<uint32_t>(d)};
                else setRatU64<!RhsNeg>(n, d);
            }else if(p1 < p2){
                const uint64_t n = p2 - p1;
                if(((n | d) >> 32) == 0ULL) [[likely]] { s.r32 = Rat32Data{static_cast<uint32_t>(n), static_cast<uint32_t>(d)}; tag = same_r32; }
                else setRatU64<RhsNeg>(n, d);
            }else{
                setZero();
            }
            return;
        }
        default:
            addRat64<RhsNeg>(num, den);
            return;
    }
}

template<bool RhsNeg>
void RealValue::addRat64(uint64_t num, uint64_t den) {
    ASSERT(num >= 1 && den >= 1);
    constexpr Tag same_i32 = RhsNeg ? Tag::Int32Neg : Tag::Int32Pos;
    constexpr Tag opp_i32  = RhsNeg ? Tag::Int32Pos : Tag::Int32Neg;
    constexpr Tag same_i64 = RhsNeg ? Tag::Int64Neg : Tag::Int64Pos;
    constexpr Tag opp_i64  = RhsNeg ? Tag::Int64Pos : Tag::Int64Neg;
    constexpr Tag same_r32 = RhsNeg ? Tag::Rat32Neg : Tag::Rat32Pos;
    constexpr Tag opp_r32  = RhsNeg ? Tag::Rat32Pos : Tag::Rat32Neg;
    constexpr Tag same_r64 = RhsNeg ? Tag::Rat64Neg : Tag::Rat64Pos;
    constexpr Tag opp_r64  = RhsNeg ? Tag::Rat64Pos : Tag::Rat64Neg;

    switch(tag){
        case Tag::Zero:
            setRatU64Unreduced<RhsNeg>(num, den);
            return;
        case same_i32:
            s.u64 = s.u32;
            tag = same_i64;
            [[fallthrough]];
        case same_i64: {
            const U128 p = mulU64(s.u64, den);
            const uint64_t lo = p.lo + num;
            const uint64_t hi = p.hi + (lo < p.lo ? 1ULL : 0ULL);
            if(hi == 0ULL) [[likely]] setRatU64Unreduced<RhsNeg>(lo, den);
            else setRatU128(hi, lo, den, RhsNeg);
            return;
        }
        case opp_i32:
            s.u64 = s.u32;
            tag = opp_i64;
            [[fallthrough]];
        case opp_i64: {
            const U128 p = mulU64(s.u64, den);
            if(p.hi == 0ULL) [[likely]] {
                if(p.lo > num) setRatU64Unreduced<!RhsNeg>(p.lo - num, den);
                else if(p.lo < num) setRatU64Unreduced<RhsNeg>(num - p.lo, den);
                else setZero();
                return;
            }
            const uint64_t hi = p.hi - (p.lo < num ? 1ULL : 0ULL);
            const uint64_t lo = p.lo - num;
            if(hi == 0ULL) setRatU64Unreduced<!RhsNeg>(lo, den);
            else setRatU128(hi, lo, den, !RhsNeg);
            return;
        }
        case same_r32:
            s.r64 = Rat64Data{s.r32.num, s.r32.den};
            tag = same_r64;
            [[fallthrough]];
        case same_r64: {
            const Rat64Data a = s.r64;
            if(a.den == den){
                const uint64_t sum = a.num + num;
                if(sum >= a.num) [[likely]] { s.r64.num = sum; return; }
                setRatU128(1ULL, sum, den, RhsNeg);
                return;
            }
            const U128 new_den_128 = mulU64(a.den, den);
            if(new_den_128.hi == 0ULL){
                const U64Checked res = tryAddProductsU64(a.num, den, num, a.den);
                if(res.ok){ setRatU64Unreduced<RhsNeg>(res.val, new_den_128.lo); return; }
            }
            reduce();
            if(tag != same_r64){ addRat64<RhsNeg>(num, den); return; }
            const Rat64Data ra = s.r64;
            const uint64_t g = std::gcd(ra.den, den);
            const uint64_t a_den_g = ra.den / g;
            const uint64_t b_den_g = den / g;
            const U64Checked res = tryAddProductsU64(ra.num, b_den_g, num, a_den_g);
            if(res.ok){
                uint64_t new_num = res.val;
                const uint64_t g2 = std::gcd(new_num, g);
                if(g2 != 1) new_num /= g2;
                const uint64_t den_div_g2 = (g2 == 1) ? den : (den / g2);
                const U128 red_den = mulU64(a_den_g, den_div_g2);
                if(red_den.hi == 0ULL){ setRatU64Unreduced<RhsNeg>(new_num, red_den.lo); return; }
            }
            addRatU64ToBig(num, den, RhsNeg);
            return;
        }
        case opp_r32:
            s.r64 = Rat64Data{s.r32.num, s.r32.den};
            tag = opp_r64;
            [[fallthrough]];
        case opp_r64: {
            const Rat64Data a = s.r64;
            if(a.den == den){
                if(a.num > num){ s.r64.num = a.num - num; }
                else if(a.num < num){ s.r64.num = num - a.num; tag = same_r64; }
                else { setZero(); }
                return;
            }
            const U128 new_den_128 = mulU64(a.den, den);
            if(new_den_128.hi == 0ULL){
                const U64SignedChecked res = trySubProductsU64(a.num, den, num, a.den, !RhsNeg);
                if(res.ok){
                    if(res.neg) setRatU64Unreduced<true>(res.val, new_den_128.lo);
                    else setRatU64Unreduced<false>(res.val, new_den_128.lo);
                    return;
                }
            }
            reduce();
            if(tag != opp_r64){ addRat64<RhsNeg>(num, den); return; }
            const Rat64Data ra = s.r64;
            const uint64_t g = std::gcd(ra.den, den);
            const uint64_t a_den_g = ra.den / g;
            const uint64_t b_den_g = den / g;
            const U64SignedChecked res = trySubProductsU64(ra.num, b_den_g, num, a_den_g, !RhsNeg);
            if(res.ok){
                uint64_t new_num = res.val;
                if(new_num == 0){ setZero(); return; }
                const uint64_t g2 = std::gcd(new_num, g);
                if(g2 != 1) new_num /= g2;
                const uint64_t den_div_g2 = (g2 == 1) ? den : (den / g2);
                const U128 red_den = mulU64(a_den_g, den_div_g2);
                if(red_den.hi == 0ULL){
                    if(res.neg) setRatU64Unreduced<true>(new_num, red_den.lo);
                    else setRatU64Unreduced<false>(new_num, red_den.lo);
                    return;
                }
            }
            addRatU64ToBig(num, den, RhsNeg);
            return;
        }
        case Tag::BigInt:
        case Tag::BigRat:
            addRatU64ToBig(num, den, RhsNeg);
            return;
        case Tag::Float: {
            const FloatingPoint v = static_cast<FloatingPoint>(num) / static_cast<FloatingPoint>(den);
            if constexpr(RhsNeg) s.fp -= v;
            else s.fp += v;
            return;
        }
    }
}

void RealValue::addBigInt(const __mpz_struct& rhs) {
    if(tag == Tag::Float){
        s.fp += static_cast<FloatingPoint>(mpz_get_d(&rhs));
        return;
    }
    if(tag == Tag::Zero || tag == Tag::Int32Pos || tag == Tag::Int32Neg ||
       tag == Tag::Int64Pos || tag == Tag::Int64Neg || tag == Tag::BigInt){
        promoteToBigInt();
        mpz_add(&s.z, &s.z, &rhs);
        normalizeBigIntZero();
        return;
    }
    promoteToBigRat();
    mpq_t tmp;
    mpz_init_set(mpq_numref(tmp), &rhs);
    mpz_init_set_ui(mpq_denref(tmp), 1);
    mpq_add(&s.q, &s.q, tmp);
    mpq_clear(tmp);
    normalizeBigRatZero();
}

void RealValue::addBigRat(const __mpq_struct& rhs) {
    if(tag == Tag::Float){
        s.fp += static_cast<FloatingPoint>(mpq_get_d(&rhs));
        return;
    }
    promoteToBigRat();
    mpq_add(&s.q, &s.q, &rhs);
    normalizeBigRatZero();
}

// ---------------------------------------------------------------------------
// RealValue::add / RealValue::sub (12 x 12 single-switch double dispatch)
// ---------------------------------------------------------------------------

void RealValue::add(const RealValue& rhs) {
    switch(tagPair(tag, rhs.tag)){
        // ---- Zero rhs ----
        case tagPair(Tag::Int32Pos, Tag::Zero):
        case tagPair(Tag::Int32Neg, Tag::Zero):
        case tagPair(Tag::Rat32Pos, Tag::Zero):
        case tagPair(Tag::Rat32Neg, Tag::Zero):
        case tagPair(Tag::Int64Pos, Tag::Zero):
        case tagPair(Tag::Int64Neg, Tag::Zero):
        case tagPair(Tag::Rat64Pos, Tag::Zero):
        case tagPair(Tag::Rat64Neg, Tag::Zero):
        case tagPair(Tag::Zero,     Tag::Zero):
        case tagPair(Tag::BigInt,   Tag::Zero):
        case tagPair(Tag::BigRat,   Tag::Zero):
        case tagPair(Tag::Float,    Tag::Zero):
            return;

        // ---- Zero lhs ----
        case tagPair(Tag::Zero, Tag::Int32Pos): s.u32 = rhs.s.u32; tag = Tag::Int32Pos; return;
        case tagPair(Tag::Zero, Tag::Int32Neg): s.u32 = rhs.s.u32; tag = Tag::Int32Neg; return;
        case tagPair(Tag::Zero, Tag::Rat32Pos): s.r32 = rhs.s.r32; tag = Tag::Rat32Pos; return;
        case tagPair(Tag::Zero, Tag::Rat32Neg): s.r32 = rhs.s.r32; tag = Tag::Rat32Neg; return;
        case tagPair(Tag::Zero, Tag::Int64Pos): s.u64 = rhs.s.u64; tag = Tag::Int64Pos; return;
        case tagPair(Tag::Zero, Tag::Int64Neg): s.u64 = rhs.s.u64; tag = Tag::Int64Neg; return;
        case tagPair(Tag::Zero, Tag::Rat64Pos): s.r64 = rhs.s.r64; tag = Tag::Rat64Pos; return;
        case tagPair(Tag::Zero, Tag::Rat64Neg): s.r64 = rhs.s.r64; tag = Tag::Rat64Neg; return;
        case tagPair(Tag::Zero, Tag::Float):    s.fp  = rhs.s.fp;  tag = Tag::Float;    return;

        // ---- Float absorbing all types ----
        case tagPair(Tag::Float, Tag::Float):
            s.fp += rhs.s.fp;
            return;
        case tagPair(Tag::Float, Tag::Int32Pos): s.fp += static_cast<FloatingPoint>(rhs.s.u32); return;
        case tagPair(Tag::Float, Tag::Int32Neg): s.fp -= static_cast<FloatingPoint>(rhs.s.u32); return;
        case tagPair(Tag::Float, Tag::Int64Pos): s.fp += static_cast<FloatingPoint>(rhs.s.u64); return;
        case tagPair(Tag::Float, Tag::Int64Neg): s.fp -= static_cast<FloatingPoint>(rhs.s.u64); return;
        case tagPair(Tag::Float, Tag::Rat32Pos): s.fp += static_cast<FloatingPoint>(rhs.s.r32.num) / static_cast<FloatingPoint>(rhs.s.r32.den); return;
        case tagPair(Tag::Float, Tag::Rat32Neg): s.fp -= static_cast<FloatingPoint>(rhs.s.r32.num) / static_cast<FloatingPoint>(rhs.s.r32.den); return;
        case tagPair(Tag::Float, Tag::Rat64Pos): s.fp += static_cast<FloatingPoint>(rhs.s.r64.num) / static_cast<FloatingPoint>(rhs.s.r64.den); return;
        case tagPair(Tag::Float, Tag::Rat64Neg): s.fp -= static_cast<FloatingPoint>(rhs.s.r64.num) / static_cast<FloatingPoint>(rhs.s.r64.den); return;
        case tagPair(Tag::Float, Tag::BigInt):   addBigInt(rhs.s.z); return;
        case tagPair(Tag::Float, Tag::BigRat):   addBigRat(rhs.s.q); return;
        case tagPair(Tag::Int32Pos, Tag::Float):
        case tagPair(Tag::Int32Neg, Tag::Float):
        case tagPair(Tag::Rat32Pos, Tag::Float):
        case tagPair(Tag::Rat32Neg, Tag::Float):
        case tagPair(Tag::Int64Pos, Tag::Float):
        case tagPair(Tag::Int64Neg, Tag::Float):
        case tagPair(Tag::Rat64Pos, Tag::Float):
        case tagPair(Tag::Rat64Neg, Tag::Float):
        case tagPair(Tag::BigInt,   Tag::Float):
        case tagPair(Tag::BigRat,   Tag::Float):
            s.fp = toFloatAndDestroy() + rhs.s.fp;
            tag = Tag::Float;
            return;

        // ---- Int32 + Int32 ----
        case tagPair(Tag::Int32Pos, Tag::Int32Pos): {
            const uint64_t sum = static_cast<uint64_t>(s.u32) + rhs.s.u32;
            if(sum <= UINT32_MAX) [[likely]] s.u32 = static_cast<uint32_t>(sum);
            else { s.u64 = sum; tag = Tag::Int64Pos; }
            return;
        }
        case tagPair(Tag::Int32Neg, Tag::Int32Neg): {
            const uint64_t sum = static_cast<uint64_t>(s.u32) + rhs.s.u32;
            if(sum <= UINT32_MAX) [[likely]] s.u32 = static_cast<uint32_t>(sum);
            else { s.u64 = sum; tag = Tag::Int64Neg; }
            return;
        }
        case tagPair(Tag::Int32Pos, Tag::Int32Neg):
            if(s.u32 > rhs.s.u32) s.u32 -= rhs.s.u32;
            else if(s.u32 < rhs.s.u32){ s.u32 = rhs.s.u32 - s.u32; tag = Tag::Int32Neg; }
            else setZero();
            return;
        case tagPair(Tag::Int32Neg, Tag::Int32Pos):
            if(s.u32 > rhs.s.u32) s.u32 -= rhs.s.u32;
            else if(s.u32 < rhs.s.u32){ s.u32 = rhs.s.u32 - s.u32; tag = Tag::Int32Pos; }
            else setZero();
            return;

        // ---- Int64 + Int64 ----
        case tagPair(Tag::Int64Pos, Tag::Int64Pos): {
            const uint64_t sum = s.u64 + rhs.s.u64;
            if(sum >= s.u64) [[likely]] s.u64 = sum;
            else setU128NonZero<false>(1ULL, sum);
            return;
        }
        case tagPair(Tag::Int64Neg, Tag::Int64Neg): {
            const uint64_t sum = s.u64 + rhs.s.u64;
            if(sum >= s.u64) [[likely]] s.u64 = sum;
            else setU128NonZero<true>(1ULL, sum);
            return;
        }
        case tagPair(Tag::Int64Pos, Tag::Int64Neg):
            if(s.u64 > rhs.s.u64) setU64NonZero<false>(s.u64 - rhs.s.u64);
            else if(s.u64 < rhs.s.u64) setU64NonZero<true>(rhs.s.u64 - s.u64);
            else setZero();
            return;
        case tagPair(Tag::Int64Neg, Tag::Int64Pos):
            if(s.u64 > rhs.s.u64) setU64NonZero<true>(s.u64 - rhs.s.u64);
            else if(s.u64 < rhs.s.u64) setU64NonZero<false>(rhs.s.u64 - s.u64);
            else setZero();
            return;

        // ---- Remaining native Int rhs ----
        case tagPair(Tag::Int64Pos, Tag::Int32Pos):
        case tagPair(Tag::Int64Neg, Tag::Int32Pos):
        case tagPair(Tag::Rat32Pos, Tag::Int32Pos):
        case tagPair(Tag::Rat32Neg, Tag::Int32Pos):
        case tagPair(Tag::Rat64Pos, Tag::Int32Pos):
        case tagPair(Tag::Rat64Neg, Tag::Int32Pos):
        case tagPair(Tag::BigInt,   Tag::Int32Pos):
        case tagPair(Tag::BigRat,   Tag::Int32Pos):
            addU64<false>(rhs.s.u32);
            return;
        case tagPair(Tag::Int64Pos, Tag::Int32Neg):
        case tagPair(Tag::Int64Neg, Tag::Int32Neg):
        case tagPair(Tag::Rat32Pos, Tag::Int32Neg):
        case tagPair(Tag::Rat32Neg, Tag::Int32Neg):
        case tagPair(Tag::Rat64Pos, Tag::Int32Neg):
        case tagPair(Tag::Rat64Neg, Tag::Int32Neg):
        case tagPair(Tag::BigInt,   Tag::Int32Neg):
        case tagPair(Tag::BigRat,   Tag::Int32Neg):
            addU64<true>(rhs.s.u32);
            return;
        case tagPair(Tag::Int32Pos, Tag::Int64Pos):
        case tagPair(Tag::Int32Neg, Tag::Int64Pos):
        case tagPair(Tag::Rat32Pos, Tag::Int64Pos):
        case tagPair(Tag::Rat32Neg, Tag::Int64Pos):
        case tagPair(Tag::Rat64Pos, Tag::Int64Pos):
        case tagPair(Tag::Rat64Neg, Tag::Int64Pos):
        case tagPair(Tag::BigInt,   Tag::Int64Pos):
        case tagPair(Tag::BigRat,   Tag::Int64Pos):
            addU64<false>(rhs.s.u64);
            return;
        case tagPair(Tag::Int32Pos, Tag::Int64Neg):
        case tagPair(Tag::Int32Neg, Tag::Int64Neg):
        case tagPair(Tag::Rat32Pos, Tag::Int64Neg):
        case tagPair(Tag::Rat32Neg, Tag::Int64Neg):
        case tagPair(Tag::Rat64Pos, Tag::Int64Neg):
        case tagPair(Tag::Rat64Neg, Tag::Int64Neg):
        case tagPair(Tag::BigInt,   Tag::Int64Neg):
        case tagPair(Tag::BigRat,   Tag::Int64Neg):
            addU64<true>(rhs.s.u64);
            return;

        // ---- Rat32 rhs ----
        case tagPair(Tag::Int32Pos, Tag::Rat32Pos):
        case tagPair(Tag::Int32Neg, Tag::Rat32Pos):
        case tagPair(Tag::Rat32Pos, Tag::Rat32Pos):
        case tagPair(Tag::Rat32Neg, Tag::Rat32Pos):
            addRat32<false>(rhs.s.r32.num, rhs.s.r32.den);
            return;
        case tagPair(Tag::Int32Pos, Tag::Rat32Neg):
        case tagPair(Tag::Int32Neg, Tag::Rat32Neg):
        case tagPair(Tag::Rat32Pos, Tag::Rat32Neg):
        case tagPair(Tag::Rat32Neg, Tag::Rat32Neg):
            addRat32<true>(rhs.s.r32.num, rhs.s.r32.den);
            return;
        case tagPair(Tag::Int64Pos, Tag::Rat32Pos):
        case tagPair(Tag::Int64Neg, Tag::Rat32Pos):
        case tagPair(Tag::Rat64Pos, Tag::Rat32Pos):
        case tagPair(Tag::Rat64Neg, Tag::Rat32Pos):
        case tagPair(Tag::BigInt,   Tag::Rat32Pos):
        case tagPair(Tag::BigRat,   Tag::Rat32Pos):
            addRat64<false>(rhs.s.r32.num, rhs.s.r32.den);
            return;
        case tagPair(Tag::Int64Pos, Tag::Rat32Neg):
        case tagPair(Tag::Int64Neg, Tag::Rat32Neg):
        case tagPair(Tag::Rat64Pos, Tag::Rat32Neg):
        case tagPair(Tag::Rat64Neg, Tag::Rat32Neg):
        case tagPair(Tag::BigInt,   Tag::Rat32Neg):
        case tagPair(Tag::BigRat,   Tag::Rat32Neg):
            addRat64<true>(rhs.s.r32.num, rhs.s.r32.den);
            return;

        // ---- Rat64 rhs ----
        case tagPair(Tag::Int32Pos, Tag::Rat64Pos):
        case tagPair(Tag::Int32Neg, Tag::Rat64Pos):
        case tagPair(Tag::Rat32Pos, Tag::Rat64Pos):
        case tagPair(Tag::Rat32Neg, Tag::Rat64Pos):
        case tagPair(Tag::Int64Pos, Tag::Rat64Pos):
        case tagPair(Tag::Int64Neg, Tag::Rat64Pos):
        case tagPair(Tag::Rat64Pos, Tag::Rat64Pos):
        case tagPair(Tag::Rat64Neg, Tag::Rat64Pos):
        case tagPair(Tag::BigInt,   Tag::Rat64Pos):
        case tagPair(Tag::BigRat,   Tag::Rat64Pos):
            addRat64<false>(rhs.s.r64.num, rhs.s.r64.den);
            return;
        case tagPair(Tag::Int32Pos, Tag::Rat64Neg):
        case tagPair(Tag::Int32Neg, Tag::Rat64Neg):
        case tagPair(Tag::Rat32Pos, Tag::Rat64Neg):
        case tagPair(Tag::Rat32Neg, Tag::Rat64Neg):
        case tagPair(Tag::Int64Pos, Tag::Rat64Neg):
        case tagPair(Tag::Int64Neg, Tag::Rat64Neg):
        case tagPair(Tag::Rat64Pos, Tag::Rat64Neg):
        case tagPair(Tag::Rat64Neg, Tag::Rat64Neg):
        case tagPair(Tag::BigInt,   Tag::Rat64Neg):
        case tagPair(Tag::BigRat,   Tag::Rat64Neg):
            addRat64<true>(rhs.s.r64.num, rhs.s.r64.den);
            return;

        // ---- BigInt / BigRat rhs ----
        case tagPair(Tag::Zero,     Tag::BigInt):
        case tagPair(Tag::Int32Pos, Tag::BigInt):
        case tagPair(Tag::Int32Neg, Tag::BigInt):
        case tagPair(Tag::Int64Pos, Tag::BigInt):
        case tagPair(Tag::Int64Neg, Tag::BigInt):
        case tagPair(Tag::BigInt,   Tag::BigInt):
            promoteToBigInt();
            mpz_add(&s.z, &s.z, &rhs.s.z);
            normalizeBigIntZero();
            return;
        case tagPair(Tag::Rat32Pos, Tag::BigInt):
        case tagPair(Tag::Rat32Neg, Tag::BigInt):
        case tagPair(Tag::Rat64Pos, Tag::BigInt):
        case tagPair(Tag::Rat64Neg, Tag::BigInt):
        case tagPair(Tag::BigRat,   Tag::BigInt):
            addBigInt(rhs.s.z);
            return;
        case tagPair(Tag::Zero,     Tag::BigRat):
        case tagPair(Tag::Int32Pos, Tag::BigRat):
        case tagPair(Tag::Int32Neg, Tag::BigRat):
        case tagPair(Tag::Rat32Pos, Tag::BigRat):
        case tagPair(Tag::Rat32Neg, Tag::BigRat):
        case tagPair(Tag::Int64Pos, Tag::BigRat):
        case tagPair(Tag::Int64Neg, Tag::BigRat):
        case tagPair(Tag::Rat64Pos, Tag::BigRat):
        case tagPair(Tag::Rat64Neg, Tag::BigRat):
        case tagPair(Tag::BigInt,   Tag::BigRat):
        case tagPair(Tag::BigRat,   Tag::BigRat):
            promoteToBigRat();
            mpq_add(&s.q, &s.q, &rhs.s.q);
            normalizeBigRatZero();
            return;
        default:
            ASSERT(false);
            return;
    }
}

void RealValue::sub(const RealValue& rhs) {
    switch(rhs.tag){
        case Tag::Zero:     return;
        case Tag::Int32Pos: addU64<true>(rhs.s.u32); return;
        case Tag::Int32Neg: addU64<false>(rhs.s.u32); return;
        case Tag::Rat32Pos: addRat32<true>(rhs.s.r32.num, rhs.s.r32.den); return;
        case Tag::Rat32Neg: addRat32<false>(rhs.s.r32.num, rhs.s.r32.den); return;
        case Tag::Int64Pos: addU64<true>(rhs.s.u64); return;
        case Tag::Int64Neg: addU64<false>(rhs.s.u64); return;
        case Tag::Rat64Pos: addRat64<true>(rhs.s.r64.num, rhs.s.r64.den); return;
        case Tag::Rat64Neg: addRat64<false>(rhs.s.r64.num, rhs.s.r64.den); return;
        case Tag::BigInt:
            if(tag == Tag::Float){
                s.fp -= static_cast<FloatingPoint>(mpz_get_d(&rhs.s.z));
            }else if(tag == Tag::Zero || tag == Tag::Int32Pos || tag == Tag::Int32Neg ||
               tag == Tag::Int64Pos || tag == Tag::Int64Neg || tag == Tag::BigInt){
                promoteToBigInt();
                mpz_sub(&s.z, &s.z, &rhs.s.z);
                normalizeBigIntZero();
            }else{
                subBigIntFromRat(rhs.s.z);
            }
            return;
        case Tag::BigRat:
            if(tag == Tag::Float){
                s.fp -= static_cast<FloatingPoint>(mpq_get_d(&rhs.s.q));
            }else{
                promoteToBigRat();
                mpq_sub(&s.q, &s.q, &rhs.s.q);
                normalizeBigRatZero();
            }
            return;
        case Tag::Float:
            s.fp = toFloatAndDestroy() - rhs.s.fp;
            tag = Tag::Float;
            return;
    }
}

// ---------------------------------------------------------------------------
// Static-sign multiplication helpers (nonzero operands can never shrink to 0)
// ---------------------------------------------------------------------------

template<bool RhsNeg>
void RealValue::mulU64Mag(uint64_t mag) {
    ASSERT(mag != 0);
    if(tag == Tag::Zero) return;
    if(mag == 1){
        if constexpr(RhsNeg) negate();
        return;
    }

    constexpr Tag same_i32 = RhsNeg ? Tag::Int32Neg : Tag::Int32Pos;
    constexpr Tag opp_i32  = RhsNeg ? Tag::Int32Pos : Tag::Int32Neg;
    constexpr Tag same_i64 = RhsNeg ? Tag::Int64Neg : Tag::Int64Pos;
    constexpr Tag opp_i64  = RhsNeg ? Tag::Int64Pos : Tag::Int64Neg;
    constexpr Tag same_r32 = RhsNeg ? Tag::Rat32Neg : Tag::Rat32Pos;
    constexpr Tag opp_r32  = RhsNeg ? Tag::Rat32Pos : Tag::Rat32Neg;
    constexpr Tag same_r64 = RhsNeg ? Tag::Rat64Neg : Tag::Rat64Pos;
    constexpr Tag opp_r64  = RhsNeg ? Tag::Rat64Pos : Tag::Rat64Neg;

    switch(tag){
        case same_i32: {
            if(mag <= UINT32_MAX){ setU64NonZero<false>(static_cast<uint64_t>(s.u32) * mag); return; }
            const U128 p = mulU64(s.u32, mag);
            setU128NonZero<false>(p.hi, p.lo);
            return;
        }
        case opp_i32: {
            if(mag <= UINT32_MAX){ setU64NonZero<true>(static_cast<uint64_t>(s.u32) * mag); return; }
            const U128 p = mulU64(s.u32, mag);
            setU128NonZero<true>(p.hi, p.lo);
            return;
        }
        case same_i64: {
            const U128 p = mulU64(s.u64, mag);
            setU128NonZero<false>(p.hi, p.lo);
            return;
        }
        case opp_i64: {
            const U128 p = mulU64(s.u64, mag);
            setU128NonZero<true>(p.hi, p.lo);
            return;
        }
        case same_r32: {
            const Rat32Data r = s.r32;
            if(mag <= UINT32_MAX){
                const uint64_t n = static_cast<uint64_t>(r.num) * mag;
                if(n <= UINT32_MAX) [[likely]] { s.r32.num = static_cast<uint32_t>(n); tag = Tag::Rat32Pos; }
                else setRatU64<false>(n, r.den);
                return;
            }
            s.r64 = Rat64Data{r.num, r.den};
            tag = same_r64;
            [[fallthrough]];
        }
        case same_r64: {
            const Rat64Data r = s.r64;
            const U128 p = mulU64(r.num, mag);
            if(p.hi == 0ULL) [[likely]] { s.r64.num = p.lo; tag = Tag::Rat64Pos; return; }
            const uint64_t g = std::gcd(mag, r.den);
            const U128 p_red = mulU64(r.num, mag / g);
            if(p_red.hi == 0ULL){ setRatU64Unreduced<false>(p_red.lo, r.den / g); return; }
            mulU64ToBig(mag, RhsNeg);
            return;
        }
        case opp_r32: {
            const Rat32Data r = s.r32;
            if(mag <= UINT32_MAX){
                const uint64_t n = static_cast<uint64_t>(r.num) * mag;
                if(n <= UINT32_MAX) [[likely]] { s.r32.num = static_cast<uint32_t>(n); tag = Tag::Rat32Neg; }
                else setRatU64<true>(n, r.den);
                return;
            }
            s.r64 = Rat64Data{r.num, r.den};
            tag = opp_r64;
            [[fallthrough]];
        }
        case opp_r64: {
            const Rat64Data r = s.r64;
            const U128 p = mulU64(r.num, mag);
            if(p.hi == 0ULL) [[likely]] { s.r64.num = p.lo; tag = Tag::Rat64Neg; return; }
            const uint64_t g = std::gcd(mag, r.den);
            const U128 p_red = mulU64(r.num, mag / g);
            if(p_red.hi == 0ULL){ setRatU64Unreduced<true>(p_red.lo, r.den / g); return; }
            mulU64ToBig(mag, RhsNeg);
            return;
        }
        case Tag::Zero:
            return;
        case Tag::BigInt:
        case Tag::BigRat:
            mulU64ToBig(mag, RhsNeg);
            return;
        case Tag::Float:
            s.fp *= RhsNeg ? -static_cast<FloatingPoint>(mag) : static_cast<FloatingPoint>(mag);
            return;
    }
}

template<bool RhsNeg>
void RealValue::mulRat32(uint32_t num, uint32_t den) {
    ASSERT(num >= 1 && den >= 1);
    constexpr Tag same_i32 = RhsNeg ? Tag::Int32Neg : Tag::Int32Pos;
    constexpr Tag opp_i32  = RhsNeg ? Tag::Int32Pos : Tag::Int32Neg;
    constexpr Tag same_r32 = RhsNeg ? Tag::Rat32Neg : Tag::Rat32Pos;
    constexpr Tag opp_r32  = RhsNeg ? Tag::Rat32Pos : Tag::Rat32Neg;

    switch(tag){
        case Tag::Zero:
            return;
        case same_i32: {
            const uint64_t n = static_cast<uint64_t>(s.u32) * num;
            if(n <= UINT32_MAX) [[likely]] { s.r32 = Rat32Data{static_cast<uint32_t>(n), den}; tag = Tag::Rat32Pos; }
            else setRatU64<false>(n, den);
            return;
        }
        case opp_i32: {
            const uint64_t n = static_cast<uint64_t>(s.u32) * num;
            if(n <= UINT32_MAX) [[likely]] { s.r32 = Rat32Data{static_cast<uint32_t>(n), den}; tag = Tag::Rat32Neg; }
            else setRatU64<true>(n, den);
            return;
        }
        case same_r32: {
            const uint64_t n = static_cast<uint64_t>(s.r32.num) * num;
            const uint64_t d = static_cast<uint64_t>(s.r32.den) * den;
            if(((n | d) >> 32) == 0ULL) [[likely]] {
                s.r32 = Rat32Data{static_cast<uint32_t>(n), static_cast<uint32_t>(d)};
                tag = Tag::Rat32Pos;
            }else{
                setRatU64<false>(n, d);
            }
            return;
        }
        case opp_r32: {
            const uint64_t n = static_cast<uint64_t>(s.r32.num) * num;
            const uint64_t d = static_cast<uint64_t>(s.r32.den) * den;
            if(((n | d) >> 32) == 0ULL) [[likely]] {
                s.r32 = Rat32Data{static_cast<uint32_t>(n), static_cast<uint32_t>(d)};
                tag = Tag::Rat32Neg;
            }else{
                setRatU64<true>(n, d);
            }
            return;
        }
        default:
            mulRat64<RhsNeg>(num, den);
            return;
    }
}

template<bool RhsNeg>
void RealValue::mulRat64(uint64_t num, uint64_t den) {
    ASSERT(num >= 1 && den >= 1);
    constexpr Tag same_i32 = RhsNeg ? Tag::Int32Neg : Tag::Int32Pos;
    constexpr Tag opp_i32  = RhsNeg ? Tag::Int32Pos : Tag::Int32Neg;
    constexpr Tag same_i64 = RhsNeg ? Tag::Int64Neg : Tag::Int64Pos;
    constexpr Tag opp_i64  = RhsNeg ? Tag::Int64Pos : Tag::Int64Neg;
    constexpr Tag same_r32 = RhsNeg ? Tag::Rat32Neg : Tag::Rat32Pos;
    constexpr Tag opp_r32  = RhsNeg ? Tag::Rat32Pos : Tag::Rat32Neg;
    constexpr Tag same_r64 = RhsNeg ? Tag::Rat64Neg : Tag::Rat64Pos;
    constexpr Tag opp_r64  = RhsNeg ? Tag::Rat64Pos : Tag::Rat64Neg;

    switch(tag){
        case Tag::Zero:
            return;
        case same_i32:
            s.u64 = s.u32;
            tag = same_i64;
            [[fallthrough]];
        case same_i64: {
            const uint64_t a = s.u64;
            const U128 p = mulU64(a, num);
            if(p.hi == 0ULL) [[likely]] { setRatU64Unreduced<false>(p.lo, den); return; }
            const uint64_t g = std::gcd(a, den);
            const U128 p_red = mulU64(a / g, num);
            if(p_red.hi == 0ULL){ setRatU64Unreduced<false>(p_red.lo, den / g); return; }
            mulRatU64ToBig(num, den, RhsNeg);
            return;
        }
        case opp_i32:
            s.u64 = s.u32;
            tag = opp_i64;
            [[fallthrough]];
        case opp_i64: {
            const uint64_t a = s.u64;
            const U128 p = mulU64(a, num);
            if(p.hi == 0ULL) [[likely]] { setRatU64Unreduced<true>(p.lo, den); return; }
            const uint64_t g = std::gcd(a, den);
            const U128 p_red = mulU64(a / g, num);
            if(p_red.hi == 0ULL){ setRatU64Unreduced<true>(p_red.lo, den / g); return; }
            mulRatU64ToBig(num, den, RhsNeg);
            return;
        }
        case same_r32:
            s.r64 = Rat64Data{s.r32.num, s.r32.den};
            tag = same_r64;
            [[fallthrough]];
        case same_r64: {
            const Rat64Data a = s.r64;
            const U128 raw_den = mulU64(a.den, den);
            const U128 raw_num = mulU64(a.num, num);
            if((raw_den.hi | raw_num.hi) == 0ULL) [[likely]] {
                setRatU64Unreduced<false>(raw_num.lo, raw_den.lo);
                return;
            }
            reduce();
            if(tag != same_r64){ mulRat64<RhsNeg>(num, den); return; }
            const Rat64Data ra = s.r64;
            const uint64_t g1 = std::gcd(ra.num, den);
            const uint64_t g2 = std::gcd(num, ra.den);
            const U128 new_den = mulU64(ra.den / g2, den / g1);
            const U128 new_num = mulU64(ra.num / g1, num / g2);
            if((new_den.hi | new_num.hi) == 0ULL){ setRatU64Unreduced<false>(new_num.lo, new_den.lo); return; }
            mulRatU64ToBig(num, den, RhsNeg);
            return;
        }
        case opp_r32:
            s.r64 = Rat64Data{s.r32.num, s.r32.den};
            tag = opp_r64;
            [[fallthrough]];
        case opp_r64: {
            const Rat64Data a = s.r64;
            const U128 raw_den = mulU64(a.den, den);
            const U128 raw_num = mulU64(a.num, num);
            if((raw_den.hi | raw_num.hi) == 0ULL) [[likely]] {
                setRatU64Unreduced<true>(raw_num.lo, raw_den.lo);
                return;
            }
            reduce();
            if(tag != opp_r64){ mulRat64<RhsNeg>(num, den); return; }
            const Rat64Data ra = s.r64;
            const uint64_t g1 = std::gcd(ra.num, den);
            const uint64_t g2 = std::gcd(num, ra.den);
            const U128 new_den = mulU64(ra.den / g2, den / g1);
            const U128 new_num = mulU64(ra.num / g1, num / g2);
            if((new_den.hi | new_num.hi) == 0ULL){ setRatU64Unreduced<true>(new_num.lo, new_den.lo); return; }
            mulRatU64ToBig(num, den, RhsNeg);
            return;
        }
        case Tag::BigInt:
        case Tag::BigRat:
            mulRatU64ToBig(num, den, RhsNeg);
            return;
        case Tag::Float: {
            const FloatingPoint v = static_cast<FloatingPoint>(num) / static_cast<FloatingPoint>(den);
            s.fp *= RhsNeg ? -v : v;
            return;
        }
    }
}

void RealValue::mulBigInt(const __mpz_struct& rhs) {
    if(tag == Tag::Float){
        if(mpz_sgn(&rhs) == 0){
            if(std::isfinite(s.fp)) setZero();
            else s.fp = std::numeric_limits<FloatingPoint>::quiet_NaN();
        }else{
            s.fp *= static_cast<FloatingPoint>(mpz_get_d(&rhs));
        }
        return;
    }
    if(isZero()) return;
    if(mpz_sgn(&rhs) == 0){
        destroyBig();
        setZero();
        return;
    }
    if(tag == Tag::Int32Pos || tag == Tag::Int32Neg ||
       tag == Tag::Int64Pos || tag == Tag::Int64Neg || tag == Tag::BigInt){
        promoteToBigInt();
        mpz_mul(&s.z, &s.z, &rhs);
        return;
    }
    promoteToBigRat();
    mpq_t tmp;
    mpz_init_set(mpq_numref(tmp), &rhs);
    mpz_init_set_ui(mpq_denref(tmp), 1);
    mpq_mul(&s.q, &s.q, tmp);
    mpq_clear(tmp);
}

void RealValue::mulBigRat(const __mpq_struct& rhs) {
    if(tag == Tag::Float){
        if(mpq_sgn(&rhs) == 0){
            if(std::isfinite(s.fp)) setZero();
            else s.fp = std::numeric_limits<FloatingPoint>::quiet_NaN();
        }else{
            s.fp *= static_cast<FloatingPoint>(mpq_get_d(&rhs));
        }
        return;
    }
    if(isZero()) return;
    if(mpq_sgn(&rhs) == 0){
        destroyBig();
        setZero();
        return;
    }
    promoteToBigRat();
    mpq_mul(&s.q, &s.q, &rhs);
}

void RealValue::mul(const RealValue& rhs) {
    switch(tagPair(tag, rhs.tag)){
        case tagPair(Tag::Zero, Tag::Int32Pos):
        case tagPair(Tag::Zero, Tag::Int32Neg):
        case tagPair(Tag::Zero, Tag::Rat32Pos):
        case tagPair(Tag::Zero, Tag::Rat32Neg):
        case tagPair(Tag::Zero, Tag::Int64Pos):
        case tagPair(Tag::Zero, Tag::Int64Neg):
        case tagPair(Tag::Zero, Tag::Rat64Pos):
        case tagPair(Tag::Zero, Tag::Rat64Neg):
        case tagPair(Tag::Zero, Tag::Zero):
        case tagPair(Tag::Zero, Tag::BigInt):
        case tagPair(Tag::Zero, Tag::BigRat):
            return;
        case tagPair(Tag::Zero, Tag::Float):
            if(!std::isfinite(rhs.s.fp)){
                s.fp = std::numeric_limits<FloatingPoint>::quiet_NaN();
                tag = Tag::Float;
            }
            return;
        case tagPair(Tag::Float, Tag::Zero):
            if(std::isfinite(s.fp)) setZero();
            else s.fp = std::numeric_limits<FloatingPoint>::quiet_NaN();
            return;
        case tagPair(Tag::Float, Tag::Float):
            s.fp *= rhs.s.fp;
            return;
        case tagPair(Tag::Float, Tag::Int32Pos): s.fp *= static_cast<FloatingPoint>(rhs.s.u32); return;
        case tagPair(Tag::Float, Tag::Int32Neg): s.fp *= -static_cast<FloatingPoint>(rhs.s.u32); return;
        case tagPair(Tag::Float, Tag::Int64Pos): s.fp *= static_cast<FloatingPoint>(rhs.s.u64); return;
        case tagPair(Tag::Float, Tag::Int64Neg): s.fp *= -static_cast<FloatingPoint>(rhs.s.u64); return;
        case tagPair(Tag::Float, Tag::Rat32Pos): s.fp *= static_cast<FloatingPoint>(rhs.s.r32.num) / static_cast<FloatingPoint>(rhs.s.r32.den); return;
        case tagPair(Tag::Float, Tag::Rat32Neg): s.fp *= -static_cast<FloatingPoint>(rhs.s.r32.num) / static_cast<FloatingPoint>(rhs.s.r32.den); return;
        case tagPair(Tag::Float, Tag::Rat64Pos): s.fp *= static_cast<FloatingPoint>(rhs.s.r64.num) / static_cast<FloatingPoint>(rhs.s.r64.den); return;
        case tagPair(Tag::Float, Tag::Rat64Neg): s.fp *= -static_cast<FloatingPoint>(rhs.s.r64.num) / static_cast<FloatingPoint>(rhs.s.r64.den); return;
        case tagPair(Tag::Float, Tag::BigInt):   mulBigInt(rhs.s.z); return;
        case tagPair(Tag::Float, Tag::BigRat):   mulBigRat(rhs.s.q); return;
        case tagPair(Tag::Int32Pos, Tag::Float):
        case tagPair(Tag::Int32Neg, Tag::Float):
        case tagPair(Tag::Rat32Pos, Tag::Float):
        case tagPair(Tag::Rat32Neg, Tag::Float):
        case tagPair(Tag::Int64Pos, Tag::Float):
        case tagPair(Tag::Int64Neg, Tag::Float):
        case tagPair(Tag::Rat64Pos, Tag::Float):
        case tagPair(Tag::Rat64Neg, Tag::Float):
        case tagPair(Tag::BigInt,   Tag::Float):
        case tagPair(Tag::BigRat,   Tag::Float):
            s.fp = toFloatAndDestroy() * rhs.s.fp;
            tag = Tag::Float;
            return;
        case tagPair(Tag::Int32Pos, Tag::Zero):
        case tagPair(Tag::Int32Neg, Tag::Zero):
        case tagPair(Tag::Rat32Pos, Tag::Zero):
        case tagPair(Tag::Rat32Neg, Tag::Zero):
        case tagPair(Tag::Int64Pos, Tag::Zero):
        case tagPair(Tag::Int64Neg, Tag::Zero):
        case tagPair(Tag::Rat64Pos, Tag::Zero):
        case tagPair(Tag::Rat64Neg, Tag::Zero):
        case tagPair(Tag::BigInt,   Tag::Zero):
        case tagPair(Tag::BigRat,   Tag::Zero):
            destroyBig();
            setZero();
            return;
        case tagPair(Tag::Int32Pos, Tag::Int32Pos):
        case tagPair(Tag::Int32Neg, Tag::Int32Neg):
            setU64NonZero<false>(static_cast<uint64_t>(s.u32) * rhs.s.u32);
            return;
        case tagPair(Tag::Int32Pos, Tag::Int32Neg):
        case tagPair(Tag::Int32Neg, Tag::Int32Pos):
            setU64NonZero<true>(static_cast<uint64_t>(s.u32) * rhs.s.u32);
            return;
        case tagPair(Tag::Int64Pos, Tag::Int64Pos):
        case tagPair(Tag::Int64Neg, Tag::Int64Neg): {
            const U128 p = mulU64(s.u64, rhs.s.u64);
            setU128NonZero<false>(p.hi, p.lo);
            return;
        }
        case tagPair(Tag::Int64Pos, Tag::Int64Neg):
        case tagPair(Tag::Int64Neg, Tag::Int64Pos): {
            const U128 p = mulU64(s.u64, rhs.s.u64);
            setU128NonZero<true>(p.hi, p.lo);
            return;
        }
        case tagPair(Tag::Rat32Pos, Tag::Rat32Pos):
        case tagPair(Tag::Rat32Neg, Tag::Rat32Neg): {
            const uint64_t n = static_cast<uint64_t>(s.r32.num) * rhs.s.r32.num;
            const uint64_t d = static_cast<uint64_t>(s.r32.den) * rhs.s.r32.den;
            if(((n | d) >> 32) == 0ULL) [[likely]] {
                s.r32 = Rat32Data{static_cast<uint32_t>(n), static_cast<uint32_t>(d)};
                tag = Tag::Rat32Pos;
            }else{
                setRatU64<false>(n, d);
            }
            return;
        }
        case tagPair(Tag::Rat32Pos, Tag::Rat32Neg):
        case tagPair(Tag::Rat32Neg, Tag::Rat32Pos): {
            const uint64_t n = static_cast<uint64_t>(s.r32.num) * rhs.s.r32.num;
            const uint64_t d = static_cast<uint64_t>(s.r32.den) * rhs.s.r32.den;
            if(((n | d) >> 32) == 0ULL) [[likely]] {
                s.r32 = Rat32Data{static_cast<uint32_t>(n), static_cast<uint32_t>(d)};
                tag = Tag::Rat32Neg;
            }else{
                setRatU64<true>(n, d);
            }
            return;
        }
        default:
            break;
    }

    switch(rhs.tag){
        case Tag::Zero:     destroyBig(); setZero(); break;
        case Tag::Int32Pos: mulU64Mag<false>(rhs.s.u32); break;
        case Tag::Int32Neg: mulU64Mag<true>(rhs.s.u32); break;
        case Tag::Rat32Pos: mulRat32<false>(rhs.s.r32.num, rhs.s.r32.den); break;
        case Tag::Rat32Neg: mulRat32<true>(rhs.s.r32.num, rhs.s.r32.den); break;
        case Tag::Int64Pos: mulU64Mag<false>(rhs.s.u64); break;
        case Tag::Int64Neg: mulU64Mag<true>(rhs.s.u64); break;
        case Tag::Rat64Pos: mulRat64<false>(rhs.s.r64.num, rhs.s.r64.den); break;
        case Tag::Rat64Neg: mulRat64<true>(rhs.s.r64.num, rhs.s.r64.den); break;
        case Tag::BigInt:   mulBigInt(rhs.s.z); break;
        case Tag::BigRat:   mulBigRat(rhs.s.q); break;
        case Tag::Float:
            if(tag == Tag::Zero){
                if(!std::isfinite(rhs.s.fp)){
                    s.fp = std::numeric_limits<FloatingPoint>::quiet_NaN();
                    tag = Tag::Float;
                }
            }else{
                s.fp = toFloatAndDestroy() * rhs.s.fp;
                tag = Tag::Float;
            }
            break;
    }
}

void RealValue::div(const RealValue& rhs) {
    if(tag == Tag::Float || rhs.tag == Tag::Float){
        if(tag == Tag::Zero){
            // Exact 0 / nonzero_non_NaN = exact 0; 0 / 0.0 or 0 / NaN = NaN.
            if(rhs.s.fp == static_cast<FloatingPoint>(0.0) || std::isnan(rhs.s.fp)){
                s.fp = std::numeric_limits<FloatingPoint>::quiet_NaN();
                tag = Tag::Float;
            }
            return;
        }
        s.fp = toFloatAndDestroy() / rhs.toFloat();
        tag = Tag::Float;
        return;
    }
    ASSERT(!rhs.isZero());
    if(isZero()) return;
    switch(rhs.tag){
        case Tag::Zero:
        case Tag::Float:
            ASSERT(false);
            break;
        case Tag::Int32Pos:
            if(rhs.s.u32 != 1) mulRat32<false>(1U, rhs.s.u32);
            break;
        case Tag::Int32Neg:
            if(rhs.s.u32 == 1) negate();
            else mulRat32<true>(1U, rhs.s.u32);
            break;
        case Tag::Int64Pos:
            mulRat64<false>(1ULL, rhs.s.u64);
            break;
        case Tag::Int64Neg:
            mulRat64<true>(1ULL, rhs.s.u64);
            break;
        case Tag::Rat32Pos:
            if(rhs.s.r32.num == 1) mulU64Mag<false>(rhs.s.r32.den);
            else mulRat32<false>(rhs.s.r32.den, rhs.s.r32.num);
            break;
        case Tag::Rat32Neg:
            if(rhs.s.r32.num == 1) mulU64Mag<true>(rhs.s.r32.den);
            else mulRat32<true>(rhs.s.r32.den, rhs.s.r32.num);
            break;
        case Tag::Rat64Pos:
            if(rhs.s.r64.num == 1) mulU64Mag<false>(rhs.s.r64.den);
            else mulRat64<false>(rhs.s.r64.den, rhs.s.r64.num);
            break;
        case Tag::Rat64Neg:
            if(rhs.s.r64.num == 1) mulU64Mag<true>(rhs.s.r64.den);
            else mulRat64<true>(rhs.s.r64.den, rhs.s.r64.num);
            break;
        case Tag::BigInt: {
            promoteToBigRat();
            mpq_t tmp;
            mpz_init_set(mpq_numref(tmp), &rhs.s.z);
            mpz_init_set_ui(mpq_denref(tmp), 1);
            mpq_div(&s.q, &s.q, tmp);
            mpq_clear(tmp);
            break;
        }
        case Tag::BigRat:
            promoteToBigRat();
            mpq_div(&s.q, &s.q, &rhs.s.q);
            break;
    }
}

// ---------------------------------------------------------------------------
// Static-sign inline helpers for Direct Node Folding
// ---------------------------------------------------------------------------

template<bool LhsNeg>
KICAS_FORCEINLINE void RealValue::addRat32NodeSame(const Node::Metadata& node) {
    const NativeRational p = Node::NativeRationalNode::downcast(node).payload;
    if(((p.num | p.den) >> 32) == 0ULL) [[likely]] {
        const Rat32Data a = s.r32;
        const uint32_t b_num = static_cast<uint32_t>(p.num);
        const uint32_t b_den = static_cast<uint32_t>(p.den);
        if(a.den == b_den){
            const uint64_t sum = static_cast<uint64_t>(a.num) + b_num;
            if(sum <= UINT32_MAX) [[likely]] { s.r32.num = static_cast<uint32_t>(sum); return; }
            setRatU64<LhsNeg>(sum, b_den);
            return;
        }
        const uint64_t p1 = static_cast<uint64_t>(a.num) * b_den;
        const uint64_t p2 = static_cast<uint64_t>(b_num) * a.den;
        const uint64_t n = p1 + p2;
        const uint64_t d = static_cast<uint64_t>(a.den) * b_den;
        if(n >= p1) [[likely]] {
            if(((n | d) >> 32) == 0ULL) [[likely]] {
                s.r32 = Rat32Data{static_cast<uint32_t>(n), static_cast<uint32_t>(d)};
                return;
            }
            setRatU64<LhsNeg>(n, d);
            return;
        }
        setRatU128(1ULL, n, d, LhsNeg);
        return;
    }
    addRat64<LhsNeg>(p.num, p.den);
}

template<bool LhsNeg>
KICAS_FORCEINLINE void RealValue::addRat32NodeOpp(const Node::Metadata& node) {
    constexpr Tag opp_r32 = LhsNeg ? Tag::Rat32Pos : Tag::Rat32Neg;
    const NativeRational p = Node::NativeRationalNode::downcast(node).payload;
    if(((p.num | p.den) >> 32) == 0ULL) [[likely]] {
        const Rat32Data a = s.r32;
        const uint32_t b_num = static_cast<uint32_t>(p.num);
        const uint32_t b_den = static_cast<uint32_t>(p.den);
        if(a.den == b_den){
            if(a.num > b_num){ s.r32.num = a.num - b_num; }
            else if(a.num < b_num){ s.r32.num = b_num - a.num; tag = opp_r32; }
            else { setZero(); }
            return;
        }
        const uint64_t p1 = static_cast<uint64_t>(a.num) * b_den;
        const uint64_t p2 = static_cast<uint64_t>(b_num) * a.den;
        const uint64_t d = static_cast<uint64_t>(a.den) * b_den;
        if(p1 > p2){
            const uint64_t n = p1 - p2;
            if(((n | d) >> 32) == 0ULL) [[likely]] s.r32 = Rat32Data{static_cast<uint32_t>(n), static_cast<uint32_t>(d)};
            else setRatU64<LhsNeg>(n, d);
        }else if(p1 < p2){
            const uint64_t n = p2 - p1;
            if(((n | d) >> 32) == 0ULL) [[likely]] { s.r32 = Rat32Data{static_cast<uint32_t>(n), static_cast<uint32_t>(d)}; tag = opp_r32; }
            else setRatU64<!LhsNeg>(n, d);
        }else{
            setZero();
        }
        return;
    }
    addRat64<!LhsNeg>(p.num, p.den);
}

template<bool LhsNeg>
KICAS_FORCEINLINE void RealValue::addRat32IntNodeSame(uint64_t mag) {
    const Rat32Data r = s.r32;
    if(mag <= UINT32_MAX) [[likely]] {
        const uint64_t p = mag * r.den;
        const uint64_t n = r.num + p;
        if(n >= p) [[likely]] {
            if(n <= UINT32_MAX) [[likely]] s.r32.num = static_cast<uint32_t>(n);
            else setRatU64<LhsNeg>(n, r.den);
        }else{
            setRatU128(1ULL, n, r.den, LhsNeg);
        }
        return;
    }
    s.r64 = Rat64Data{r.num, r.den};
    tag = LhsNeg ? Tag::Rat64Neg : Tag::Rat64Pos;
    addRat64IntNodeSame<LhsNeg>(mag);
}

template<bool LhsNeg>
KICAS_FORCEINLINE void RealValue::addRat32IntNodeOpp(uint64_t mag) {
    constexpr Tag opp_r32 = LhsNeg ? Tag::Rat32Pos : Tag::Rat32Neg;
    const Rat32Data r = s.r32;
    if(mag <= UINT32_MAX) [[likely]] {
        const uint64_t p = mag * r.den;
        if(r.num > p){ s.r32.num = static_cast<uint32_t>(r.num - p); return; }
        if(r.num < p){
            const uint64_t d = p - r.num;
            if(d <= UINT32_MAX) [[likely]] { s.r32.num = static_cast<uint32_t>(d); tag = opp_r32; }
            else setRatU64<!LhsNeg>(d, r.den);
            return;
        }
        setZero();
        return;
    }
    s.r64 = Rat64Data{r.num, r.den};
    tag = LhsNeg ? Tag::Rat64Neg : Tag::Rat64Pos;
    addRat64IntNodeOpp<LhsNeg>(mag);
}

template<bool LhsNeg>
KICAS_FORCEINLINE void RealValue::addRat64IntNodeSame(uint64_t mag) {
    const Rat64Data r = s.r64;
    const U128 p = mulU64(mag, r.den);
    const uint64_t lo = p.lo + r.num;
    const uint64_t hi = p.hi + (lo < p.lo ? 1ULL : 0ULL);
    if(hi == 0ULL) [[likely]] { s.r64.num = lo; return; }
    setRatU128(hi, lo, r.den, LhsNeg);
}

template<bool LhsNeg>
KICAS_FORCEINLINE void RealValue::addRat64IntNodeOpp(uint64_t mag) {
    constexpr Tag opp_r64 = LhsNeg ? Tag::Rat64Pos : Tag::Rat64Neg;
    const Rat64Data r = s.r64;
    const U128 p = mulU64(mag, r.den);
    if(p.hi == 0ULL) [[likely]] {
        if(r.num > p.lo){ s.r64.num = r.num - p.lo; }
        else if(r.num < p.lo){ s.r64.num = p.lo - r.num; tag = opp_r64; }
        else { setZero(); }
        return;
    }
    const uint64_t hi = p.hi - (p.lo < r.num ? 1ULL : 0ULL);
    const uint64_t lo = p.lo - r.num;
    if(hi == 0ULL){ s.r64.num = lo; tag = opp_r64; return; }
    setRatU128(hi, lo, r.den, !LhsNeg);
}

template<bool LhsNeg>
KICAS_FORCEINLINE void RealValue::addRat64NodeSame(const Node::Metadata& node) {
    const NativeRational p = Node::NativeRationalNode::downcast(node).payload;
    const Rat64Data a = s.r64;
    if(a.den == p.den){
        const uint64_t sum = a.num + p.num;
        if(sum >= a.num) [[likely]] { s.r64.num = sum; return; }
        setRatU128(1ULL, sum, a.den, LhsNeg);
        return;
    }
    addRat64<LhsNeg>(p.num, p.den);
}

template<bool LhsNeg>
KICAS_FORCEINLINE void RealValue::addRat64NodeOpp(const Node::Metadata& node) {
    constexpr Tag opp_r64 = LhsNeg ? Tag::Rat64Pos : Tag::Rat64Neg;
    const NativeRational p = Node::NativeRationalNode::downcast(node).payload;
    const Rat64Data a = s.r64;
    if(a.den == p.den){
        if(a.num > p.num){ s.r64.num = a.num - p.num; }
        else if(a.num < p.num){ s.r64.num = p.num - a.num; tag = opp_r64; }
        else { setZero(); }
        return;
    }
    addRat64<!LhsNeg>(p.num, p.den);
}

template<bool ResNeg, bool RhsNeg>
KICAS_FORCEINLINE void RealValue::mulRat32Node(const Node::Metadata& node) {
    const NativeRational p = Node::NativeRationalNode::downcast(node).payload;
    if(((p.num | p.den) >> 32) == 0ULL) [[likely]] {
        const uint64_t n = static_cast<uint64_t>(s.r32.num) * p.num;
        const uint64_t d = static_cast<uint64_t>(s.r32.den) * p.den;
        if(((n | d) >> 32) == 0ULL) [[likely]] {
            s.r32 = Rat32Data{static_cast<uint32_t>(n), static_cast<uint32_t>(d)};
            tag = ResNeg ? Tag::Rat32Neg : Tag::Rat32Pos;
            return;
        }
        setRatU64<ResNeg>(n, d);
        return;
    }
    mulRat64<RhsNeg>(p.num, p.den);
}

template<bool ResNeg, bool RhsNeg>
KICAS_FORCEINLINE void RealValue::mulInt32RatNode(const Node::Metadata& node) {
    const NativeRational p = Node::NativeRationalNode::downcast(node).payload;
    if(((p.num | p.den) >> 32) == 0ULL) [[likely]] {
        const uint64_t n = static_cast<uint64_t>(s.u32) * p.num;
        if(n <= UINT32_MAX) [[likely]] {
            s.r32 = Rat32Data{static_cast<uint32_t>(n), static_cast<uint32_t>(p.den)};
            tag = ResNeg ? Tag::Rat32Neg : Tag::Rat32Pos;
        }else{
            setRatU64<ResNeg>(n, p.den);
        }
        return;
    }
    mulRat64<RhsNeg>(p.num, p.den);
}

// ---------------------------------------------------------------------------
// Direct Node Folding (12 x 8 single-switch dense double dispatch, 100% static sign)
// ---------------------------------------------------------------------------

void RealValue::addNodeSlow(const Node::Metadata& node) {
    using namespace Node;
    ASSERT(static_cast<uint32_t>(node.type) - static_cast<uint32_t>(TypeZero) <= 7U);

    switch(nodePair(tag, node.type)){
        case nodePair(Tag::Int32Pos, TypeZero):
        case nodePair(Tag::Int32Neg, TypeZero):
        case nodePair(Tag::Rat32Pos, TypeZero):
        case nodePair(Tag::Rat32Neg, TypeZero):
        case nodePair(Tag::Int64Pos, TypeZero):
        case nodePair(Tag::Int64Neg, TypeZero):
        case nodePair(Tag::Rat64Pos, TypeZero):
        case nodePair(Tag::Rat64Neg, TypeZero):
        case nodePair(Tag::Zero,     TypeZero):
        case nodePair(Tag::BigInt,   TypeZero):
        case nodePair(Tag::BigRat,   TypeZero):
        case nodePair(Tag::Float,    TypeZero):
            return;

        // ---- Zero + Node (direct store, zero arithmetic!) ----
        case nodePair(Tag::Zero, TypeIntNativePos):
            setU64NonZero<false>(NativeIntegerNode::downcast(node).payload);
            return;
        case nodePair(Tag::Zero, TypeIntNativeNeg):
            setU64NonZero<true>(NativeIntegerNode::downcast(node).payload);
            return;
        case nodePair(Tag::Zero, TypeRatNativePos): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            setRatU64Unreduced<false>(p.num, p.den);
            return;
        }
        case nodePair(Tag::Zero, TypeRatNativeNeg): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            setRatU64Unreduced<true>(p.num, p.den);
            return;
        }
        // ---- Float absorbing Node (noinline so exact paths touch zero XMM regs) ----
        case nodePair(Tag::Zero,     TypeFloat):
        case nodePair(Tag::Int32Pos, TypeFloat):
        case nodePair(Tag::Int32Neg, TypeFloat):
        case nodePair(Tag::Rat32Pos, TypeFloat):
        case nodePair(Tag::Rat32Neg, TypeFloat):
        case nodePair(Tag::Int64Pos, TypeFloat):
        case nodePair(Tag::Int64Neg, TypeFloat):
        case nodePair(Tag::Rat64Pos, TypeFloat):
        case nodePair(Tag::Rat64Neg, TypeFloat):
        case nodePair(Tag::BigInt,   TypeFloat):
        case nodePair(Tag::BigRat,   TypeFloat):
        case nodePair(Tag::Float,    TypeFloat):
        case nodePair(Tag::Float,    TypeIntNativePos):
        case nodePair(Tag::Float,    TypeIntNativeNeg):
        case nodePair(Tag::Float,    TypeRatNativePos):
        case nodePair(Tag::Float,    TypeRatNativeNeg):
        case nodePair(Tag::Float,    TypeIntBig):
        case nodePair(Tag::Float,    TypeRatBig):
            addFloatNode(node);
            return;

        // ---- Int64 + IntNative (static sign) ----
        case nodePair(Tag::Int64Pos, TypeIntNativePos): {
            const uint64_t sum = s.u64 + NativeIntegerNode::downcast(node).payload;
            if(sum >= s.u64) [[likely]] s.u64 = sum;
            else setU128NonZero<false>(1ULL, sum);
            return;
        }
        case nodePair(Tag::Int64Neg, TypeIntNativeNeg): {
            const uint64_t sum = s.u64 + NativeIntegerNode::downcast(node).payload;
            if(sum >= s.u64) [[likely]] s.u64 = sum;
            else setU128NonZero<true>(1ULL, sum);
            return;
        }
        case nodePair(Tag::Int64Pos, TypeIntNativeNeg): {
            const uint64_t mag = NativeIntegerNode::downcast(node).payload;
            if(s.u64 > mag) setU64NonZero<false>(s.u64 - mag);
            else if(s.u64 < mag) setU64NonZero<true>(mag - s.u64);
            else setZero();
            return;
        }
        case nodePair(Tag::Int64Neg, TypeIntNativePos): {
            const uint64_t mag = NativeIntegerNode::downcast(node).payload;
            if(s.u64 > mag) setU64NonZero<true>(s.u64 - mag);
            else if(s.u64 < mag) setU64NonZero<false>(mag - s.u64);
            else setZero();
            return;
        }

        // ---- Int32 + Large IntNative / RatNative ----
        case nodePair(Tag::Int32Pos, TypeIntNativePos):
        case nodePair(Tag::Int32Neg, TypeIntNativePos):
            addU64<false>(NativeIntegerNode::downcast(node).payload);
            return;
        case nodePair(Tag::Int32Pos, TypeIntNativeNeg):
        case nodePair(Tag::Int32Neg, TypeIntNativeNeg):
            addU64<true>(NativeIntegerNode::downcast(node).payload);
            return;
        case nodePair(Tag::Int32Pos, TypeRatNativePos):
        case nodePair(Tag::Int32Neg, TypeRatNativePos): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(((p.num | p.den) >> 32) == 0ULL) [[likely]]
                addRat32<false>(static_cast<uint32_t>(p.num), static_cast<uint32_t>(p.den));
            else
                addRat64<false>(p.num, p.den);
            return;
        }
        case nodePair(Tag::Int32Pos, TypeRatNativeNeg):
        case nodePair(Tag::Int32Neg, TypeRatNativeNeg): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(((p.num | p.den) >> 32) == 0ULL) [[likely]]
                addRat32<true>(static_cast<uint32_t>(p.num), static_cast<uint32_t>(p.den));
            else
                addRat64<true>(p.num, p.den);
            return;
        }

        // ---- Rat32 + RatNative (static sign) ----
        case nodePair(Tag::Rat32Pos, TypeRatNativePos): addRat32NodeSame<false>(node); return;
        case nodePair(Tag::Rat32Neg, TypeRatNativeNeg): addRat32NodeSame<true>(node);  return;
        case nodePair(Tag::Rat32Pos, TypeRatNativeNeg): addRat32NodeOpp<false>(node);  return;
        case nodePair(Tag::Rat32Neg, TypeRatNativePos): addRat32NodeOpp<true>(node);   return;

        // ---- Rat32 + IntNative (static sign) ----
        case nodePair(Tag::Rat32Pos, TypeIntNativePos): addRat32IntNodeSame<false>(NativeIntegerNode::downcast(node).payload); return;
        case nodePair(Tag::Rat32Neg, TypeIntNativeNeg): addRat32IntNodeSame<true>(NativeIntegerNode::downcast(node).payload);  return;
        case nodePair(Tag::Rat32Pos, TypeIntNativeNeg): addRat32IntNodeOpp<false>(NativeIntegerNode::downcast(node).payload);  return;
        case nodePair(Tag::Rat32Neg, TypeIntNativePos): addRat32IntNodeOpp<true>(NativeIntegerNode::downcast(node).payload);   return;

        // ---- Rat64 + IntNative (static sign) ----
        case nodePair(Tag::Rat64Pos, TypeIntNativePos): addRat64IntNodeSame<false>(NativeIntegerNode::downcast(node).payload); return;
        case nodePair(Tag::Rat64Neg, TypeIntNativeNeg): addRat64IntNodeSame<true>(NativeIntegerNode::downcast(node).payload);  return;
        case nodePair(Tag::Rat64Pos, TypeIntNativeNeg): addRat64IntNodeOpp<false>(NativeIntegerNode::downcast(node).payload);  return;
        case nodePair(Tag::Rat64Neg, TypeIntNativePos): addRat64IntNodeOpp<true>(NativeIntegerNode::downcast(node).payload);   return;

        // ---- Rat64 + RatNative (static sign) ----
        case nodePair(Tag::Rat64Pos, TypeRatNativePos): addRat64NodeSame<false>(node); return;
        case nodePair(Tag::Rat64Neg, TypeRatNativeNeg): addRat64NodeSame<true>(node);  return;
        case nodePair(Tag::Rat64Pos, TypeRatNativeNeg): addRat64NodeOpp<false>(node);  return;
        case nodePair(Tag::Rat64Neg, TypeRatNativePos): addRat64NodeOpp<true>(node);   return;

        // ---- Int64 / BigInt / BigRat + Native Rat / Int ----
        case nodePair(Tag::Int64Pos, TypeRatNativePos):
        case nodePair(Tag::Int64Neg, TypeRatNativePos): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            addRat64<false>(p.num, p.den);
            return;
        }
        case nodePair(Tag::Int64Pos, TypeRatNativeNeg):
        case nodePair(Tag::Int64Neg, TypeRatNativeNeg): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            addRat64<true>(p.num, p.den);
            return;
        }
        case nodePair(Tag::BigInt, TypeIntNativePos):
        case nodePair(Tag::BigRat, TypeIntNativePos):
            addU64ToBig(NativeIntegerNode::downcast(node).payload, false);
            return;
        case nodePair(Tag::BigInt, TypeIntNativeNeg):
        case nodePair(Tag::BigRat, TypeIntNativeNeg):
            addU64ToBig(NativeIntegerNode::downcast(node).payload, true);
            return;
        case nodePair(Tag::BigInt, TypeRatNativePos):
        case nodePair(Tag::BigRat, TypeRatNativePos): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            addRatU64ToBig(p.num, p.den, false);
            return;
        }
        case nodePair(Tag::BigInt, TypeRatNativeNeg):
        case nodePair(Tag::BigRat, TypeRatNativeNeg): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            addRatU64ToBig(p.num, p.den, true);
            return;
        }

        // ---- Any + BigInt / BigRat Node ----
        case nodePair(Tag::Zero,     TypeIntBig):
        case nodePair(Tag::Int32Pos, TypeIntBig):
        case nodePair(Tag::Int32Neg, TypeIntBig):
        case nodePair(Tag::Int64Pos, TypeIntBig):
        case nodePair(Tag::Int64Neg, TypeIntBig):
        case nodePair(Tag::BigInt,   TypeIntBig):
            promoteToBigInt();
            mpz_add(&s.z, &s.z, &BigIntegerNode::downcast(node).payload);
            normalizeBigIntZero();
            return;
        case nodePair(Tag::Rat32Pos, TypeIntBig):
        case nodePair(Tag::Rat32Neg, TypeIntBig):
        case nodePair(Tag::Rat64Pos, TypeIntBig):
        case nodePair(Tag::Rat64Neg, TypeIntBig):
        case nodePair(Tag::BigRat,   TypeIntBig):
            addBigInt(BigIntegerNode::downcast(node).payload);
            return;
        case nodePair(Tag::Zero,     TypeRatBig):
        case nodePair(Tag::Int32Pos, TypeRatBig):
        case nodePair(Tag::Int32Neg, TypeRatBig):
        case nodePair(Tag::Rat32Pos, TypeRatBig):
        case nodePair(Tag::Rat32Neg, TypeRatBig):
        case nodePair(Tag::Int64Pos, TypeRatBig):
        case nodePair(Tag::Int64Neg, TypeRatBig):
        case nodePair(Tag::Rat64Pos, TypeRatBig):
        case nodePair(Tag::Rat64Neg, TypeRatBig):
        case nodePair(Tag::BigInt,   TypeRatBig):
        case nodePair(Tag::BigRat,   TypeRatBig):
            promoteToBigRat();
            mpq_add(&s.q, &s.q, &BigRationalNode::downcast(node).payload);
            normalizeBigRatZero();
            return;
        default:
            ASSERT(false);
            return;
    }
}

void RealValue::mulNodeSlow(const Node::Metadata& node) {
    using namespace Node;
    ASSERT(static_cast<uint32_t>(node.type) - static_cast<uint32_t>(TypeZero) <= 7U);

    switch(nodePair(tag, node.type)){
        case nodePair(Tag::Zero, TypeZero):
        case nodePair(Tag::Zero, TypeIntNativePos):
        case nodePair(Tag::Zero, TypeIntNativeNeg):
        case nodePair(Tag::Zero, TypeIntBig):
        case nodePair(Tag::Zero, TypeRatNativePos):
        case nodePair(Tag::Zero, TypeRatNativeNeg):
        case nodePair(Tag::Zero, TypeRatBig):
            return;
        // ---- Float absorbing Node (noinline so exact paths touch zero XMM regs) ----
        case nodePair(Tag::Zero,     TypeFloat):
        case nodePair(Tag::Int32Pos, TypeFloat):
        case nodePair(Tag::Int32Neg, TypeFloat):
        case nodePair(Tag::Rat32Pos, TypeFloat):
        case nodePair(Tag::Rat32Neg, TypeFloat):
        case nodePair(Tag::Int64Pos, TypeFloat):
        case nodePair(Tag::Int64Neg, TypeFloat):
        case nodePair(Tag::Rat64Pos, TypeFloat):
        case nodePair(Tag::Rat64Neg, TypeFloat):
        case nodePair(Tag::BigInt,   TypeFloat):
        case nodePair(Tag::BigRat,   TypeFloat):
        case nodePair(Tag::Float,    TypeZero):
        case nodePair(Tag::Float,    TypeFloat):
        case nodePair(Tag::Float,    TypeIntNativePos):
        case nodePair(Tag::Float,    TypeIntNativeNeg):
        case nodePair(Tag::Float,    TypeRatNativePos):
        case nodePair(Tag::Float,    TypeRatNativeNeg):
        case nodePair(Tag::Float,    TypeIntBig):
        case nodePair(Tag::Float,    TypeRatBig):
            mulFloatNode(node);
            return;

        case nodePair(Tag::Int32Pos, TypeZero):
        case nodePair(Tag::Int32Neg, TypeZero):
        case nodePair(Tag::Rat32Pos, TypeZero):
        case nodePair(Tag::Rat32Neg, TypeZero):
        case nodePair(Tag::Int64Pos, TypeZero):
        case nodePair(Tag::Int64Neg, TypeZero):
        case nodePair(Tag::Rat64Pos, TypeZero):
        case nodePair(Tag::Rat64Neg, TypeZero):
        case nodePair(Tag::BigInt,   TypeZero):
        case nodePair(Tag::BigRat,   TypeZero):
            destroyBig();
            setZero();
            return;

        // ---- Rat32 * RatNative (static sign, zero sign/zero checks!) ----
        case nodePair(Tag::Rat32Pos, TypeRatNativePos): mulRat32Node<false, false>(node); return;
        case nodePair(Tag::Rat32Neg, TypeRatNativeNeg): mulRat32Node<false, true>(node);  return;
        case nodePair(Tag::Rat32Pos, TypeRatNativeNeg): mulRat32Node<true,  true>(node);  return;
        case nodePair(Tag::Rat32Neg, TypeRatNativePos): mulRat32Node<true,  false>(node); return;

        // ---- Int32 * RatNative (static sign, nonzero guaranteed!) ----
        case nodePair(Tag::Int32Pos, TypeRatNativePos): mulInt32RatNode<false, false>(node); return;
        case nodePair(Tag::Int32Neg, TypeRatNativeNeg): mulInt32RatNode<false, true>(node);  return;
        case nodePair(Tag::Int32Pos, TypeRatNativeNeg): mulInt32RatNode<true,  true>(node);  return;
        case nodePair(Tag::Int32Neg, TypeRatNativePos): mulInt32RatNode<true,  false>(node); return;

        // ---- Remaining Native Int / Rat / Big cases ----
        case nodePair(Tag::Int32Pos, TypeIntNativePos):
        case nodePair(Tag::Int32Neg, TypeIntNativePos):
        case nodePair(Tag::Rat32Pos, TypeIntNativePos):
        case nodePair(Tag::Rat32Neg, TypeIntNativePos):
        case nodePair(Tag::Int64Pos, TypeIntNativePos):
        case nodePair(Tag::Int64Neg, TypeIntNativePos):
        case nodePair(Tag::Rat64Pos, TypeIntNativePos):
        case nodePair(Tag::Rat64Neg, TypeIntNativePos):
        case nodePair(Tag::BigInt,   TypeIntNativePos):
        case nodePair(Tag::BigRat,   TypeIntNativePos):
            mulU64Mag<false>(NativeIntegerNode::downcast(node).payload);
            return;
        case nodePair(Tag::Int32Pos, TypeIntNativeNeg):
        case nodePair(Tag::Int32Neg, TypeIntNativeNeg):
        case nodePair(Tag::Rat32Pos, TypeIntNativeNeg):
        case nodePair(Tag::Rat32Neg, TypeIntNativeNeg):
        case nodePair(Tag::Int64Pos, TypeIntNativeNeg):
        case nodePair(Tag::Int64Neg, TypeIntNativeNeg):
        case nodePair(Tag::Rat64Pos, TypeIntNativeNeg):
        case nodePair(Tag::Rat64Neg, TypeIntNativeNeg):
        case nodePair(Tag::BigInt,   TypeIntNativeNeg):
        case nodePair(Tag::BigRat,   TypeIntNativeNeg):
            mulU64Mag<true>(NativeIntegerNode::downcast(node).payload);
            return;
        case nodePair(Tag::Int64Pos, TypeRatNativePos):
        case nodePair(Tag::Int64Neg, TypeRatNativePos):
        case nodePair(Tag::Rat64Pos, TypeRatNativePos):
        case nodePair(Tag::Rat64Neg, TypeRatNativePos):
        case nodePair(Tag::BigInt,   TypeRatNativePos):
        case nodePair(Tag::BigRat,   TypeRatNativePos): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            mulRat64<false>(p.num, p.den);
            return;
        }
        case nodePair(Tag::Int64Pos, TypeRatNativeNeg):
        case nodePair(Tag::Int64Neg, TypeRatNativeNeg):
        case nodePair(Tag::Rat64Pos, TypeRatNativeNeg):
        case nodePair(Tag::Rat64Neg, TypeRatNativeNeg):
        case nodePair(Tag::BigInt,   TypeRatNativeNeg):
        case nodePair(Tag::BigRat,   TypeRatNativeNeg): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            mulRat64<true>(p.num, p.den);
            return;
        }
        case nodePair(Tag::Int32Pos, TypeIntBig):
        case nodePair(Tag::Int32Neg, TypeIntBig):
        case nodePair(Tag::Rat32Pos, TypeIntBig):
        case nodePair(Tag::Rat32Neg, TypeIntBig):
        case nodePair(Tag::Int64Pos, TypeIntBig):
        case nodePair(Tag::Int64Neg, TypeIntBig):
        case nodePair(Tag::Rat64Pos, TypeIntBig):
        case nodePair(Tag::Rat64Neg, TypeIntBig):
        case nodePair(Tag::BigInt,   TypeIntBig):
        case nodePair(Tag::BigRat,   TypeIntBig):
            mulBigInt(BigIntegerNode::downcast(node).payload);
            return;
        case nodePair(Tag::Int32Pos, TypeRatBig):
        case nodePair(Tag::Int32Neg, TypeRatBig):
        case nodePair(Tag::Rat32Pos, TypeRatBig):
        case nodePair(Tag::Rat32Neg, TypeRatBig):
        case nodePair(Tag::Int64Pos, TypeRatBig):
        case nodePair(Tag::Int64Neg, TypeRatBig):
        case nodePair(Tag::Rat64Pos, TypeRatBig):
        case nodePair(Tag::Rat64Neg, TypeRatBig):
        case nodePair(Tag::BigInt,   TypeRatBig):
        case nodePair(Tag::BigRat,   TypeRatBig):
            mulBigRat(BigRationalNode::downcast(node).payload);
            return;
        default:
            ASSERT(false);
            return;
    }
}

KICAS_NOINLINE void RealValue::addFloatNode(const Node::Metadata& node) {
    using namespace Node;
    if(node.type == TypeFloat){
        const FloatingPoint d = FloatNode::downcast(node).payload;
        if(tag == Tag::Float) s.fp += d;
        else if(tag == Tag::Zero){ s.fp = d; tag = Tag::Float; }
        else { s.fp = toFloatAndDestroy() + d; tag = Tag::Float; }
        return;
    }
    ASSERT(tag == Tag::Float);
    switch(node.type){
        case TypeIntNativePos: s.fp += static_cast<FloatingPoint>(NativeIntegerNode::downcast(node).payload); break;
        case TypeIntNativeNeg: s.fp -= static_cast<FloatingPoint>(NativeIntegerNode::downcast(node).payload); break;
        case TypeRatNativePos: {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            s.fp += static_cast<FloatingPoint>(p.num) / static_cast<FloatingPoint>(p.den);
            break;
        }
        case TypeRatNativeNeg: {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            s.fp -= static_cast<FloatingPoint>(p.num) / static_cast<FloatingPoint>(p.den);
            break;
        }
        case TypeIntBig: addBigInt(BigIntegerNode::downcast(node).payload); break;
        case TypeRatBig: addBigRat(BigRationalNode::downcast(node).payload); break;
        default: ASSERT(false); break;
    }
}

KICAS_NOINLINE void RealValue::mulFloatNode(const Node::Metadata& node) {
    using namespace Node;
    if(node.type == TypeFloat){
        const FloatingPoint d = FloatNode::downcast(node).payload;
        if(tag == Tag::Float){
            s.fp *= d;
        }else if(tag == Tag::Zero){
            if(!std::isfinite(d)){ s.fp = std::numeric_limits<FloatingPoint>::quiet_NaN(); tag = Tag::Float; }
        }else{
            s.fp = toFloatAndDestroy() * d;
            tag = Tag::Float;
        }
        return;
    }
    ASSERT(tag == Tag::Float);
    switch(node.type){
        case TypeZero:
            if(std::isfinite(s.fp)) setZero();
            else s.fp = std::numeric_limits<FloatingPoint>::quiet_NaN();
            break;
        case TypeIntNativePos: s.fp *= static_cast<FloatingPoint>(NativeIntegerNode::downcast(node).payload); break;
        case TypeIntNativeNeg: s.fp *= -static_cast<FloatingPoint>(NativeIntegerNode::downcast(node).payload); break;
        case TypeRatNativePos: {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            s.fp *= static_cast<FloatingPoint>(p.num) / static_cast<FloatingPoint>(p.den);
            break;
        }
        case TypeRatNativeNeg: {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            s.fp *= -static_cast<FloatingPoint>(p.num) / static_cast<FloatingPoint>(p.den);
            break;
        }
        case TypeIntBig: mulBigInt(BigIntegerNode::downcast(node).payload); break;
        case TypeRatBig: mulBigRat(BigRationalNode::downcast(node).payload); break;
        default: ASSERT(false); break;
    }
}

// ---------------------------------------------------------------------------
// Canonicalisation into NodePool
// ---------------------------------------------------------------------------

const Node::Metadata& RealValue::memoise(Node::NodePool& pool) {
    using namespace Node;

    switch(tag){
        case Tag::Zero:
            return Integer::getStaticMemoisedPositive(0).metadata;
        case Tag::Int32Pos:
            return Integer::memoiseIntPositive(s.u32, pool);
        case Tag::Int32Neg:
            return Integer::memoiseIntNegative(s.u32, pool);
        case Tag::Int64Pos:
            return Integer::memoiseIntPositive(s.u64, pool);
        case Tag::Int64Neg:
            return Integer::memoiseIntNegative(s.u64, pool);
        case Tag::Rat32Pos:
            return Rational::memoiseRationalPositive(NativeRational(s.r32.num, s.r32.den), pool);
        case Tag::Rat32Neg:
            return Rational::memoiseRationalNegative(NativeRational(s.r32.num, s.r32.den), pool);
        case Tag::Rat64Pos:
            return Rational::memoiseRationalPositive(NativeRational(s.r64.num, s.r64.den), pool);
        case Tag::Rat64Neg:
            return Rational::memoiseRationalNegative(NativeRational(s.r64.num, s.r64.den), pool);
        case Tag::BigInt: {
            const __mpz_struct owned = s.z;
            setZero();
            return Integer::memoiseIntWithOwnership(owned, pool);
        }
        case Tag::BigRat: {
            const __mpq_struct owned = s.q;
            setZero();
            return Rational::memoiseRatWithOwnership(owned, pool);
        }
        case Tag::Float:
            return Float::memoiseFloat(s.fp, pool);
    }

    ASSERT(false);
    return Integer::getStaticMemoisedPositive(0).metadata;
}

}  // namespace KiCAS2
