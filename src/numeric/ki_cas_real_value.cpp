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

/// Unsigned 128-bit by 64-bit division when `hi < divisor` (quotient guaranteed <= UINT64_MAX).
inline uint64_t divModU128ByU64(uint64_t hi, uint64_t lo, uint64_t divisor, uint64_t& rem) NOEXCEPT_IN_RELEASE {
    ASSERT(divisor > 0 && hi < divisor);
#if defined(__SIZEOF_INT128__)
    const __uint128_t n = (static_cast<__uint128_t>(hi) << 64) | lo;
    rem = static_cast<uint64_t>(n % divisor);
    return static_cast<uint64_t>(n / divisor);
#elif defined(_MSC_VER) && defined(_M_X64)
    return _udiv128(hi, lo, divisor, &rem);
#else
    uint64_t q = 0;
    uint64_t r = hi;
    for(int i = 63; i >= 0; --i){
        const uint64_t top = r >> 63;
        r = (r << 1) | ((lo >> i) & 1ULL);
        if(top || r >= divisor){
            r -= divisor;
            q |= (1ULL << i);
        }
    }
    rem = r;
    return q;
#endif
}

inline FloatingPoint nodeToFloat(const Node::Metadata& node) NOEXCEPT_IN_RELEASE {
    using namespace Node;
    switch(node.type){
        case TypeZero:         return static_cast<FloatingPoint>(0.0);
        case TypeIntNativePos: return static_cast<FloatingPoint>(NativeIntegerNode::downcast(node).payload);
        case TypeIntNativeNeg: return -static_cast<FloatingPoint>(NativeIntegerNode::downcast(node).payload);
        case TypeRatNativePos: {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            return static_cast<FloatingPoint>(p.num) / static_cast<FloatingPoint>(p.den);
        }
        case TypeRatNativeNeg: {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            return -static_cast<FloatingPoint>(p.num) / static_cast<FloatingPoint>(p.den);
        }
        case TypeIntBig: return static_cast<FloatingPoint>(mpz_get_d(&BigIntegerNode::downcast(node).payload));
        case TypeRatBig: return static_cast<FloatingPoint>(mpq_get_d(&BigRationalNode::downcast(node).payload));
        case TypeFloat:  return FloatNode::downcast(node).payload;
        default: ASSERT(false); return static_cast<FloatingPoint>(0.0);
    }
}

constexpr uint32_t makeTagSwitchCode(RealValue::Tag a, RealValue::Tag b, RationalPolicy p) noexcept {
    return static_cast<uint32_t>(p) * 144U +
           static_cast<uint32_t>(a) * 12U +
           static_cast<uint32_t>(b);
}

constexpr uint32_t makeNodeSwitchCode(RealValue::Tag a, Node::Type b, RationalPolicy p) noexcept {
    static_assert(Node::TypeIntNativePos == Node::TypeZero + 1 &&
                  Node::TypeIntNativeNeg == Node::TypeZero + 2 &&
                  Node::TypeIntBig       == Node::TypeZero + 3 &&
                  Node::TypeRatNativePos == Node::TypeZero + 4 &&
                  Node::TypeRatNativeNeg == Node::TypeZero + 5 &&
                  Node::TypeRatBig       == Node::TypeZero + 6 &&
                  Node::TypeFloat        == Node::TypeZero + 7);
    return static_cast<uint32_t>(p) * 96U +
           (static_cast<uint32_t>(a) << 3) +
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

template<RationalPolicy Policy>
KICAS_NOINLINE void RealValue::setRatU128(uint64_t hi, uint64_t lo, uint64_t den, bool negative) {
    ASSERT(tag != Tag::BigInt && tag != Tag::BigRat);
    ASSERT(den >= 1);
    if(hi == 0ULL){
        if(negative) setRatU64Unreduced<true>(lo, den);
        else setRatU64Unreduced<false>(lo, den);
        return;
    }
    if constexpr(Policy == RationalPolicy::ConvertOnOverflow){
        if(hi < den){
            uint64_t rem = 0;
            (void)divModU128ByU64(hi, lo, den, rem);
            const uint64_t g = std::gcd(rem, den);
            if(hi < g){
                uint64_t zero_rem = 0;
                const uint64_t red_num = divModU128ByU64(hi, lo, g, zero_rem);
                ASSERT(zero_rem == 0);
                const uint64_t red_den = den / g;
                if(negative) setRatU64Unreduced<true>(red_num, red_den);
                else setRatU64Unreduced<false>(red_num, red_den);
                return;
            }
        }
        const FloatingPoint num_fp = std::ldexp(static_cast<FloatingPoint>(hi), 64) + static_cast<FloatingPoint>(lo);
        const FloatingPoint val = num_fp / static_cast<FloatingPoint>(den);
        s.fp = negative ? -val : val;
        tag = Tag::Float;
        return;
    }else{
        mpzInitSetSignedU128(mpq_numref(&s.q), hi, lo, negative);
        mpz_init_set_u64(mpq_denref(&s.q), den);
        mpq_canonicalize(&s.q);
        tag = Tag::BigRat;
    }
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
// Compact inline dispatch helpers (keeps switch tables single-line)
// ---------------------------------------------------------------------------

template<bool Neg>
KICAS_FORCEINLINE void RealValue::addInt32Same(uint32_t b) {
    const uint64_t sum = static_cast<uint64_t>(s.u32) + b;
    if(sum <= UINT32_MAX) [[likely]] s.u32 = static_cast<uint32_t>(sum);
    else { s.u64 = sum; tag = Neg ? Tag::Int64Neg : Tag::Int64Pos; }
}

template<bool LhsNeg>
KICAS_FORCEINLINE void RealValue::addInt32Opp(uint32_t b) {
    if(s.u32 > b) s.u32 -= b;
    else if(s.u32 < b){ s.u32 = b - s.u32; tag = LhsNeg ? Tag::Int32Pos : Tag::Int32Neg; }
    else setZero();
}

template<bool Neg>
KICAS_FORCEINLINE void RealValue::addInt64Same(uint64_t b) {
    const uint64_t sum = s.u64 + b;
    if(sum >= s.u64) [[likely]] s.u64 = sum;
    else setU128NonZero<Neg>(1ULL, sum);
}

template<bool LhsNeg>
KICAS_FORCEINLINE void RealValue::addInt64Opp(uint64_t b) {
    if(s.u64 > b) setU64NonZero<LhsNeg>(s.u64 - b);
    else if(s.u64 < b) setU64NonZero<!LhsNeg>(b - s.u64);
    else setZero();
}

KICAS_FORCEINLINE void RealValue::addBigIntDirect(const __mpz_struct& rhs) {
    promoteToBigInt();
    mpz_add(&s.z, &s.z, &rhs);
    normalizeBigIntZero();
}

KICAS_FORCEINLINE void RealValue::addBigRatDirect(const __mpq_struct& rhs) {
    promoteToBigRat();
    mpq_add(&s.q, &s.q, &rhs);
    normalizeBigRatZero();
}

template<bool ResNeg>
KICAS_FORCEINLINE void RealValue::mulInt64Pair(uint64_t b) {
    const U128 p = mulU64(s.u64, b);
    setU128NonZero<ResNeg>(p.hi, p.lo);
}

template<bool ResNeg>
KICAS_FORCEINLINE void RealValue::mulRat32Pair(Rat32Data b) {
    const uint64_t n = static_cast<uint64_t>(s.r32.num) * b.num;
    const uint64_t d = static_cast<uint64_t>(s.r32.den) * b.den;
    if(((n | d) >> 32) == 0ULL) [[likely]] {
        s.r32 = Rat32Data{static_cast<uint32_t>(n), static_cast<uint32_t>(d)};
        tag = ResNeg ? Tag::Rat32Neg : Tag::Rat32Pos;
    }else{
        setRatU64<ResNeg>(n, d);
    }
}

KICAS_FORCEINLINE void RealValue::mulZeroByFloat(FloatingPoint fp) noexcept {
    if(!std::isfinite(fp)){
        s.fp = std::numeric_limits<FloatingPoint>::quiet_NaN();
        tag = Tag::Float;
    }
}

KICAS_FORCEINLINE void RealValue::mulFloatByZero() noexcept {
    if(std::isfinite(s.fp)) setZero();
    else s.fp = std::numeric_limits<FloatingPoint>::quiet_NaN();
}

template<bool Neg>
KICAS_FORCEINLINE void RealValue::setZeroFromNodeRat(const Node::Metadata& node) {
    const NativeRational p = Node::NativeRationalNode::downcast(node).payload;
    setRatU64Unreduced<Neg>(p.num, p.den);
}

template<bool RhsNeg, RationalPolicy Policy>
KICAS_FORCEINLINE void RealValue::addInt32RatNode(const Node::Metadata& node) {
    const NativeRational p = Node::NativeRationalNode::downcast(node).payload;
    if(((p.num | p.den) >> 32) == 0ULL) [[likely]]
        addRat32<RhsNeg, Policy>(static_cast<uint32_t>(p.num), static_cast<uint32_t>(p.den));
    else
        addRat64<RhsNeg, Policy>(p.num, p.den);
}

template<bool RhsNeg, RationalPolicy Policy>
KICAS_FORCEINLINE void RealValue::addRat64Node(const Node::Metadata& node) {
    const NativeRational p = Node::NativeRationalNode::downcast(node).payload;
    addRat64<RhsNeg, Policy>(p.num, p.den);
}

template<bool RhsNeg, RationalPolicy Policy>
KICAS_FORCEINLINE void RealValue::addRatU64NodeToBig(const Node::Metadata& node) {
    const NativeRational p = Node::NativeRationalNode::downcast(node).payload;
    addRatU64ToBig<Policy>(p.num, p.den, RhsNeg);
}

template<bool RhsNeg, RationalPolicy Policy>
KICAS_FORCEINLINE void RealValue::mulRat64Node(const Node::Metadata& node) {
    const NativeRational p = Node::NativeRationalNode::downcast(node).payload;
    mulRat64<RhsNeg, Policy>(p.num, p.den);
}

// ---------------------------------------------------------------------------
// Factories & unary ops
// ---------------------------------------------------------------------------

RealValue RealValue::fromRational(int64_t num, uint64_t den, RationalPolicy policy) {
    ASSERT(den >= 1);
    RealValue r;
    if(num > 0){
        r.setRatU64<false>(static_cast<uint64_t>(num), den);
    }else if(num < 0){
        const uint64_t mag = static_cast<uint64_t>(-(num + 1)) + 1ULL;
        r.setRatU64<true>(mag, den);
    }
    if(policy == RationalPolicy::ConvertToFloat &&
       (r.tag == Tag::Rat32Pos || r.tag == Tag::Rat32Neg ||
        r.tag == Tag::Rat64Pos || r.tag == Tag::Rat64Neg)){
        r.s.fp = r.toFloat();
        r.tag = Tag::Float;
    }
    return r;
}

RealValue RealValue::fromNode(const Node::Metadata& node, RationalPolicy policy) {
    using namespace Node;
    RealValue r;
    switch(makeNodeSwitchCode(Tag::Zero, node.type, policy)){
        case makeNodeSwitchCode(Tag::Zero, TypeFloat, RationalPolicy::ArbitraryPrecision): r.setFloat(FloatNode::downcast(node).payload); break;
        case makeNodeSwitchCode(Tag::Zero, TypeFloat, RationalPolicy::ConvertOnOverflow): r.setFloat(FloatNode::downcast(node).payload); break;
        case makeNodeSwitchCode(Tag::Zero, TypeFloat, RationalPolicy::ConvertToFloat): r.setFloat(FloatNode::downcast(node).payload); break;
        case makeNodeSwitchCode(Tag::Zero, TypeIntBig, RationalPolicy::ArbitraryPrecision): r.setBigIntCopy(BigIntegerNode::downcast(node).payload); break;
        case makeNodeSwitchCode(Tag::Zero, TypeIntBig, RationalPolicy::ConvertOnOverflow): r.setBigIntCopy(BigIntegerNode::downcast(node).payload); break;
        case makeNodeSwitchCode(Tag::Zero, TypeIntBig, RationalPolicy::ConvertToFloat): r.setBigIntCopy(BigIntegerNode::downcast(node).payload); break;
        case makeNodeSwitchCode(Tag::Zero, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): r.setU64NonZero<true>(NativeIntegerNode::downcast(node).payload); break;
        case makeNodeSwitchCode(Tag::Zero, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): r.setU64NonZero<true>(NativeIntegerNode::downcast(node).payload); break;
        case makeNodeSwitchCode(Tag::Zero, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): r.setU64NonZero<true>(NativeIntegerNode::downcast(node).payload); break;
        case makeNodeSwitchCode(Tag::Zero, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): r.setU64NonZero<false>(NativeIntegerNode::downcast(node).payload); break;
        case makeNodeSwitchCode(Tag::Zero, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): r.setU64NonZero<false>(NativeIntegerNode::downcast(node).payload); break;
        case makeNodeSwitchCode(Tag::Zero, TypeIntNativePos, RationalPolicy::ConvertToFloat): r.setU64NonZero<false>(NativeIntegerNode::downcast(node).payload); break;
        case makeNodeSwitchCode(Tag::Zero, TypeRatBig, RationalPolicy::ArbitraryPrecision): r.setBigRatCopy(BigRationalNode::downcast(node).payload); break;
        case makeNodeSwitchCode(Tag::Zero, TypeRatBig, RationalPolicy::ConvertOnOverflow): r.setFloat(nodeToFloat(node)); break;
        case makeNodeSwitchCode(Tag::Zero, TypeRatBig, RationalPolicy::ConvertToFloat): r.setFloat(nodeToFloat(node)); break;
        case makeNodeSwitchCode(Tag::Zero, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): r.setZeroFromNodeRat<true>(node); break;
        case makeNodeSwitchCode(Tag::Zero, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): r.setZeroFromNodeRat<true>(node); break;
        case makeNodeSwitchCode(Tag::Zero, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): r.setFloat(nodeToFloat(node)); break;
        case makeNodeSwitchCode(Tag::Zero, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): r.setZeroFromNodeRat<false>(node); break;
        case makeNodeSwitchCode(Tag::Zero, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): r.setZeroFromNodeRat<false>(node); break;
        case makeNodeSwitchCode(Tag::Zero, TypeRatNativePos, RationalPolicy::ConvertToFloat): r.setFloat(nodeToFloat(node)); break;
        case makeNodeSwitchCode(Tag::Zero, TypeZero, RationalPolicy::ArbitraryPrecision): break;
        case makeNodeSwitchCode(Tag::Zero, TypeZero, RationalPolicy::ConvertOnOverflow): break;
        case makeNodeSwitchCode(Tag::Zero, TypeZero, RationalPolicy::ConvertToFloat): break;
        default: ASSERT(false); break;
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

void RealValue::invert(RationalPolicy policy) {
    ASSERT(!isZero());
    if(policy == RationalPolicy::ConvertToFloat){
        reduce();
        if(tag == Tag::Int32Pos && s.u32 == 1) return;
        if(tag == Tag::Int32Neg && s.u32 == 1) return;
        if(tag == Tag::Rat32Pos && s.r32.num == 1){ setU32NonZero<false>(s.r32.den); return; }
        if(tag == Tag::Rat32Neg && s.r32.num == 1){ setU32NonZero<true>(s.r32.den); return; }
        if(tag == Tag::Rat64Pos && s.r64.num == 1){ setU64NonZero<false>(s.r64.den); return; }
        if(tag == Tag::Rat64Neg && s.r64.num == 1){ setU64NonZero<true>(s.r64.den); return; }
        s.fp = static_cast<FloatingPoint>(1.0) / toFloatAndDestroy();
        tag = Tag::Float;
        return;
    }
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
            if(policy == RationalPolicy::ConvertOnOverflow){
                s.fp = static_cast<FloatingPoint>(1.0) / toFloatAndDestroy();
                tag = Tag::Float;
            }else{
                promoteToBigRat();
                mpq_inv(&s.q, &s.q);
            }
            break;
        case Tag::BigRat:
            if(policy == RationalPolicy::ConvertOnOverflow){
                if(mpz_cmpabs_ui(&s.q._mp_num, 1) == 0){
                    const int sgn = mpz_sgn(&s.q._mp_num);
                    __mpz_struct den = s.q._mp_den;
                    mpz_clear(&s.q._mp_num);
                    if(sgn < 0) mpz_neg_inplace(&den);
                    s.z = den;
                    tag = Tag::BigInt;
                }else{
                    s.fp = static_cast<FloatingPoint>(1.0) / toFloatAndDestroy();
                    tag = Tag::Float;
                }
            }else{
                mpq_inv(&s.q, &s.q);
            }
            break;
        case Tag::Float:
            s.fp = static_cast<FloatingPoint>(1.0) / s.fp;
            break;
    }
}

// ---------------------------------------------------------------------------
// Cold noinline GMP helpers (keeps hot double-dispatch switches frame-free)
// ---------------------------------------------------------------------------

template<RationalPolicy Policy>
KICAS_NOINLINE void RealValue::addU64ToBig(uint64_t mag, bool negative) {
    if(tag == Tag::BigInt){
        mpz_t tmp;
        mpzInitSetSignedU64(tmp, mag, negative);
        mpz_add(&s.z, &s.z, tmp);
        mpz_clear(tmp);
        normalizeBigIntZero();
        return;
    }
    if constexpr(Policy != RationalPolicy::ArbitraryPrecision){
        const FloatingPoint r = negative ? -static_cast<FloatingPoint>(mag) : static_cast<FloatingPoint>(mag);
        s.fp = toFloatAndDestroy() + r;
        tag = Tag::Float;
        return;
    }else{
        promoteToBigRat();
        mpq_t tmp;
        mpzInitSetSignedU64(mpq_numref(tmp), mag, negative);
        mpz_init_set_ui(mpq_denref(tmp), 1);
        mpq_add(&s.q, &s.q, tmp);
        mpq_clear(tmp);
        normalizeBigRatZero();
    }
}

template<RationalPolicy Policy>
KICAS_NOINLINE void RealValue::addRatU64ToBig(uint64_t num, uint64_t den, bool negative) {
    if constexpr(Policy == RationalPolicy::ConvertOnOverflow){
        const uint64_t g = std::gcd(num, den);
        num /= g;
        den /= g;
        if(den == 1ULL){
            addU64ToBig<Policy>(num, negative);
            return;
        }
        const FloatingPoint r = static_cast<FloatingPoint>(num) / static_cast<FloatingPoint>(den);
        s.fp = toFloatAndDestroy() + (negative ? -r : r);
        tag = Tag::Float;
        return;
    }else{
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
}

template<RationalPolicy Policy>
KICAS_NOINLINE void RealValue::subBigIntFromRat(const __mpz_struct& rhs) {
    if constexpr(Policy == RationalPolicy::ConvertOnOverflow){
        reduce();
        if(tag == Tag::Zero || tag == Tag::Int32Pos || tag == Tag::Int32Neg ||
           tag == Tag::Int64Pos || tag == Tag::Int64Neg || tag == Tag::BigInt){
            promoteToBigInt();
            mpz_sub(&s.z, &s.z, &rhs);
            normalizeBigIntZero();
            return;
        }
        s.fp = toFloatAndDestroy() - static_cast<FloatingPoint>(mpz_get_d(&rhs));
        tag = Tag::Float;
        return;
    }else{
        promoteToBigRat();
        mpq_t tmp;
        mpz_init_set(mpq_numref(tmp), &rhs);
        mpz_init_set_ui(mpq_denref(tmp), 1);
        mpq_sub(&s.q, &s.q, tmp);
        mpq_clear(tmp);
        normalizeBigRatZero();
    }
}

template<RationalPolicy Policy>
KICAS_NOINLINE void RealValue::mulU64ToBig(uint64_t mag, bool negative) {
    if(tag == Tag::BigInt){
        mpz_t tmp;
        mpzInitSetSignedU64(tmp, mag, negative);
        mpz_mul(&s.z, &s.z, tmp);
        mpz_clear(tmp);
        return;
    }
    if constexpr(Policy == RationalPolicy::ConvertOnOverflow){
        const FloatingPoint r = negative ? -static_cast<FloatingPoint>(mag) : static_cast<FloatingPoint>(mag);
        s.fp = toFloatAndDestroy() * r;
        tag = Tag::Float;
        return;
    }else{
        promoteToBigRat();
        mpq_t tmp;
        mpzInitSetSignedU64(mpq_numref(tmp), mag, negative);
        mpz_init_set_ui(mpq_denref(tmp), 1);
        mpq_mul(&s.q, &s.q, tmp);
        mpq_clear(tmp);
    }
}

template<RationalPolicy Policy>
KICAS_NOINLINE void RealValue::mulRatU64ToBig(uint64_t num, uint64_t den, bool negative) {
    if constexpr(Policy == RationalPolicy::ConvertOnOverflow){
        const uint64_t g0 = std::gcd(num, den);
        num /= g0;
        den /= g0;
        if(den == 1ULL){
            mulU64ToBig<Policy>(num, negative);
            return;
        }
        if(tag == Tag::BigInt){
            mpz_t d_mpz, g_mpz;
            mpz_init_set_u64(d_mpz, den);
            mpz_init(g_mpz);
            mpz_gcd(g_mpz, &s.z, d_mpz);
            const uint64_t g_z = mpz_get_u64(*g_mpz);
            mpz_clear(g_mpz);
            mpz_clear(d_mpz);
            const uint64_t rem_den = den / g_z;
            if(rem_den == 1ULL){
                if(g_z > 1ULL){
                    mpz_t gz_mpz;
                    mpz_init_set_u64(gz_mpz, g_z);
                    mpz_divexact(&s.z, &s.z, gz_mpz);
                    mpz_clear(gz_mpz);
                }
                mulU64ToBig<Policy>(num, negative);
                return;
            }
            if(g_z > 1ULL){
                mpz_t q_mpz, gz_mpz;
                mpz_init(q_mpz);
                mpz_init_set_u64(gz_mpz, g_z);
                mpz_divexact(q_mpz, &s.z, gz_mpz);
                mpz_clear(gz_mpz);
                constexpr int WORDS_PER_64BITS = sizeof(uint64_t) / sizeof(mp_limb_t);
                if(q_mpz->_mp_size <= WORDS_PER_64BITS && q_mpz->_mp_size >= -WORDS_PER_64BITS){
                    const bool z_neg = (q_mpz->_mp_size < 0);
                    const uint64_t q_u64 = mpz_get_u64(*q_mpz);
                    mpz_clear(q_mpz);
                    const U128 prod = mulU64(q_u64, num);
                    if(prod.hi == 0ULL){
                        mpz_clear(&s.z);
                        tag = Tag::Zero;
                        if(z_neg != negative) setRatU64Unreduced<true>(prod.lo, rem_den);
                        else setRatU64Unreduced<false>(prod.lo, rem_den);
                        return;
                    }
                }else{
                    mpz_clear(q_mpz);
                }
            }
        }
        const FloatingPoint r = static_cast<FloatingPoint>(num) / static_cast<FloatingPoint>(den);
        s.fp = toFloatAndDestroy() * (negative ? -r : r);
        tag = Tag::Float;
        return;
    }else{
        promoteToBigRat();
        mpq_t tmp;
        mpqInitSetRatU64(tmp, num, den, negative);
        mpq_canonicalize(tmp);
        mpq_mul(&s.q, &s.q, tmp);
        mpq_clear(tmp);
    }
}

// ---------------------------------------------------------------------------
// Static-sign addition helpers
// ---------------------------------------------------------------------------

template<bool RhsNeg, RationalPolicy Policy>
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
            addRat32IntNodeSame<RhsNeg, Policy>(mag);
            return;
        case opp_r32:
            addRat32IntNodeOpp<!RhsNeg, Policy>(mag);
            return;
        case same_r64:
            addRat64IntNodeSame<RhsNeg, Policy>(mag);
            return;
        case opp_r64:
            addRat64IntNodeOpp<!RhsNeg, Policy>(mag);
            return;
        case Tag::BigInt:
        case Tag::BigRat:
            addU64ToBig<Policy>(mag, RhsNeg);
            return;
        case Tag::Float:
            if constexpr(RhsNeg) s.fp -= static_cast<FloatingPoint>(mag);
            else s.fp += static_cast<FloatingPoint>(mag);
            return;
    }
}

template<bool RhsNeg, RationalPolicy Policy>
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
                setRatU128<Policy>(1ULL, n, den, RhsNeg);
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
            setRatU128<Policy>(1ULL, n, d, RhsNeg);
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
            addRat64<RhsNeg, Policy>(num, den);
            return;
    }
}

template<bool RhsNeg, RationalPolicy Policy>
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
            else setRatU128<Policy>(hi, lo, den, RhsNeg);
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
            else setRatU128<Policy>(hi, lo, den, !RhsNeg);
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
                setRatU128<Policy>(1ULL, sum, den, RhsNeg);
                return;
            }
            const U128 new_den_128 = mulU64(a.den, den);
            if(new_den_128.hi == 0ULL){
                const U64Checked res = tryAddProductsU64(a.num, den, num, a.den);
                if(res.ok){ setRatU64Unreduced<RhsNeg>(res.val, new_den_128.lo); return; }
            }
            const uint64_t ga = std::gcd(a.num, a.den);
            const uint64_t ra_num = a.num / ga;
            const uint64_t ra_den = a.den / ga;
            if(ra_den == 1ULL){
                const U128 p = mulU64(ra_num, den);
                const uint64_t lo = p.lo + num;
                const uint64_t hi = p.hi + (lo < p.lo ? 1ULL : 0ULL);
                if(hi == 0ULL) [[likely]] setRatU64Unreduced<RhsNeg>(lo, den);
                else setRatU128<Policy>(hi, lo, den, RhsNeg);
                return;
            }
            const uint64_t g = std::gcd(ra_den, den);
            const uint64_t a_den_g = ra_den / g;
            const uint64_t b_den_g = den / g;
            const U64Checked res = tryAddProductsU64(ra_num, b_den_g, num, a_den_g);
            if(res.ok){
                uint64_t new_num = res.val;
                const uint64_t g2 = std::gcd(new_num, g);
                if(g2 != 1) new_num /= g2;
                const uint64_t den_div_g2 = (g2 == 1) ? den : (den / g2);
                const U128 red_den = mulU64(a_den_g, den_div_g2);
                if(red_den.hi == 0ULL){ setRatU64Unreduced<RhsNeg>(new_num, red_den.lo); return; }
            }
            s.r64 = Rat64Data{ra_num, ra_den};
            addRatU64ToBig<Policy>(num, den, RhsNeg);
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
            const uint64_t ga = std::gcd(a.num, a.den);
            const uint64_t ra_num = a.num / ga;
            const uint64_t ra_den = a.den / ga;
            if(ra_den == 1ULL){
                const U128 p = mulU64(ra_num, den);
                if(p.hi == 0ULL) [[likely]] {
                    if(p.lo > num) setRatU64Unreduced<!RhsNeg>(p.lo - num, den);
                    else if(p.lo < num) setRatU64Unreduced<RhsNeg>(num - p.lo, den);
                    else setZero();
                    return;
                }
                const uint64_t hi = p.hi - (p.lo < num ? 1ULL : 0ULL);
                const uint64_t lo = p.lo - num;
                if(hi == 0ULL) setRatU64Unreduced<!RhsNeg>(lo, den);
                else setRatU128<Policy>(hi, lo, den, !RhsNeg);
                return;
            }
            const uint64_t g = std::gcd(ra_den, den);
            const uint64_t a_den_g = ra_den / g;
            const uint64_t b_den_g = den / g;
            const U64SignedChecked res = trySubProductsU64(ra_num, b_den_g, num, a_den_g, !RhsNeg);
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
            s.r64 = Rat64Data{ra_num, ra_den};
            addRatU64ToBig<Policy>(num, den, RhsNeg);
            return;
        }
        case Tag::BigInt:
        case Tag::BigRat:
            addRatU64ToBig<Policy>(num, den, RhsNeg);
            return;
        case Tag::Float: {
            const FloatingPoint v = static_cast<FloatingPoint>(num) / static_cast<FloatingPoint>(den);
            if constexpr(RhsNeg) s.fp -= v;
            else s.fp += v;
            return;
        }
    }
}

template<RationalPolicy Policy>
void RealValue::addBigInt(const __mpz_struct& rhs) {
    if(tag == Tag::Float){
        s.fp += static_cast<FloatingPoint>(mpz_get_d(&rhs));
        return;
    }
    if constexpr(Policy == RationalPolicy::ConvertOnOverflow){
        reduce();
    }
    if(tag == Tag::Zero || tag == Tag::Int32Pos || tag == Tag::Int32Neg ||
       tag == Tag::Int64Pos || tag == Tag::Int64Neg || tag == Tag::BigInt){
        promoteToBigInt();
        mpz_add(&s.z, &s.z, &rhs);
        normalizeBigIntZero();
        return;
    }
    if constexpr(Policy == RationalPolicy::ConvertOnOverflow){
        s.fp = toFloatAndDestroy() + static_cast<FloatingPoint>(mpz_get_d(&rhs));
        tag = Tag::Float;
        return;
    }else{
        promoteToBigRat();
        mpq_t tmp;
        mpz_init_set(mpq_numref(tmp), &rhs);
        mpz_init_set_ui(mpq_denref(tmp), 1);
        mpq_add(&s.q, &s.q, tmp);
        mpq_clear(tmp);
        normalizeBigRatZero();
    }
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
// RealValue::add / RealValue::sub (12 x 12 x 3 single-switch dense dispatch)
// ---------------------------------------------------------------------------

void RealValue::add(const RealValue& rhs, RationalPolicy policy) {
    switch(makeTagSwitchCode(tag, rhs.tag, policy)){
        case makeTagSwitchCode(Tag::BigInt, Tag::BigInt, RationalPolicy::ArbitraryPrecision): addBigIntDirect(rhs.s.z); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::BigInt, RationalPolicy::ConvertOnOverflow): addBigIntDirect(rhs.s.z); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::BigInt, RationalPolicy::ConvertToFloat): addBigIntDirect(rhs.s.z); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::BigRat, RationalPolicy::ArbitraryPrecision): addBigRatDirect(rhs.s.q); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::BigRat, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::BigRat, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Float, RationalPolicy::ArbitraryPrecision): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Float, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Float, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int32Neg, RationalPolicy::ConvertToFloat): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int32Pos, RationalPolicy::ConvertToFloat): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int64Neg, RationalPolicy::ConvertToFloat): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int64Pos, RationalPolicy::ConvertToFloat): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): addRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): addRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): addRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): addRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): addRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): addRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): addRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): addRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Zero, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Zero, RationalPolicy::ConvertOnOverflow): return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Zero, RationalPolicy::ConvertToFloat): return;
        case makeTagSwitchCode(Tag::BigRat, Tag::BigInt, RationalPolicy::ArbitraryPrecision): addBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::BigInt, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::BigInt, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::BigRat, RationalPolicy::ArbitraryPrecision): addBigRatDirect(rhs.s.q); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::BigRat, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::BigRat, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Float, RationalPolicy::ArbitraryPrecision): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Float, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Float, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int32Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int32Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int64Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int64Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): addRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): addRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): addRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): addRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Zero, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Zero, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Zero, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Float, Tag::BigInt, RationalPolicy::ArbitraryPrecision): addBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Float, Tag::BigInt, RationalPolicy::ConvertOnOverflow): addBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Float, Tag::BigInt, RationalPolicy::ConvertToFloat): addBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Float, Tag::BigRat, RationalPolicy::ArbitraryPrecision): addBigRat(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Float, Tag::BigRat, RationalPolicy::ConvertOnOverflow): addBigRat(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Float, Tag::BigRat, RationalPolicy::ConvertToFloat): addBigRat(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Float, Tag::Float, RationalPolicy::ArbitraryPrecision): s.fp += rhs.s.fp; return;
        case makeTagSwitchCode(Tag::Float, Tag::Float, RationalPolicy::ConvertOnOverflow): s.fp += rhs.s.fp; return;
        case makeTagSwitchCode(Tag::Float, Tag::Float, RationalPolicy::ConvertToFloat): s.fp += rhs.s.fp; return;
        case makeTagSwitchCode(Tag::Float, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): s.fp -= static_cast<FloatingPoint>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Float, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): s.fp -= static_cast<FloatingPoint>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Float, Tag::Int32Neg, RationalPolicy::ConvertToFloat): s.fp -= static_cast<FloatingPoint>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Float, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): s.fp += static_cast<FloatingPoint>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Float, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): s.fp += static_cast<FloatingPoint>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Float, Tag::Int32Pos, RationalPolicy::ConvertToFloat): s.fp += static_cast<FloatingPoint>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Float, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): s.fp -= static_cast<FloatingPoint>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Float, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): s.fp -= static_cast<FloatingPoint>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Float, Tag::Int64Neg, RationalPolicy::ConvertToFloat): s.fp -= static_cast<FloatingPoint>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Float, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): s.fp += static_cast<FloatingPoint>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Float, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): s.fp += static_cast<FloatingPoint>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Float, Tag::Int64Pos, RationalPolicy::ConvertToFloat): s.fp += static_cast<FloatingPoint>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): s.fp -= static_cast<FloatingPoint>(rhs.s.r32.num) / static_cast<FloatingPoint>(rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): s.fp -= static_cast<FloatingPoint>(rhs.s.r32.num) / static_cast<FloatingPoint>(rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): s.fp -= static_cast<FloatingPoint>(rhs.s.r32.num) / static_cast<FloatingPoint>(rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): s.fp += static_cast<FloatingPoint>(rhs.s.r32.num) / static_cast<FloatingPoint>(rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): s.fp += static_cast<FloatingPoint>(rhs.s.r32.num) / static_cast<FloatingPoint>(rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): s.fp += static_cast<FloatingPoint>(rhs.s.r32.num) / static_cast<FloatingPoint>(rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): s.fp -= static_cast<FloatingPoint>(rhs.s.r64.num) / static_cast<FloatingPoint>(rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): s.fp -= static_cast<FloatingPoint>(rhs.s.r64.num) / static_cast<FloatingPoint>(rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): s.fp -= static_cast<FloatingPoint>(rhs.s.r64.num) / static_cast<FloatingPoint>(rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): s.fp += static_cast<FloatingPoint>(rhs.s.r64.num) / static_cast<FloatingPoint>(rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): s.fp += static_cast<FloatingPoint>(rhs.s.r64.num) / static_cast<FloatingPoint>(rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): s.fp += static_cast<FloatingPoint>(rhs.s.r64.num) / static_cast<FloatingPoint>(rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Zero, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::Float, Tag::Zero, RationalPolicy::ConvertOnOverflow): return;
        case makeTagSwitchCode(Tag::Float, Tag::Zero, RationalPolicy::ConvertToFloat): return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::BigInt, RationalPolicy::ArbitraryPrecision): addBigIntDirect(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::BigInt, RationalPolicy::ConvertOnOverflow): addBigIntDirect(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::BigInt, RationalPolicy::ConvertToFloat): addBigIntDirect(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::BigRat, RationalPolicy::ArbitraryPrecision): addBigRatDirect(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::BigRat, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::BigRat, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Float, RationalPolicy::ArbitraryPrecision): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Float, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Float, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): addInt32Same<true>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): addInt32Same<true>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int32Neg, RationalPolicy::ConvertToFloat): addInt32Same<true>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): addInt32Opp<true>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): addInt32Opp<true>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int32Pos, RationalPolicy::ConvertToFloat): addInt32Opp<true>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int64Neg, RationalPolicy::ConvertToFloat): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int64Pos, RationalPolicy::ConvertToFloat): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): addRat32<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): addRat32<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): addRat32<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): addRat32<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): addRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): addRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): addRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): addRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Zero, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Zero, RationalPolicy::ConvertOnOverflow): return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Zero, RationalPolicy::ConvertToFloat): return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::BigInt, RationalPolicy::ArbitraryPrecision): addBigIntDirect(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::BigInt, RationalPolicy::ConvertOnOverflow): addBigIntDirect(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::BigInt, RationalPolicy::ConvertToFloat): addBigIntDirect(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::BigRat, RationalPolicy::ArbitraryPrecision): addBigRatDirect(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::BigRat, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::BigRat, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Float, RationalPolicy::ArbitraryPrecision): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Float, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Float, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): addInt32Opp<false>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): addInt32Opp<false>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int32Neg, RationalPolicy::ConvertToFloat): addInt32Opp<false>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): addInt32Same<false>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): addInt32Same<false>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int32Pos, RationalPolicy::ConvertToFloat): addInt32Same<false>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int64Neg, RationalPolicy::ConvertToFloat): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int64Pos, RationalPolicy::ConvertToFloat): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): addRat32<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): addRat32<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): addRat32<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): addRat32<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): addRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): addRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): addRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): addRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Zero, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Zero, RationalPolicy::ConvertOnOverflow): return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Zero, RationalPolicy::ConvertToFloat): return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::BigInt, RationalPolicy::ArbitraryPrecision): addBigIntDirect(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::BigInt, RationalPolicy::ConvertOnOverflow): addBigIntDirect(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::BigInt, RationalPolicy::ConvertToFloat): addBigIntDirect(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::BigRat, RationalPolicy::ArbitraryPrecision): addBigRatDirect(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::BigRat, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::BigRat, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Float, RationalPolicy::ArbitraryPrecision): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Float, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Float, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int32Neg, RationalPolicy::ConvertToFloat): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int32Pos, RationalPolicy::ConvertToFloat): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): addInt64Same<true>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): addInt64Same<true>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int64Neg, RationalPolicy::ConvertToFloat): addInt64Same<true>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): addInt64Opp<true>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): addInt64Opp<true>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int64Pos, RationalPolicy::ConvertToFloat): addInt64Opp<true>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): addRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): addRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): addRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): addRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): addRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): addRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): addRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): addRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Zero, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Zero, RationalPolicy::ConvertOnOverflow): return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Zero, RationalPolicy::ConvertToFloat): return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::BigInt, RationalPolicy::ArbitraryPrecision): addBigIntDirect(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::BigInt, RationalPolicy::ConvertOnOverflow): addBigIntDirect(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::BigInt, RationalPolicy::ConvertToFloat): addBigIntDirect(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::BigRat, RationalPolicy::ArbitraryPrecision): addBigRatDirect(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::BigRat, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::BigRat, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Float, RationalPolicy::ArbitraryPrecision): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Float, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Float, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int32Neg, RationalPolicy::ConvertToFloat): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int32Pos, RationalPolicy::ConvertToFloat): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): addInt64Opp<false>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): addInt64Opp<false>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int64Neg, RationalPolicy::ConvertToFloat): addInt64Opp<false>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): addInt64Same<false>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): addInt64Same<false>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int64Pos, RationalPolicy::ConvertToFloat): addInt64Same<false>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): addRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): addRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): addRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): addRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): addRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): addRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): addRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): addRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Zero, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Zero, RationalPolicy::ConvertOnOverflow): return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Zero, RationalPolicy::ConvertToFloat): return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::BigInt, RationalPolicy::ArbitraryPrecision): addBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::BigInt, RationalPolicy::ConvertOnOverflow): addBigInt<RationalPolicy::ConvertOnOverflow>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::BigInt, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::BigRat, RationalPolicy::ArbitraryPrecision): addBigRatDirect(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::BigRat, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::BigRat, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Float, RationalPolicy::ArbitraryPrecision): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Float, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Float, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): addU64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int32Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): addU64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int32Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): addU64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int64Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): addU64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int64Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): addRat32<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): addRat32<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): addRat32<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): addRat32<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): addRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): addRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): addRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): addRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Zero, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Zero, RationalPolicy::ConvertOnOverflow): return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Zero, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::BigInt, RationalPolicy::ArbitraryPrecision): addBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::BigInt, RationalPolicy::ConvertOnOverflow): addBigInt<RationalPolicy::ConvertOnOverflow>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::BigInt, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::BigRat, RationalPolicy::ArbitraryPrecision): addBigRatDirect(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::BigRat, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::BigRat, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Float, RationalPolicy::ArbitraryPrecision): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Float, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Float, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): addU64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int32Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): addU64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int32Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): addU64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int64Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): addU64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int64Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): addRat32<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): addRat32<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): addRat32<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): addRat32<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): addRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): addRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): addRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): addRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Zero, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Zero, RationalPolicy::ConvertOnOverflow): return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Zero, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::BigInt, RationalPolicy::ArbitraryPrecision): addBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::BigInt, RationalPolicy::ConvertOnOverflow): addBigInt<RationalPolicy::ConvertOnOverflow>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::BigInt, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::BigRat, RationalPolicy::ArbitraryPrecision): addBigRatDirect(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::BigRat, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::BigRat, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Float, RationalPolicy::ArbitraryPrecision): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Float, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Float, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): addU64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int32Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): addU64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int32Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): addU64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int64Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): addU64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int64Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): addRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): addRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): addRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): addRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): addRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): addRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): addRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): addRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Zero, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Zero, RationalPolicy::ConvertOnOverflow): return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Zero, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::BigInt, RationalPolicy::ArbitraryPrecision): addBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::BigInt, RationalPolicy::ConvertOnOverflow): addBigInt<RationalPolicy::ConvertOnOverflow>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::BigInt, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::BigRat, RationalPolicy::ArbitraryPrecision): addBigRatDirect(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::BigRat, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::BigRat, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Float, RationalPolicy::ArbitraryPrecision): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Float, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Float, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): addU64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int32Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): addU64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int32Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): addU64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int64Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): addU64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int64Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): addRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): addRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): addRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): addRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): addRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): addRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): addRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): addRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Zero, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Zero, RationalPolicy::ConvertOnOverflow): return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Zero, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Zero, Tag::BigInt, RationalPolicy::ArbitraryPrecision): setBigIntCopy(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Zero, Tag::BigInt, RationalPolicy::ConvertOnOverflow): setBigIntCopy(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Zero, Tag::BigInt, RationalPolicy::ConvertToFloat): setBigIntCopy(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Zero, Tag::BigRat, RationalPolicy::ArbitraryPrecision): setBigRatCopy(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Zero, Tag::BigRat, RationalPolicy::ConvertOnOverflow): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Zero, Tag::BigRat, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Float, RationalPolicy::ArbitraryPrecision): setFloat(rhs.s.fp); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Float, RationalPolicy::ConvertOnOverflow): setFloat(rhs.s.fp); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Float, RationalPolicy::ConvertToFloat): setFloat(rhs.s.fp); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): setU32NonZero<true>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): setU32NonZero<true>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int32Neg, RationalPolicy::ConvertToFloat): setU32NonZero<true>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): setU32NonZero<false>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): setU32NonZero<false>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int32Pos, RationalPolicy::ConvertToFloat): setU32NonZero<false>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): setU64NonZero<true>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): setU64NonZero<true>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int64Neg, RationalPolicy::ConvertToFloat): setU64NonZero<true>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): setU64NonZero<false>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): setU64NonZero<false>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int64Pos, RationalPolicy::ConvertToFloat): setU64NonZero<false>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): setFromRat32<true>(rhs.s.r32); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): setFromRat32<true>(rhs.s.r32); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): setFromRat32<false>(rhs.s.r32); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): setFromRat32<false>(rhs.s.r32); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): setFromRat64<true>(rhs.s.r64); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): setFromRat64<true>(rhs.s.r64); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): setFromRat64<false>(rhs.s.r64); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): setFromRat64<false>(rhs.s.r64); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): addToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Zero, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Zero, RationalPolicy::ConvertOnOverflow): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Zero, RationalPolicy::ConvertToFloat):  return;
        default: ASSERT(false); return;
    }
}

void RealValue::sub(const RealValue& rhs, RationalPolicy policy) {
    const bool lhs_is_rat = (tag == Tag::Rat32Pos || tag == Tag::Rat32Neg ||
                             tag == Tag::Rat64Pos || tag == Tag::Rat64Neg || tag == Tag::BigRat);
    const bool rhs_is_rat = (rhs.tag == Tag::Rat32Pos || rhs.tag == Tag::Rat32Neg ||
                             rhs.tag == Tag::Rat64Pos || rhs.tag == Tag::Rat64Neg || rhs.tag == Tag::BigRat);
    if((policy == RationalPolicy::ConvertToFloat && (lhs_is_rat || rhs_is_rat)) ||
       (policy == RationalPolicy::ConvertOnOverflow && (tag == Tag::BigRat || rhs.tag == Tag::BigRat))){
        s.fp = toFloatAndDestroy() - rhs.toFloat();
        tag = Tag::Float;
        return;
    }

    switch(rhs.tag){
        case Tag::Zero:     return;
        case Tag::Int32Pos:
            if(policy == RationalPolicy::ConvertOnOverflow) addU64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.u32);
            else addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32);
            return;
        case Tag::Int32Neg:
            if(policy == RationalPolicy::ConvertOnOverflow) addU64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.u32);
            else addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32);
            return;
        case Tag::Rat32Pos:
            if(policy == RationalPolicy::ConvertOnOverflow) addRat32<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den);
            else addRat32<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den);
            return;
        case Tag::Rat32Neg:
            if(policy == RationalPolicy::ConvertOnOverflow) addRat32<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den);
            else addRat32<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den);
            return;
        case Tag::Int64Pos:
            if(policy == RationalPolicy::ConvertOnOverflow) addU64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.u64);
            else addU64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64);
            return;
        case Tag::Int64Neg:
            if(policy == RationalPolicy::ConvertOnOverflow) addU64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.u64);
            else addU64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64);
            return;
        case Tag::Rat64Pos:
            if(policy == RationalPolicy::ConvertOnOverflow) addRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den);
            else addRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den);
            return;
        case Tag::Rat64Neg:
            if(policy == RationalPolicy::ConvertOnOverflow) addRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den);
            else addRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den);
            return;
        case Tag::BigInt:
            if(tag == Tag::Float){
                s.fp -= static_cast<FloatingPoint>(mpz_get_d(&rhs.s.z));
            }else if(tag == Tag::Zero || tag == Tag::Int32Pos || tag == Tag::Int32Neg ||
               tag == Tag::Int64Pos || tag == Tag::Int64Neg || tag == Tag::BigInt){
                promoteToBigInt();
                mpz_sub(&s.z, &s.z, &rhs.s.z);
                normalizeBigIntZero();
            }else if(policy == RationalPolicy::ConvertOnOverflow){
                subBigIntFromRat<RationalPolicy::ConvertOnOverflow>(rhs.s.z);
            }else{
                subBigIntFromRat<RationalPolicy::ArbitraryPrecision>(rhs.s.z);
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

template<bool RhsNeg, RationalPolicy Policy>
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
            const uint64_t gr = std::gcd(r.num, r.den);
            const uint64_t rr_num = r.num / gr;
            const uint64_t rr_den = r.den / gr;
            const uint64_t g = std::gcd(mag, rr_den);
            const uint64_t new_den = rr_den / g;
            const U128 p_red = mulU64(rr_num, mag / g);
            if(new_den == 1ULL){ setU128NonZero<false>(p_red.hi, p_red.lo); return; }
            if(p_red.hi == 0ULL){ setRatU64Unreduced<false>(p_red.lo, new_den); return; }
            s.r64 = Rat64Data{rr_num, rr_den};
            mulU64ToBig<Policy>(mag, RhsNeg);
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
            const uint64_t gr = std::gcd(r.num, r.den);
            const uint64_t rr_num = r.num / gr;
            const uint64_t rr_den = r.den / gr;
            const uint64_t g = std::gcd(mag, rr_den);
            const uint64_t new_den = rr_den / g;
            const U128 p_red = mulU64(rr_num, mag / g);
            if(new_den == 1ULL){ setU128NonZero<true>(p_red.hi, p_red.lo); return; }
            if(p_red.hi == 0ULL){ setRatU64Unreduced<true>(p_red.lo, new_den); return; }
            s.r64 = Rat64Data{rr_num, rr_den};
            mulU64ToBig<Policy>(mag, RhsNeg);
            return;
        }
        case Tag::Zero:
            return;
        case Tag::BigInt:
        case Tag::BigRat:
            mulU64ToBig<Policy>(mag, RhsNeg);
            return;
        case Tag::Float:
            s.fp *= RhsNeg ? -static_cast<FloatingPoint>(mag) : static_cast<FloatingPoint>(mag);
            return;
    }
}

template<bool RhsNeg, RationalPolicy Policy>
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
            mulRat64<RhsNeg, Policy>(num, den);
            return;
    }
}

template<bool RhsNeg, RationalPolicy Policy>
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
            const uint64_t g0 = std::gcd(num, den);
            const uint64_t rnum = num / g0;
            const uint64_t rden = den / g0;
            const uint64_t g = std::gcd(a, rden);
            const uint64_t new_den = rden / g;
            const U128 p_red = mulU64(a / g, rnum);
            if(new_den == 1ULL){ setU128NonZero<false>(p_red.hi, p_red.lo); return; }
            if(p_red.hi == 0ULL){ setRatU64Unreduced<false>(p_red.lo, new_den); return; }
            mulRatU64ToBig<Policy>(rnum, rden, RhsNeg);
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
            const uint64_t g0 = std::gcd(num, den);
            const uint64_t rnum = num / g0;
            const uint64_t rden = den / g0;
            const uint64_t g = std::gcd(a, rden);
            const uint64_t new_den = rden / g;
            const U128 p_red = mulU64(a / g, rnum);
            if(new_den == 1ULL){ setU128NonZero<true>(p_red.hi, p_red.lo); return; }
            if(p_red.hi == 0ULL){ setRatU64Unreduced<true>(p_red.lo, new_den); return; }
            mulRatU64ToBig<Policy>(rnum, rden, RhsNeg);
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
            const uint64_t ga = std::gcd(a.num, a.den);
            const uint64_t ra_num = a.num / ga;
            const uint64_t ra_den = a.den / ga;
            const uint64_t g0 = std::gcd(num, den);
            const uint64_t rnum = num / g0;
            const uint64_t rden = den / g0;
            const uint64_t g1 = std::gcd(ra_num, rden);
            const uint64_t g2 = std::gcd(rnum, ra_den);
            const U128 new_den = mulU64(ra_den / g2, rden / g1);
            const U128 new_num = mulU64(ra_num / g1, rnum / g2);
            if(new_den.hi == 0ULL && new_den.lo == 1ULL){ setU128NonZero<false>(new_num.hi, new_num.lo); return; }
            if((new_den.hi | new_num.hi) == 0ULL){ setRatU64Unreduced<false>(new_num.lo, new_den.lo); return; }
            s.r64 = Rat64Data{ra_num, ra_den};
            mulRatU64ToBig<Policy>(rnum, rden, RhsNeg);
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
            const uint64_t ga = std::gcd(a.num, a.den);
            const uint64_t ra_num = a.num / ga;
            const uint64_t ra_den = a.den / ga;
            const uint64_t g0 = std::gcd(num, den);
            const uint64_t rnum = num / g0;
            const uint64_t rden = den / g0;
            const uint64_t g1 = std::gcd(ra_num, rden);
            const uint64_t g2 = std::gcd(rnum, ra_den);
            const U128 new_den = mulU64(ra_den / g2, rden / g1);
            const U128 new_num = mulU64(ra_num / g1, rnum / g2);
            if(new_den.hi == 0ULL && new_den.lo == 1ULL){ setU128NonZero<true>(new_num.hi, new_num.lo); return; }
            if((new_den.hi | new_num.hi) == 0ULL){ setRatU64Unreduced<true>(new_num.lo, new_den.lo); return; }
            s.r64 = Rat64Data{ra_num, ra_den};
            mulRatU64ToBig<Policy>(rnum, rden, RhsNeg);
            return;
        }
        case Tag::BigInt:
        case Tag::BigRat:
            mulRatU64ToBig<Policy>(num, den, RhsNeg);
            return;
        case Tag::Float: {
            const FloatingPoint v = static_cast<FloatingPoint>(num) / static_cast<FloatingPoint>(den);
            s.fp *= RhsNeg ? -v : v;
            return;
        }
    }
}

template<RationalPolicy Policy>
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
    if constexpr(Policy == RationalPolicy::ConvertOnOverflow){
        reduce();
    }
    if(tag == Tag::Int32Pos || tag == Tag::Int32Neg ||
       tag == Tag::Int64Pos || tag == Tag::Int64Neg || tag == Tag::BigInt){
        promoteToBigInt();
        mpz_mul(&s.z, &s.z, &rhs);
        return;
    }
    if constexpr(Policy == RationalPolicy::ConvertOnOverflow){
        // `this` is a reduced Rat32* or Rat64* (den >= 2). Delegate symmetrically via BigInt * Rat.
        const bool rat_neg = isNativeNeg(tag);
        const uint64_t rnum = (tag == Tag::Rat32Pos || tag == Tag::Rat32Neg) ? s.r32.num : s.r64.num;
        const uint64_t rden = (tag == Tag::Rat32Pos || tag == Tag::Rat32Neg) ? s.r32.den : s.r64.den;
        mpz_init_set(&s.z, &rhs);
        tag = Tag::BigInt;
        mulRatU64ToBig<Policy>(rnum, rden, rat_neg);
        return;
    }else{
        promoteToBigRat();
        mpq_t tmp;
        mpz_init_set(mpq_numref(tmp), &rhs);
        mpz_init_set_ui(mpq_denref(tmp), 1);
        mpq_mul(&s.q, &s.q, tmp);
        mpq_clear(tmp);
    }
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

void RealValue::mul(const RealValue& rhs, RationalPolicy policy) {
    switch(makeTagSwitchCode(tag, rhs.tag, policy)){
        case makeTagSwitchCode(Tag::BigInt, Tag::BigInt, RationalPolicy::ArbitraryPrecision): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::BigInt, RationalPolicy::ConvertOnOverflow): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::BigInt, RationalPolicy::ConvertToFloat): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::BigRat, RationalPolicy::ArbitraryPrecision): mulBigRat(rhs.s.q); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::BigRat, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::BigRat, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Float, RationalPolicy::ArbitraryPrecision): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Float, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Float, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int32Neg, RationalPolicy::ConvertToFloat): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int32Pos, RationalPolicy::ConvertToFloat): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int64Neg, RationalPolicy::ConvertToFloat): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Int64Pos, RationalPolicy::ConvertToFloat): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): mulRat32<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): mulRat32<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): mulRat32<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): mulRat32<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): mulRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): mulRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): mulRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): mulRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Zero, RationalPolicy::ArbitraryPrecision): clearToZero(); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Zero, RationalPolicy::ConvertOnOverflow): clearToZero(); return;
        case makeTagSwitchCode(Tag::BigInt, Tag::Zero, RationalPolicy::ConvertToFloat): clearToZero(); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::BigInt, RationalPolicy::ArbitraryPrecision): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::BigInt, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::BigInt, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::BigRat, RationalPolicy::ArbitraryPrecision): mulBigRat(rhs.s.q); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::BigRat, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::BigRat, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Float, RationalPolicy::ArbitraryPrecision): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Float, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Float, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int32Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int32Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int64Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Int64Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): mulRat32<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): mulRat32<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): mulRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): mulRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Zero, RationalPolicy::ArbitraryPrecision): clearToZero(); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Zero, RationalPolicy::ConvertOnOverflow): clearToZero(); return;
        case makeTagSwitchCode(Tag::BigRat, Tag::Zero, RationalPolicy::ConvertToFloat): clearToZero(); return;
        case makeTagSwitchCode(Tag::Float, Tag::BigInt, RationalPolicy::ArbitraryPrecision): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Float, Tag::BigInt, RationalPolicy::ConvertOnOverflow): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Float, Tag::BigInt, RationalPolicy::ConvertToFloat): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Float, Tag::BigRat, RationalPolicy::ArbitraryPrecision): mulBigRat(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Float, Tag::BigRat, RationalPolicy::ConvertOnOverflow): mulBigRat(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Float, Tag::BigRat, RationalPolicy::ConvertToFloat): mulBigRat(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Float, Tag::Float, RationalPolicy::ArbitraryPrecision): s.fp *= rhs.s.fp; return;
        case makeTagSwitchCode(Tag::Float, Tag::Float, RationalPolicy::ConvertOnOverflow): s.fp *= rhs.s.fp; return;
        case makeTagSwitchCode(Tag::Float, Tag::Float, RationalPolicy::ConvertToFloat): s.fp *= rhs.s.fp; return;
        case makeTagSwitchCode(Tag::Float, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): s.fp *= -static_cast<FloatingPoint>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Float, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): s.fp *= -static_cast<FloatingPoint>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Float, Tag::Int32Neg, RationalPolicy::ConvertToFloat): s.fp *= -static_cast<FloatingPoint>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Float, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): s.fp *= static_cast<FloatingPoint>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Float, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): s.fp *= static_cast<FloatingPoint>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Float, Tag::Int32Pos, RationalPolicy::ConvertToFloat): s.fp *= static_cast<FloatingPoint>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Float, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): s.fp *= -static_cast<FloatingPoint>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Float, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): s.fp *= -static_cast<FloatingPoint>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Float, Tag::Int64Neg, RationalPolicy::ConvertToFloat): s.fp *= -static_cast<FloatingPoint>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Float, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): s.fp *= static_cast<FloatingPoint>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Float, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): s.fp *= static_cast<FloatingPoint>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Float, Tag::Int64Pos, RationalPolicy::ConvertToFloat): s.fp *= static_cast<FloatingPoint>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): s.fp *= -static_cast<FloatingPoint>(rhs.s.r32.num) / static_cast<FloatingPoint>(rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): s.fp *= -static_cast<FloatingPoint>(rhs.s.r32.num) / static_cast<FloatingPoint>(rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): s.fp *= -static_cast<FloatingPoint>(rhs.s.r32.num) / static_cast<FloatingPoint>(rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): s.fp *= static_cast<FloatingPoint>(rhs.s.r32.num) / static_cast<FloatingPoint>(rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): s.fp *= static_cast<FloatingPoint>(rhs.s.r32.num) / static_cast<FloatingPoint>(rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): s.fp *= static_cast<FloatingPoint>(rhs.s.r32.num) / static_cast<FloatingPoint>(rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): s.fp *= -static_cast<FloatingPoint>(rhs.s.r64.num) / static_cast<FloatingPoint>(rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): s.fp *= -static_cast<FloatingPoint>(rhs.s.r64.num) / static_cast<FloatingPoint>(rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): s.fp *= -static_cast<FloatingPoint>(rhs.s.r64.num) / static_cast<FloatingPoint>(rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): s.fp *= static_cast<FloatingPoint>(rhs.s.r64.num) / static_cast<FloatingPoint>(rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): s.fp *= static_cast<FloatingPoint>(rhs.s.r64.num) / static_cast<FloatingPoint>(rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): s.fp *= static_cast<FloatingPoint>(rhs.s.r64.num) / static_cast<FloatingPoint>(rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Float, Tag::Zero, RationalPolicy::ArbitraryPrecision): mulFloatByZero(); return;
        case makeTagSwitchCode(Tag::Float, Tag::Zero, RationalPolicy::ConvertOnOverflow): mulFloatByZero(); return;
        case makeTagSwitchCode(Tag::Float, Tag::Zero, RationalPolicy::ConvertToFloat): mulFloatByZero(); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::BigInt, RationalPolicy::ArbitraryPrecision): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::BigInt, RationalPolicy::ConvertOnOverflow): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::BigInt, RationalPolicy::ConvertToFloat): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::BigRat, RationalPolicy::ArbitraryPrecision): mulBigRat(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::BigRat, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::BigRat, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Float, RationalPolicy::ArbitraryPrecision): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Float, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Float, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): setU64NonZero<false>(static_cast<uint64_t>(s.u32) * rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): setU64NonZero<false>(static_cast<uint64_t>(s.u32) * rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int32Neg, RationalPolicy::ConvertToFloat): setU64NonZero<false>(static_cast<uint64_t>(s.u32) * rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): setU64NonZero<true>(static_cast<uint64_t>(s.u32) * rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): setU64NonZero<true>(static_cast<uint64_t>(s.u32) * rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int32Pos, RationalPolicy::ConvertToFloat): setU64NonZero<true>(static_cast<uint64_t>(s.u32) * rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int64Neg, RationalPolicy::ConvertToFloat): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Int64Pos, RationalPolicy::ConvertToFloat): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): mulRat32<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): mulRat32<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): mulRat32<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): mulRat32<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): mulRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): mulRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): mulRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): mulRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Zero, RationalPolicy::ArbitraryPrecision): clearToZero(); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Zero, RationalPolicy::ConvertOnOverflow): clearToZero(); return;
        case makeTagSwitchCode(Tag::Int32Neg, Tag::Zero, RationalPolicy::ConvertToFloat): clearToZero(); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::BigInt, RationalPolicy::ArbitraryPrecision): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::BigInt, RationalPolicy::ConvertOnOverflow): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::BigInt, RationalPolicy::ConvertToFloat): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::BigRat, RationalPolicy::ArbitraryPrecision): mulBigRat(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::BigRat, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::BigRat, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Float, RationalPolicy::ArbitraryPrecision): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Float, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Float, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): setU64NonZero<true>(static_cast<uint64_t>(s.u32) * rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): setU64NonZero<true>(static_cast<uint64_t>(s.u32) * rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int32Neg, RationalPolicy::ConvertToFloat): setU64NonZero<true>(static_cast<uint64_t>(s.u32) * rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): setU64NonZero<false>(static_cast<uint64_t>(s.u32) * rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): setU64NonZero<false>(static_cast<uint64_t>(s.u32) * rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int32Pos, RationalPolicy::ConvertToFloat): setU64NonZero<false>(static_cast<uint64_t>(s.u32) * rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int64Neg, RationalPolicy::ConvertToFloat): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Int64Pos, RationalPolicy::ConvertToFloat): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): mulRat32<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): mulRat32<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): mulRat32<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): mulRat32<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): mulRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): mulRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): mulRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): mulRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Zero, RationalPolicy::ArbitraryPrecision): clearToZero(); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Zero, RationalPolicy::ConvertOnOverflow): clearToZero(); return;
        case makeTagSwitchCode(Tag::Int32Pos, Tag::Zero, RationalPolicy::ConvertToFloat): clearToZero(); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::BigInt, RationalPolicy::ArbitraryPrecision): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::BigInt, RationalPolicy::ConvertOnOverflow): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::BigInt, RationalPolicy::ConvertToFloat): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::BigRat, RationalPolicy::ArbitraryPrecision): mulBigRat(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::BigRat, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::BigRat, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Float, RationalPolicy::ArbitraryPrecision): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Float, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Float, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int32Neg, RationalPolicy::ConvertToFloat): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int32Pos, RationalPolicy::ConvertToFloat): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): mulInt64Pair<false>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): mulInt64Pair<false>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int64Neg, RationalPolicy::ConvertToFloat): mulInt64Pair<false>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): mulInt64Pair<true>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): mulInt64Pair<true>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Int64Pos, RationalPolicy::ConvertToFloat): mulInt64Pair<true>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): mulRat32<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): mulRat32<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): mulRat32<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): mulRat32<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): mulRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): mulRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): mulRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): mulRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Zero, RationalPolicy::ArbitraryPrecision): clearToZero(); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Zero, RationalPolicy::ConvertOnOverflow): clearToZero(); return;
        case makeTagSwitchCode(Tag::Int64Neg, Tag::Zero, RationalPolicy::ConvertToFloat): clearToZero(); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::BigInt, RationalPolicy::ArbitraryPrecision): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::BigInt, RationalPolicy::ConvertOnOverflow): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::BigInt, RationalPolicy::ConvertToFloat): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::BigRat, RationalPolicy::ArbitraryPrecision): mulBigRat(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::BigRat, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::BigRat, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Float, RationalPolicy::ArbitraryPrecision): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Float, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Float, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int32Neg, RationalPolicy::ConvertToFloat): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int32Pos, RationalPolicy::ConvertToFloat): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): mulInt64Pair<true>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): mulInt64Pair<true>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int64Neg, RationalPolicy::ConvertToFloat): mulInt64Pair<true>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): mulInt64Pair<false>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): mulInt64Pair<false>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Int64Pos, RationalPolicy::ConvertToFloat): mulInt64Pair<false>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): mulRat32<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): mulRat32<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): mulRat32<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): mulRat32<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): mulRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): mulRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): mulRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): mulRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Zero, RationalPolicy::ArbitraryPrecision): clearToZero(); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Zero, RationalPolicy::ConvertOnOverflow): clearToZero(); return;
        case makeTagSwitchCode(Tag::Int64Pos, Tag::Zero, RationalPolicy::ConvertToFloat): clearToZero(); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::BigInt, RationalPolicy::ArbitraryPrecision): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::BigInt, RationalPolicy::ConvertOnOverflow): mulBigInt<RationalPolicy::ConvertOnOverflow>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::BigInt, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::BigRat, RationalPolicy::ArbitraryPrecision): mulBigRat(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::BigRat, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::BigRat, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Float, RationalPolicy::ArbitraryPrecision): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Float, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Float, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ConvertOnOverflow>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int32Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ConvertOnOverflow>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int32Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ConvertOnOverflow>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int64Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ConvertOnOverflow>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Int64Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): mulRat32Pair<false>(rhs.s.r32); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): mulRat32Pair<false>(rhs.s.r32); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): mulRat32Pair<true>(rhs.s.r32); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): mulRat32Pair<true>(rhs.s.r32); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): mulRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): mulRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): mulRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): mulRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Zero, RationalPolicy::ArbitraryPrecision): clearToZero(); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Zero, RationalPolicy::ConvertOnOverflow): clearToZero(); return;
        case makeTagSwitchCode(Tag::Rat32Neg, Tag::Zero, RationalPolicy::ConvertToFloat): clearToZero(); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::BigInt, RationalPolicy::ArbitraryPrecision): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::BigInt, RationalPolicy::ConvertOnOverflow): mulBigInt<RationalPolicy::ConvertOnOverflow>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::BigInt, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::BigRat, RationalPolicy::ArbitraryPrecision): mulBigRat(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::BigRat, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::BigRat, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Float, RationalPolicy::ArbitraryPrecision): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Float, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Float, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ConvertOnOverflow>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int32Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ConvertOnOverflow>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int32Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ConvertOnOverflow>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int64Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ConvertOnOverflow>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Int64Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): mulRat32Pair<true>(rhs.s.r32); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): mulRat32Pair<true>(rhs.s.r32); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): mulRat32Pair<false>(rhs.s.r32); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): mulRat32Pair<false>(rhs.s.r32); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): mulRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): mulRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): mulRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): mulRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Zero, RationalPolicy::ArbitraryPrecision): clearToZero(); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Zero, RationalPolicy::ConvertOnOverflow): clearToZero(); return;
        case makeTagSwitchCode(Tag::Rat32Pos, Tag::Zero, RationalPolicy::ConvertToFloat): clearToZero(); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::BigInt, RationalPolicy::ArbitraryPrecision): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::BigInt, RationalPolicy::ConvertOnOverflow): mulBigInt<RationalPolicy::ConvertOnOverflow>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::BigInt, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::BigRat, RationalPolicy::ArbitraryPrecision): mulBigRat(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::BigRat, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::BigRat, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Float, RationalPolicy::ArbitraryPrecision): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Float, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Float, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ConvertOnOverflow>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int32Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ConvertOnOverflow>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int32Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ConvertOnOverflow>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int64Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ConvertOnOverflow>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Int64Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): mulRat32<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): mulRat32<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): mulRat32<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): mulRat32<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): mulRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): mulRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): mulRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): mulRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Zero, RationalPolicy::ArbitraryPrecision): clearToZero(); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Zero, RationalPolicy::ConvertOnOverflow): clearToZero(); return;
        case makeTagSwitchCode(Tag::Rat64Neg, Tag::Zero, RationalPolicy::ConvertToFloat): clearToZero(); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::BigInt, RationalPolicy::ArbitraryPrecision): mulBigInt<RationalPolicy::ArbitraryPrecision>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::BigInt, RationalPolicy::ConvertOnOverflow): mulBigInt<RationalPolicy::ConvertOnOverflow>(rhs.s.z); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::BigInt, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::BigRat, RationalPolicy::ArbitraryPrecision): mulBigRat(rhs.s.q); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::BigRat, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::BigRat, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Float, RationalPolicy::ArbitraryPrecision): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Float, RationalPolicy::ConvertOnOverflow): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Float, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ConvertOnOverflow>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int32Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ConvertOnOverflow>(rhs.s.u32); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int32Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ConvertOnOverflow>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int64Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ConvertOnOverflow>(rhs.s.u64); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Int64Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): mulRat32<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): mulRat32<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): mulRat32<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): mulRat32<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.num, rhs.s.r32.den); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): mulRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): mulRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): mulRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): mulRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.num, rhs.s.r64.den); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): mulToFloat(rhs); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Zero, RationalPolicy::ArbitraryPrecision): clearToZero(); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Zero, RationalPolicy::ConvertOnOverflow): clearToZero(); return;
        case makeTagSwitchCode(Tag::Rat64Pos, Tag::Zero, RationalPolicy::ConvertToFloat): clearToZero(); return;
        case makeTagSwitchCode(Tag::Zero, Tag::BigInt, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::Zero, Tag::BigInt, RationalPolicy::ConvertOnOverflow): return;
        case makeTagSwitchCode(Tag::Zero, Tag::BigInt, RationalPolicy::ConvertToFloat): return;
        case makeTagSwitchCode(Tag::Zero, Tag::BigRat, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::Zero, Tag::BigRat, RationalPolicy::ConvertOnOverflow): return;
        case makeTagSwitchCode(Tag::Zero, Tag::BigRat, RationalPolicy::ConvertToFloat): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Float, RationalPolicy::ArbitraryPrecision): mulZeroByFloat(rhs.s.fp); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Float, RationalPolicy::ConvertOnOverflow): mulZeroByFloat(rhs.s.fp); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Float, RationalPolicy::ConvertToFloat): mulZeroByFloat(rhs.s.fp); return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int32Neg, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int32Neg, RationalPolicy::ConvertOnOverflow): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int32Neg, RationalPolicy::ConvertToFloat): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int32Pos, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int32Pos, RationalPolicy::ConvertOnOverflow): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int32Pos, RationalPolicy::ConvertToFloat): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int64Neg, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int64Neg, RationalPolicy::ConvertOnOverflow): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int64Neg, RationalPolicy::ConvertToFloat): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int64Pos, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int64Pos, RationalPolicy::ConvertOnOverflow): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Int64Pos, RationalPolicy::ConvertToFloat): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat32Neg, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat32Neg, RationalPolicy::ConvertOnOverflow): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat32Neg, RationalPolicy::ConvertToFloat): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat32Pos, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat32Pos, RationalPolicy::ConvertOnOverflow): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat32Pos, RationalPolicy::ConvertToFloat): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat64Neg, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat64Neg, RationalPolicy::ConvertOnOverflow): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat64Neg, RationalPolicy::ConvertToFloat): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat64Pos, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat64Pos, RationalPolicy::ConvertOnOverflow): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Rat64Pos, RationalPolicy::ConvertToFloat): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Zero, RationalPolicy::ArbitraryPrecision): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Zero, RationalPolicy::ConvertOnOverflow): return;
        case makeTagSwitchCode(Tag::Zero, Tag::Zero, RationalPolicy::ConvertToFloat):  return;
        default: ASSERT(false); return;
    }
}

void RealValue::div(const RealValue& rhs, RationalPolicy policy) {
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
    if(policy == RationalPolicy::ConvertToFloat){
        // Check exact integer division before converting to Float
        const bool lhs_int = (tag == Tag::Int32Pos || tag == Tag::Int32Neg ||
                              tag == Tag::Int64Pos || tag == Tag::Int64Neg || tag == Tag::BigInt);
        const bool rhs_int = (rhs.tag == Tag::Int32Pos || rhs.tag == Tag::Int32Neg ||
                              rhs.tag == Tag::Int64Pos || rhs.tag == Tag::Int64Neg || rhs.tag == Tag::BigInt);
        if(lhs_int && rhs_int){
            if(rhs.tag == Tag::Int32Pos && rhs.s.u32 == 1) return;
            if(rhs.tag == Tag::Int32Neg && rhs.s.u32 == 1){ negate(); return; }
        }
        s.fp = toFloatAndDestroy() / rhs.toFloat();
        tag = Tag::Float;
        return;
    }
    if(policy == RationalPolicy::ConvertOnOverflow){
        if(tag == Tag::BigRat || rhs.tag == Tag::BigRat){
            s.fp = toFloatAndDestroy() / rhs.toFloat();
            tag = Tag::Float;
            return;
        }
        switch(rhs.tag){
            case Tag::Zero:
            case Tag::Float:
            case Tag::BigRat:
                ASSERT(false);
                break;
            case Tag::Int32Pos:
                if(rhs.s.u32 != 1) mulRat32<false, RationalPolicy::ConvertOnOverflow>(1U, rhs.s.u32);
                break;
            case Tag::Int32Neg:
                if(rhs.s.u32 == 1) negate();
                else mulRat32<true, RationalPolicy::ConvertOnOverflow>(1U, rhs.s.u32);
                break;
            case Tag::Int64Pos:
                mulRat64<false, RationalPolicy::ConvertOnOverflow>(1ULL, rhs.s.u64);
                break;
            case Tag::Int64Neg:
                mulRat64<true, RationalPolicy::ConvertOnOverflow>(1ULL, rhs.s.u64);
                break;
            case Tag::Rat32Pos:
                if(rhs.s.r32.num == 1) mulU64Mag<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.den);
                else mulRat32<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.den, rhs.s.r32.num);
                break;
            case Tag::Rat32Neg:
                if(rhs.s.r32.num == 1) mulU64Mag<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.den);
                else mulRat32<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r32.den, rhs.s.r32.num);
                break;
            case Tag::Rat64Pos:
                if(rhs.s.r64.num == 1) mulU64Mag<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.den);
                else mulRat64<false, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.den, rhs.s.r64.num);
                break;
            case Tag::Rat64Neg:
                if(rhs.s.r64.num == 1) mulU64Mag<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.den);
                else mulRat64<true, RationalPolicy::ConvertOnOverflow>(rhs.s.r64.den, rhs.s.r64.num);
                break;
            case Tag::BigInt: {
                if(tag == Tag::BigInt && mpz_divisible_p(&s.z, &rhs.s.z) != 0){
                    mpz_divexact(&s.z, &s.z, &rhs.s.z);
                    return;
                }
                s.fp = toFloatAndDestroy() / rhs.toFloat();
                tag = Tag::Float;
                break;
            }
        }
        return;
    }
    switch(rhs.tag){
        case Tag::Zero:
        case Tag::Float:
            ASSERT(false);
            break;
        case Tag::Int32Pos:
            if(rhs.s.u32 != 1) mulRat32<false, RationalPolicy::ArbitraryPrecision>(1U, rhs.s.u32);
            break;
        case Tag::Int32Neg:
            if(rhs.s.u32 == 1) negate();
            else mulRat32<true, RationalPolicy::ArbitraryPrecision>(1U, rhs.s.u32);
            break;
        case Tag::Int64Pos:
            mulRat64<false, RationalPolicy::ArbitraryPrecision>(1ULL, rhs.s.u64);
            break;
        case Tag::Int64Neg:
            mulRat64<true, RationalPolicy::ArbitraryPrecision>(1ULL, rhs.s.u64);
            break;
        case Tag::Rat32Pos:
            if(rhs.s.r32.num == 1) mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.den);
            else mulRat32<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.den, rhs.s.r32.num);
            break;
        case Tag::Rat32Neg:
            if(rhs.s.r32.num == 1) mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.den);
            else mulRat32<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r32.den, rhs.s.r32.num);
            break;
        case Tag::Rat64Pos:
            if(rhs.s.r64.num == 1) mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.den);
            else mulRat64<false, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.den, rhs.s.r64.num);
            break;
        case Tag::Rat64Neg:
            if(rhs.s.r64.num == 1) mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.den);
            else mulRat64<true, RationalPolicy::ArbitraryPrecision>(rhs.s.r64.den, rhs.s.r64.num);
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

template<bool LhsNeg, RationalPolicy Policy>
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
        setRatU128<Policy>(1ULL, n, d, LhsNeg);
        return;
    }
    addRat64<LhsNeg, Policy>(p.num, p.den);
}

template<bool LhsNeg, RationalPolicy Policy>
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
    addRat64<!LhsNeg, Policy>(p.num, p.den);
}

template<bool LhsNeg, RationalPolicy Policy>
KICAS_FORCEINLINE void RealValue::addRat32IntNodeSame(uint64_t mag) {
    const Rat32Data r = s.r32;
    if(mag <= UINT32_MAX) [[likely]] {
        const uint64_t p = mag * r.den;
        const uint64_t n = r.num + p;
        if(n >= p) [[likely]] {
            if(n <= UINT32_MAX) [[likely]] s.r32.num = static_cast<uint32_t>(n);
            else setRatU64<LhsNeg>(n, r.den);
        }else{
            setRatU128<Policy>(1ULL, n, r.den, LhsNeg);
        }
        return;
    }
    s.r64 = Rat64Data{r.num, r.den};
    tag = LhsNeg ? Tag::Rat64Neg : Tag::Rat64Pos;
    addRat64IntNodeSame<LhsNeg, Policy>(mag);
}

template<bool LhsNeg, RationalPolicy Policy>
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
    addRat64IntNodeOpp<LhsNeg, Policy>(mag);
}

template<bool LhsNeg, RationalPolicy Policy>
KICAS_FORCEINLINE void RealValue::addRat64IntNodeSame(uint64_t mag) {
    const Rat64Data r = s.r64;
    const U128 p = mulU64(mag, r.den);
    const uint64_t lo = p.lo + r.num;
    const uint64_t hi = p.hi + (lo < p.lo ? 1ULL : 0ULL);
    if(hi == 0ULL) [[likely]] { s.r64.num = lo; return; }
    setRatU128<Policy>(hi, lo, r.den, LhsNeg);
}

template<bool LhsNeg, RationalPolicy Policy>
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
    setRatU128<Policy>(hi, lo, r.den, !LhsNeg);
}

template<bool LhsNeg, RationalPolicy Policy>
KICAS_FORCEINLINE void RealValue::addRat64NodeSame(const Node::Metadata& node) {
    const NativeRational p = Node::NativeRationalNode::downcast(node).payload;
    const Rat64Data a = s.r64;
    if(a.den == p.den){
        const uint64_t sum = a.num + p.num;
        if(sum >= a.num) [[likely]] { s.r64.num = sum; return; }
        setRatU128<Policy>(1ULL, sum, a.den, LhsNeg);
        return;
    }
    addRat64<LhsNeg, Policy>(p.num, p.den);
}

template<bool LhsNeg, RationalPolicy Policy>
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
    addRat64<!LhsNeg, Policy>(p.num, p.den);
}

template<bool ResNeg, bool RhsNeg, RationalPolicy Policy>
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
    mulRat64<RhsNeg, Policy>(p.num, p.den);
}

template<bool ResNeg, bool RhsNeg, RationalPolicy Policy>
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
    mulRat64<RhsNeg, Policy>(p.num, p.den);
}

// ---------------------------------------------------------------------------
// Direct Node Folding (12 x 8 x 3 single-switch dense dispatch, 100% static sign)
// ---------------------------------------------------------------------------

void RealValue::addNodeSlow(const Node::Metadata& node, RationalPolicy policy) {
    using namespace Node;
    ASSERT(static_cast<uint32_t>(node.type) - static_cast<uint32_t>(TypeZero) <= 7U);

    switch(makeNodeSwitchCode(tag, node.type, policy)){
        case makeNodeSwitchCode(Tag::BigInt, TypeFloat, RationalPolicy::ArbitraryPrecision): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeFloat, RationalPolicy::ConvertOnOverflow):  addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeFloat, RationalPolicy::ConvertToFloat):     addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeIntBig, RationalPolicy::ArbitraryPrecision): addBigIntDirect(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeIntBig, RationalPolicy::ConvertOnOverflow): addBigIntDirect(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeIntBig, RationalPolicy::ConvertToFloat):    addBigIntDirect(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): addU64ToBig<RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload, true); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): addU64ToBig<RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload, true); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): addU64ToBig<RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload, true); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): addU64ToBig<RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload, false); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): addU64ToBig<RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload, false); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeIntNativePos, RationalPolicy::ConvertToFloat): addU64ToBig<RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload, false); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeRatBig, RationalPolicy::ArbitraryPrecision): addBigRatDirect(BigRationalNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeRatBig, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeRatBig, RationalPolicy::ConvertToFloat):    addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): addRatU64NodeToBig<true, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): addRatU64NodeToBig<true, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): addRatU64NodeToBig<false, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): addRatU64NodeToBig<false, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeRatNativePos, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeZero, RationalPolicy::ArbitraryPrecision):  return;
        case makeNodeSwitchCode(Tag::BigInt, TypeZero, RationalPolicy::ConvertOnOverflow):   return;
        case makeNodeSwitchCode(Tag::BigInt, TypeZero, RationalPolicy::ConvertToFloat):      return;
        case makeNodeSwitchCode(Tag::BigRat, TypeFloat, RationalPolicy::ArbitraryPrecision): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeFloat, RationalPolicy::ConvertOnOverflow):  addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeFloat, RationalPolicy::ConvertToFloat):     addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeIntBig, RationalPolicy::ArbitraryPrecision): addBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeIntBig, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeIntBig, RationalPolicy::ConvertToFloat):    addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): addU64ToBig<RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload, true); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): addU64ToBig<RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload, false); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeIntNativePos, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeRatBig, RationalPolicy::ArbitraryPrecision): addBigRatDirect(BigRationalNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeRatBig, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeRatBig, RationalPolicy::ConvertToFloat):    addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): addRatU64NodeToBig<true, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): addRatU64NodeToBig<false, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeRatNativePos, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeZero, RationalPolicy::ArbitraryPrecision):  return;
        case makeNodeSwitchCode(Tag::BigRat, TypeZero, RationalPolicy::ConvertOnOverflow):   addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeZero, RationalPolicy::ConvertToFloat):      addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeFloat, RationalPolicy::ArbitraryPrecision):  addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeFloat, RationalPolicy::ConvertOnOverflow):   addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeFloat, RationalPolicy::ConvertToFloat):      addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeIntBig, RationalPolicy::ArbitraryPrecision): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeIntBig, RationalPolicy::ConvertOnOverflow):  addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeIntBig, RationalPolicy::ConvertToFloat):     addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeIntNativePos, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeRatBig, RationalPolicy::ArbitraryPrecision): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeRatBig, RationalPolicy::ConvertOnOverflow):  addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeRatBig, RationalPolicy::ConvertToFloat):     addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeRatNativePos, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeZero, RationalPolicy::ArbitraryPrecision):   return;
        case makeNodeSwitchCode(Tag::Float, TypeZero, RationalPolicy::ConvertOnOverflow):    return;
        case makeNodeSwitchCode(Tag::Float, TypeZero, RationalPolicy::ConvertToFloat):       return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeFloat, RationalPolicy::ArbitraryPrecision): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeFloat, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeFloat, RationalPolicy::ConvertToFloat):   addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeIntBig, RationalPolicy::ArbitraryPrecision): addBigIntDirect(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeIntBig, RationalPolicy::ConvertOnOverflow): addBigIntDirect(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeIntBig, RationalPolicy::ConvertToFloat):  addBigIntDirect(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): addU64<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): addU64<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): addU64<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): addU64<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): addU64<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeIntNativePos, RationalPolicy::ConvertToFloat): addU64<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeRatBig, RationalPolicy::ArbitraryPrecision): addBigRatDirect(BigRationalNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeRatBig, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeRatBig, RationalPolicy::ConvertToFloat):  addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): addInt32RatNode<true, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): addInt32RatNode<true, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): addInt32RatNode<false, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): addInt32RatNode<false, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeRatNativePos, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeZero, RationalPolicy::ArbitraryPrecision): return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeZero, RationalPolicy::ConvertOnOverflow): return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeZero, RationalPolicy::ConvertToFloat):    return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeFloat, RationalPolicy::ArbitraryPrecision): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeFloat, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeFloat, RationalPolicy::ConvertToFloat):   addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeIntBig, RationalPolicy::ArbitraryPrecision): addBigIntDirect(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeIntBig, RationalPolicy::ConvertOnOverflow): addBigIntDirect(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeIntBig, RationalPolicy::ConvertToFloat):  addBigIntDirect(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): addU64<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): addU64<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): addU64<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): addU64<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): addU64<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeIntNativePos, RationalPolicy::ConvertToFloat): addU64<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeRatBig, RationalPolicy::ArbitraryPrecision): addBigRatDirect(BigRationalNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeRatBig, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeRatBig, RationalPolicy::ConvertToFloat):  addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): addInt32RatNode<true, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): addInt32RatNode<true, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): addInt32RatNode<false, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): addInt32RatNode<false, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeRatNativePos, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeZero, RationalPolicy::ArbitraryPrecision): return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeZero, RationalPolicy::ConvertOnOverflow): return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeZero, RationalPolicy::ConvertToFloat):    return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeFloat, RationalPolicy::ArbitraryPrecision): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeFloat, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeFloat, RationalPolicy::ConvertToFloat):   addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeIntBig, RationalPolicy::ArbitraryPrecision): addBigIntDirect(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeIntBig, RationalPolicy::ConvertOnOverflow): addBigIntDirect(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeIntBig, RationalPolicy::ConvertToFloat):  addBigIntDirect(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): addInt64Same<true>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): addInt64Same<true>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): addInt64Same<true>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): addInt64Opp<true>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): addInt64Opp<true>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeIntNativePos, RationalPolicy::ConvertToFloat): addInt64Opp<true>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeRatBig, RationalPolicy::ArbitraryPrecision): addBigRatDirect(BigRationalNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeRatBig, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeRatBig, RationalPolicy::ConvertToFloat):  addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): addRat64Node<true, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): addRat64Node<true, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): addRat64Node<false, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): addRat64Node<false, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeRatNativePos, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeZero, RationalPolicy::ArbitraryPrecision): return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeZero, RationalPolicy::ConvertOnOverflow): return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeZero, RationalPolicy::ConvertToFloat):    return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeFloat, RationalPolicy::ArbitraryPrecision): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeFloat, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeFloat, RationalPolicy::ConvertToFloat):   addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeIntBig, RationalPolicy::ArbitraryPrecision): addBigIntDirect(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeIntBig, RationalPolicy::ConvertOnOverflow): addBigIntDirect(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeIntBig, RationalPolicy::ConvertToFloat):  addBigIntDirect(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): addInt64Opp<false>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): addInt64Opp<false>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): addInt64Opp<false>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): addInt64Same<false>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): addInt64Same<false>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeIntNativePos, RationalPolicy::ConvertToFloat): addInt64Same<false>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeRatBig, RationalPolicy::ArbitraryPrecision): addBigRatDirect(BigRationalNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeRatBig, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeRatBig, RationalPolicy::ConvertToFloat):  addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): addRat64Node<true, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): addRat64Node<true, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): addRat64Node<false, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): addRat64Node<false, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeRatNativePos, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeZero, RationalPolicy::ArbitraryPrecision): return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeZero, RationalPolicy::ConvertOnOverflow): return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeZero, RationalPolicy::ConvertToFloat):    return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeFloat, RationalPolicy::ArbitraryPrecision): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeFloat, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeFloat, RationalPolicy::ConvertToFloat):   addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeIntBig, RationalPolicy::ArbitraryPrecision): addBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeIntBig, RationalPolicy::ConvertOnOverflow): addBigInt<RationalPolicy::ConvertOnOverflow>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeIntBig, RationalPolicy::ConvertToFloat):  addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): addRat32IntNodeSame<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): addRat32IntNodeSame<true, RationalPolicy::ConvertOnOverflow>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): addRat32IntNodeOpp<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): addRat32IntNodeOpp<true, RationalPolicy::ConvertOnOverflow>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeIntNativePos, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeRatBig, RationalPolicy::ArbitraryPrecision): addBigRatDirect(BigRationalNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeRatBig, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeRatBig, RationalPolicy::ConvertToFloat):  addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): addRat32NodeSame<true, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): addRat32NodeSame<true, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): addRat32NodeOpp<true, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): addRat32NodeOpp<true, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeRatNativePos, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeZero, RationalPolicy::ArbitraryPrecision): return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeZero, RationalPolicy::ConvertOnOverflow): return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeZero, RationalPolicy::ConvertToFloat):    addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeFloat, RationalPolicy::ArbitraryPrecision): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeFloat, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeFloat, RationalPolicy::ConvertToFloat):   addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeIntBig, RationalPolicy::ArbitraryPrecision): addBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeIntBig, RationalPolicy::ConvertOnOverflow): addBigInt<RationalPolicy::ConvertOnOverflow>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeIntBig, RationalPolicy::ConvertToFloat):  addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): addRat32IntNodeOpp<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): addRat32IntNodeOpp<false, RationalPolicy::ConvertOnOverflow>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): addRat32IntNodeSame<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): addRat32IntNodeSame<false, RationalPolicy::ConvertOnOverflow>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeIntNativePos, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeRatBig, RationalPolicy::ArbitraryPrecision): addBigRatDirect(BigRationalNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeRatBig, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeRatBig, RationalPolicy::ConvertToFloat):  addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): addRat32NodeOpp<false, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): addRat32NodeOpp<false, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): addRat32NodeSame<false, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): addRat32NodeSame<false, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeRatNativePos, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeZero, RationalPolicy::ArbitraryPrecision): return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeZero, RationalPolicy::ConvertOnOverflow): return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeZero, RationalPolicy::ConvertToFloat):    addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeFloat, RationalPolicy::ArbitraryPrecision): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeFloat, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeFloat, RationalPolicy::ConvertToFloat):   addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeIntBig, RationalPolicy::ArbitraryPrecision): addBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeIntBig, RationalPolicy::ConvertOnOverflow): addBigInt<RationalPolicy::ConvertOnOverflow>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeIntBig, RationalPolicy::ConvertToFloat):  addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): addRat64IntNodeSame<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): addRat64IntNodeSame<true, RationalPolicy::ConvertOnOverflow>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): addRat64IntNodeOpp<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): addRat64IntNodeOpp<true, RationalPolicy::ConvertOnOverflow>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeIntNativePos, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeRatBig, RationalPolicy::ArbitraryPrecision): addBigRatDirect(BigRationalNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeRatBig, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeRatBig, RationalPolicy::ConvertToFloat):  addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): addRat64NodeSame<true, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): addRat64NodeSame<true, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): addRat64NodeOpp<true, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): addRat64NodeOpp<true, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeRatNativePos, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeZero, RationalPolicy::ArbitraryPrecision): return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeZero, RationalPolicy::ConvertOnOverflow): return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeZero, RationalPolicy::ConvertToFloat):    addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeFloat, RationalPolicy::ArbitraryPrecision): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeFloat, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeFloat, RationalPolicy::ConvertToFloat):   addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeIntBig, RationalPolicy::ArbitraryPrecision): addBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeIntBig, RationalPolicy::ConvertOnOverflow): addBigInt<RationalPolicy::ConvertOnOverflow>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeIntBig, RationalPolicy::ConvertToFloat):  addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): addRat64IntNodeOpp<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): addRat64IntNodeOpp<false, RationalPolicy::ConvertOnOverflow>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): addRat64IntNodeSame<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): addRat64IntNodeSame<false, RationalPolicy::ConvertOnOverflow>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeIntNativePos, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeRatBig, RationalPolicy::ArbitraryPrecision): addBigRatDirect(BigRationalNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeRatBig, RationalPolicy::ConvertOnOverflow): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeRatBig, RationalPolicy::ConvertToFloat):  addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): addRat64NodeOpp<false, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): addRat64NodeOpp<false, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): addRat64NodeSame<false, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): addRat64NodeSame<false, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeRatNativePos, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeZero, RationalPolicy::ArbitraryPrecision): return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeZero, RationalPolicy::ConvertOnOverflow): return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeZero, RationalPolicy::ConvertToFloat):    addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Zero, TypeFloat, RationalPolicy::ArbitraryPrecision):   addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Zero, TypeFloat, RationalPolicy::ConvertOnOverflow):    addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Zero, TypeFloat, RationalPolicy::ConvertToFloat):       addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Zero, TypeIntBig, RationalPolicy::ArbitraryPrecision):  setBigIntCopy(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Zero, TypeIntBig, RationalPolicy::ConvertOnOverflow):   setBigIntCopy(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Zero, TypeIntBig, RationalPolicy::ConvertToFloat):      setBigIntCopy(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Zero, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): setU64NonZero<true>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Zero, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): setU64NonZero<true>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Zero, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): setU64NonZero<true>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Zero, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): setU64NonZero<false>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Zero, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): setU64NonZero<false>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Zero, TypeIntNativePos, RationalPolicy::ConvertToFloat): setU64NonZero<false>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Zero, TypeRatBig, RationalPolicy::ArbitraryPrecision):  setBigRatCopy(BigRationalNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Zero, TypeRatBig, RationalPolicy::ConvertOnOverflow):   addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Zero, TypeRatBig, RationalPolicy::ConvertToFloat):      addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Zero, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): setZeroFromNodeRat<true>(node); return;
        case makeNodeSwitchCode(Tag::Zero, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): setZeroFromNodeRat<true>(node); return;
        case makeNodeSwitchCode(Tag::Zero, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Zero, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): setZeroFromNodeRat<false>(node); return;
        case makeNodeSwitchCode(Tag::Zero, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): setZeroFromNodeRat<false>(node); return;
        case makeNodeSwitchCode(Tag::Zero, TypeRatNativePos, RationalPolicy::ConvertToFloat): addFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Zero, TypeZero, RationalPolicy::ArbitraryPrecision):    return;
        case makeNodeSwitchCode(Tag::Zero, TypeZero, RationalPolicy::ConvertOnOverflow):     return;
        case makeNodeSwitchCode(Tag::Zero, TypeZero, RationalPolicy::ConvertToFloat):        return;
        default: ASSERT(false); return;
    }
}

void RealValue::mulNodeSlow(const Node::Metadata& node, RationalPolicy policy) {
    using namespace Node;
    ASSERT(static_cast<uint32_t>(node.type) - static_cast<uint32_t>(TypeZero) <= 7U);

    switch(makeNodeSwitchCode(tag, node.type, policy)){
        case makeNodeSwitchCode(Tag::BigInt, TypeFloat, RationalPolicy::ArbitraryPrecision): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeFloat, RationalPolicy::ConvertOnOverflow):  mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeFloat, RationalPolicy::ConvertToFloat):     mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeIntBig, RationalPolicy::ArbitraryPrecision): mulBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeIntBig, RationalPolicy::ConvertOnOverflow): mulBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeIntBig, RationalPolicy::ConvertToFloat):    mulBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeIntNativePos, RationalPolicy::ConvertToFloat): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeRatBig, RationalPolicy::ArbitraryPrecision): mulBigRat(BigRationalNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeRatBig, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeRatBig, RationalPolicy::ConvertToFloat):    mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): mulRat64Node<true, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): mulRat64Node<true, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): mulRat64Node<false, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): mulRat64Node<false, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeRatNativePos, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeZero, RationalPolicy::ArbitraryPrecision):  clearToZero(); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeZero, RationalPolicy::ConvertOnOverflow):   clearToZero(); return;
        case makeNodeSwitchCode(Tag::BigInt, TypeZero, RationalPolicy::ConvertToFloat):      clearToZero(); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeFloat, RationalPolicy::ArbitraryPrecision): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeFloat, RationalPolicy::ConvertOnOverflow):  mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeFloat, RationalPolicy::ConvertToFloat):     mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeIntBig, RationalPolicy::ArbitraryPrecision): mulBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeIntBig, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeIntBig, RationalPolicy::ConvertToFloat):    mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeIntNativePos, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeRatBig, RationalPolicy::ArbitraryPrecision): mulBigRat(BigRationalNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeRatBig, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeRatBig, RationalPolicy::ConvertToFloat):    mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): mulRat64Node<true, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): mulRat64Node<false, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeRatNativePos, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeZero, RationalPolicy::ArbitraryPrecision):  clearToZero(); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeZero, RationalPolicy::ConvertOnOverflow):   clearToZero(); return;
        case makeNodeSwitchCode(Tag::BigRat, TypeZero, RationalPolicy::ConvertToFloat):      clearToZero(); return;
        case makeNodeSwitchCode(Tag::Float, TypeFloat, RationalPolicy::ArbitraryPrecision):  mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeFloat, RationalPolicy::ConvertOnOverflow):   mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeFloat, RationalPolicy::ConvertToFloat):      mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeIntBig, RationalPolicy::ArbitraryPrecision): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeIntBig, RationalPolicy::ConvertOnOverflow):  mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeIntBig, RationalPolicy::ConvertToFloat):     mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeIntNativePos, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeRatBig, RationalPolicy::ArbitraryPrecision): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeRatBig, RationalPolicy::ConvertOnOverflow):  mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeRatBig, RationalPolicy::ConvertToFloat):     mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeRatNativePos, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeZero, RationalPolicy::ArbitraryPrecision):   mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeZero, RationalPolicy::ConvertOnOverflow):    mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Float, TypeZero, RationalPolicy::ConvertToFloat):       mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeFloat, RationalPolicy::ArbitraryPrecision): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeFloat, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeFloat, RationalPolicy::ConvertToFloat):   mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeIntBig, RationalPolicy::ArbitraryPrecision): mulBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeIntBig, RationalPolicy::ConvertOnOverflow): mulBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeIntBig, RationalPolicy::ConvertToFloat):  mulBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeIntNativePos, RationalPolicy::ConvertToFloat): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeRatBig, RationalPolicy::ArbitraryPrecision): mulBigRat(BigRationalNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeRatBig, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeRatBig, RationalPolicy::ConvertToFloat):  mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): mulInt32RatNode<false, true, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): mulInt32RatNode<false, true, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): mulInt32RatNode<true, false, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): mulInt32RatNode<true, false, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeRatNativePos, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeZero, RationalPolicy::ArbitraryPrecision): clearToZero(); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeZero, RationalPolicy::ConvertOnOverflow): clearToZero(); return;
        case makeNodeSwitchCode(Tag::Int32Neg, TypeZero, RationalPolicy::ConvertToFloat):    clearToZero(); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeFloat, RationalPolicy::ArbitraryPrecision): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeFloat, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeFloat, RationalPolicy::ConvertToFloat):   mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeIntBig, RationalPolicy::ArbitraryPrecision): mulBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeIntBig, RationalPolicy::ConvertOnOverflow): mulBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeIntBig, RationalPolicy::ConvertToFloat):  mulBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeIntNativePos, RationalPolicy::ConvertToFloat): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeRatBig, RationalPolicy::ArbitraryPrecision): mulBigRat(BigRationalNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeRatBig, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeRatBig, RationalPolicy::ConvertToFloat):  mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): mulInt32RatNode<true, true, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): mulInt32RatNode<true, true, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): mulInt32RatNode<false, false, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): mulInt32RatNode<false, false, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeRatNativePos, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeZero, RationalPolicy::ArbitraryPrecision): clearToZero(); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeZero, RationalPolicy::ConvertOnOverflow): clearToZero(); return;
        case makeNodeSwitchCode(Tag::Int32Pos, TypeZero, RationalPolicy::ConvertToFloat):    clearToZero(); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeFloat, RationalPolicy::ArbitraryPrecision): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeFloat, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeFloat, RationalPolicy::ConvertToFloat):   mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeIntBig, RationalPolicy::ArbitraryPrecision): mulBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeIntBig, RationalPolicy::ConvertOnOverflow): mulBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeIntBig, RationalPolicy::ConvertToFloat):  mulBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeIntNativePos, RationalPolicy::ConvertToFloat): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeRatBig, RationalPolicy::ArbitraryPrecision): mulBigRat(BigRationalNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeRatBig, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeRatBig, RationalPolicy::ConvertToFloat):  mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): mulRat64Node<true, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): mulRat64Node<true, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): mulRat64Node<false, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): mulRat64Node<false, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeRatNativePos, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeZero, RationalPolicy::ArbitraryPrecision): clearToZero(); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeZero, RationalPolicy::ConvertOnOverflow): clearToZero(); return;
        case makeNodeSwitchCode(Tag::Int64Neg, TypeZero, RationalPolicy::ConvertToFloat):    clearToZero(); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeFloat, RationalPolicy::ArbitraryPrecision): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeFloat, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeFloat, RationalPolicy::ConvertToFloat):   mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeIntBig, RationalPolicy::ArbitraryPrecision): mulBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeIntBig, RationalPolicy::ConvertOnOverflow): mulBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeIntBig, RationalPolicy::ConvertToFloat):  mulBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeIntNativePos, RationalPolicy::ConvertToFloat): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeRatBig, RationalPolicy::ArbitraryPrecision): mulBigRat(BigRationalNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeRatBig, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeRatBig, RationalPolicy::ConvertToFloat):  mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): mulRat64Node<true, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): mulRat64Node<true, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): mulRat64Node<false, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): mulRat64Node<false, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeRatNativePos, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeZero, RationalPolicy::ArbitraryPrecision): clearToZero(); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeZero, RationalPolicy::ConvertOnOverflow): clearToZero(); return;
        case makeNodeSwitchCode(Tag::Int64Pos, TypeZero, RationalPolicy::ConvertToFloat):    clearToZero(); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeFloat, RationalPolicy::ArbitraryPrecision): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeFloat, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeFloat, RationalPolicy::ConvertToFloat):   mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeIntBig, RationalPolicy::ArbitraryPrecision): mulBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeIntBig, RationalPolicy::ConvertOnOverflow): mulBigInt<RationalPolicy::ConvertOnOverflow>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeIntBig, RationalPolicy::ConvertToFloat):  mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ConvertOnOverflow>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ConvertOnOverflow>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeIntNativePos, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeRatBig, RationalPolicy::ArbitraryPrecision): mulBigRat(BigRationalNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeRatBig, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeRatBig, RationalPolicy::ConvertToFloat):  mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): mulRat32Node<false, true, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): mulRat32Node<false, true, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): mulRat32Node<true, false, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): mulRat32Node<true, false, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeRatNativePos, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeZero, RationalPolicy::ArbitraryPrecision): clearToZero(); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeZero, RationalPolicy::ConvertOnOverflow): clearToZero(); return;
        case makeNodeSwitchCode(Tag::Rat32Neg, TypeZero, RationalPolicy::ConvertToFloat):    clearToZero(); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeFloat, RationalPolicy::ArbitraryPrecision): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeFloat, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeFloat, RationalPolicy::ConvertToFloat):   mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeIntBig, RationalPolicy::ArbitraryPrecision): mulBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeIntBig, RationalPolicy::ConvertOnOverflow): mulBigInt<RationalPolicy::ConvertOnOverflow>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeIntBig, RationalPolicy::ConvertToFloat):  mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ConvertOnOverflow>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ConvertOnOverflow>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeIntNativePos, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeRatBig, RationalPolicy::ArbitraryPrecision): mulBigRat(BigRationalNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeRatBig, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeRatBig, RationalPolicy::ConvertToFloat):  mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): mulRat32Node<true, true, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): mulRat32Node<true, true, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): mulRat32Node<false, false, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): mulRat32Node<false, false, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeRatNativePos, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeZero, RationalPolicy::ArbitraryPrecision): clearToZero(); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeZero, RationalPolicy::ConvertOnOverflow): clearToZero(); return;
        case makeNodeSwitchCode(Tag::Rat32Pos, TypeZero, RationalPolicy::ConvertToFloat):    clearToZero(); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeFloat, RationalPolicy::ArbitraryPrecision): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeFloat, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeFloat, RationalPolicy::ConvertToFloat):   mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeIntBig, RationalPolicy::ArbitraryPrecision): mulBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeIntBig, RationalPolicy::ConvertOnOverflow): mulBigInt<RationalPolicy::ConvertOnOverflow>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeIntBig, RationalPolicy::ConvertToFloat):  mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ConvertOnOverflow>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ConvertOnOverflow>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeIntNativePos, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeRatBig, RationalPolicy::ArbitraryPrecision): mulBigRat(BigRationalNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeRatBig, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeRatBig, RationalPolicy::ConvertToFloat):  mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): mulRat64Node<true, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): mulRat64Node<true, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): mulRat64Node<false, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): mulRat64Node<false, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeRatNativePos, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeZero, RationalPolicy::ArbitraryPrecision): clearToZero(); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeZero, RationalPolicy::ConvertOnOverflow): clearToZero(); return;
        case makeNodeSwitchCode(Tag::Rat64Neg, TypeZero, RationalPolicy::ConvertToFloat):    clearToZero(); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeFloat, RationalPolicy::ArbitraryPrecision): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeFloat, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeFloat, RationalPolicy::ConvertToFloat):   mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeIntBig, RationalPolicy::ArbitraryPrecision): mulBigInt<RationalPolicy::ArbitraryPrecision>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeIntBig, RationalPolicy::ConvertOnOverflow): mulBigInt<RationalPolicy::ConvertOnOverflow>(BigIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeIntBig, RationalPolicy::ConvertToFloat):  mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): mulU64Mag<true, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): mulU64Mag<true, RationalPolicy::ConvertOnOverflow>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): mulU64Mag<false, RationalPolicy::ArbitraryPrecision>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): mulU64Mag<false, RationalPolicy::ConvertOnOverflow>(NativeIntegerNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeIntNativePos, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeRatBig, RationalPolicy::ArbitraryPrecision): mulBigRat(BigRationalNode::downcast(node).payload); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeRatBig, RationalPolicy::ConvertOnOverflow): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeRatBig, RationalPolicy::ConvertToFloat):  mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): mulRat64Node<true, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): mulRat64Node<true, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): mulRat64Node<false, RationalPolicy::ArbitraryPrecision>(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): mulRat64Node<false, RationalPolicy::ConvertOnOverflow>(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeRatNativePos, RationalPolicy::ConvertToFloat): mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeZero, RationalPolicy::ArbitraryPrecision): clearToZero(); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeZero, RationalPolicy::ConvertOnOverflow): clearToZero(); return;
        case makeNodeSwitchCode(Tag::Rat64Pos, TypeZero, RationalPolicy::ConvertToFloat):    clearToZero(); return;
        case makeNodeSwitchCode(Tag::Zero, TypeFloat, RationalPolicy::ArbitraryPrecision):   mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Zero, TypeFloat, RationalPolicy::ConvertOnOverflow):    mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Zero, TypeFloat, RationalPolicy::ConvertToFloat):       mulFloatNode(node); return;
        case makeNodeSwitchCode(Tag::Zero, TypeIntBig, RationalPolicy::ArbitraryPrecision):  return;
        case makeNodeSwitchCode(Tag::Zero, TypeIntBig, RationalPolicy::ConvertOnOverflow):   return;
        case makeNodeSwitchCode(Tag::Zero, TypeIntBig, RationalPolicy::ConvertToFloat):      return;
        case makeNodeSwitchCode(Tag::Zero, TypeIntNativeNeg, RationalPolicy::ArbitraryPrecision): return;
        case makeNodeSwitchCode(Tag::Zero, TypeIntNativeNeg, RationalPolicy::ConvertOnOverflow): return;
        case makeNodeSwitchCode(Tag::Zero, TypeIntNativeNeg, RationalPolicy::ConvertToFloat): return;
        case makeNodeSwitchCode(Tag::Zero, TypeIntNativePos, RationalPolicy::ArbitraryPrecision): return;
        case makeNodeSwitchCode(Tag::Zero, TypeIntNativePos, RationalPolicy::ConvertOnOverflow): return;
        case makeNodeSwitchCode(Tag::Zero, TypeIntNativePos, RationalPolicy::ConvertToFloat): return;
        case makeNodeSwitchCode(Tag::Zero, TypeRatBig, RationalPolicy::ArbitraryPrecision):  return;
        case makeNodeSwitchCode(Tag::Zero, TypeRatBig, RationalPolicy::ConvertOnOverflow):   return;
        case makeNodeSwitchCode(Tag::Zero, TypeRatBig, RationalPolicy::ConvertToFloat):      return;
        case makeNodeSwitchCode(Tag::Zero, TypeRatNativeNeg, RationalPolicy::ArbitraryPrecision): return;
        case makeNodeSwitchCode(Tag::Zero, TypeRatNativeNeg, RationalPolicy::ConvertOnOverflow): return;
        case makeNodeSwitchCode(Tag::Zero, TypeRatNativeNeg, RationalPolicy::ConvertToFloat): return;
        case makeNodeSwitchCode(Tag::Zero, TypeRatNativePos, RationalPolicy::ArbitraryPrecision): return;
        case makeNodeSwitchCode(Tag::Zero, TypeRatNativePos, RationalPolicy::ConvertOnOverflow): return;
        case makeNodeSwitchCode(Tag::Zero, TypeRatNativePos, RationalPolicy::ConvertToFloat): return;
        case makeNodeSwitchCode(Tag::Zero, TypeZero, RationalPolicy::ArbitraryPrecision):    return;
        case makeNodeSwitchCode(Tag::Zero, TypeZero, RationalPolicy::ConvertOnOverflow):     return;
        case makeNodeSwitchCode(Tag::Zero, TypeZero, RationalPolicy::ConvertToFloat):        return;
        default: ASSERT(false); return;
    }
}

KICAS_NOINLINE void RealValue::addFloatNode(const Node::Metadata& node) {
    const FloatingPoint d = nodeToFloat(node);
    if(tag == Tag::Float) s.fp += d;
    else if(tag == Tag::Zero){ s.fp = d; tag = Tag::Float; }
    else { s.fp = toFloatAndDestroy() + d; tag = Tag::Float; }
}

KICAS_NOINLINE void RealValue::mulFloatNode(const Node::Metadata& node) {
    if(node.type == Node::TypeZero){
        if(tag == Tag::Float && !std::isfinite(s.fp))
            s.fp = std::numeric_limits<FloatingPoint>::quiet_NaN();
        else{
            destroyBig();
            setZero();
        }
        return;
    }
    const FloatingPoint d = nodeToFloat(node);
    if(tag == Tag::Zero){
        if(!std::isfinite(d)){
            s.fp = std::numeric_limits<FloatingPoint>::quiet_NaN();
            tag = Tag::Float;
        }
        return;
    }
    s.fp = toFloatAndDestroy() * d;
    tag = Tag::Float;
}

KICAS_NOINLINE void RealValue::addToFloat(const RealValue& rhs) {
    const FloatingPoint r = rhs.toFloat();
    if(tag == Tag::Float) s.fp += r;
    else if(tag == Tag::Zero){ s.fp = r; tag = Tag::Float; }
    else { s.fp = toFloatAndDestroy() + r; tag = Tag::Float; }
}

KICAS_NOINLINE void RealValue::mulToFloat(const RealValue& rhs) {
    if(rhs.tag == Tag::Zero){
        if(tag == Tag::Float && !std::isfinite(s.fp))
            s.fp = std::numeric_limits<FloatingPoint>::quiet_NaN();
        else{
            destroyBig();
            setZero();
        }
        return;
    }
    const FloatingPoint r = rhs.toFloat();
    if(tag == Tag::Zero){
        if(!std::isfinite(r)){
            s.fp = std::numeric_limits<FloatingPoint>::quiet_NaN();
            tag = Tag::Float;
        }
        return;
    }
    s.fp = toFloatAndDestroy() * r;
    tag = Tag::Float;
}

// ---------------------------------------------------------------------------
// Canonicalisation into NodePool
// ---------------------------------------------------------------------------

const Node::Metadata& RealValue::memoise(Node::NodePool& pool, RationalPolicy policy) {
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
            if(policy == RationalPolicy::ConvertToFloat){
                reduce();
                if(tag == Tag::Int32Pos) return Integer::memoiseIntPositive(s.u32, pool);
                if(tag == Tag::Zero) return Integer::getStaticMemoisedPositive(0).metadata;
                return Float::memoiseFloat(toFloat(), pool);
            }
            return Rational::memoiseRationalPositive(NativeRational(s.r32.num, s.r32.den), pool);
        case Tag::Rat32Neg:
            if(policy == RationalPolicy::ConvertToFloat){
                reduce();
                if(tag == Tag::Int32Neg) return Integer::memoiseIntNegative(s.u32, pool);
                if(tag == Tag::Zero) return Integer::getStaticMemoisedPositive(0).metadata;
                return Float::memoiseFloat(toFloat(), pool);
            }
            return Rational::memoiseRationalNegative(NativeRational(s.r32.num, s.r32.den), pool);
        case Tag::Rat64Pos:
            if(policy == RationalPolicy::ConvertToFloat){
                reduce();
                if(tag == Tag::Int32Pos) return Integer::memoiseIntPositive(s.u32, pool);
                if(tag == Tag::Int64Pos) return Integer::memoiseIntPositive(s.u64, pool);
                if(tag == Tag::Zero) return Integer::getStaticMemoisedPositive(0).metadata;
                return Float::memoiseFloat(toFloat(), pool);
            }
            return Rational::memoiseRationalPositive(NativeRational(s.r64.num, s.r64.den), pool);
        case Tag::Rat64Neg:
            if(policy == RationalPolicy::ConvertToFloat){
                reduce();
                if(tag == Tag::Int32Neg) return Integer::memoiseIntNegative(s.u32, pool);
                if(tag == Tag::Int64Neg) return Integer::memoiseIntNegative(s.u64, pool);
                if(tag == Tag::Zero) return Integer::getStaticMemoisedPositive(0).metadata;
                return Float::memoiseFloat(toFloat(), pool);
            }
            return Rational::memoiseRationalNegative(NativeRational(s.r64.num, s.r64.den), pool);
        case Tag::BigInt: {
            const __mpz_struct owned = s.z;
            setZero();
            return Integer::memoiseIntWithOwnership(owned, pool);
        }
        case Tag::BigRat: {
            if(policy == RationalPolicy::ConvertToFloat){
                if(mpz_cmp_ui(&s.q._mp_den, 1) == 0){
                    __mpz_struct num = s.q._mp_num;
                    mpz_clear(&s.q._mp_den);
                    setZero();
                    return Integer::memoiseIntWithOwnership(num, pool);
                }
                const FloatingPoint fp_val = convertBigToFloatAndClear();
                setZero();
                return Float::memoiseFloat(fp_val, pool);
            }
            if(policy == RationalPolicy::ConvertOnOverflow){
                constexpr int WORDS_PER_64BITS = sizeof(uint64_t) / sizeof(mp_limb_t);
                const bool num_fits = (s.q._mp_num._mp_size <= WORDS_PER_64BITS &&
                                       s.q._mp_num._mp_size >= -WORDS_PER_64BITS);
                const bool den_fits = (s.q._mp_den._mp_size <= WORDS_PER_64BITS);
                if(mpz_cmp_ui(&s.q._mp_den, 1) == 0 || (num_fits && den_fits)){
                    const __mpq_struct owned = s.q;
                    setZero();
                    return Rational::memoiseRatWithOwnership(owned, pool);
                }
                const FloatingPoint fp_val = convertBigToFloatAndClear();
                setZero();
                return Float::memoiseFloat(fp_val, pool);
            }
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
