#include "ki_cas_exact_real.h"

#include "ki_cas_big_num_wrapper.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_rationals.h"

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
#elif defined(__GNUC__) || defined(__clang__)
#define KICAS_NOINLINE __attribute__((noinline))
#else
#define KICAS_NOINLINE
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

constexpr uint32_t tagPair(ExactReal::Tag a, ExactReal::Tag b) noexcept {
    return static_cast<uint32_t>(a) * 10U + static_cast<uint32_t>(b);
}

constexpr uint32_t nodePair(ExactReal::Tag a, Node::Type b) noexcept {
    static_assert(Node::TypeIntNativePos == Node::TypeZero + 1 &&
                  Node::TypeIntNativeNeg == Node::TypeZero + 2 &&
                  Node::TypeIntBig       == Node::TypeZero + 3 &&
                  Node::TypeRatNativePos == Node::TypeZero + 4 &&
                  Node::TypeRatNativeNeg == Node::TypeZero + 5 &&
                  Node::TypeRatBig       == Node::TypeZero + 6);
    return static_cast<uint32_t>(a) * 7U + (static_cast<uint32_t>(b) - static_cast<uint32_t>(Node::TypeZero));
}

}  // namespace

// ---------------------------------------------------------------------------
// Core setters & promotions
// ---------------------------------------------------------------------------

void ExactReal::setU128(uint64_t hi, uint64_t lo, bool negative) {
    ASSERT(tag != Tag::BigInt && tag != Tag::BigRat);
    if(hi == 0){
        setU64(lo, negative);
    }else{
        mpzInitSetSignedU128(&s.z, hi, lo, negative);
        tag = Tag::BigInt;
    }
}

KICAS_NOINLINE void ExactReal::setRatU128(uint64_t hi, uint64_t lo, uint64_t den, bool negative) {
    ASSERT(tag != Tag::BigInt && tag != Tag::BigRat);
    ASSERT(den >= 1);
    if(hi == 0ULL){
        setRatU64Unreduced(lo, den, negative);
        return;
    }
    mpzInitSetSignedU128(mpq_numref(&s.q), hi, lo, negative);
    mpz_init_set_u64(mpq_denref(&s.q), den);
    mpq_canonicalize(&s.q);
    tag = Tag::BigRat;
}

void ExactReal::setRatU64Unreduced(uint64_t num, uint64_t den, bool negative) NOEXCEPT_IN_RELEASE {
    ASSERT(tag != Tag::BigInt && tag != Tag::BigRat);
    ASSERT(den >= 1);
    if(num == 0){
        setZero();
    }else if(den == 1){
        setU64(num, negative);
    }else if(((num | den) >> 32) == 0ULL){
        s.r32 = Rat32Data{static_cast<uint32_t>(num), static_cast<uint32_t>(den)};
        tag = negative ? Tag::Rat32Neg : Tag::Rat32Pos;
    }else{
        s.r64 = Rat64Data{num, den};
        tag = negative ? Tag::Rat64Neg : Tag::Rat64Pos;
    }
}

void ExactReal::setRatU64(uint64_t num, uint64_t den, bool negative) NOEXCEPT_IN_RELEASE {
    ASSERT(tag != Tag::BigInt && tag != Tag::BigRat);
    ASSERT(den >= 1);
    if(num == 0){
        setZero();
        return;
    }
    if(den == 1){
        setU64(num, negative);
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
    setRatU64Unreduced(num, den, negative);
}

void ExactReal::reduce() NOEXCEPT_IN_RELEASE {
    if(tag == Tag::Rat32Pos || tag == Tag::Rat32Neg){
        const Rat32Data r = s.r32;
        setRatU64(r.num, r.den, isNativeNeg(tag));
    }else if(tag == Tag::Rat64Pos || tag == Tag::Rat64Neg){
        const Rat64Data r = s.r64;
        setRatU64(r.num, r.den, isNativeNeg(tag));
    }
}

void ExactReal::promoteToBigInt() {
    switch(tag){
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

void ExactReal::promoteToBigRat() {
    switch(tag){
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
    }
}

// ---------------------------------------------------------------------------
// Factories & unary ops
// ---------------------------------------------------------------------------

ExactReal ExactReal::fromRational(int64_t num, uint64_t den) {
    ASSERT(den >= 1);
    ExactReal r;
    if(num >= 0){
        r.setRatU64(static_cast<uint64_t>(num), den, false);
    }else{
        const uint64_t mag = static_cast<uint64_t>(-(num + 1)) + 1ULL;
        r.setRatU64(mag, den, true);
    }
    return r;
}

ExactReal ExactReal::fromNode(const Node::Metadata& node) {
    using namespace Node;
    ExactReal r;
    switch(node.type){
        case TypeZero:
            break;
        case TypeIntNativePos:
            r.setU64(NativeIntegerNode::downcast(node).payload, false);
            break;
        case TypeIntNativeNeg:
            r.setU64(NativeIntegerNode::downcast(node).payload, true);
            break;
        case TypeIntBig:
            mpz_init_set(&r.s.z, &BigIntegerNode::downcast(node).payload);
            r.tag = Tag::BigInt;
            break;
        case TypeRatNativePos: {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            r.setRatU64Unreduced(p.num, p.den, false);
            break;
        }
        case TypeRatNativeNeg: {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            r.setRatU64Unreduced(p.num, p.den, true);
            break;
        }
        case TypeRatBig:
            mpq_init(&r.s.q);
            mpq_set(&r.s.q, &BigRationalNode::downcast(node).payload);
            r.tag = Tag::BigRat;
            break;
        default:
            ASSERT(false);
            break;
    }
    return r;
}

void ExactReal::negate() noexcept {
    if(tag < Tag::BigInt){
        if(tag == Tag::Int32Pos && s.u32 == 0) return;
        tag = flipNativeSign(tag);
    }else if(tag == Tag::BigInt){
        mpz_neg_inplace(&s.z);
    }else{
        mpq_neg(&s.q, &s.q);
    }
}

void ExactReal::invert() {
    ASSERT(!isZero());
    switch(tag){
        case Tag::Int32Pos:
        case Tag::Int32Neg: {
            const uint32_t v = s.u32;
            if(v == 1) return;
            const bool neg = isNativeNeg(tag);
            s.r32 = Rat32Data{1U, v};
            tag = neg ? Tag::Rat32Neg : Tag::Rat32Pos;
            break;
        }
        case Tag::Int64Pos:
        case Tag::Int64Neg: {
            const uint64_t v = s.u64;
            const bool neg = isNativeNeg(tag);
            s.r64 = Rat64Data{1ULL, v};
            tag = neg ? Tag::Rat64Neg : Tag::Rat64Pos;
            break;
        }
        case Tag::Rat32Pos:
        case Tag::Rat32Neg: {
            const Rat32Data r = s.r32;
            const bool neg = isNativeNeg(tag);
            if(r.num == 1){ setU32(r.den, neg); }
            else { s.r32 = Rat32Data{r.den, r.num}; }
            break;
        }
        case Tag::Rat64Pos:
        case Tag::Rat64Neg: {
            const Rat64Data r = s.r64;
            const bool neg = isNativeNeg(tag);
            if(r.num == 1){ setU64(r.den, neg); }
            else { s.r64 = Rat64Data{r.den, r.num}; }
            break;
        }
        case Tag::BigInt: {
            promoteToBigRat();
            mpq_inv(&s.q, &s.q);
            break;
        }
        case Tag::BigRat:
            mpq_inv(&s.q, &s.q);
            break;
    }
}

// ---------------------------------------------------------------------------
// Cold noinline GMP helpers (keeps hot double-dispatch switches frame-free)
// ---------------------------------------------------------------------------

KICAS_NOINLINE void ExactReal::addU64ToBig(uint64_t mag, bool negative) {
    if(tag == Tag::BigInt){
        mpz_t tmp;
        mpzInitSetSignedU64(tmp, mag, negative);
        mpz_add(&s.z, &s.z, tmp);
        mpz_clear(tmp);
        return;
    }
    promoteToBigRat();
    mpq_t tmp;
    mpzInitSetSignedU64(mpq_numref(tmp), mag, negative);
    mpz_init_set_ui(mpq_denref(tmp), 1);
    mpq_add(&s.q, &s.q, tmp);
    mpq_clear(tmp);
}

KICAS_NOINLINE void ExactReal::addRatU64ToBig(uint64_t num, uint64_t den, bool negative) {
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
        if(num != 1ULL) mpq_canonicalize(&s.q);
        return;
    }
    promoteToBigRat();
    mpq_t tmp;
    mpqInitSetRatU64(tmp, num, den, negative);
    mpq_canonicalize(tmp);
    mpq_add(&s.q, &s.q, tmp);
    mpq_clear(tmp);
}

KICAS_NOINLINE void ExactReal::subBigIntFromRat(const __mpz_struct& rhs) {
    promoteToBigRat();
    mpq_t tmp;
    mpz_init_set(mpq_numref(tmp), &rhs);
    mpz_init_set_ui(mpq_denref(tmp), 1);
    mpq_sub(&s.q, &s.q, tmp);
    mpq_clear(tmp);
}

KICAS_NOINLINE void ExactReal::mulU64ToBig(uint64_t mag, bool negative) {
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

KICAS_NOINLINE void ExactReal::mulRatU64ToBig(uint64_t num, uint64_t den, bool negative) {
    if(isZero()) return;
    promoteToBigRat();
    mpq_t tmp;
    mpqInitSetRatU64(tmp, num, den, negative);
    mpq_canonicalize(tmp);
    mpq_mul(&s.q, &s.q, tmp);
    mpq_clear(tmp);
}

// ---------------------------------------------------------------------------
// Addition helpers
// ---------------------------------------------------------------------------

void ExactReal::addU64(uint64_t mag, bool negative) {
    if(mag == 0) return;

    switch(tag){
        case Tag::Int32Pos:
        case Tag::Int32Neg: {
            const uint64_t a = s.u32;
            const bool a_neg = isNativeNeg(tag);
            if(a_neg == negative){
                const uint64_t sum = a + mag;
                if(sum >= a) [[likely]] setU64(sum, a_neg);
                else setU128(1ULL, sum, a_neg);
            }else if(a >= mag){
                setU64(a - mag, a_neg);
            }else{
                setU64(mag - a, negative);
            }
            return;
        }
        case Tag::Int64Pos:
        case Tag::Int64Neg: {
            const uint64_t a = s.u64;
            const bool a_neg = isNativeNeg(tag);
            if(a_neg == negative){
                const uint64_t sum = a + mag;
                if(sum >= a) [[likely]] s.u64 = sum;
                else setU128(1ULL, sum, a_neg);
            }else if(a >= mag){
                setU64(a - mag, a_neg);
            }else{
                setU64(mag - a, negative);
            }
            return;
        }
        case Tag::Rat32Pos:
        case Tag::Rat32Neg: {
            const Rat32Data r = s.r32;
            const bool a_neg = isNativeNeg(tag);
            if(mag <= UINT32_MAX){
                const uint64_t p = mag * static_cast<uint64_t>(r.den);
                if(a_neg == negative){
                    const uint64_t n = static_cast<uint64_t>(r.num) + p;
                    if(n >= p) [[likely]] {
                        if(n <= UINT32_MAX) [[likely]] s.r32.num = static_cast<uint32_t>(n);
                        else setRatU64(n, r.den, a_neg);
                    }else{
                        setRatU128(1ULL, n, r.den, a_neg);
                    }
                    return;
                }else if(r.num > p){
                    s.r32.num = static_cast<uint32_t>(r.num - p);
                    return;
                }else if(r.num < p){
                    const uint64_t d = p - r.num;
                    if(d <= UINT32_MAX) [[likely]] {
                        s.r32.num = static_cast<uint32_t>(d);
                        tag = negative ? Tag::Rat32Neg : Tag::Rat32Pos;
                    }else{
                        setRatU64(d, r.den, negative);
                    }
                    return;
                }else{
                    setZero();
                    return;
                }
            }
            s.r64 = Rat64Data{r.num, r.den};
            tag = a_neg ? Tag::Rat64Neg : Tag::Rat64Pos;
            [[fallthrough]];
        }
        case Tag::Rat64Pos:
        case Tag::Rat64Neg: {
            const Rat64Data r = s.r64;
            const bool a_neg = isNativeNeg(tag);
            const U128 p = mulU64(mag, r.den);
            if(a_neg == negative){
                const uint64_t lo = p.lo + r.num;
                const uint64_t hi = p.hi + (lo < p.lo ? 1ULL : 0ULL);
                if(hi == 0ULL) [[likely]] { s.r64.num = lo; return; }
                setRatU128(hi, lo, r.den, a_neg);
                return;
            }
            if(p.hi == 0ULL) [[likely]] {
                if(r.num > p.lo){ s.r64.num = r.num - p.lo; }
                else if(r.num < p.lo){ s.r64.num = p.lo - r.num; tag = negative ? Tag::Rat64Neg : Tag::Rat64Pos; }
                else { setZero(); }
                return;
            }
            const uint64_t hi = p.hi - (p.lo < r.num ? 1ULL : 0ULL);
            const uint64_t lo = p.lo - r.num;
            if(hi == 0ULL){ s.r64.num = lo; tag = negative ? Tag::Rat64Neg : Tag::Rat64Pos; return; }
            setRatU128(hi, lo, r.den, negative);
            return;
        }
        case Tag::BigInt:
        case Tag::BigRat:
            addU64ToBig(mag, negative);
            return;
    }
}

void ExactReal::addRat32(uint32_t num, uint32_t den, bool negative) {
    ASSERT(num >= 1 && den >= 1);
    if(tag == Tag::Int32Pos || tag == Tag::Int32Neg){
        const uint32_t a = s.u32;
        if(a == 0){
            s.r32 = Rat32Data{num, den};
            tag = negative ? Tag::Rat32Neg : Tag::Rat32Pos;
            return;
        }
        const bool a_neg = isNativeNeg(tag);
        const uint64_t p = static_cast<uint64_t>(a) * static_cast<uint64_t>(den);
        if(a_neg == negative){
            const uint64_t n = p + num;
            if(n >= p) [[likely]] {
                if(n <= UINT32_MAX) [[likely]] {
                    s.r32 = Rat32Data{static_cast<uint32_t>(n), den};
                    tag = a_neg ? Tag::Rat32Neg : Tag::Rat32Pos;
                }else{
                    setRatU64(n, den, a_neg);
                }
                return;
            }
            setRatU128(1ULL, n, den, a_neg);
            return;
        }
        if(p > num){
            const uint64_t d = p - num;
            if(d <= UINT32_MAX) [[likely]] {
                s.r32 = Rat32Data{static_cast<uint32_t>(d), den};
                tag = a_neg ? Tag::Rat32Neg : Tag::Rat32Pos;
            }else{
                setRatU64(d, den, a_neg);
            }
        }else if(p < num){
            s.r32 = Rat32Data{static_cast<uint32_t>(num - p), den};
            tag = negative ? Tag::Rat32Neg : Tag::Rat32Pos;
        }else{
            setZero();
        }
        return;
    }
    if(tag == Tag::Rat32Pos || tag == Tag::Rat32Neg){
        const Rat32Data a = s.r32;
        const bool a_neg = isNativeNeg(tag);
        if(a.den == den){
            if(a_neg == negative){
                const uint64_t sum = static_cast<uint64_t>(a.num) + num;
                if(sum <= UINT32_MAX) [[likely]] { s.r32.num = static_cast<uint32_t>(sum); return; }
                setRatU64(sum, den, a_neg);
                return;
            }
            if(a.num > num){ s.r32.num = a.num - num; }
            else if(a.num < num){ s.r32.num = num - a.num; tag = negative ? Tag::Rat32Neg : Tag::Rat32Pos; }
            else { setZero(); }
            return;
        }
        const uint64_t p1 = static_cast<uint64_t>(a.num) * static_cast<uint64_t>(den);
        const uint64_t p2 = static_cast<uint64_t>(num) * static_cast<uint64_t>(a.den);
        const uint64_t d = static_cast<uint64_t>(a.den) * static_cast<uint64_t>(den);
        if(a_neg == negative){
            const uint64_t n = p1 + p2;
            if(n >= p1) [[likely]] {
                if(((n | d) >> 32) == 0ULL) [[likely]] {
                    s.r32 = Rat32Data{static_cast<uint32_t>(n), static_cast<uint32_t>(d)};
                    return;
                }
                setRatU64(n, d, a_neg);
                return;
            }
            setRatU128(1ULL, n, d, a_neg);
            return;
        }
        if(p1 == p2){ setZero(); return; }
        const bool res_neg = (p1 > p2) ? a_neg : negative;
        const uint64_t n = (p1 > p2) ? (p1 - p2) : (p2 - p1);
        if(((n | d) >> 32) == 0ULL) [[likely]] {
            s.r32 = Rat32Data{static_cast<uint32_t>(n), static_cast<uint32_t>(d)};
            tag = res_neg ? Tag::Rat32Neg : Tag::Rat32Pos;
            return;
        }
        setRatU64(n, d, res_neg);
        return;
    }
    addRat64(num, den, negative);
}

void ExactReal::addRat64(uint64_t num, uint64_t den, bool negative) {
    ASSERT(num >= 1 && den >= 1);
    switch(tag){
        case Tag::Int32Pos:
        case Tag::Int32Neg: {
            const uint64_t a = s.u32;
            if(a == 0){ setRatU64Unreduced(num, den, negative); return; }
            const bool a_neg = isNativeNeg(tag);
            const U128 p = mulU64(a, den);
            if(a_neg == negative){
                const uint64_t lo = p.lo + num;
                const uint64_t hi = p.hi + (lo < p.lo ? 1ULL : 0ULL);
                if(hi == 0ULL) [[likely]] setRatU64Unreduced(lo, den, a_neg);
                else setRatU128(hi, lo, den, a_neg);
                return;
            }
            if(p.hi == 0ULL) [[likely]] {
                if(p.lo > num) setRatU64Unreduced(p.lo - num, den, a_neg);
                else if(p.lo < num) setRatU64Unreduced(num - p.lo, den, negative);
                else setZero();
                return;
            }
            const uint64_t hi = p.hi - (p.lo < num ? 1ULL : 0ULL);
            const uint64_t lo = p.lo - num;
            if(hi == 0ULL) setRatU64Unreduced(lo, den, a_neg);
            else setRatU128(hi, lo, den, a_neg);
            return;
        }
        case Tag::Int64Pos:
        case Tag::Int64Neg: {
            const uint64_t a = s.u64;
            const bool a_neg = isNativeNeg(tag);
            const U128 p = mulU64(a, den);
            if(a_neg == negative){
                const uint64_t lo = p.lo + num;
                const uint64_t hi = p.hi + (lo < p.lo ? 1ULL : 0ULL);
                if(hi == 0ULL) [[likely]] setRatU64Unreduced(lo, den, a_neg);
                else setRatU128(hi, lo, den, a_neg);
                return;
            }
            if(p.hi == 0ULL) [[likely]] {
                if(p.lo > num) setRatU64Unreduced(p.lo - num, den, a_neg);
                else if(p.lo < num) setRatU64Unreduced(num - p.lo, den, negative);
                else setZero();
                return;
            }
            const uint64_t hi = p.hi - (p.lo < num ? 1ULL : 0ULL);
            const uint64_t lo = p.lo - num;
            if(hi == 0ULL) setRatU64Unreduced(lo, den, a_neg);
            else setRatU128(hi, lo, den, a_neg);
            return;
        }
        case Tag::Rat32Pos:
        case Tag::Rat32Neg:
            s.r64 = Rat64Data{s.r32.num, s.r32.den};
            tag = isNativeNeg(tag) ? Tag::Rat64Neg : Tag::Rat64Pos;
            [[fallthrough]];
        case Tag::Rat64Pos:
        case Tag::Rat64Neg: {
            const Rat64Data a = s.r64;
            const bool a_neg = isNativeNeg(tag);
            if(a.den == den){
                if(a_neg == negative){
                    const uint64_t sum = a.num + num;
                    if(sum >= a.num) [[likely]] { s.r64.num = sum; return; }
                    setRatU128(1ULL, sum, den, a_neg);
                    return;
                }
                if(a.num > num){ s.r64.num = a.num - num; }
                else if(a.num < num){ s.r64.num = num - a.num; tag = negative ? Tag::Rat64Neg : Tag::Rat64Pos; }
                else { setZero(); }
                return;
            }

            // Fast unreduced path: zero GCD if products fit in 64-bit.
            const U128 new_den_128 = mulU64(a.den, den);
            if(new_den_128.hi == 0ULL){
                if(a_neg == negative){
                    const U64Checked res = tryAddProductsU64(a.num, den, num, a.den);
                    if(res.ok){ setRatU64Unreduced(res.val, new_den_128.lo, a_neg); return; }
                }else{
                    const U64SignedChecked res = trySubProductsU64(a.num, den, num, a.den, a_neg);
                    if(res.ok){ setRatU64Unreduced(res.val, new_den_128.lo, res.neg); return; }
                }
            }

            // Overflow: reduce `a` first, then reduce by `gcd(a.den, den)` before promoting to BigRat.
            reduce();
            if(tag != Tag::Rat64Pos && tag != Tag::Rat64Neg){
                addRat64(num, den, negative);
                return;
            }
            const Rat64Data ra = s.r64;
            const uint64_t g = std::gcd(ra.den, den);
            const uint64_t a_den_g = ra.den / g;
            const uint64_t b_den_g = den / g;
            uint64_t new_num = 0;
            bool res_neg = a_neg;
            bool ok = false;
            if(a_neg == negative){
                const U64Checked res = tryAddProductsU64(ra.num, b_den_g, num, a_den_g);
                new_num = res.val;
                ok = res.ok;
            }else{
                const U64SignedChecked res = trySubProductsU64(ra.num, b_den_g, num, a_den_g, a_neg);
                new_num = res.val;
                res_neg = res.neg;
                ok = res.ok;
            }
            if(ok){
                if(new_num == 0){ setZero(); return; }
                const uint64_t g2 = std::gcd(new_num, g);
                if(g2 != 1) new_num /= g2;
                const uint64_t den_div_g2 = (g2 == 1) ? den : (den / g2);
                const U128 red_den = mulU64(a_den_g, den_div_g2);
                if(red_den.hi == 0ULL){
                    setRatU64Unreduced(new_num, red_den.lo, res_neg);
                    return;
                }
            }
            addRatU64ToBig(num, den, negative);
            return;
        }
        case Tag::BigInt:
        case Tag::BigRat:
            addRatU64ToBig(num, den, negative);
            return;
    }
}

void ExactReal::addBigInt(const __mpz_struct& rhs) {
    if(tag == Tag::Int32Pos || tag == Tag::Int32Neg ||
       tag == Tag::Int64Pos || tag == Tag::Int64Neg || tag == Tag::BigInt){
        promoteToBigInt();
        mpz_add(&s.z, &s.z, &rhs);
        return;
    }
    promoteToBigRat();
    mpq_t tmp;
    mpz_init_set(mpq_numref(tmp), &rhs);
    mpz_init_set_ui(mpq_denref(tmp), 1);
    mpq_add(&s.q, &s.q, tmp);
    mpq_clear(tmp);
}

void ExactReal::addBigRat(const __mpq_struct& rhs) {
    promoteToBigRat();
    mpq_add(&s.q, &s.q, &rhs);
}

// ---------------------------------------------------------------------------
// ExactReal::add / ExactReal::sub (10 x 10 single-switch double dispatch)
// ---------------------------------------------------------------------------

void ExactReal::add(const ExactReal& rhs) {
    switch(tagPair(tag, rhs.tag)){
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
            if(s.u32 >= rhs.s.u32) s.u32 -= rhs.s.u32;
            else { s.u32 = rhs.s.u32 - s.u32; tag = Tag::Int32Neg; }
            return;
        case tagPair(Tag::Int32Neg, Tag::Int32Pos):
            if(s.u32 > rhs.s.u32) s.u32 -= rhs.s.u32;
            else { s.u32 = rhs.s.u32 - s.u32; tag = Tag::Int32Pos; }
            return;

        // ---- Int64 + Int64 / Int32 ----
        case tagPair(Tag::Int64Pos, Tag::Int64Pos): {
            const uint64_t sum = s.u64 + rhs.s.u64;
            if(sum >= s.u64) [[likely]] s.u64 = sum;
            else setU128(1ULL, sum, false);
            return;
        }
        case tagPair(Tag::Int64Neg, Tag::Int64Neg): {
            const uint64_t sum = s.u64 + rhs.s.u64;
            if(sum >= s.u64) [[likely]] s.u64 = sum;
            else setU128(1ULL, sum, true);
            return;
        }
        case tagPair(Tag::Int64Pos, Tag::Int64Neg):
            if(s.u64 >= rhs.s.u64) setU64(s.u64 - rhs.s.u64, false);
            else setU64(rhs.s.u64 - s.u64, true);
            return;
        case tagPair(Tag::Int64Neg, Tag::Int64Pos):
            if(s.u64 >= rhs.s.u64) setU64(s.u64 - rhs.s.u64, true);
            else setU64(rhs.s.u64 - s.u64, false);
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
            addU64(rhs.s.u32, false);
            return;
        case tagPair(Tag::Int64Pos, Tag::Int32Neg):
        case tagPair(Tag::Int64Neg, Tag::Int32Neg):
        case tagPair(Tag::Rat32Pos, Tag::Int32Neg):
        case tagPair(Tag::Rat32Neg, Tag::Int32Neg):
        case tagPair(Tag::Rat64Pos, Tag::Int32Neg):
        case tagPair(Tag::Rat64Neg, Tag::Int32Neg):
        case tagPair(Tag::BigInt,   Tag::Int32Neg):
        case tagPair(Tag::BigRat,   Tag::Int32Neg):
            addU64(rhs.s.u32, true);
            return;
        case tagPair(Tag::Int32Pos, Tag::Int64Pos):
        case tagPair(Tag::Int32Neg, Tag::Int64Pos):
        case tagPair(Tag::Rat32Pos, Tag::Int64Pos):
        case tagPair(Tag::Rat32Neg, Tag::Int64Pos):
        case tagPair(Tag::Rat64Pos, Tag::Int64Pos):
        case tagPair(Tag::Rat64Neg, Tag::Int64Pos):
        case tagPair(Tag::BigInt,   Tag::Int64Pos):
        case tagPair(Tag::BigRat,   Tag::Int64Pos):
            addU64(rhs.s.u64, false);
            return;
        case tagPair(Tag::Int32Pos, Tag::Int64Neg):
        case tagPair(Tag::Int32Neg, Tag::Int64Neg):
        case tagPair(Tag::Rat32Pos, Tag::Int64Neg):
        case tagPair(Tag::Rat32Neg, Tag::Int64Neg):
        case tagPair(Tag::Rat64Pos, Tag::Int64Neg):
        case tagPair(Tag::Rat64Neg, Tag::Int64Neg):
        case tagPair(Tag::BigInt,   Tag::Int64Neg):
        case tagPair(Tag::BigRat,   Tag::Int64Neg):
            addU64(rhs.s.u64, true);
            return;

        // ---- Rat32 rhs ----
        case tagPair(Tag::Int32Pos, Tag::Rat32Pos):
        case tagPair(Tag::Int32Neg, Tag::Rat32Pos):
        case tagPair(Tag::Rat32Pos, Tag::Rat32Pos):
        case tagPair(Tag::Rat32Neg, Tag::Rat32Pos):
            addRat32(rhs.s.r32.num, rhs.s.r32.den, false);
            return;
        case tagPair(Tag::Int32Pos, Tag::Rat32Neg):
        case tagPair(Tag::Int32Neg, Tag::Rat32Neg):
        case tagPair(Tag::Rat32Pos, Tag::Rat32Neg):
        case tagPair(Tag::Rat32Neg, Tag::Rat32Neg):
            addRat32(rhs.s.r32.num, rhs.s.r32.den, true);
            return;
        case tagPair(Tag::Int64Pos, Tag::Rat32Pos):
        case tagPair(Tag::Int64Neg, Tag::Rat32Pos):
        case tagPair(Tag::Rat64Pos, Tag::Rat32Pos):
        case tagPair(Tag::Rat64Neg, Tag::Rat32Pos):
        case tagPair(Tag::BigInt,   Tag::Rat32Pos):
        case tagPair(Tag::BigRat,   Tag::Rat32Pos):
            addRat64(rhs.s.r32.num, rhs.s.r32.den, false);
            return;
        case tagPair(Tag::Int64Pos, Tag::Rat32Neg):
        case tagPair(Tag::Int64Neg, Tag::Rat32Neg):
        case tagPair(Tag::Rat64Pos, Tag::Rat32Neg):
        case tagPair(Tag::Rat64Neg, Tag::Rat32Neg):
        case tagPair(Tag::BigInt,   Tag::Rat32Neg):
        case tagPair(Tag::BigRat,   Tag::Rat32Neg):
            addRat64(rhs.s.r32.num, rhs.s.r32.den, true);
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
            addRat64(rhs.s.r64.num, rhs.s.r64.den, false);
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
            addRat64(rhs.s.r64.num, rhs.s.r64.den, true);
            return;

        // ---- BigInt / BigRat rhs ----
        case tagPair(Tag::Int32Pos, Tag::BigInt):
        case tagPair(Tag::Int32Neg, Tag::BigInt):
        case tagPair(Tag::Int64Pos, Tag::BigInt):
        case tagPair(Tag::Int64Neg, Tag::BigInt):
        case tagPair(Tag::BigInt,   Tag::BigInt):
            promoteToBigInt();
            mpz_add(&s.z, &s.z, &rhs.s.z);
            return;
        case tagPair(Tag::Rat32Pos, Tag::BigInt):
        case tagPair(Tag::Rat32Neg, Tag::BigInt):
        case tagPair(Tag::Rat64Pos, Tag::BigInt):
        case tagPair(Tag::Rat64Neg, Tag::BigInt):
        case tagPair(Tag::BigRat,   Tag::BigInt):
            addBigInt(rhs.s.z);
            return;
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
            return;
        default:
            ASSERT(false);
            return;
    }
}

void ExactReal::sub(const ExactReal& rhs) {
    if(rhs.tag < Tag::BigInt){
        switch(rhs.tag){
            case Tag::Int32Pos: addU64(rhs.s.u32, true); return;
            case Tag::Int32Neg: addU64(rhs.s.u32, false); return;
            case Tag::Rat32Pos: addRat32(rhs.s.r32.num, rhs.s.r32.den, true); return;
            case Tag::Rat32Neg: addRat32(rhs.s.r32.num, rhs.s.r32.den, false); return;
            case Tag::Int64Pos: addU64(rhs.s.u64, true); return;
            case Tag::Int64Neg: addU64(rhs.s.u64, false); return;
            case Tag::Rat64Pos: addRat64(rhs.s.r64.num, rhs.s.r64.den, true); return;
            case Tag::Rat64Neg: addRat64(rhs.s.r64.num, rhs.s.r64.den, false); return;
            default: break;
        }
    }
    if(rhs.tag == Tag::BigInt){
        if(tag == Tag::Int32Pos || tag == Tag::Int32Neg ||
           tag == Tag::Int64Pos || tag == Tag::Int64Neg || tag == Tag::BigInt){
            promoteToBigInt();
            mpz_sub(&s.z, &s.z, &rhs.s.z);
        }else{
            subBigIntFromRat(rhs.s.z);
        }
        return;
    }
    promoteToBigRat();
    mpq_sub(&s.q, &s.q, &rhs.s.q);
}

// ---------------------------------------------------------------------------
// Multiplication
// ---------------------------------------------------------------------------

void ExactReal::mulU64Mag(uint64_t mag, bool negative) {
    if(mag == 0){
        destroyBig();
        setZero();
        return;
    }
    if(mag == 1){
        if(negative) negate();
        return;
    }

    switch(tag){
        case Tag::Int32Pos:
        case Tag::Int32Neg: {
            const uint64_t a = s.u32;
            if(a == 0) return;
            const bool res_neg = isNativeNeg(tag) != negative;
            if(mag <= UINT32_MAX){
                setU64(a * mag, res_neg);
                return;
            }
            const U128 p = mulU64(a, mag);
            setU128(p.hi, p.lo, res_neg);
            return;
        }
        case Tag::Int64Pos:
        case Tag::Int64Neg: {
            const bool res_neg = isNativeNeg(tag) != negative;
            const U128 p = mulU64(s.u64, mag);
            setU128(p.hi, p.lo, res_neg);
            return;
        }
        case Tag::Rat32Pos:
        case Tag::Rat32Neg: {
            const Rat32Data r = s.r32;
            const bool res_neg = isNativeNeg(tag) != negative;
            if(mag <= UINT32_MAX){
                const uint64_t new_num = static_cast<uint64_t>(r.num) * mag;
                if(new_num <= UINT32_MAX) [[likely]] {
                    s.r32.num = static_cast<uint32_t>(new_num);
                    tag = res_neg ? Tag::Rat32Neg : Tag::Rat32Pos;
                }else{
                    setRatU64(new_num, r.den, res_neg);
                }
                return;
            }
            s.r64 = Rat64Data{r.num, r.den};
            tag = isNativeNeg(tag) ? Tag::Rat64Neg : Tag::Rat64Pos;
            [[fallthrough]];
        }
        case Tag::Rat64Pos:
        case Tag::Rat64Neg: {
            const Rat64Data r = s.r64;
            const bool res_neg = isNativeNeg(tag) != negative;
            const U128 p = mulU64(r.num, mag);
            if(p.hi == 0ULL) [[likely]] {
                s.r64.num = p.lo;
                tag = res_neg ? Tag::Rat64Neg : Tag::Rat64Pos;
                return;
            }
            const uint64_t g = std::gcd(mag, r.den);
            const uint64_t new_den = r.den / g;
            const U128 p_red = mulU64(r.num, mag / g);
            if(p_red.hi == 0ULL){
                setRatU64Unreduced(p_red.lo, new_den, res_neg);
                return;
            }
            mulU64ToBig(mag, negative);
            return;
        }
        case Tag::BigInt:
        case Tag::BigRat:
            mulU64ToBig(mag, negative);
            return;
    }
}

void ExactReal::mulRat32(uint32_t num, uint32_t den, bool negative) {
    ASSERT(num >= 1 && den >= 1);
    if(tag == Tag::Int32Pos || tag == Tag::Int32Neg){
        const uint32_t v = s.u32;
        if(v == 0) return;
        const bool res_neg = isNativeNeg(tag) != negative;
        const uint64_t new_num = static_cast<uint64_t>(v) * static_cast<uint64_t>(num);
        if(new_num <= UINT32_MAX) [[likely]] {
            s.r32 = Rat32Data{static_cast<uint32_t>(new_num), den};
            tag = res_neg ? Tag::Rat32Neg : Tag::Rat32Pos;
        }else{
            setRatU64(new_num, den, res_neg);
        }
        return;
    }
    if(tag == Tag::Rat32Pos || tag == Tag::Rat32Neg){
        const Rat32Data a = s.r32;
        const bool res_neg = isNativeNeg(tag) != negative;
        const uint64_t new_num = static_cast<uint64_t>(a.num) * static_cast<uint64_t>(num);
        const uint64_t new_den = static_cast<uint64_t>(a.den) * static_cast<uint64_t>(den);
        if(((new_num | new_den) >> 32) == 0ULL) [[likely]] {
            s.r32 = Rat32Data{static_cast<uint32_t>(new_num), static_cast<uint32_t>(new_den)};
            tag = res_neg ? Tag::Rat32Neg : Tag::Rat32Pos;
            return;
        }
        setRatU64(new_num, new_den, res_neg);
        return;
    }
    mulRat64(num, den, negative);
}

void ExactReal::mulRat64(uint64_t num, uint64_t den, bool negative) {
    ASSERT(num >= 1 && den >= 1);
    switch(tag){
        case Tag::Int32Pos:
        case Tag::Int32Neg: {
            const uint64_t a = s.u32;
            if(a == 0) return;
            const bool res_neg = isNativeNeg(tag) != negative;
            const U128 p = mulU64(a, num);
            if(p.hi == 0ULL) [[likely]] {
                setRatU64Unreduced(p.lo, den, res_neg);
                return;
            }
            const uint64_t g = std::gcd(a, den);
            const U128 p_red = mulU64(a / g, num);
            if(p_red.hi == 0ULL){
                setRatU64Unreduced(p_red.lo, den / g, res_neg);
                return;
            }
            mulRatU64ToBig(num, den, negative);
            return;
        }
        case Tag::Int64Pos:
        case Tag::Int64Neg: {
            const uint64_t a = s.u64;
            const bool res_neg = isNativeNeg(tag) != negative;
            const U128 p = mulU64(a, num);
            if(p.hi == 0ULL) [[likely]] {
                setRatU64Unreduced(p.lo, den, res_neg);
                return;
            }
            const uint64_t g = std::gcd(a, den);
            const U128 p_red = mulU64(a / g, num);
            if(p_red.hi == 0ULL){
                setRatU64Unreduced(p_red.lo, den / g, res_neg);
                return;
            }
            mulRatU64ToBig(num, den, negative);
            return;
        }
        case Tag::Rat32Pos:
        case Tag::Rat32Neg:
            s.r64 = Rat64Data{s.r32.num, s.r32.den};
            tag = isNativeNeg(tag) ? Tag::Rat64Neg : Tag::Rat64Pos;
            [[fallthrough]];
        case Tag::Rat64Pos:
        case Tag::Rat64Neg: {
            const Rat64Data a = s.r64;
            const bool res_neg = isNativeNeg(tag) != negative;
            const U128 raw_den = mulU64(a.den, den);
            const U128 raw_num = mulU64(a.num, num);
            if((raw_den.hi | raw_num.hi) == 0ULL) [[likely]] {
                setRatU64Unreduced(raw_num.lo, raw_den.lo, res_neg);
                return;
            }
            reduce();
            if(tag != Tag::Rat64Pos && tag != Tag::Rat64Neg){
                mulRat64(num, den, negative);
                return;
            }
            const Rat64Data ra = s.r64;
            const uint64_t g1 = std::gcd(ra.num, den);
            const uint64_t g2 = std::gcd(num, ra.den);
            const U128 new_den = mulU64(ra.den / g2, den / g1);
            const U128 new_num = mulU64(ra.num / g1, num / g2);
            if((new_den.hi | new_num.hi) == 0ULL){
                setRatU64Unreduced(new_num.lo, new_den.lo, res_neg);
                return;
            }
            mulRatU64ToBig(num, den, negative);
            return;
        }
        case Tag::BigInt:
        case Tag::BigRat:
            mulRatU64ToBig(num, den, negative);
            return;
    }
}

void ExactReal::mulBigInt(const __mpz_struct& rhs) {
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

void ExactReal::mulBigRat(const __mpq_struct& rhs) {
    if(isZero()) return;
    if(mpq_sgn(&rhs) == 0){
        destroyBig();
        setZero();
        return;
    }
    promoteToBigRat();
    mpq_mul(&s.q, &s.q, &rhs);
}

void ExactReal::mul(const ExactReal& rhs) {
    switch(tagPair(tag, rhs.tag)){
        case tagPair(Tag::Int32Pos, Tag::Int32Pos):
            setU64(static_cast<uint64_t>(s.u32) * rhs.s.u32, false);
            return;
        case tagPair(Tag::Int32Neg, Tag::Int32Neg):
            setU64(static_cast<uint64_t>(s.u32) * rhs.s.u32, false);
            return;
        case tagPair(Tag::Int32Pos, Tag::Int32Neg):
        case tagPair(Tag::Int32Neg, Tag::Int32Pos):
            setU64(static_cast<uint64_t>(s.u32) * rhs.s.u32, true);
            return;
        case tagPair(Tag::Int64Pos, Tag::Int64Pos):
        case tagPair(Tag::Int64Neg, Tag::Int64Neg): {
            const U128 p = mulU64(s.u64, rhs.s.u64);
            setU128(p.hi, p.lo, false);
            return;
        }
        case tagPair(Tag::Int64Pos, Tag::Int64Neg):
        case tagPair(Tag::Int64Neg, Tag::Int64Pos): {
            const U128 p = mulU64(s.u64, rhs.s.u64);
            setU128(p.hi, p.lo, true);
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
                setRatU64(n, d, false);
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
                setRatU64(n, d, true);
            }
            return;
        }
        default:
            break;
    }

    switch(rhs.tag){
        case Tag::Int32Pos: mulU64Mag(rhs.s.u32, false); break;
        case Tag::Int32Neg: mulU64Mag(rhs.s.u32, true); break;
        case Tag::Rat32Pos: mulRat32(rhs.s.r32.num, rhs.s.r32.den, false); break;
        case Tag::Rat32Neg: mulRat32(rhs.s.r32.num, rhs.s.r32.den, true); break;
        case Tag::Int64Pos: mulU64Mag(rhs.s.u64, false); break;
        case Tag::Int64Neg: mulU64Mag(rhs.s.u64, true); break;
        case Tag::Rat64Pos: mulRat64(rhs.s.r64.num, rhs.s.r64.den, false); break;
        case Tag::Rat64Neg: mulRat64(rhs.s.r64.num, rhs.s.r64.den, true); break;
        case Tag::BigInt:   mulBigInt(rhs.s.z); break;
        case Tag::BigRat:   mulBigRat(rhs.s.q); break;
    }
}

void ExactReal::div(const ExactReal& rhs) {
    ASSERT(!rhs.isZero());
    if(isZero()) return;
    switch(rhs.tag){
        case Tag::Int32Pos:
            if(rhs.s.u32 != 1) mulRat32(1U, rhs.s.u32, false);
            break;
        case Tag::Int32Neg:
            if(rhs.s.u32 == 1) negate();
            else mulRat32(1U, rhs.s.u32, true);
            break;
        case Tag::Int64Pos:
            mulRat64(1ULL, rhs.s.u64, false);
            break;
        case Tag::Int64Neg:
            mulRat64(1ULL, rhs.s.u64, true);
            break;
        case Tag::Rat32Pos:
            if(rhs.s.r32.num == 1) mulU64Mag(rhs.s.r32.den, false);
            else mulRat32(rhs.s.r32.den, rhs.s.r32.num, false);
            break;
        case Tag::Rat32Neg:
            if(rhs.s.r32.num == 1) mulU64Mag(rhs.s.r32.den, true);
            else mulRat32(rhs.s.r32.den, rhs.s.r32.num, true);
            break;
        case Tag::Rat64Pos:
            if(rhs.s.r64.num == 1) mulU64Mag(rhs.s.r64.den, false);
            else mulRat64(rhs.s.r64.den, rhs.s.r64.num, false);
            break;
        case Tag::Rat64Neg:
            if(rhs.s.r64.num == 1) mulU64Mag(rhs.s.r64.den, true);
            else mulRat64(rhs.s.r64.den, rhs.s.r64.num, true);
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
// Direct Node Folding (10 x 7 single-switch dense double dispatch, zero mpq_t frames)
// ---------------------------------------------------------------------------

void ExactReal::addNodeSlow(const Node::Metadata& node) {
    using namespace Node;
    ASSERT(static_cast<uint32_t>(node.type) - static_cast<uint32_t>(TypeZero) <= 6U);

    switch(nodePair(tag, node.type)){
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
            return;

        // ---- Int64 + IntNative (same sign / opposite sign) ----
        case nodePair(Tag::Int64Pos, TypeIntNativePos): {
            const uint64_t mag = NativeIntegerNode::downcast(node).payload;
            const uint64_t sum = s.u64 + mag;
            if(sum >= s.u64) [[likely]] s.u64 = sum;
            else setU128(1ULL, sum, false);
            return;
        }
        case nodePair(Tag::Int64Neg, TypeIntNativeNeg): {
            const uint64_t mag = NativeIntegerNode::downcast(node).payload;
            const uint64_t sum = s.u64 + mag;
            if(sum >= s.u64) [[likely]] s.u64 = sum;
            else setU128(1ULL, sum, true);
            return;
        }
        case nodePair(Tag::Int64Pos, TypeIntNativeNeg): {
            const uint64_t mag = NativeIntegerNode::downcast(node).payload;
            if(s.u64 >= mag) setU64(s.u64 - mag, false);
            else setU64(mag - s.u64, true);
            return;
        }
        case nodePair(Tag::Int64Neg, TypeIntNativePos): {
            const uint64_t mag = NativeIntegerNode::downcast(node).payload;
            if(s.u64 >= mag) setU64(s.u64 - mag, true);
            else setU64(mag - s.u64, false);
            return;
        }

        // ---- Int32 + Large IntNative / RatNative ----
        case nodePair(Tag::Int32Pos, TypeIntNativePos):
        case nodePair(Tag::Int32Neg, TypeIntNativePos):
            addU64(NativeIntegerNode::downcast(node).payload, false);
            return;
        case nodePair(Tag::Int32Pos, TypeIntNativeNeg):
        case nodePair(Tag::Int32Neg, TypeIntNativeNeg):
            addU64(NativeIntegerNode::downcast(node).payload, true);
            return;
        case nodePair(Tag::Int32Pos, TypeRatNativePos): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(((p.num | p.den) >> 32) == 0ULL) [[likely]] {
                addRat32(static_cast<uint32_t>(p.num), static_cast<uint32_t>(p.den), false);
            }else{
                addRat64(p.num, p.den, false);
            }
            return;
        }
        case nodePair(Tag::Int32Pos, TypeRatNativeNeg): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(((p.num | p.den) >> 32) == 0ULL) [[likely]] {
                addRat32(static_cast<uint32_t>(p.num), static_cast<uint32_t>(p.den), true);
            }else{
                addRat64(p.num, p.den, true);
            }
            return;
        }
        case nodePair(Tag::Int32Neg, TypeRatNativePos): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(((p.num | p.den) >> 32) == 0ULL) [[likely]] {
                addRat32(static_cast<uint32_t>(p.num), static_cast<uint32_t>(p.den), false);
            }else{
                addRat64(p.num, p.den, false);
            }
            return;
        }
        case nodePair(Tag::Int32Neg, TypeRatNativeNeg): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(((p.num | p.den) >> 32) == 0ULL) [[likely]] {
                addRat32(static_cast<uint32_t>(p.num), static_cast<uint32_t>(p.den), true);
            }else{
                addRat64(p.num, p.den, true);
            }
            return;
        }

        // ---- Rat32 + RatNative (same sign) ----
        case nodePair(Tag::Rat32Pos, TypeRatNativePos):
        case nodePair(Tag::Rat32Neg, TypeRatNativeNeg): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            const bool a_neg = (tag == Tag::Rat32Neg);
            if(((p.num | p.den) >> 32) == 0ULL) [[likely]] {
                const Rat32Data a = s.r32;
                const uint32_t b_num = static_cast<uint32_t>(p.num);
                const uint32_t b_den = static_cast<uint32_t>(p.den);
                if(a.den == b_den){
                    const uint64_t sum = static_cast<uint64_t>(a.num) + b_num;
                    if(sum <= UINT32_MAX) [[likely]] { s.r32.num = static_cast<uint32_t>(sum); return; }
                    setRatU64(sum, b_den, a_neg);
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
                    setRatU64(n, d, a_neg);
                    return;
                }
                setRatU128(1ULL, n, d, a_neg);
                return;
            }
            addRat64(p.num, p.den, a_neg);
            return;
        }

        // ---- Rat32 + RatNative (opposite sign) ----
        case nodePair(Tag::Rat32Pos, TypeRatNativeNeg):
        case nodePair(Tag::Rat32Neg, TypeRatNativePos): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            const bool a_neg = (tag == Tag::Rat32Neg);
            if(((p.num | p.den) >> 32) == 0ULL) [[likely]] {
                const Rat32Data a = s.r32;
                const uint32_t b_num = static_cast<uint32_t>(p.num);
                const uint32_t b_den = static_cast<uint32_t>(p.den);
                if(a.den == b_den){
                    if(a.num > b_num){ s.r32.num = a.num - b_num; }
                    else if(a.num < b_num){ s.r32.num = b_num - a.num; tag = flipNativeSign(tag); }
                    else { setZero(); }
                    return;
                }
                const uint64_t p1 = static_cast<uint64_t>(a.num) * b_den;
                const uint64_t p2 = static_cast<uint64_t>(b_num) * a.den;
                if(p1 == p2){ setZero(); return; }
                const bool res_neg = (p1 > p2) ? a_neg : !a_neg;
                const uint64_t n = (p1 > p2) ? (p1 - p2) : (p2 - p1);
                const uint64_t d = static_cast<uint64_t>(a.den) * b_den;
                if(((n | d) >> 32) == 0ULL) [[likely]] {
                    s.r32 = Rat32Data{static_cast<uint32_t>(n), static_cast<uint32_t>(d)};
                    tag = res_neg ? Tag::Rat32Neg : Tag::Rat32Pos;
                    return;
                }
                setRatU64(n, d, res_neg);
                return;
            }
            addRat64(p.num, p.den, !a_neg);
            return;
        }

        // ---- Rat32 + IntNative ----
        case nodePair(Tag::Rat32Pos, TypeIntNativePos):
        case nodePair(Tag::Rat32Neg, TypeIntNativeNeg): {
            const uint64_t mag = NativeIntegerNode::downcast(node).payload;
            const bool a_neg = (tag == Tag::Rat32Neg);
            if(mag <= UINT32_MAX) [[likely]] {
                const Rat32Data r = s.r32;
                const uint64_t p = mag * r.den;
                const uint64_t n = r.num + p;
                if(n >= p) [[likely]] {
                    if(n <= UINT32_MAX) [[likely]] s.r32.num = static_cast<uint32_t>(n);
                    else setRatU64(n, r.den, a_neg);
                }else{
                    setRatU128(1ULL, n, r.den, a_neg);
                }
                return;
            }
            addU64(mag, a_neg);
            return;
        }
        case nodePair(Tag::Rat32Pos, TypeIntNativeNeg):
        case nodePair(Tag::Rat32Neg, TypeIntNativePos): {
            const uint64_t mag = NativeIntegerNode::downcast(node).payload;
            const bool a_neg = (tag == Tag::Rat32Neg);
            if(mag <= UINT32_MAX) [[likely]] {
                const Rat32Data r = s.r32;
                const uint64_t p = mag * r.den;
                if(r.num > p){ s.r32.num = static_cast<uint32_t>(r.num - p); return; }
                if(r.num < p){
                    const uint64_t d = p - r.num;
                    if(d <= UINT32_MAX) [[likely]] { s.r32.num = static_cast<uint32_t>(d); tag = flipNativeSign(tag); }
                    else setRatU64(d, r.den, !a_neg);
                    return;
                }
                setZero();
                return;
            }
            addU64(mag, !a_neg);
            return;
        }

        // ---- Rat64 + IntNative (same sign / opposite sign: keep 128-bit result directly) ----
        case nodePair(Tag::Rat64Pos, TypeIntNativePos):
        case nodePair(Tag::Rat64Neg, TypeIntNativeNeg): {
            const uint64_t mag = NativeIntegerNode::downcast(node).payload;
            const Rat64Data r = s.r64;
            const U128 p = mulU64(mag, r.den);
            const uint64_t lo = p.lo + r.num;
            const uint64_t hi = p.hi + (lo < p.lo ? 1ULL : 0ULL);
            if(hi == 0ULL) [[likely]] {
                s.r64.num = lo;
                return;
            }
            setRatU128(hi, lo, r.den, tag == Tag::Rat64Neg);
            return;
        }
        case nodePair(Tag::Rat64Pos, TypeIntNativeNeg):
        case nodePair(Tag::Rat64Neg, TypeIntNativePos): {
            const uint64_t mag = NativeIntegerNode::downcast(node).payload;
            const Rat64Data r = s.r64;
            const U128 p = mulU64(mag, r.den);
            if(p.hi == 0ULL) [[likely]] {
                if(r.num > p.lo){ s.r64.num = r.num - p.lo; }
                else if(r.num < p.lo){ s.r64.num = p.lo - r.num; tag = flipNativeSign(tag); }
                else { setZero(); }
                return;
            }
            const uint64_t hi = p.hi - (p.lo < r.num ? 1ULL : 0ULL);
            const uint64_t lo = p.lo - r.num;
            if(hi == 0ULL){ s.r64.num = lo; tag = flipNativeSign(tag); return; }
            setRatU128(hi, lo, r.den, tag == Tag::Rat64Pos);
            return;
        }

        // ---- Rat64 + RatNative (same sign / opposite sign) ----
        case nodePair(Tag::Rat64Pos, TypeRatNativePos):
        case nodePair(Tag::Rat64Neg, TypeRatNativeNeg): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            const Rat64Data a = s.r64;
            if(a.den == p.den){
                const uint64_t sum = a.num + p.num;
                if(sum >= a.num) [[likely]] { s.r64.num = sum; return; }
                setRatU128(1ULL, sum, a.den, tag == Tag::Rat64Neg);
                return;
            }
            addRat64(p.num, p.den, tag == Tag::Rat64Neg);
            return;
        }
        case nodePair(Tag::Rat64Pos, TypeRatNativeNeg):
        case nodePair(Tag::Rat64Neg, TypeRatNativePos): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            const Rat64Data a = s.r64;
            if(a.den == p.den){
                if(a.num > p.num){ s.r64.num = a.num - p.num; }
                else if(a.num < p.num){ s.r64.num = p.num - a.num; tag = flipNativeSign(tag); }
                else { setZero(); }
                return;
            }
            addRat64(p.num, p.den, tag == Tag::Rat64Pos);
            return;
        }

        // ---- Int64 / BigInt / BigRat + Native Rat / Int ----
        case nodePair(Tag::Int64Pos, TypeRatNativePos):
        case nodePair(Tag::Int64Neg, TypeRatNativePos): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            addRat64(p.num, p.den, false);
            return;
        }
        case nodePair(Tag::Int64Pos, TypeRatNativeNeg):
        case nodePair(Tag::Int64Neg, TypeRatNativeNeg): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            addRat64(p.num, p.den, true);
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
        case nodePair(Tag::Int32Pos, TypeIntBig):
        case nodePair(Tag::Int32Neg, TypeIntBig):
        case nodePair(Tag::Int64Pos, TypeIntBig):
        case nodePair(Tag::Int64Neg, TypeIntBig):
        case nodePair(Tag::BigInt,   TypeIntBig):
            promoteToBigInt();
            mpz_add(&s.z, &s.z, &BigIntegerNode::downcast(node).payload);
            return;
        case nodePair(Tag::Rat32Pos, TypeIntBig):
        case nodePair(Tag::Rat32Neg, TypeIntBig):
        case nodePair(Tag::Rat64Pos, TypeIntBig):
        case nodePair(Tag::Rat64Neg, TypeIntBig):
        case nodePair(Tag::BigRat,   TypeIntBig):
            addBigInt(BigIntegerNode::downcast(node).payload);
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
            promoteToBigRat();
            mpq_add(&s.q, &s.q, &BigRationalNode::downcast(node).payload);
            return;
        default:
            ASSERT(false);
            return;
    }
}

void ExactReal::mulNodeSlow(const Node::Metadata& node) {
    using namespace Node;
    ASSERT(static_cast<uint32_t>(node.type) - static_cast<uint32_t>(TypeZero) <= 6U);

    switch(nodePair(tag, node.type)){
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

        // ---- Rat32 * RatNative (zero sign branches!) ----
        case nodePair(Tag::Rat32Pos, TypeRatNativePos):
        case nodePair(Tag::Rat32Neg, TypeRatNativeNeg): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(((p.num | p.den) >> 32) == 0ULL) [[likely]] {
                const uint64_t n = static_cast<uint64_t>(s.r32.num) * p.num;
                const uint64_t d = static_cast<uint64_t>(s.r32.den) * p.den;
                if(((n | d) >> 32) == 0ULL) [[likely]] {
                    s.r32 = Rat32Data{static_cast<uint32_t>(n), static_cast<uint32_t>(d)};
                    tag = Tag::Rat32Pos;
                    return;
                }
                setRatU64(n, d, false);
                return;
            }
            mulRat64(p.num, p.den, tag == Tag::Rat32Neg);
            return;
        }
        case nodePair(Tag::Rat32Pos, TypeRatNativeNeg):
        case nodePair(Tag::Rat32Neg, TypeRatNativePos): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(((p.num | p.den) >> 32) == 0ULL) [[likely]] {
                const uint64_t n = static_cast<uint64_t>(s.r32.num) * p.num;
                const uint64_t d = static_cast<uint64_t>(s.r32.den) * p.den;
                if(((n | d) >> 32) == 0ULL) [[likely]] {
                    s.r32 = Rat32Data{static_cast<uint32_t>(n), static_cast<uint32_t>(d)};
                    tag = Tag::Rat32Neg;
                    return;
                }
                setRatU64(n, d, true);
                return;
            }
            mulRat64(p.num, p.den, tag == Tag::Rat32Pos);
            return;
        }

        // ---- Int32 * RatNative ----
        case nodePair(Tag::Int32Pos, TypeRatNativePos):
        case nodePair(Tag::Int32Neg, TypeRatNativeNeg): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(((p.num | p.den) >> 32) == 0ULL) [[likely]] {
                if(s.u32 == 0) return;
                const uint64_t n = static_cast<uint64_t>(s.u32) * p.num;
                if(n <= UINT32_MAX) [[likely]] {
                    s.r32 = Rat32Data{static_cast<uint32_t>(n), static_cast<uint32_t>(p.den)};
                    tag = Tag::Rat32Pos;
                }else{
                    setRatU64(n, p.den, false);
                }
                return;
            }
            mulRat64(p.num, p.den, tag == Tag::Int32Neg);
            return;
        }
        case nodePair(Tag::Int32Pos, TypeRatNativeNeg):
        case nodePair(Tag::Int32Neg, TypeRatNativePos): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(((p.num | p.den) >> 32) == 0ULL) [[likely]] {
                if(s.u32 == 0) return;
                const uint64_t n = static_cast<uint64_t>(s.u32) * p.num;
                if(n <= UINT32_MAX) [[likely]] {
                    s.r32 = Rat32Data{static_cast<uint32_t>(n), static_cast<uint32_t>(p.den)};
                    tag = Tag::Rat32Neg;
                }else{
                    setRatU64(n, p.den, true);
                }
                return;
            }
            mulRat64(p.num, p.den, tag == Tag::Int32Pos);
            return;
        }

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
            mulU64Mag(NativeIntegerNode::downcast(node).payload, false);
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
            mulU64Mag(NativeIntegerNode::downcast(node).payload, true);
            return;
        case nodePair(Tag::Int64Pos, TypeRatNativePos):
        case nodePair(Tag::Int64Neg, TypeRatNativePos):
        case nodePair(Tag::Rat64Pos, TypeRatNativePos):
        case nodePair(Tag::Rat64Neg, TypeRatNativePos):
        case nodePair(Tag::BigInt,   TypeRatNativePos):
        case nodePair(Tag::BigRat,   TypeRatNativePos): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            mulRat64(p.num, p.den, false);
            return;
        }
        case nodePair(Tag::Int64Pos, TypeRatNativeNeg):
        case nodePair(Tag::Int64Neg, TypeRatNativeNeg):
        case nodePair(Tag::Rat64Pos, TypeRatNativeNeg):
        case nodePair(Tag::Rat64Neg, TypeRatNativeNeg):
        case nodePair(Tag::BigInt,   TypeRatNativeNeg):
        case nodePair(Tag::BigRat,   TypeRatNativeNeg): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            mulRat64(p.num, p.den, true);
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

// ---------------------------------------------------------------------------
// Canonicalisation into NodePool
// ---------------------------------------------------------------------------

const Node::Metadata& ExactReal::memoise(Node::NodePool& pool) {
    using namespace Node;

    switch(tag){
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
    }

    ASSERT(false);
    return Integer::getStaticMemoisedPositive(0).metadata;
}

}  // namespace KiCAS2
