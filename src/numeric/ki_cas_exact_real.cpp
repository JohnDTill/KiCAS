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

struct I64Checked {
    int64_t val;
    bool ok;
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

inline uint64_t absI64(int64_t v) NOEXCEPT_IN_RELEASE {
    ASSERT(v != INT64_MIN);
    return static_cast<uint64_t>(v < 0 ? -v : v);
}

inline uint32_t absI32(int32_t v) NOEXCEPT_IN_RELEASE {
    ASSERT(v != INT32_MIN);
    return static_cast<uint32_t>(v < 0 ? -v : v);
}

#if !defined(__SIZEOF_INT128__)
/// Signed 128-bit addition: returns false if magnitude overflows 128 bits.
inline bool addSignedU128(
    U128 a, bool a_neg, U128 b, bool b_neg, U128& out, bool& out_neg) noexcept {
    if(a_neg == b_neg){
        const uint64_t lo = a.lo + b.lo;
        const uint64_t carry = (lo < a.lo) ? 1ULL : 0ULL;
        const uint64_t hi = a.hi + b.hi + carry;
        if(hi < a.hi || (carry && hi == a.hi)) return false;
        out = {hi, lo};
        out_neg = a_neg && (hi != 0 || lo != 0);
        return true;
    }
    const bool a_ge_b = (a.hi > b.hi) || (a.hi == b.hi && a.lo >= b.lo);
    const U128 big = a_ge_b ? a : b;
    const U128 small = a_ge_b ? b : a;
    const uint64_t borrow = (big.lo < small.lo) ? 1ULL : 0ULL;
    out = {big.hi - small.hi - borrow, big.lo - small.lo};
    out_neg = (out.hi != 0 || out.lo != 0) && (a_ge_b ? a_neg : b_neg);
    return true;
}
#endif

/// Compute `a1 * b1 + a2 * b2` exactly in 128 bits, returning `{val, true}`
/// iff the result fits in `[-INT64_MAX, INT64_MAX]`.
inline I64Checked tryAddSignedProductsToI64(
    int64_t a1, uint64_t b1, int64_t a2, uint64_t b2) noexcept {
#if defined(__SIZEOF_INT128__)
    const __int128_t p1 = static_cast<__int128_t>(a1) * static_cast<__int128_t>(b1);
    const __int128_t p2 = static_cast<__int128_t>(a2) * static_cast<__int128_t>(b2);
    __int128_t sum;
    if(__builtin_add_overflow(p1, p2, &sum)) return {0, false};
    if(sum <= INT64_MIN || sum > INT64_MAX) return {0, false};
    return {static_cast<int64_t>(sum), true};
#else
    const U128 p1 = (b1 == 1ULL) ? U128{0, absI64(a1)} : mulU64(absI64(a1), b1);
    const U128 p2 = (b2 == 1ULL) ? U128{0, absI64(a2)} : mulU64(absI64(a2), b2);
    U128 sum;
    bool sum_neg;
    if(!addSignedU128(p1, a1 < 0, p2, a2 < 0, sum, sum_neg)) return {0, false};
    if(sum.hi != 0 || sum.lo > static_cast<uint64_t>(INT64_MAX)) return {0, false};
    return {sum_neg ? -static_cast<int64_t>(sum.lo) : static_cast<int64_t>(sum.lo), true};
#endif
}

inline void mpzInitSetSignedU64(mpz_t rop, uint64_t mag, bool negative) {
    mpz_init_set_u64(rop, mag);
    if(negative && mag != 0) mpz_neg_inplace(rop);
}

inline void mpzInitSetI64(mpz_t rop, int64_t v) {
    if(v >= 0){
        mpz_init_set_u64(rop, static_cast<uint64_t>(v));
    }else{
        const uint64_t mag = static_cast<uint64_t>(-(v + 1)) + 1ULL;
        mpz_init_set_u64(rop, mag);
        mpz_neg_inplace(rop);
    }
}

inline void mpzInitSetSignedU128(mpz_t rop, uint64_t hi, uint64_t lo, bool negative) {
    mpz_init_set_u64(rop, hi);
    mpz_mul_2exp(rop, rop, 64);
    if(lo != 0){
        mpz_t tmp;
        mpz_init_set_u64(tmp, lo);
        mpz_add(rop, rop, tmp);
        mpz_clear(tmp);
    }
    if(negative && (hi != 0 || lo != 0)) mpz_neg_inplace(rop);
}

inline void mpqInitSetRat64(mpq_t rop, int64_t num, uint64_t den) {
    mpzInitSetI64(mpq_numref(rop), num);
    mpz_init_set_u64(mpq_denref(rop), den);
}

constexpr uint32_t tagPair(ExactReal::Tag a, ExactReal::Tag b) noexcept {
    return static_cast<uint32_t>(a) * 6U + static_cast<uint32_t>(b);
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

void ExactReal::setU64Signed(uint64_t mag, bool negative) {
    ASSERT(tag != Tag::BigInt && tag != Tag::BigRat);
    if(mag <= static_cast<uint64_t>(INT32_MAX)){
        const int32_t v = static_cast<int32_t>(mag);
        setInt32(negative ? -v : v);
    }else if(mag <= static_cast<uint64_t>(INT64_MAX)){
        const int64_t v = static_cast<int64_t>(mag);
        s.i64 = negative ? -v : v;
        tag = Tag::Int64;
    }else{
        mpzInitSetSignedU64(&s.z, mag, negative);
        tag = Tag::BigInt;
    }
}

void ExactReal::setU128Signed(uint64_t hi, uint64_t lo, bool negative) {
    ASSERT(tag != Tag::BigInt && tag != Tag::BigRat);
    if(hi == 0){
        setU64Signed(lo, negative);
    }else{
        mpzInitSetSignedU128(&s.z, hi, lo, negative);
        tag = Tag::BigInt;
    }
}

void ExactReal::setBigIntFromI64(int64_t v) {
    ASSERT(tag != Tag::BigInt && tag != Tag::BigRat);
    mpzInitSetI64(&s.z, v);
    tag = Tag::BigInt;
}

void ExactReal::setRat64Unreduced(int64_t num, uint64_t den) NOEXCEPT_IN_RELEASE {
    ASSERT(tag != Tag::BigInt && tag != Tag::BigRat);
    ASSERT(den >= 1);
    ASSERT(num != INT64_MIN);

    if(num == 0){
        setInt32(0);
    }else if(den == 1){
        setInt64(num);
    }else if(num > INT32_MIN && num <= INT32_MAX && den <= static_cast<uint64_t>(INT32_MAX)){
        s.r32 = Rat32Data{static_cast<int32_t>(num), static_cast<int32_t>(den)};
        tag = Tag::Rat32;
    }else{
        s.r64 = Rat64Data{num, den};
        tag = Tag::Rat64;
    }
}

void ExactReal::setRat64(int64_t num, uint64_t den) NOEXCEPT_IN_RELEASE {
    ASSERT(den >= 1);
    ASSERT(num != INT64_MIN);
    if(num == 0){
        setInt32(0);
        return;
    }
    if(den == 1){
        setInt64(num);
        return;
    }
    const uint64_t mag = absI64(num);
    if(mag != 1){
        if(((mag | den) >> 32) == 0){
            const uint32_t m32 = static_cast<uint32_t>(mag);
            const uint32_t d32 = static_cast<uint32_t>(den);
            const uint32_t g = std::gcd(m32, d32);
            if(g != 1){
                const int32_t q = static_cast<int32_t>(m32 / g);
                num = (num < 0) ? -q : q;
                den = d32 / g;
            }
        }else{
            const uint64_t g = std::gcd(mag, den);
            if(g != 1){
                const int64_t q = static_cast<int64_t>(mag / g);
                num = (num < 0) ? -q : q;
                den /= g;
            }
        }
    }
    setRat64Unreduced(num, den);
}

void ExactReal::reduce() NOEXCEPT_IN_RELEASE {
    if(tag == Tag::Rat32){
        const Rat32Data r = s.r32;
        setRat64(r.num, static_cast<uint64_t>(r.den));
    }else if(tag == Tag::Rat64){
        const Rat64Data r = s.r64;
        setRat64(r.num, r.den);
    }
}

void ExactReal::promoteToBigInt() {
    switch(tag){
        case Tag::Int32: {
            const int32_t v = s.i32;
            mpz_init_set_si(&s.z, v);
            tag = Tag::BigInt;
            break;
        }
        case Tag::Int64: {
            const int64_t v = s.i64;
            mpzInitSetI64(&s.z, v);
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
        case Tag::Int32: {
            const int32_t v = s.i32;
            mpz_init_set_si(&s.q._mp_num, v);
            mpz_init_set_ui(&s.q._mp_den, 1);
            tag = Tag::BigRat;
            break;
        }
        case Tag::Int64: {
            const int64_t v = s.i64;
            mpzInitSetI64(&s.q._mp_num, v);
            mpz_init_set_ui(&s.q._mp_den, 1);
            tag = Tag::BigRat;
            break;
        }
        case Tag::Rat32: {
            const Rat32Data r = s.r32;
            mpz_init_set_si(&s.q._mp_num, r.num);
            mpz_init_set_ui(&s.q._mp_den, static_cast<unsigned long>(r.den));
            mpq_canonicalize(&s.q);
            tag = Tag::BigRat;
            break;
        }
        case Tag::Rat64: {
            const Rat64Data r = s.r64;
            mpqInitSetRat64(&s.q, r.num, r.den);
            mpq_canonicalize(&s.q);
            tag = Tag::BigRat;
            break;
        }
        case Tag::BigInt: {
            // In-place promotion: move _mp_num with zero copy, only init _mp_den = 1.
            const __mpz_struct z = s.z;
            s.q._mp_num = z;
            mpz_init_set_ui(&s.q._mp_den, 1);
            tag = Tag::BigRat;
            break;
        }
        case Tag::BigRat:
            break;
    }
}

ExactReal ExactReal::fromRational(int64_t num, uint64_t den) {
    ASSERT(den != 0);
    ExactReal r;
    if(num == INT64_MIN){
        mpqInitSetRat64(&r.s.q, num, den);
        mpq_canonicalize(&r.s.q);
        r.tag = Tag::BigRat;
    }else{
        r.setRat64(num, den);
    }
    return r;
}

ExactReal ExactReal::fromNode(const Node::Metadata& node) {
    ExactReal r;
    switch(node.type){
        case Node::TypeZero:
            break;
        case Node::TypeIntNativePos:
            r.setU64Signed(Node::NativeIntegerNode::downcast(node).payload, false);
            break;
        case Node::TypeIntNativeNeg:
            r.setU64Signed(Node::NativeIntegerNode::downcast(node).payload, true);
            break;
        case Node::TypeIntBig:
            mpz_init_set(&r.s.z, &Node::BigIntegerNode::downcast(node).payload);
            r.tag = Tag::BigInt;
            break;
        case Node::TypeRatNativePos: {
            const NativeRational p = Node::NativeRationalNode::downcast(node).payload;
            if(p.num <= static_cast<uint64_t>(INT64_MAX)){
                r.setRat64Unreduced(static_cast<int64_t>(p.num), p.den);
            }else{
                mpz_init_set_u64(&r.s.q._mp_num, p.num);
                mpz_init_set_u64(&r.s.q._mp_den, p.den);
                r.tag = Tag::BigRat;
            }
            break;
        }
        case Node::TypeRatNativeNeg: {
            const NativeRational p = Node::NativeRationalNode::downcast(node).payload;
            if(p.num <= static_cast<uint64_t>(INT64_MAX)){
                r.setRat64Unreduced(-static_cast<int64_t>(p.num), p.den);
            }else{
                mpzInitSetSignedU64(&r.s.q._mp_num, p.num, true);
                mpz_init_set_u64(&r.s.q._mp_den, p.den);
                r.tag = Tag::BigRat;
            }
            break;
        }
        case Node::TypeRatBig: {
            const __mpq_struct& q = Node::BigRationalNode::downcast(node).payload;
            mpz_init_set(&r.s.q._mp_num, &q._mp_num);
            mpz_init_set(&r.s.q._mp_den, &q._mp_den);
            r.tag = Tag::BigRat;
            break;
        }
        default:
            ASSERT(false);
            break;
    }
    return r;
}

void ExactReal::negate() noexcept {
    switch(tag){
        case Tag::Int32:  s.i32 = -s.i32; break;
        case Tag::Rat32:  s.r32.num = -s.r32.num; break;
        case Tag::Int64:  s.i64 = -s.i64; break;
        case Tag::Rat64:  s.r64.num = -s.r64.num; break;
        case Tag::BigInt: mpz_neg_inplace(&s.z); break;
        case Tag::BigRat: mpz_neg_inplace(&s.q._mp_num); break;
    }
}

void ExactReal::invert() {
    ASSERT(!isZero());
    switch(tag){
        case Tag::Int32: {
            const int32_t v = s.i32;
            const bool neg = (v < 0);
            const uint32_t mag = absI32(v);
            if(mag == 1) return;
            setRat64Unreduced(neg ? -1 : 1, mag);
            break;
        }
        case Tag::Int64: {
            const int64_t v = s.i64;
            const bool neg = (v < 0);
            const uint64_t mag = absI64(v);
            setRat64Unreduced(neg ? -1 : 1, mag);
            break;
        }
        case Tag::Rat32: {
            const Rat32Data r = s.r32;
            const bool neg = (r.num < 0);
            const uint32_t mag = absI32(r.num);
            setRat64Unreduced(neg ? -static_cast<int64_t>(r.den) : static_cast<int64_t>(r.den), mag);
            break;
        }
        case Tag::Rat64: {
            const Rat64Data r = s.r64;
            const bool neg = (r.num < 0);
            const uint64_t num_mag = absI64(r.num);
            if(r.den <= static_cast<uint64_t>(INT64_MAX)){
                const int64_t new_num = neg ? -static_cast<int64_t>(r.den) : static_cast<int64_t>(r.den);
                setRat64Unreduced(new_num, num_mag);
            }else{
                promoteToBigRat();
                mpq_inv(&s.q, &s.q);
            }
            break;
        }
        case Tag::BigInt:
            promoteToBigRat();
            mpq_inv(&s.q, &s.q);
            break;
        case Tag::BigRat:
            mpq_inv(&s.q, &s.q);
            break;
    }
}

// ---------------------------------------------------------------------------
// Addition
// ---------------------------------------------------------------------------

void ExactReal::addI64(int64_t rhs) {
    if(rhs == 0) return;

    switch(tag){
        case Tag::Int32: {
            if(rhs > INT32_MIN && rhs <= INT32_MAX){
                // 32-bit + 32-bit -> native 64-bit, guaranteed zero overflow.
                setInt64(static_cast<int64_t>(s.i32) + rhs);
                return;
            }
            // Fall through to Int64 addition.
            s.i64 = s.i32;
            tag = Tag::Int64;
            [[fallthrough]];
        }
        case Tag::Int64: {
            const int64_t a = s.i64;
            const bool same_sign = ((a ^ rhs) >= 0);
            if(same_sign){
                const uint64_t sum_mag = absI64(a) + absI64(rhs);
                setU64Signed(sum_mag, a < 0);
            }else{
                setInt64(a + rhs);
            }
            return;
        }
        case Tag::Rat32: {
            const Rat32Data r = s.r32;
            if(rhs > INT32_MIN && rhs <= INT32_MAX){
                const int64_t new_num = static_cast<int64_t>(r.num) + rhs * static_cast<int64_t>(r.den);
                if(new_num > INT32_MIN && new_num <= INT32_MAX){
                    if(new_num == 0) setInt32(0);
                    else s.r32.num = static_cast<int32_t>(new_num);
                }else{
                    setRat64(new_num, static_cast<uint64_t>(r.den));
                }
                return;
            }
            s.r64 = Rat64Data{r.num, static_cast<uint64_t>(r.den)};
            tag = Tag::Rat64;
            [[fallthrough]];
        }
        case Tag::Rat64: {
            const Rat64Data r = s.r64;
            const I64Checked res = tryAddSignedProductsToI64(r.num, 1ULL, rhs, r.den);
            if(res.ok){
                setRat64Unreduced(res.val, r.den);
                return;
            }
            promoteToBigRat();
            [[fallthrough]];
        }
        case Tag::BigRat: {
            mpq_t tmp;
            mpzInitSetI64(mpq_numref(tmp), rhs);
            mpz_init_set_ui(mpq_denref(tmp), 1);
            mpq_add(&s.q, &s.q, tmp);
            mpq_clear(tmp);
            return;
        }
        case Tag::BigInt: {
            mpz_t tmp;
            mpzInitSetI64(tmp, rhs);
            mpz_add(&s.z, &s.z, tmp);
            mpz_clear(tmp);
            return;
        }
    }
}

void ExactReal::addU64Signed(uint64_t mag, bool negative) {
    if(mag == 0) return;
    if(mag <= static_cast<uint64_t>(INT64_MAX)){
        const int64_t v = static_cast<int64_t>(mag);
        addI64(negative ? -v : v);
        return;
    }
    mpz_t tmp;
    mpzInitSetSignedU64(tmp, mag, negative);
    addBigInt(*tmp);
    mpz_clear(tmp);
}

void ExactReal::addRat32(int32_t num, int32_t den) {
    ASSERT(num != 0 && num != INT32_MIN && den >= 1);
    if(tag == Tag::Int32){
        const int64_t new_num = static_cast<int64_t>(s.i32) * static_cast<int64_t>(den) + static_cast<int64_t>(num);
        if(new_num > INT32_MIN && new_num <= INT32_MAX){
            if(new_num == 0) setInt32(0);
            else { s.r32 = Rat32Data{static_cast<int32_t>(new_num), den}; tag = Tag::Rat32; }
        }else{
            setRat64(new_num, static_cast<uint64_t>(den));
        }
        return;
    }
    if(tag == Tag::Rat32){
        const Rat32Data a = s.r32;
        if(a.den == den){
            const int64_t sum = static_cast<int64_t>(a.num) + static_cast<int64_t>(num);
            if(sum == 0){ setInt32(0); return; }
            if(sum > INT32_MIN && sum <= INT32_MAX) [[likely]] {
                s.r32.num = static_cast<int32_t>(sum);
                return;
            }
            setRat64(sum, static_cast<uint64_t>(den));
            return;
        }

        const int64_t new_num = static_cast<int64_t>(a.num) * static_cast<int64_t>(den)
                              + static_cast<int64_t>(num) * static_cast<int64_t>(a.den);
        if(new_num == 0){ setInt32(0); return; }
        const uint64_t new_den = static_cast<uint64_t>(a.den) * static_cast<uint64_t>(den);
        if(new_num > INT32_MIN && new_num <= INT32_MAX && new_den <= static_cast<uint64_t>(INT32_MAX)) [[likely]] {
            s.r32 = Rat32Data{static_cast<int32_t>(new_num), static_cast<int32_t>(new_den)};
            return;
        }
        // Only reduce when crossing out of 32-bit tier.
        setRat64(new_num, new_den);
        return;
    }
    addRat64(num, static_cast<uint64_t>(den));
}

void ExactReal::addRat64(int64_t num, uint64_t den) {
    ASSERT(num != 0 && num != INT64_MIN && den >= 1);
    switch(tag){
        case Tag::Int32:
            s.i64 = s.i32;
            tag = Tag::Int64;
            [[fallthrough]];
        case Tag::Int64: {
            const int64_t a = s.i64;
            const I64Checked res = tryAddSignedProductsToI64(a, den, num, 1ULL);
            if(res.ok){
                setRat64Unreduced(res.val, den);
                return;
            }
            promoteToBigRat();
            break;
        }
        case Tag::Rat32:
            s.r64 = Rat64Data{s.r32.num, static_cast<uint64_t>(s.r32.den)};
            tag = Tag::Rat64;
            [[fallthrough]];
        case Tag::Rat64: {
            const Rat64Data a = s.r64;
            if(a.den == den){
                if((a.num ^ num) < 0){
                    const int64_t sum = a.num + num;
                    if(sum == 0) setInt32(0);
                    else s.r64.num = sum;
                    return;
                }
                const uint64_t sum_mag = absI64(a.num) + absI64(num);
                if(sum_mag <= static_cast<uint64_t>(INT64_MAX)) [[likely]] {
                    s.r64.num = (a.num < 0) ? -static_cast<int64_t>(sum_mag)
                                            : static_cast<int64_t>(sum_mag);
                    return;
                }
                // Overflowed INT64_MAX: try reducing before promoting to BigRat.
                const uint64_t g2 = std::gcd(sum_mag, den);
                const uint64_t red_mag = (g2 == 1) ? sum_mag : (sum_mag / g2);
                const uint64_t red_den = (g2 == 1) ? den : (den / g2);
                if(red_den == 1){
                    setU64Signed(red_mag, a.num < 0);
                    return;
                }
                if(red_mag <= static_cast<uint64_t>(INT64_MAX)){
                    const int64_t signed_num = (a.num < 0) ? -static_cast<int64_t>(red_mag)
                                                           : static_cast<int64_t>(red_mag);
                    setRat64Unreduced(signed_num, red_den);
                    return;
                }
                promoteToBigRat();
                break;
            }

            // Fast unreduced path: zero GCD if products fit in 64-bit.
            {
                const U128 new_den_128 = mulU64(a.den, den);
                if(new_den_128.hi == 0){
                    const I64Checked res = tryAddSignedProductsToI64(a.num, den, num, a.den);
                    if(res.ok){
                        setRat64Unreduced(res.val, new_den_128.lo);
                        return;
                    }
                }
            }

            // Overflow: reduce `a` first, then reduce by `gcd(a.den, den)` before promoting to BigRat.
            reduce();
            if(tag != Tag::Rat64){
                addRat64(num, den);
                return;
            }
            const Rat64Data ra = s.r64;
            const uint64_t g = std::gcd(ra.den, den);
            const uint64_t a_den_g = ra.den / g;
            const uint64_t b_den_g = den / g;
            if(const I64Checked res = tryAddSignedProductsToI64(ra.num, b_den_g, num, a_den_g); res.ok){
                int64_t new_num = res.val;
                if(new_num == 0){ setInt32(0); return; }
                const uint64_t g2 = std::gcd(absI64(new_num), g);
                if(g2 != 1) new_num /= static_cast<int64_t>(g2);
                const uint64_t den_div_g2 = (g2 == 1) ? den : (den / g2);
                const U128 new_den_128 = mulU64(a_den_g, den_div_g2);
                if(new_den_128.hi == 0){
                    setRat64Unreduced(new_num, new_den_128.lo);
                    return;
                }
            }
            promoteToBigRat();
            break;
        }
        case Tag::BigInt:
            promoteToBigRat();
            break;
        case Tag::BigRat:
            break;
    }

    mpq_t tmp;
    mpqInitSetRat64(tmp, num, den);
    mpq_canonicalize(tmp);
    mpq_add(&s.q, &s.q, tmp);
    mpq_clear(tmp);
}

void ExactReal::addBigInt(const __mpz_struct& rhs) {
    if(tag == Tag::Int32 || tag == Tag::Int64 || tag == Tag::BigInt){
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

KICAS_NOINLINE void ExactReal::addRatU64Big(uint64_t num, uint64_t den, bool negative) {
    promoteToBigRat();
    mpq_t tmp;
    mpzInitSetSignedU64(mpq_numref(tmp), num, negative);
    mpz_init_set_u64(mpq_denref(tmp), den);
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

void ExactReal::add(const ExactReal& rhs) {
    switch(tagPair(tag, rhs.tag)){
        case tagPair(Tag::Int32, Tag::Int32):
            setInt64(static_cast<int64_t>(s.i32) + static_cast<int64_t>(rhs.s.i32));
            return;
        case tagPair(Tag::Int32, Tag::Int64):
            s.i64 = s.i32;
            tag = Tag::Int64;
            [[fallthrough]];
        case tagPair(Tag::Int64, Tag::Int64): {
            const int64_t a = s.i64;
            const int64_t b = rhs.s.i64;
            if((a ^ b) >= 0) setU64Signed(absI64(a) + absI64(b), a < 0);
            else setInt64(a + b);
            return;
        }
        case tagPair(Tag::Int64, Tag::Int32): {
            const int64_t a = s.i64;
            const int64_t b = rhs.s.i32;
            if((a ^ b) >= 0) setU64Signed(absI64(a) + absI64(b), a < 0);
            else setInt64(a + b);
            return;
        }
        case tagPair(Tag::Int32, Tag::Rat32): {
            const Rat32Data r = rhs.s.r32;
            const int64_t n = static_cast<int64_t>(s.i32) * static_cast<int64_t>(r.den) + static_cast<int64_t>(r.num);
            if(n > INT32_MIN && n <= INT32_MAX){
                if(n == 0) setInt32(0);
                else { s.r32 = Rat32Data{static_cast<int32_t>(n), r.den}; tag = Tag::Rat32; }
            }else{
                setRat64(n, static_cast<uint64_t>(r.den));
            }
            return;
        }
        case tagPair(Tag::Rat32, Tag::Int32): {
            const Rat32Data r = s.r32;
            const int64_t n = static_cast<int64_t>(r.num) + static_cast<int64_t>(rhs.s.i32) * static_cast<int64_t>(r.den);
            if(n > INT32_MIN && n <= INT32_MAX){
                if(n == 0) setInt32(0);
                else s.r32.num = static_cast<int32_t>(n);
            }else{
                setRat64(n, static_cast<uint64_t>(r.den));
            }
            return;
        }
        case tagPair(Tag::Rat32, Tag::Rat32):
            addRat32(rhs.s.r32.num, rhs.s.r32.den);
            return;
        case tagPair(Tag::Rat32, Tag::Int64):
        case tagPair(Tag::Rat64, Tag::Int64):
            addI64(rhs.s.i64);
            return;
        case tagPair(Tag::Rat64, Tag::Int32):
            addI64(rhs.s.i32);
            return;
        case tagPair(Tag::Int64, Tag::Rat32):
        case tagPair(Tag::Rat64, Tag::Rat32):
            addRat64(rhs.s.r32.num, static_cast<uint64_t>(rhs.s.r32.den));
            return;
        case tagPair(Tag::Int32, Tag::Rat64):
        case tagPair(Tag::Int64, Tag::Rat64):
        case tagPair(Tag::Rat32, Tag::Rat64):
        case tagPair(Tag::Rat64, Tag::Rat64):
            addRat64(rhs.s.r64.num, rhs.s.r64.den);
            return;
        case tagPair(Tag::BigInt, Tag::Int32):
            addI64(rhs.s.i32);
            return;
        case tagPair(Tag::BigInt, Tag::Int64):
            addI64(rhs.s.i64);
            return;
        case tagPair(Tag::BigInt, Tag::Rat32):
            addRat64(rhs.s.r32.num, static_cast<uint64_t>(rhs.s.r32.den));
            return;
        case tagPair(Tag::BigInt, Tag::Rat64):
            addRat64(rhs.s.r64.num, rhs.s.r64.den);
            return;
        case tagPair(Tag::BigRat, Tag::Int32):
            addI64(rhs.s.i32);
            return;
        case tagPair(Tag::BigRat, Tag::Int64):
            addI64(rhs.s.i64);
            return;
        case tagPair(Tag::BigRat, Tag::Rat32):
            addRat64(rhs.s.r32.num, static_cast<uint64_t>(rhs.s.r32.den));
            return;
        case tagPair(Tag::BigRat, Tag::Rat64):
            addRat64(rhs.s.r64.num, rhs.s.r64.den);
            return;
        case tagPair(Tag::Int32, Tag::BigInt):
        case tagPair(Tag::Int64, Tag::BigInt):
        case tagPair(Tag::BigInt, Tag::BigInt):
            promoteToBigInt();
            mpz_add(&s.z, &s.z, &rhs.s.z);
            return;
        case tagPair(Tag::Rat32, Tag::BigInt):
        case tagPair(Tag::Rat64, Tag::BigInt):
        case tagPair(Tag::BigRat, Tag::BigInt):
            addBigInt(rhs.s.z);
            return;
        case tagPair(Tag::Int32, Tag::BigRat):
        case tagPair(Tag::Int64, Tag::BigRat):
        case tagPair(Tag::Rat32, Tag::BigRat):
        case tagPair(Tag::Rat64, Tag::BigRat):
        case tagPair(Tag::BigInt, Tag::BigRat):
        case tagPair(Tag::BigRat, Tag::BigRat):
            promoteToBigRat();
            mpq_add(&s.q, &s.q, &rhs.s.q);
            return;
        default:
            ASSERT(false);
            return;
    }
}

void ExactReal::sub(const ExactReal& rhs) {
    switch(tagPair(tag, rhs.tag)){
        case tagPair(Tag::Int32, Tag::Int32):
            setInt64(static_cast<int64_t>(s.i32) - static_cast<int64_t>(rhs.s.i32));
            return;
        case tagPair(Tag::Int32, Tag::Int64):
            s.i64 = s.i32;
            tag = Tag::Int64;
            [[fallthrough]];
        case tagPair(Tag::Int64, Tag::Int64): {
            const int64_t a = s.i64;
            const int64_t b = -rhs.s.i64;
            if((a ^ b) >= 0) setU64Signed(absI64(a) + absI64(b), a < 0);
            else setInt64(a + b);
            return;
        }
        case tagPair(Tag::Int64, Tag::Int32): {
            const int64_t a = s.i64;
            const int64_t b = -static_cast<int64_t>(rhs.s.i32);
            if((a ^ b) >= 0) setU64Signed(absI64(a) + absI64(b), a < 0);
            else setInt64(a + b);
            return;
        }
        case tagPair(Tag::Int32, Tag::Rat32):
        case tagPair(Tag::Rat32, Tag::Rat32):
            addRat32(-rhs.s.r32.num, rhs.s.r32.den);
            return;
        case tagPair(Tag::Rat32, Tag::Int32):
        case tagPair(Tag::Rat64, Tag::Int32):
        case tagPair(Tag::BigInt, Tag::Int32):
        case tagPair(Tag::BigRat, Tag::Int32):
            addI64(-static_cast<int64_t>(rhs.s.i32));
            return;
        case tagPair(Tag::Rat32, Tag::Int64):
        case tagPair(Tag::Rat64, Tag::Int64):
        case tagPair(Tag::BigInt, Tag::Int64):
        case tagPair(Tag::BigRat, Tag::Int64):
            addI64(-rhs.s.i64);
            return;
        case tagPair(Tag::Int64, Tag::Rat32):
        case tagPair(Tag::Rat64, Tag::Rat32):
        case tagPair(Tag::BigInt, Tag::Rat32):
        case tagPair(Tag::BigRat, Tag::Rat32):
            addRat64(-rhs.s.r32.num, static_cast<uint64_t>(rhs.s.r32.den));
            return;
        case tagPair(Tag::Int32, Tag::Rat64):
        case tagPair(Tag::Int64, Tag::Rat64):
        case tagPair(Tag::Rat32, Tag::Rat64):
        case tagPair(Tag::Rat64, Tag::Rat64):
        case tagPair(Tag::BigInt, Tag::Rat64):
        case tagPair(Tag::BigRat, Tag::Rat64):
            addRat64(-rhs.s.r64.num, rhs.s.r64.den);
            return;
        case tagPair(Tag::Int32, Tag::BigInt):
        case tagPair(Tag::Int64, Tag::BigInt):
        case tagPair(Tag::BigInt, Tag::BigInt):
            promoteToBigInt();
            mpz_sub(&s.z, &s.z, &rhs.s.z);
            return;
        case tagPair(Tag::Rat32, Tag::BigInt):
        case tagPair(Tag::Rat64, Tag::BigInt):
        case tagPair(Tag::BigRat, Tag::BigInt):
            subBigIntFromRat(rhs.s.z);
            return;
        case tagPair(Tag::Int32, Tag::BigRat):
        case tagPair(Tag::Int64, Tag::BigRat):
        case tagPair(Tag::Rat32, Tag::BigRat):
        case tagPair(Tag::Rat64, Tag::BigRat):
        case tagPair(Tag::BigInt, Tag::BigRat):
        case tagPair(Tag::BigRat, Tag::BigRat):
            promoteToBigRat();
            mpq_sub(&s.q, &s.q, &rhs.s.q);
            return;
        default:
            ASSERT(false);
            return;
    }
}

// ---------------------------------------------------------------------------
// Multiplication
// ---------------------------------------------------------------------------

void ExactReal::mulI64(int64_t rhs) {
    if(rhs == 1) return;
    if(rhs == 0){
        destroyBig();
        setInt32(0);
        return;
    }
    if(rhs == -1){
        negate();
        return;
    }

    switch(tag){
        case Tag::Int32: {
            if(rhs > INT32_MIN && rhs <= INT32_MAX){
                // 32-bit * 32-bit -> native 64-bit, guaranteed zero overflow.
                setInt64(static_cast<int64_t>(s.i32) * rhs);
                return;
            }
            s.i64 = s.i32;
            tag = Tag::Int64;
            [[fallthrough]];
        }
        case Tag::Int64: {
            const int64_t a = s.i64;
            const U128 p = mulU64(absI64(a), absI64(rhs));
            setU128Signed(p.hi, p.lo, (a < 0) != (rhs < 0));
            return;
        }
        case Tag::Rat32: {
            const Rat32Data r = s.r32;
            if(rhs > INT32_MIN && rhs <= INT32_MAX){
                const int64_t new_num = static_cast<int64_t>(r.num) * rhs;
                if(new_num > INT32_MIN && new_num <= INT32_MAX) [[likely]] {
                    s.r32.num = static_cast<int32_t>(new_num);
                }else{
                    setRat64(new_num, static_cast<uint64_t>(r.den));
                }
                return;
            }
            s.r64 = Rat64Data{r.num, static_cast<uint64_t>(r.den)};
            tag = Tag::Rat64;
            [[fallthrough]];
        }
        case Tag::Rat64: {
            const Rat64Data r = s.r64;
            const uint64_t rhs_mag = absI64(rhs);
            const U128 p = mulU64(absI64(r.num), rhs_mag);
            if(p.hi == 0 && p.lo <= static_cast<uint64_t>(INT64_MAX)) [[likely]] {
                const bool neg = (r.num < 0) != (rhs < 0);
                s.r64.num = neg ? -static_cast<int64_t>(p.lo) : static_cast<int64_t>(p.lo);
                return;
            }
            const uint64_t g = std::gcd(rhs_mag, r.den);
            const uint64_t new_den = r.den / g;
            const U128 p_red = mulU64(absI64(r.num), rhs_mag / g);
            if(p_red.hi == 0 && p_red.lo <= static_cast<uint64_t>(INT64_MAX)){
                const bool neg = (r.num < 0) != (rhs < 0);
                const int64_t new_num = neg ? -static_cast<int64_t>(p_red.lo) : static_cast<int64_t>(p_red.lo);
                setRat64Unreduced(new_num, new_den);
                return;
            }
            promoteToBigRat();
            [[fallthrough]];
        }
        case Tag::BigRat: {
            mpq_t tmp;
            mpzInitSetI64(mpq_numref(tmp), rhs);
            mpz_init_set_ui(mpq_denref(tmp), 1);
            mpq_mul(&s.q, &s.q, tmp);
            mpq_clear(tmp);
            return;
        }
        case Tag::BigInt: {
            mpz_t tmp;
            mpzInitSetI64(tmp, rhs);
            mpz_mul(&s.z, &s.z, tmp);
            mpz_clear(tmp);
            return;
        }
    }
}

void ExactReal::mulU64Signed(uint64_t mag, bool negative) {
    if(mag == 0){
        destroyBig();
        setInt32(0);
        return;
    }
    if(mag <= static_cast<uint64_t>(INT64_MAX)){
        const int64_t v = static_cast<int64_t>(mag);
        mulI64(negative ? -v : v);
        return;
    }
    mpz_t tmp;
    mpzInitSetSignedU64(tmp, mag, negative);
    mulBigInt(*tmp);
    mpz_clear(tmp);
}

void ExactReal::mulRat32(int32_t num, int32_t den) {
    ASSERT(num != 0 && num != INT32_MIN && den >= 1);
    if(tag == Tag::Int32){
        const int32_t v = s.i32;
        if(v == 0) return;
        const int64_t new_num = static_cast<int64_t>(v) * static_cast<int64_t>(num);
        if(new_num > INT32_MIN && new_num <= INT32_MAX) [[likely]] {
            s.r32 = Rat32Data{static_cast<int32_t>(new_num), den};
            tag = Tag::Rat32;
        }else{
            setRat64(new_num, static_cast<uint64_t>(den));
        }
        return;
    }
    if(tag == Tag::Rat32){
        const Rat32Data a = s.r32;
        const int64_t new_num = static_cast<int64_t>(a.num) * static_cast<int64_t>(num);
        const uint64_t new_den = static_cast<uint64_t>(a.den) * static_cast<uint64_t>(den);
        if(new_num > INT32_MIN && new_num <= INT32_MAX && new_den <= static_cast<uint64_t>(INT32_MAX)) [[likely]] {
            s.r32 = Rat32Data{static_cast<int32_t>(new_num), static_cast<int32_t>(new_den)};
            return;
        }
        // Only reduce when crossing out of 32-bit tier (collapses telescoping products back to Rat32).
        setRat64(new_num, new_den);
        return;
    }
    mulRat64(num, static_cast<uint64_t>(den));
}

void ExactReal::mulRat64(int64_t num, uint64_t den) {
    ASSERT(num != 0 && num != INT64_MIN && den >= 1);
    switch(tag){
        case Tag::Int32:
            s.i64 = s.i32;
            tag = Tag::Int64;
            [[fallthrough]];
        case Tag::Int64: {
            const int64_t a = s.i64;
            if(a == 0) return;
            const U128 p = mulU64(absI64(a), absI64(num));
            if(p.hi == 0 && p.lo <= static_cast<uint64_t>(INT64_MAX)) [[likely]] {
                const bool neg = (a < 0) != (num < 0);
                setRat64Unreduced(neg ? -static_cast<int64_t>(p.lo) : static_cast<int64_t>(p.lo), den);
                return;
            }
            const uint64_t g = std::gcd(absI64(a), den);
            const uint64_t new_den = den / g;
            const U128 p_red = mulU64(absI64(a) / g, absI64(num));
            if(p_red.hi == 0 && p_red.lo <= static_cast<uint64_t>(INT64_MAX)){
                const bool neg = (a < 0) != (num < 0);
                const int64_t new_num = neg ? -static_cast<int64_t>(p_red.lo) : static_cast<int64_t>(p_red.lo);
                setRat64Unreduced(new_num, new_den);
                return;
            }
            promoteToBigRat();
            break;
        }
        case Tag::Rat32:
            s.r64 = Rat64Data{s.r32.num, static_cast<uint64_t>(s.r32.den)};
            tag = Tag::Rat64;
            [[fallthrough]];
        case Tag::Rat64: {
            const Rat64Data a = s.r64;
            const U128 raw_den = mulU64(a.den, den);
            const U128 raw_num = mulU64(absI64(a.num), absI64(num));
            if(raw_den.hi == 0 && raw_num.hi == 0 && raw_num.lo <= static_cast<uint64_t>(INT64_MAX)) [[likely]] {
                const bool neg = (a.num < 0) != (num < 0);
                setRat64Unreduced(neg ? -static_cast<int64_t>(raw_num.lo) : static_cast<int64_t>(raw_num.lo), raw_den.lo);
                return;
            }
            // Overflow: reduce `a` first, then cross-reduce before promoting to BigRat.
            reduce();
            if(tag != Tag::Rat64){
                mulRat64(num, den);
                return;
            }
            const Rat64Data ra = s.r64;
            const uint64_t g1 = std::gcd(absI64(ra.num), den);
            const uint64_t g2 = std::gcd(absI64(num), ra.den);
            const U128 new_den_128 = mulU64(ra.den / g2, den / g1);
            const U128 new_num_128 = mulU64(absI64(ra.num) / g1, absI64(num) / g2);
            if(new_den_128.hi == 0 && new_num_128.hi == 0 &&
               new_num_128.lo <= static_cast<uint64_t>(INT64_MAX)){
                const bool neg = (ra.num < 0) != (num < 0);
                const int64_t new_num = neg ? -static_cast<int64_t>(new_num_128.lo)
                                            : static_cast<int64_t>(new_num_128.lo);
                setRat64Unreduced(new_num, new_den_128.lo);
                return;
            }
            promoteToBigRat();
            break;
        }
        case Tag::BigInt:
            promoteToBigRat();
            break;
        case Tag::BigRat:
            break;
    }

    mpq_t tmp;
    mpqInitSetRat64(tmp, num, den);
    mpq_canonicalize(tmp);
    mpq_mul(&s.q, &s.q, tmp);
    mpq_clear(tmp);
}

void ExactReal::mulBigInt(const __mpz_struct& rhs) {
    if(isZero()) return;
    if(mpz_sgn(&rhs) == 0){
        destroyBig();
        setInt32(0);
        return;
    }
    if(tag == Tag::Int32 || tag == Tag::Int64 || tag == Tag::BigInt){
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
        setInt32(0);
        return;
    }
    promoteToBigRat();
    mpq_mul(&s.q, &s.q, &rhs);
}

KICAS_NOINLINE void ExactReal::mulRatU64Big(uint64_t num, uint64_t den, bool negative) {
    if(isZero()) return;
    promoteToBigRat();
    mpq_t tmp;
    mpzInitSetSignedU64(mpq_numref(tmp), num, negative);
    mpz_init_set_u64(mpq_denref(tmp), den);
    mpq_mul(&s.q, &s.q, tmp);
    mpq_clear(tmp);
}

void ExactReal::mul(const ExactReal& rhs) {
    switch(tagPair(tag, rhs.tag)){
        case tagPair(Tag::Int32, Tag::Int32):
            setInt64(static_cast<int64_t>(s.i32) * static_cast<int64_t>(rhs.s.i32));
            return;
        case tagPair(Tag::Int32, Tag::Int64):
            s.i64 = s.i32;
            tag = Tag::Int64;
            [[fallthrough]];
        case tagPair(Tag::Int64, Tag::Int64): {
            const int64_t a = s.i64;
            const int64_t b = rhs.s.i64;
            const U128 p = mulU64(absI64(a), absI64(b));
            setU128Signed(p.hi, p.lo, (a < 0) != (b < 0));
            return;
        }
        case tagPair(Tag::Int64, Tag::Int32): {
            const int64_t a = s.i64;
            const int64_t b = rhs.s.i32;
            if(b == 0){ setInt32(0); return; }
            const U128 p = mulU64(absI64(a), absI64(b));
            setU128Signed(p.hi, p.lo, (a < 0) != (b < 0));
            return;
        }
        case tagPair(Tag::Int32, Tag::Rat32):
        case tagPair(Tag::Rat32, Tag::Rat32):
            mulRat32(rhs.s.r32.num, rhs.s.r32.den);
            return;
        case tagPair(Tag::Rat32, Tag::Int32):
        case tagPair(Tag::Rat64, Tag::Int32):
        case tagPair(Tag::BigInt, Tag::Int32):
        case tagPair(Tag::BigRat, Tag::Int32):
            mulI64(rhs.s.i32);
            return;
        case tagPair(Tag::Rat32, Tag::Int64):
        case tagPair(Tag::Rat64, Tag::Int64):
        case tagPair(Tag::BigInt, Tag::Int64):
        case tagPair(Tag::BigRat, Tag::Int64):
            mulI64(rhs.s.i64);
            return;
        case tagPair(Tag::Int64, Tag::Rat32):
        case tagPair(Tag::Rat64, Tag::Rat32):
        case tagPair(Tag::BigInt, Tag::Rat32):
        case tagPair(Tag::BigRat, Tag::Rat32):
            mulRat64(rhs.s.r32.num, static_cast<uint64_t>(rhs.s.r32.den));
            return;
        case tagPair(Tag::Int32, Tag::Rat64):
        case tagPair(Tag::Int64, Tag::Rat64):
        case tagPair(Tag::Rat32, Tag::Rat64):
        case tagPair(Tag::Rat64, Tag::Rat64):
        case tagPair(Tag::BigInt, Tag::Rat64):
        case tagPair(Tag::BigRat, Tag::Rat64):
            mulRat64(rhs.s.r64.num, rhs.s.r64.den);
            return;
        case tagPair(Tag::Int32, Tag::BigInt):
        case tagPair(Tag::Int64, Tag::BigInt):
        case tagPair(Tag::BigInt, Tag::BigInt):
            if(isZero()) return;
            if(mpz_sgn(&rhs.s.z) == 0){ destroyBig(); setInt32(0); return; }
            promoteToBigInt();
            mpz_mul(&s.z, &s.z, &rhs.s.z);
            return;
        case tagPair(Tag::Rat32, Tag::BigInt):
        case tagPair(Tag::Rat64, Tag::BigInt):
        case tagPair(Tag::BigRat, Tag::BigInt):
            mulBigInt(rhs.s.z);
            return;
        case tagPair(Tag::Int32, Tag::BigRat):
        case tagPair(Tag::Int64, Tag::BigRat):
        case tagPair(Tag::Rat32, Tag::BigRat):
        case tagPair(Tag::Rat64, Tag::BigRat):
        case tagPair(Tag::BigInt, Tag::BigRat):
        case tagPair(Tag::BigRat, Tag::BigRat):
            mulBigRat(rhs.s.q);
            return;
        default:
            ASSERT(false);
            return;
    }
}

void ExactReal::div(const ExactReal& rhs) {
    ASSERT(!rhs.isZero());
    if(isZero()) return;
    switch(rhs.tag){
        case Tag::Int32: {
            const int32_t v = rhs.s.i32;
            const uint32_t mag = absI32(v);
            if(mag == 1){ if(v < 0) negate(); }
            else mulRat32(v < 0 ? -1 : 1, static_cast<int32_t>(mag));
            break;
        }
        case Tag::Int64: {
            const int64_t v = rhs.s.i64;
            mulRat64(v < 0 ? -1 : 1, absI64(v));
            break;
        }
        case Tag::Rat32: {
            const Rat32Data r = rhs.s.r32;
            const uint32_t mag = absI32(r.num);
            if(mag == 1) mulI64(r.num < 0 ? -r.den : r.den);
            else mulRat32(r.num < 0 ? -r.den : r.den, static_cast<int32_t>(mag));
            break;
        }
        case Tag::Rat64: {
            const Rat64Data r = rhs.s.r64;
            const uint64_t mag = absI64(r.num);
            if(r.den <= static_cast<uint64_t>(INT64_MAX)){
                const int64_t inv_num = r.num < 0 ? -static_cast<int64_t>(r.den) : static_cast<int64_t>(r.den);
                if(mag == 1) mulI64(inv_num);
                else mulRat64(inv_num, mag);
            }else{
                promoteToBigRat();
                mpq_t tmp;
                mpqInitSetRat64(tmp, r.num, r.den);
                mpq_canonicalize(tmp);
                mpq_div(&s.q, &s.q, tmp);
                mpq_clear(tmp);
            }
            break;
        }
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
// Direct Node Folding (single-switch dense double dispatch: tag x node.type)
// ---------------------------------------------------------------------------

void ExactReal::addNodeSlow(const Node::Metadata& node) {
    using namespace Node;
    ASSERT(static_cast<uint32_t>(node.type) - static_cast<uint32_t>(TypeZero) <= 6U);

    switch(nodePair(tag, node.type)){
        case nodePair(Tag::Int32,  TypeZero):
        case nodePair(Tag::Rat32,  TypeZero):
        case nodePair(Tag::Int64,  TypeZero):
        case nodePair(Tag::Rat64,  TypeZero):
        case nodePair(Tag::BigInt, TypeZero):
        case nodePair(Tag::BigRat, TypeZero):
            return;

        // ---- Int32 + Node ----
        case nodePair(Tag::Int32, TypeIntNativePos):
            addU64Signed(NativeIntegerNode::downcast(node).payload, false);
            return;
        case nodePair(Tag::Int32, TypeIntNativeNeg):
            addU64Signed(NativeIntegerNode::downcast(node).payload, true);
            return;
        case nodePair(Tag::Int32, TypeRatNativePos): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(p.num <= static_cast<uint64_t>(INT32_MAX) && p.den <= static_cast<uint64_t>(INT32_MAX)) [[likely]] {
                const int64_t n = static_cast<int64_t>(s.i32) * static_cast<int64_t>(p.den) + static_cast<int64_t>(p.num);
                if(n > INT32_MIN && n <= INT32_MAX){
                    if(n == 0) setInt32(0);
                    else { s.r32 = Rat32Data{static_cast<int32_t>(n), static_cast<int32_t>(p.den)}; tag = Tag::Rat32; }
                }else{
                    setRat64(n, p.den);
                }
            }else if(p.num <= static_cast<uint64_t>(INT64_MAX)){
                addRat64(static_cast<int64_t>(p.num), p.den);
            }else{
                addRatU64Big(p.num, p.den, false);
            }
            return;
        }
        case nodePair(Tag::Int32, TypeRatNativeNeg): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(p.num <= static_cast<uint64_t>(INT32_MAX) && p.den <= static_cast<uint64_t>(INT32_MAX)) [[likely]] {
                const int64_t n = static_cast<int64_t>(s.i32) * static_cast<int64_t>(p.den) - static_cast<int64_t>(p.num);
                if(n > INT32_MIN && n <= INT32_MAX){
                    if(n == 0) setInt32(0);
                    else { s.r32 = Rat32Data{static_cast<int32_t>(n), static_cast<int32_t>(p.den)}; tag = Tag::Rat32; }
                }else{
                    setRat64(n, p.den);
                }
            }else if(p.num <= static_cast<uint64_t>(INT64_MAX)){
                addRat64(-static_cast<int64_t>(p.num), p.den);
            }else{
                addRatU64Big(p.num, p.den, true);
            }
            return;
        }

        // ---- Int64 + Node ----
        case nodePair(Tag::Int64, TypeIntNativePos): {
            const uint64_t mag = NativeIntegerNode::downcast(node).payload;
            if(mag <= static_cast<uint64_t>(INT64_MAX)) [[likely]] {
                const int64_t a = s.i64;
                if(a >= 0){
                    const uint64_t sum = static_cast<uint64_t>(a) + mag;
                    if(sum <= static_cast<uint64_t>(INT64_MAX)) [[likely]] s.i64 = static_cast<int64_t>(sum);
                    else setU64Signed(sum, false);
                }else{
                    setInt64(a + static_cast<int64_t>(mag));
                }
            }else{
                addU64Signed(mag, false);
            }
            return;
        }
        case nodePair(Tag::Int64, TypeIntNativeNeg): {
            const uint64_t mag = NativeIntegerNode::downcast(node).payload;
            if(mag <= static_cast<uint64_t>(INT64_MAX)) [[likely]] {
                const int64_t a = s.i64;
                if(a < 0){
                    const uint64_t sum = absI64(a) + mag;
                    if(sum <= static_cast<uint64_t>(INT64_MAX)) [[likely]] s.i64 = -static_cast<int64_t>(sum);
                    else setU64Signed(sum, true);
                }else{
                    setInt64(a - static_cast<int64_t>(mag));
                }
            }else{
                addU64Signed(mag, true);
            }
            return;
        }
        case nodePair(Tag::Int64, TypeRatNativePos): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(p.num <= static_cast<uint64_t>(INT64_MAX)) addRat64(static_cast<int64_t>(p.num), p.den);
            else addRatU64Big(p.num, p.den, false);
            return;
        }
        case nodePair(Tag::Int64, TypeRatNativeNeg): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(p.num <= static_cast<uint64_t>(INT64_MAX)) addRat64(-static_cast<int64_t>(p.num), p.den);
            else addRatU64Big(p.num, p.den, true);
            return;
        }

        // ---- Rat32 + Node ----
        case nodePair(Tag::Rat32, TypeIntNativePos): {
            const uint64_t mag = NativeIntegerNode::downcast(node).payload;
            if(mag <= static_cast<uint64_t>(INT32_MAX)) [[likely]] {
                const Rat32Data r = s.r32;
                const int64_t n = static_cast<int64_t>(r.num) + static_cast<int64_t>(mag) * static_cast<int64_t>(r.den);
                if(n > INT32_MIN && n <= INT32_MAX){
                    if(n == 0) setInt32(0);
                    else s.r32.num = static_cast<int32_t>(n);
                }else{
                    setRat64(n, static_cast<uint64_t>(r.den));
                }
            }else{
                addU64Signed(mag, false);
            }
            return;
        }
        case nodePair(Tag::Rat32, TypeIntNativeNeg): {
            const uint64_t mag = NativeIntegerNode::downcast(node).payload;
            if(mag <= static_cast<uint64_t>(INT32_MAX)) [[likely]] {
                const Rat32Data r = s.r32;
                const int64_t n = static_cast<int64_t>(r.num) - static_cast<int64_t>(mag) * static_cast<int64_t>(r.den);
                if(n > INT32_MIN && n <= INT32_MAX){
                    if(n == 0) setInt32(0);
                    else s.r32.num = static_cast<int32_t>(n);
                }else{
                    setRat64(n, static_cast<uint64_t>(r.den));
                }
            }else{
                addU64Signed(mag, true);
            }
            return;
        }
        case nodePair(Tag::Rat32, TypeRatNativePos): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(p.num <= static_cast<uint64_t>(INT32_MAX) && p.den <= static_cast<uint64_t>(INT32_MAX)) [[likely]] {
                const Rat32Data a = s.r32;
                const int32_t b_den = static_cast<int32_t>(p.den);
                if(a.den == b_den){
                    const int64_t sum = static_cast<int64_t>(a.num) + static_cast<int64_t>(p.num);
                    if(sum == 0){ setInt32(0); return; }
                    if(sum > INT32_MIN && sum <= INT32_MAX) [[likely]] { s.r32.num = static_cast<int32_t>(sum); return; }
                    setRat64(sum, p.den);
                    return;
                }
                const int64_t n = static_cast<int64_t>(a.num) * static_cast<int64_t>(b_den)
                                + static_cast<int64_t>(p.num) * static_cast<int64_t>(a.den);
                if(n == 0){ setInt32(0); return; }
                const uint64_t d = static_cast<uint64_t>(a.den) * p.den;
                if(n > INT32_MIN && n <= INT32_MAX && d <= static_cast<uint64_t>(INT32_MAX)) [[likely]] {
                    s.r32 = Rat32Data{static_cast<int32_t>(n), static_cast<int32_t>(d)};
                    return;
                }
                setRat64(n, d);
            }else if(p.num <= static_cast<uint64_t>(INT64_MAX)){
                addRat64(static_cast<int64_t>(p.num), p.den);
            }else{
                addRatU64Big(p.num, p.den, false);
            }
            return;
        }
        case nodePair(Tag::Rat32, TypeRatNativeNeg): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(p.num <= static_cast<uint64_t>(INT32_MAX) && p.den <= static_cast<uint64_t>(INT32_MAX)) [[likely]] {
                const Rat32Data a = s.r32;
                const int32_t b_den = static_cast<int32_t>(p.den);
                if(a.den == b_den){
                    const int64_t sum = static_cast<int64_t>(a.num) - static_cast<int64_t>(p.num);
                    if(sum == 0){ setInt32(0); return; }
                    if(sum > INT32_MIN && sum <= INT32_MAX) [[likely]] { s.r32.num = static_cast<int32_t>(sum); return; }
                    setRat64(sum, p.den);
                    return;
                }
                const int64_t n = static_cast<int64_t>(a.num) * static_cast<int64_t>(b_den)
                                - static_cast<int64_t>(p.num) * static_cast<int64_t>(a.den);
                if(n == 0){ setInt32(0); return; }
                const uint64_t d = static_cast<uint64_t>(a.den) * p.den;
                if(n > INT32_MIN && n <= INT32_MAX && d <= static_cast<uint64_t>(INT32_MAX)) [[likely]] {
                    s.r32 = Rat32Data{static_cast<int32_t>(n), static_cast<int32_t>(d)};
                    return;
                }
                setRat64(n, d);
            }else if(p.num <= static_cast<uint64_t>(INT64_MAX)){
                addRat64(-static_cast<int64_t>(p.num), p.den);
            }else{
                addRatU64Big(p.num, p.den, true);
            }
            return;
        }

        // ---- Rat64 + Node ----
        case nodePair(Tag::Rat64, TypeIntNativePos): {
            const uint64_t mag = NativeIntegerNode::downcast(node).payload;
            if(mag <= static_cast<uint64_t>(INT64_MAX)) [[likely]] {
                const Rat64Data r = s.r64;
                const I64Checked res = tryAddSignedProductsToI64(r.num, 1ULL, static_cast<int64_t>(mag), r.den);
                if(res.ok) [[likely]] {
                    setRat64Unreduced(res.val, r.den);
                    return;
                }
            }
            addU64Signed(mag, false);
            return;
        }
        case nodePair(Tag::Rat64, TypeIntNativeNeg): {
            const uint64_t mag = NativeIntegerNode::downcast(node).payload;
            if(mag <= static_cast<uint64_t>(INT64_MAX)) [[likely]] {
                const Rat64Data r = s.r64;
                const I64Checked res = tryAddSignedProductsToI64(r.num, 1ULL, -static_cast<int64_t>(mag), r.den);
                if(res.ok) [[likely]] {
                    setRat64Unreduced(res.val, r.den);
                    return;
                }
            }
            addU64Signed(mag, true);
            return;
        }
        case nodePair(Tag::Rat64, TypeRatNativePos): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(p.num <= static_cast<uint64_t>(INT64_MAX)) [[likely]] {
                const Rat64Data a = s.r64;
                const int64_t b_num = static_cast<int64_t>(p.num);
                if(a.den == p.den){
                    if(a.num < 0){
                        const int64_t sum = a.num + b_num;
                        if(sum == 0) setInt32(0);
                        else s.r64.num = sum;
                        return;
                    }
                    const uint64_t sum_mag = static_cast<uint64_t>(a.num) + p.num;
                    if(sum_mag <= static_cast<uint64_t>(INT64_MAX)) [[likely]] {
                        s.r64.num = static_cast<int64_t>(sum_mag);
                        return;
                    }
                }
                addRat64(b_num, p.den);
            }else{
                addRatU64Big(p.num, p.den, false);
            }
            return;
        }
        case nodePair(Tag::Rat64, TypeRatNativeNeg): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(p.num <= static_cast<uint64_t>(INT64_MAX)) [[likely]] {
                const Rat64Data a = s.r64;
                const int64_t b_num = -static_cast<int64_t>(p.num);
                if(a.den == p.den){
                    if(a.num >= 0){
                        const int64_t sum = a.num + b_num;
                        if(sum == 0) setInt32(0);
                        else s.r64.num = sum;
                        return;
                    }
                    const uint64_t sum_mag = absI64(a.num) + p.num;
                    if(sum_mag <= static_cast<uint64_t>(INT64_MAX)) [[likely]] {
                        s.r64.num = -static_cast<int64_t>(sum_mag);
                        return;
                    }
                }
                addRat64(b_num, p.den);
            }else{
                addRatU64Big(p.num, p.den, true);
            }
            return;
        }

        // ---- BigInt / BigRat + Native Node ----
        case nodePair(Tag::BigInt, TypeIntNativePos):
        case nodePair(Tag::BigRat, TypeIntNativePos):
            addU64Signed(NativeIntegerNode::downcast(node).payload, false);
            return;
        case nodePair(Tag::BigInt, TypeIntNativeNeg):
        case nodePair(Tag::BigRat, TypeIntNativeNeg):
            addU64Signed(NativeIntegerNode::downcast(node).payload, true);
            return;
        case nodePair(Tag::BigInt, TypeRatNativePos):
        case nodePair(Tag::BigRat, TypeRatNativePos): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            addRatU64Big(p.num, p.den, false);
            return;
        }
        case nodePair(Tag::BigInt, TypeRatNativeNeg):
        case nodePair(Tag::BigRat, TypeRatNativeNeg): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            addRatU64Big(p.num, p.den, true);
            return;
        }

        // ---- Any + BigInt / BigRat Node ----
        case nodePair(Tag::Int32,  TypeIntBig):
        case nodePair(Tag::Int64,  TypeIntBig):
        case nodePair(Tag::BigInt, TypeIntBig):
            promoteToBigInt();
            mpz_add(&s.z, &s.z, &BigIntegerNode::downcast(node).payload);
            return;
        case nodePair(Tag::Rat32,  TypeIntBig):
        case nodePair(Tag::Rat64,  TypeIntBig):
        case nodePair(Tag::BigRat, TypeIntBig):
            addBigInt(BigIntegerNode::downcast(node).payload);
            return;
        case nodePair(Tag::Int32,  TypeRatBig):
        case nodePair(Tag::Rat32,  TypeRatBig):
        case nodePair(Tag::Int64,  TypeRatBig):
        case nodePair(Tag::Rat64,  TypeRatBig):
        case nodePair(Tag::BigInt, TypeRatBig):
        case nodePair(Tag::BigRat, TypeRatBig):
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
        case nodePair(Tag::Int32,  TypeZero):
        case nodePair(Tag::Rat32,  TypeZero):
        case nodePair(Tag::Int64,  TypeZero):
        case nodePair(Tag::Rat64,  TypeZero):
        case nodePair(Tag::BigInt, TypeZero):
        case nodePair(Tag::BigRat, TypeZero):
            destroyBig();
            setInt32(0);
            return;

        // ---- Rat32 * RatNative (most common rational fold) ----
        case nodePair(Tag::Rat32, TypeRatNativePos): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(p.num <= static_cast<uint64_t>(INT32_MAX) && p.den <= static_cast<uint64_t>(INT32_MAX)) [[likely]] {
                const Rat32Data a = s.r32;
                const int64_t n = static_cast<int64_t>(a.num) * static_cast<int64_t>(p.num);
                const uint64_t d = static_cast<uint64_t>(a.den) * p.den;
                if(n > INT32_MIN && n <= INT32_MAX && d <= static_cast<uint64_t>(INT32_MAX)) [[likely]] {
                    s.r32 = Rat32Data{static_cast<int32_t>(n), static_cast<int32_t>(d)};
                    return;
                }
                setRat64(n, d);
            }else if(p.num <= static_cast<uint64_t>(INT64_MAX)){
                mulRat64(static_cast<int64_t>(p.num), p.den);
            }else{
                mulRatU64Big(p.num, p.den, false);
            }
            return;
        }
        case nodePair(Tag::Rat32, TypeRatNativeNeg): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(p.num <= static_cast<uint64_t>(INT32_MAX) && p.den <= static_cast<uint64_t>(INT32_MAX)) [[likely]] {
                const Rat32Data a = s.r32;
                const int64_t n = static_cast<int64_t>(a.num) * -static_cast<int64_t>(p.num);
                const uint64_t d = static_cast<uint64_t>(a.den) * p.den;
                if(n > INT32_MIN && n <= INT32_MAX && d <= static_cast<uint64_t>(INT32_MAX)) [[likely]] {
                    s.r32 = Rat32Data{static_cast<int32_t>(n), static_cast<int32_t>(d)};
                    return;
                }
                setRat64(n, d);
            }else if(p.num <= static_cast<uint64_t>(INT64_MAX)){
                mulRat64(-static_cast<int64_t>(p.num), p.den);
            }else{
                mulRatU64Big(p.num, p.den, true);
            }
            return;
        }
        case nodePair(Tag::Int32, TypeRatNativePos): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(p.num <= static_cast<uint64_t>(INT32_MAX) && p.den <= static_cast<uint64_t>(INT32_MAX)) [[likely]] {
                if(s.i32 == 0) return;
                const int64_t n = static_cast<int64_t>(s.i32) * static_cast<int64_t>(p.num);
                if(n > INT32_MIN && n <= INT32_MAX) [[likely]] {
                    s.r32 = Rat32Data{static_cast<int32_t>(n), static_cast<int32_t>(p.den)};
                    tag = Tag::Rat32;
                }else{
                    setRat64(n, p.den);
                }
            }else if(p.num <= static_cast<uint64_t>(INT64_MAX)){
                mulRat64(static_cast<int64_t>(p.num), p.den);
            }else{
                mulRatU64Big(p.num, p.den, false);
            }
            return;
        }
        case nodePair(Tag::Int32, TypeRatNativeNeg): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(p.num <= static_cast<uint64_t>(INT32_MAX) && p.den <= static_cast<uint64_t>(INT32_MAX)) [[likely]] {
                if(s.i32 == 0) return;
                const int64_t n = static_cast<int64_t>(s.i32) * -static_cast<int64_t>(p.num);
                if(n > INT32_MIN && n <= INT32_MAX) [[likely]] {
                    s.r32 = Rat32Data{static_cast<int32_t>(n), static_cast<int32_t>(p.den)};
                    tag = Tag::Rat32;
                }else{
                    setRat64(n, p.den);
                }
            }else if(p.num <= static_cast<uint64_t>(INT64_MAX)){
                mulRat64(-static_cast<int64_t>(p.num), p.den);
            }else{
                mulRatU64Big(p.num, p.den, true);
            }
            return;
        }

        // ---- Remaining Native Int / Rat cases ----
        case nodePair(Tag::Int32,  TypeIntNativePos):
        case nodePair(Tag::Rat32,  TypeIntNativePos):
        case nodePair(Tag::Int64,  TypeIntNativePos):
        case nodePair(Tag::Rat64,  TypeIntNativePos):
        case nodePair(Tag::BigInt, TypeIntNativePos):
        case nodePair(Tag::BigRat, TypeIntNativePos):
            mulU64Signed(NativeIntegerNode::downcast(node).payload, false);
            return;
        case nodePair(Tag::Int32,  TypeIntNativeNeg):
        case nodePair(Tag::Rat32,  TypeIntNativeNeg):
        case nodePair(Tag::Int64,  TypeIntNativeNeg):
        case nodePair(Tag::Rat64,  TypeIntNativeNeg):
        case nodePair(Tag::BigInt, TypeIntNativeNeg):
        case nodePair(Tag::BigRat, TypeIntNativeNeg):
            mulU64Signed(NativeIntegerNode::downcast(node).payload, true);
            return;
        case nodePair(Tag::Int64,  TypeRatNativePos):
        case nodePair(Tag::Rat64,  TypeRatNativePos):
        case nodePair(Tag::BigInt, TypeRatNativePos):
        case nodePair(Tag::BigRat, TypeRatNativePos): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(p.num <= static_cast<uint64_t>(INT64_MAX)) mulRat64(static_cast<int64_t>(p.num), p.den);
            else mulRatU64Big(p.num, p.den, false);
            return;
        }
        case nodePair(Tag::Int64,  TypeRatNativeNeg):
        case nodePair(Tag::Rat64,  TypeRatNativeNeg):
        case nodePair(Tag::BigInt, TypeRatNativeNeg):
        case nodePair(Tag::BigRat, TypeRatNativeNeg): {
            const NativeRational p = NativeRationalNode::downcast(node).payload;
            if(p.num <= static_cast<uint64_t>(INT64_MAX)) mulRat64(-static_cast<int64_t>(p.num), p.den);
            else mulRatU64Big(p.num, p.den, true);
            return;
        }
        case nodePair(Tag::Int32,  TypeIntBig):
        case nodePair(Tag::Rat32,  TypeIntBig):
        case nodePair(Tag::Int64,  TypeIntBig):
        case nodePair(Tag::Rat64,  TypeIntBig):
        case nodePair(Tag::BigInt, TypeIntBig):
        case nodePair(Tag::BigRat, TypeIntBig):
            mulBigInt(BigIntegerNode::downcast(node).payload);
            return;
        case nodePair(Tag::Int32,  TypeRatBig):
        case nodePair(Tag::Rat32,  TypeRatBig):
        case nodePair(Tag::Int64,  TypeRatBig):
        case nodePair(Tag::Rat64,  TypeRatBig):
        case nodePair(Tag::BigInt, TypeRatBig):
        case nodePair(Tag::BigRat, TypeRatBig):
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
        case Tag::Int32: {
            const int32_t v = s.i32;
            return (v >= 0) ? Integer::memoiseIntPositive(static_cast<uint64_t>(v), pool)
                            : Integer::memoiseIntNegative(absI32(v), pool);
        }
        case Tag::Int64: {
            const int64_t v = s.i64;
            return (v >= 0) ? Integer::memoiseIntPositive(static_cast<uint64_t>(v), pool)
                            : Integer::memoiseIntNegative(absI64(v), pool);
        }
        case Tag::Rat32: {
            const Rat32Data r = s.r32;
            const NativeRational nat(absI32(r.num), static_cast<uint64_t>(r.den));
            return (r.num >= 0) ? Rational::memoiseRationalPositive(nat, pool)
                                : Rational::memoiseRationalNegative(nat, pool);
        }
        case Tag::Rat64: {
            const Rat64Data r = s.r64;
            const NativeRational nat(absI64(r.num), r.den);
            return (r.num >= 0) ? Rational::memoiseRationalPositive(nat, pool)
                                : Rational::memoiseRationalNegative(nat, pool);
        }
        case Tag::BigInt: {
            const __mpz_struct owned = s.z;
            tag = Tag::Int32;
            s.i32 = 0;
            return Integer::memoiseIntWithOwnership(owned, pool);
        }
        case Tag::BigRat: {
            const __mpq_struct owned = s.q;
            tag = Tag::Int32;
            s.i32 = 0;
            return Rational::memoiseRatWithOwnership(owned, pool);
        }
    }

    ASSERT(false);
    return Integer::getStaticMemoisedPositive(0).metadata;
}

}  // namespace KiCAS2
