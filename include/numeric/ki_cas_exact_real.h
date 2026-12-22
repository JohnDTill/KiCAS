#ifndef KI_CAS_EXACT_REAL_H
#define KI_CAS_EXACT_REAL_H

#include "ki_cas_node_integers.h"
#include "ki_cas_node_template.h"
#include "ki_cas_test_hooks.h"

#include <cstdint>
#include <gmp.h>

namespace KiCAS2 {

/// Mutable, stack-friendly exact real number accumulator with a 10-state sign-in-tag ladder:
///   Int32Pos / Int32Neg -> Int64Pos / Int64Neg -> BigInt (__mpz_struct)
///   Rat32Pos / Rat32Neg -> Rat64Pos / Rat64Neg -> BigRat (__mpq_struct)
///
/// Design:
/// - Sign is folded into the tag for all native tiers (LSB = 1 iff negative), so magnitudes are
///   unsigned (`uint32_t` / `uint64_t`), matching `NativeIntegerNode` and `NativeRational` 1-to-1
///   with zero `abs()` calls and full unsigned dynamic range.
/// - Zero is canonically `Tag::Int32Pos` with `u32 == 0`.
/// - **Delayed normalisation:** `Rat32*` and `Rat64*` accumulate unreduced (`num >= 1, den >= 1`),
///   deferring `std::gcd` until a tier boundary would overflow, `reduce()` is called, or
///   `memoise(pool)` canonicalises the final result.
/// - `__mpz_struct` and `__mpq_struct` live directly in the union (no second-level heap wrapper).
/// - Single-switch dense double dispatch (`10 x 10` for `ExactReal`, `10 x 7` for `Node::Metadata`)
///   with cold GMP paths hoisted into `noinline` helpers.
class ExactReal {
public:
    enum class Tag : uint8_t {
        Int32Pos = 0,
        Int32Neg = 1,
        Rat32Pos = 2,
        Rat32Neg = 3,
        Int64Pos = 4,
        Int64Neg = 5,
        Rat64Pos = 6,
        Rat64Neg = 7,
        BigInt   = 8,
        BigRat   = 9,
    };

    struct Rat32Data {
        uint32_t num;  // >= 1 (may be unreduced with den)
        uint32_t den;  // >= 1
    };

    struct Rat64Data {
        uint64_t num;  // >= 1 (may be unreduced with den)
        uint64_t den;  // >= 1
    };

private:
    union Storage {
        uint32_t u32;
        Rat32Data r32;
        uint64_t u64;
        Rat64Data r64;
        __mpz_struct z;
        __mpq_struct q;

        constexpr Storage() noexcept : u32(0) {}
    };

    Storage s;
    Tag tag = Tag::Int32Pos;

    static constexpr bool isNativeNeg(Tag t) noexcept {
        return (static_cast<uint8_t>(t) & 1U) != 0U;
    }

    static constexpr Tag flipNativeSign(Tag t) noexcept {
        return static_cast<Tag>(static_cast<uint8_t>(t) ^ 1U);
    }

    void destroyBig() noexcept {
        if(tag == Tag::BigInt) mpz_clear(&s.z);
        else if(tag == Tag::BigRat) mpq_clear(&s.q);
    }

    void setZero() noexcept {
        s.u32 = 0;
        tag = Tag::Int32Pos;
    }

    void setU32(uint32_t mag, bool negative) noexcept {
        s.u32 = mag;
        tag = (negative && mag != 0) ? Tag::Int32Neg : Tag::Int32Pos;
    }

    void setU64(uint64_t mag, bool negative) NOEXCEPT_IN_RELEASE {
        ASSERT(tag != Tag::BigInt && tag != Tag::BigRat);
        if(mag <= UINT32_MAX) [[likely]] {
            setU32(static_cast<uint32_t>(mag), negative);
        }else{
            s.u64 = mag;
            tag = negative ? Tag::Int64Neg : Tag::Int64Pos;
        }
    }

    void setSignedI64(int64_t v) NOEXCEPT_IN_RELEASE {
        if(v >= 0){
            setU64(static_cast<uint64_t>(v), false);
        }else{
            const uint64_t mag = static_cast<uint64_t>(-(v + 1)) + 1ULL;
            setU64(mag, true);
        }
    }

    void setRatU64Unreduced(uint64_t num, uint64_t den, bool negative) NOEXCEPT_IN_RELEASE;
    void setRatU64(uint64_t num, uint64_t den, bool negative) NOEXCEPT_IN_RELEASE;
    void setRatU128(uint64_t hi, uint64_t lo, uint64_t den, bool negative);
    void setU128(uint64_t hi, uint64_t lo, bool negative);
    void promoteToBigInt();
    void promoteToBigRat();

    void addU64(uint64_t mag, bool negative);
    void addRat32(uint32_t num, uint32_t den, bool negative);
    void addRat64(uint64_t num, uint64_t den, bool negative);
    void addBigInt(const __mpz_struct& rhs);
    void addBigRat(const __mpq_struct& rhs);
    void addU64ToBig(uint64_t mag, bool negative);
    void addRatU64ToBig(uint64_t num, uint64_t den, bool negative);
    void subBigIntFromRat(const __mpz_struct& rhs);

    void mulU64Mag(uint64_t mag, bool negative);
    void mulRat32(uint32_t num, uint32_t den, bool negative);
    void mulRat64(uint64_t num, uint64_t den, bool negative);
    void mulBigInt(const __mpz_struct& rhs);
    void mulBigRat(const __mpq_struct& rhs);
    void mulU64ToBig(uint64_t mag, bool negative);
    void mulRatU64ToBig(uint64_t num, uint64_t den, bool negative);

    void addNodeSlow(const Node::Metadata& node);
    void mulNodeSlow(const Node::Metadata& node);

public:
    constexpr ExactReal() noexcept = default;

    explicit ExactReal(int32_t v) noexcept {
        if(v >= 0){
            s.u32 = static_cast<uint32_t>(v);
            tag = Tag::Int32Pos;
        }else{
            const uint32_t mag = static_cast<uint32_t>(-(v + 1)) + 1U;
            s.u32 = mag;
            tag = Tag::Int32Neg;
        }
    }

    explicit ExactReal(int64_t v) NOEXCEPT_IN_RELEASE { setSignedI64(v); }

    ExactReal(ExactReal&& other) noexcept : tag(other.tag) {
        switch(tag){
            case Tag::Int32Pos:
            case Tag::Int32Neg: s.u32 = other.s.u32; break;
            case Tag::Rat32Pos:
            case Tag::Rat32Neg: s.r32 = other.s.r32; break;
            case Tag::Int64Pos:
            case Tag::Int64Neg: s.u64 = other.s.u64; break;
            case Tag::Rat64Pos:
            case Tag::Rat64Neg: s.r64 = other.s.r64; break;
            case Tag::BigInt:   s.z   = other.s.z;   break;
            case Tag::BigRat:   s.q   = other.s.q;   break;
        }
        other.setZero();
    }

    ExactReal& operator=(ExactReal&& other) noexcept {
        if(this != &other){
            destroyBig();
            tag = other.tag;
            switch(tag){
                case Tag::Int32Pos:
                case Tag::Int32Neg: s.u32 = other.s.u32; break;
                case Tag::Rat32Pos:
                case Tag::Rat32Neg: s.r32 = other.s.r32; break;
                case Tag::Int64Pos:
                case Tag::Int64Neg: s.u64 = other.s.u64; break;
                case Tag::Rat64Pos:
                case Tag::Rat64Neg: s.r64 = other.s.r64; break;
                case Tag::BigInt:   s.z   = other.s.z;   break;
                case Tag::BigRat:   s.q   = other.s.q;   break;
            }
            other.setZero();
        }
        return *this;
    }

    ExactReal(const ExactReal&) = delete;
    ExactReal& operator=(const ExactReal&) = delete;

    ~ExactReal() noexcept { destroyBig(); }

    static ExactReal fromRational(int64_t num, uint64_t den);
    static ExactReal fromNode(const Node::Metadata& node);

    Tag getTag() const noexcept { return tag; }

    bool isZero() const noexcept {
        return (tag == Tag::Int32Pos && s.u32 == 0) ||
               (tag == Tag::BigInt && mpz_sgn(&s.z) == 0) ||
               (tag == Tag::BigRat && mpq_sgn(&s.q) == 0);
    }

    bool isOne() const noexcept {
        switch(tag){
            case Tag::Int32Pos: return s.u32 == 1;
            case Tag::Rat32Pos: return s.r32.num == s.r32.den;
            case Tag::Rat64Pos: return s.r64.num == s.r64.den;
            case Tag::BigInt:   return mpz_cmp_ui(&s.z, 1) == 0;
            case Tag::BigRat:   return mpz_cmp(&s.q._mp_num, &s.q._mp_den) == 0;
            default:            return false;
        }
    }

    bool isNegOne() const noexcept {
        switch(tag){
            case Tag::Int32Neg: return s.u32 == 1;
            case Tag::Rat32Neg: return s.r32.num == s.r32.den;
            case Tag::Rat64Neg: return s.r64.num == s.r64.den;
            case Tag::BigInt:   return mpz_cmp_si(&s.z, -1) == 0;
            case Tag::BigRat:   return mpz_sgn(&s.q._mp_num) < 0 && mpz_cmpabs(&s.q._mp_num, &s.q._mp_den) == 0;
            default:            return false;
        }
    }

    bool isNegative() const noexcept {
        if(tag < Tag::BigInt) return isNativeNeg(tag);
        return (tag == Tag::BigInt) ? (mpz_sgn(&s.z) < 0) : (mpq_sgn(&s.q) < 0);
    }

    bool isInteger() const noexcept {
        switch(tag){
            case Tag::Int32Pos:
            case Tag::Int32Neg:
            case Tag::Int64Pos:
            case Tag::Int64Neg:
            case Tag::BigInt:
                return true;
            case Tag::Rat32Pos:
            case Tag::Rat32Neg:
                return s.r32.den == 1 || (s.r32.num % s.r32.den == 0);
            case Tag::Rat64Pos:
            case Tag::Rat64Neg:
                return s.r64.den == 1 || (s.r64.num % s.r64.den == 0);
            case Tag::BigRat:
                return mpz_divisible_p(&s.q._mp_num, &s.q._mp_den) != 0;
        }
        return false;
    }

    /// Reduce an unreduced `Rat32*` / `Rat64*` to lowest terms (demoting to `Int32*`/`Int64*` if integral).
    void reduce() NOEXCEPT_IN_RELEASE;

    void negate() noexcept;
    void invert();

    void add(const ExactReal& rhs);
    void sub(const ExactReal& rhs);
    void mul(const ExactReal& rhs);
    void div(const ExactReal& rhs);

    ExactReal& operator+=(const ExactReal& rhs) { add(rhs); return *this; }
    ExactReal& operator-=(const ExactReal& rhs) { sub(rhs); return *this; }
    ExactReal& operator*=(const ExactReal& rhs) { mul(rhs); return *this; }
    ExactReal& operator/=(const ExactReal& rhs) { div(rhs); return *this; }

    /// Single-switch direct node folding (inline Int32 fast path + out-of-line slow path).
    void addNode(const Node::Metadata& node) {
        if(tag <= Tag::Int32Neg) [[likely]] {
            const uint32_t dt = static_cast<uint32_t>(node.type) - static_cast<uint32_t>(Node::TypeIntNativePos);
            if(dt <= 1U) [[likely]] {
                const uint64_t mag = Node::NativeIntegerNode::downcast(node).payload;
                if(mag <= UINT32_MAX) [[likely]] {
                    const uint32_t b = static_cast<uint32_t>(mag);
                    if((static_cast<uint32_t>(tag) ^ dt) == 0U){
                        const uint64_t sum = static_cast<uint64_t>(s.u32) + b;
                        if(sum <= UINT32_MAX) [[likely]] s.u32 = static_cast<uint32_t>(sum);
                        else { s.u64 = sum; tag = static_cast<Tag>(static_cast<uint8_t>(tag) + 4U); }
                    }else{
                        if(s.u32 >= b){
                            s.u32 -= b;
                            if(s.u32 == 0) tag = Tag::Int32Pos;
                        }else{
                            s.u32 = b - s.u32;
                            tag = flipNativeSign(tag);
                        }
                    }
                    return;
                }
            }
        }
        addNodeSlow(node);
    }

    void mulNode(const Node::Metadata& node) {
        if(tag <= Tag::Int32Neg) [[likely]] {
            const uint32_t dt = static_cast<uint32_t>(node.type) - static_cast<uint32_t>(Node::TypeIntNativePos);
            if(dt <= 1U) [[likely]] {
                const uint64_t mag = Node::NativeIntegerNode::downcast(node).payload;
                if(mag <= UINT32_MAX) [[likely]] {
                    const uint64_t prod = static_cast<uint64_t>(s.u32) * mag;
                    if(prod == 0){ setZero(); return; }
                    const uint8_t neg = (static_cast<uint8_t>(tag) ^ static_cast<uint8_t>(dt)) & 1U;
                    if(prod <= UINT32_MAX) [[likely]] {
                        s.u32 = static_cast<uint32_t>(prod);
                        tag = static_cast<Tag>(neg);
                    }else{
                        s.u64 = prod;
                        tag = static_cast<Tag>(static_cast<uint8_t>(Tag::Int64Pos) | neg);
                    }
                    return;
                }
            }
        }
        mulNodeSlow(node);
    }

    /// Canonicalise and memoise into `pool`. Consumes GMP ownership (resets `*this` to 0).
    const Node::Metadata& memoise(Node::NodePool& pool);
};

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_EXACT_REAL_H
