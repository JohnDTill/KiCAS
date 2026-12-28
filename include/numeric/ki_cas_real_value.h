#ifndef KI_CAS_REAL_VALUE_H
#define KI_CAS_REAL_VALUE_H

#include "ki_cas_native_float.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_template.h"
#include "ki_cas_test_hooks.h"

#include <cmath>
#include <cstdint>
#include <gmp.h>
#include <limits>

namespace KiCAS2 {

/// Mutable, stack-friendly real number accumulator with a 12-state sign-in-tag ladder:
///   Zero
///   Int32Pos / Int32Neg -> Int64Pos / Int64Neg -> BigInt (__mpz_struct)
///   Rat32Pos / Rat32Neg -> Rat64Pos / Rat64Neg -> BigRat (__mpq_struct)
///   Float (FloatingPoint, absorbing / sticky)
///
/// Design:
/// - `Tag::Zero` is its own tag, so all nonzero native tiers are strictly positive magnitudes
///   (`u32 >= 1`, `u64 > UINT32_MAX`, `num >= 1`, `den >= 1`) and multiplication can never shrink
///   or produce zero on nonzero operands.
/// - Sign is folded into the tag for all nonzero native tiers (`tag < Tag::Zero`, LSB = 1 iff
///   negative) and dispatched statically via `template<bool>` helpers in the jump tables.
/// - **Delayed normalisation:** `Rat32*` and `Rat64*` accumulate unreduced (`num >= 1, den >= 1`),
///   deferring `std::gcd` until a tier boundary would overflow, `reduce()` is called, or
///   `memoise(pool)` canonicalises the final result.
/// - `__mpz_struct`, `__mpq_struct`, and `FloatingPoint` live directly in the union.
/// - Single-switch dense double dispatch (`12 x 12` for `RealValue`, `12 x 8` for `Node::Metadata`)
///   with cold GMP and Float paths hoisted into `noinline` helpers.
class RealValue {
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
        Zero     = 8,
        BigInt   = 9,
        BigRat   = 10,
        Float    = 11,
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
        FloatingPoint fp;

        constexpr Storage() noexcept : u32(0) {}
    };

    Storage s;
    Tag tag = Tag::Zero;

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

    void setZero() noexcept { tag = Tag::Zero; }
    void clearToZero() noexcept { destroyBig(); setZero(); }
    void setFloat(FloatingPoint v) noexcept { s.fp = v; tag = Tag::Float; }
    void setBigIntCopy(const __mpz_struct& z) { mpz_init_set(&s.z, &z); tag = Tag::BigInt; }
    void setBigRatCopy(const __mpq_struct& q) { mpq_init(&s.q); mpq_set(&s.q, &q); tag = Tag::BigRat; }
    template<bool Neg> void setFromRat32(Rat32Data r) noexcept { s.r32 = r; tag = Neg ? Tag::Rat32Neg : Tag::Rat32Pos; }
    template<bool Neg> void setFromRat64(Rat64Data r) noexcept { s.r64 = r; tag = Neg ? Tag::Rat64Neg : Tag::Rat64Pos; }

    void normalizeBigIntZero() noexcept {
        if(mpz_sgn(&s.z) == 0){
            mpz_clear(&s.z);
            setZero();
        }
    }

    void normalizeBigRatZero() noexcept {
        if(mpq_sgn(&s.q) == 0){
            mpq_clear(&s.q);
            setZero();
        }
    }

    template<bool Neg>
    void setU32NonZero(uint32_t mag) NOEXCEPT_IN_RELEASE {
        ASSERT(mag != 0);
        s.u32 = mag;
        tag = Neg ? Tag::Int32Neg : Tag::Int32Pos;
    }

    template<bool Neg>
    void setU64NonZero(uint64_t mag) NOEXCEPT_IN_RELEASE {
        ASSERT(tag != Tag::BigInt && tag != Tag::BigRat);
        ASSERT(mag != 0);
        if(mag <= UINT32_MAX) [[likely]] {
            s.u32 = static_cast<uint32_t>(mag);
            tag = Neg ? Tag::Int32Neg : Tag::Int32Pos;
        }else{
            s.u64 = mag;
            tag = Neg ? Tag::Int64Neg : Tag::Int64Pos;
        }
    }

    template<bool Neg>
    void setU64(uint64_t mag) NOEXCEPT_IN_RELEASE {
        if(mag == 0) setZero();
        else setU64NonZero<Neg>(mag);
    }

    void setSignedI64(int64_t v) NOEXCEPT_IN_RELEASE {
        if(v > 0){
            setU64NonZero<false>(static_cast<uint64_t>(v));
        }else if(v < 0){
            const uint64_t mag = static_cast<uint64_t>(-(v + 1)) + 1ULL;
            setU64NonZero<true>(mag);
        }else{
            setZero();
        }
    }

    template<bool Neg> void setRatU64Unreduced(uint64_t num, uint64_t den) NOEXCEPT_IN_RELEASE;
    template<bool Neg> void setRatU64(uint64_t num, uint64_t den) NOEXCEPT_IN_RELEASE;
    template<bool Neg> void setU128NonZero(uint64_t hi, uint64_t lo);
    template<RationalPolicy Policy>
    void setRatU128(uint64_t hi, uint64_t lo, uint64_t den, bool negative);
    void promoteToBigInt();
    void promoteToBigRat();
    FloatingPoint convertBigToFloatAndClear() noexcept;
    FloatingPoint toFloatAndDestroy() noexcept;

    template<bool RhsNeg, RationalPolicy Policy> void addU64(uint64_t mag);
    template<bool RhsNeg, RationalPolicy Policy> void addRat32(uint32_t num, uint32_t den);
    template<bool RhsNeg, RationalPolicy Policy> void addRat64(uint64_t num, uint64_t den);
    template<RationalPolicy Policy> void addBigInt(const __mpz_struct& rhs);
    void addBigRat(const __mpq_struct& rhs);
    template<RationalPolicy Policy> void addU64ToBig(uint64_t mag, bool negative);
    template<RationalPolicy Policy> void addRatU64ToBig(uint64_t num, uint64_t den, bool negative);
    template<RationalPolicy Policy> void subBigIntFromRat(const __mpz_struct& rhs);

    template<bool RhsNeg, RationalPolicy Policy> void mulU64Mag(uint64_t mag);
    template<bool RhsNeg, RationalPolicy Policy> void mulRat32(uint32_t num, uint32_t den);
    template<bool RhsNeg, RationalPolicy Policy> void mulRat64(uint64_t num, uint64_t den);
    template<RationalPolicy Policy> void mulBigInt(const __mpz_struct& rhs);
    void mulBigRat(const __mpq_struct& rhs);
    template<RationalPolicy Policy> void mulU64ToBig(uint64_t mag, bool negative);
    template<RationalPolicy Policy> void mulRatU64ToBig(uint64_t num, uint64_t den, bool negative);

    template<bool Neg> void addInt32Same(uint32_t b);
    template<bool LhsNeg> void addInt32Opp(uint32_t b);
    template<bool Neg> void addInt64Same(uint64_t b);
    template<bool LhsNeg> void addInt64Opp(uint64_t b);
    void addBigIntDirect(const __mpz_struct& rhs);
    void addBigRatDirect(const __mpq_struct& rhs);
    template<bool ResNeg> void mulInt64Pair(uint64_t b);
    template<bool ResNeg> void mulRat32Pair(Rat32Data b);
    void mulZeroByFloat(FloatingPoint fp) noexcept;
    void mulFloatByZero() noexcept;
    template<bool Neg> void setZeroFromNodeRat(const Node::Metadata& node);
    template<bool RhsNeg, RationalPolicy Policy> void addInt32RatNode(const Node::Metadata& node);
    template<bool RhsNeg, RationalPolicy Policy> void addRat64Node(const Node::Metadata& node);
    template<bool RhsNeg, RationalPolicy Policy> void addRatU64NodeToBig(const Node::Metadata& node);
    template<bool RhsNeg, RationalPolicy Policy> void mulRat64Node(const Node::Metadata& node);

    template<bool LhsNeg, RationalPolicy Policy> void addRat32NodeSame(const Node::Metadata& node);
    template<bool LhsNeg, RationalPolicy Policy> void addRat32NodeOpp(const Node::Metadata& node);
    template<bool LhsNeg, RationalPolicy Policy> void addRat32IntNodeSame(uint64_t mag);
    template<bool LhsNeg, RationalPolicy Policy> void addRat32IntNodeOpp(uint64_t mag);
    template<bool LhsNeg, RationalPolicy Policy> void addRat64IntNodeSame(uint64_t mag);
    template<bool LhsNeg, RationalPolicy Policy> void addRat64IntNodeOpp(uint64_t mag);
    template<bool LhsNeg, RationalPolicy Policy> void addRat64NodeSame(const Node::Metadata& node);
    template<bool LhsNeg, RationalPolicy Policy> void addRat64NodeOpp(const Node::Metadata& node);
    template<bool ResNeg, bool RhsNeg, RationalPolicy Policy> void mulRat32Node(const Node::Metadata& node);
    template<bool ResNeg, bool RhsNeg, RationalPolicy Policy> void mulInt32RatNode(const Node::Metadata& node);

    void addNodeSlow(const Node::Metadata& node, RationalPolicy policy);
    void mulNodeSlow(const Node::Metadata& node, RationalPolicy policy);
    void addFloatNode(const Node::Metadata& node);
    void mulFloatNode(const Node::Metadata& node);
    void addToFloat(const RealValue& rhs);
    void mulToFloat(const RealValue& rhs);

public:
    constexpr RealValue() noexcept = default;

    explicit RealValue(int32_t v) noexcept {
        if(v > 0){
            s.u32 = static_cast<uint32_t>(v);
            tag = Tag::Int32Pos;
        }else if(v < 0){
            s.u32 = static_cast<uint32_t>(-(v + 1)) + 1U;
            tag = Tag::Int32Neg;
        }else{
            tag = Tag::Zero;
        }
    }

    explicit RealValue(int64_t v) NOEXCEPT_IN_RELEASE { setSignedI64(v); }

    explicit RealValue(FloatingPoint v) noexcept {
        s.fp = v;
        tag = Tag::Float;
    }

    RealValue(RealValue&& other) noexcept : tag(other.tag) {
        switch(tag){
            case Tag::Int32Pos:
            case Tag::Int32Neg: s.u32 = other.s.u32; break;
            case Tag::Rat32Pos:
            case Tag::Rat32Neg: s.r32 = other.s.r32; break;
            case Tag::Int64Pos:
            case Tag::Int64Neg: s.u64 = other.s.u64; break;
            case Tag::Rat64Pos:
            case Tag::Rat64Neg: s.r64 = other.s.r64; break;
            case Tag::Zero:     break;
            case Tag::BigInt:   s.z   = other.s.z;   break;
            case Tag::BigRat:   s.q   = other.s.q;   break;
            case Tag::Float:    s.fp  = other.s.fp;  break;
        }
        other.setZero();
    }

    RealValue& operator=(RealValue&& other) noexcept {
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
                case Tag::Zero:     break;
                case Tag::BigInt:   s.z   = other.s.z;   break;
                case Tag::BigRat:   s.q   = other.s.q;   break;
                case Tag::Float:    s.fp  = other.s.fp;  break;
            }
            other.setZero();
        }
        return *this;
    }

    RealValue(const RealValue&) = delete;
    RealValue& operator=(const RealValue&) = delete;

    ~RealValue() noexcept { destroyBig(); }

    static RealValue fromRational(int64_t num, uint64_t den,
                                  RationalPolicy policy = RationalPolicy::ArbitraryPrecision);
    static RealValue fromNode(const Node::Metadata& node,
                              RationalPolicy policy = RationalPolicy::ArbitraryPrecision);

    Tag getTag() const noexcept { return tag; }

    bool isFloat() const noexcept { return tag == Tag::Float; }

    FloatingPoint toFloat() const noexcept;

    bool isZero() const noexcept {
        return tag == Tag::Zero ||
               (tag == Tag::Float && s.fp == static_cast<FloatingPoint>(0.0));
    }

    bool isOne() const noexcept {
        switch(tag){
            case Tag::Int32Pos: return s.u32 == 1;
            case Tag::Rat32Pos: return s.r32.num == s.r32.den;
            case Tag::Rat64Pos: return s.r64.num == s.r64.den;
            case Tag::BigInt:   return mpz_cmp_ui(&s.z, 1) == 0;
            case Tag::BigRat:   return mpz_cmp(&s.q._mp_num, &s.q._mp_den) == 0;
            case Tag::Float:    return s.fp == static_cast<FloatingPoint>(1.0);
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
            case Tag::Float:    return s.fp == static_cast<FloatingPoint>(-1.0);
            default:            return false;
        }
    }

    bool isNegative() const noexcept {
        if(tag < Tag::Zero) return isNativeNeg(tag);
        if(tag == Tag::Zero) return false;
        if(tag == Tag::Float) return s.fp < static_cast<FloatingPoint>(0.0);
        return (tag == Tag::BigInt) ? (mpz_sgn(&s.z) < 0) : (mpq_sgn(&s.q) < 0);
    }

    bool isInteger() const noexcept {
        switch(tag){
            case Tag::Int32Pos:
            case Tag::Int32Neg:
            case Tag::Int64Pos:
            case Tag::Int64Neg:
            case Tag::Zero:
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
            case Tag::Float:
                return false;
        }
        return false;
    }

    /// Reduce an unreduced `Rat32*` / `Rat64*` to lowest terms (demoting to `Int32*`/`Int64*` if integral).
    void reduce() NOEXCEPT_IN_RELEASE;

    void negate() noexcept;
    void invert(RationalPolicy policy = RationalPolicy::ArbitraryPrecision);

    void add(const RealValue& rhs, RationalPolicy policy = RationalPolicy::ArbitraryPrecision);
    void sub(const RealValue& rhs, RationalPolicy policy = RationalPolicy::ArbitraryPrecision);
    void mul(const RealValue& rhs, RationalPolicy policy = RationalPolicy::ArbitraryPrecision);
    void div(const RealValue& rhs, RationalPolicy policy = RationalPolicy::ArbitraryPrecision);

    RealValue& operator+=(const RealValue& rhs) { add(rhs); return *this; }
    RealValue& operator-=(const RealValue& rhs) { sub(rhs); return *this; }
    RealValue& operator*=(const RealValue& rhs) { mul(rhs); return *this; }
    RealValue& operator/=(const RealValue& rhs) { div(rhs); return *this; }

    /// Single-switch direct node folding (inline Int32 fast path + out-of-line slow path).
    void addNode(const Node::Metadata& node, RationalPolicy policy = RationalPolicy::ArbitraryPrecision) {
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
                    }else if(s.u32 > b){
                        s.u32 -= b;
                    }else if(s.u32 < b){
                        s.u32 = b - s.u32;
                        tag = flipNativeSign(tag);
                    }else{
                        setZero();
                    }
                    return;
                }
            }
        }
        addNodeSlow(node, policy);
    }

    void mulNode(const Node::Metadata& node, RationalPolicy policy = RationalPolicy::ArbitraryPrecision) {
        if(tag <= Tag::Int32Neg) [[likely]] {
            const uint32_t dt = static_cast<uint32_t>(node.type) - static_cast<uint32_t>(Node::TypeIntNativePos);
            if(dt <= 1U) [[likely]] {
                const uint64_t mag = Node::NativeIntegerNode::downcast(node).payload;
                if(mag <= UINT32_MAX) [[likely]] {
                    // Both operands are strictly >= 1: product can never be 0.
                    const uint64_t prod = static_cast<uint64_t>(s.u32) * mag;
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
        mulNodeSlow(node, policy);
    }

    /// Canonicalise and memoise into `pool`. Consumes GMP ownership (resets `*this` to 0).
    const Node::Metadata& memoise(Node::NodePool& pool,
                                  RationalPolicy policy = RationalPolicy::ArbitraryPrecision);
};

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_REAL_VALUE_H
