#ifndef KI_CAS_EXACT_REAL_H
#define KI_CAS_EXACT_REAL_H

#include "ki_cas_node_integers.h"
#include "ki_cas_node_template.h"
#include "ki_cas_test_hooks.h"

#include <cstdint>
#include <gmp.h>

namespace KiCAS2 {

/// Mutable, stack-friendly exact real number accumulator with a 6-state widening ladder:
///   Int32 -> Int64 -> BigInt (__mpz_struct)
///   Rat32 -> Rat64 -> BigRat (__mpq_struct)
///
/// Design:
/// - All native tags are signed (`|i32| <= INT32_MAX`, `|i64| <= INT64_MAX`), eliminating
///   separate Pos/Neg dispatch cases and INT_MIN negation traps.
/// - 32-bit tier (`Int32`, `Rat32`) executes in native 64-bit arithmetic with provably zero
///   intermediate overflow.
/// - 64-bit tier (`Int64`, `Rat64`) widens through 128-bit arithmetic before promoting to GMP.
/// - **Delayed normalisation:** `Rat32` and `Rat64` accumulate unreduced (`den >= 1, num != 0`),
///   deferring `std::gcd` until a tier boundary would overflow, `reduce()` is called, or
///   `memoise(pool)` canonicalises the final result.
/// - `__mpz_struct` and `__mpq_struct` live directly in the union (no second-level heap wrapper).
/// - Supports single-switch `addNode` / `mulNode` folding directly from `Node::Metadata`.
class ExactReal {
public:
    enum class Tag : uint8_t {
        Int32,
        Rat32,
        Int64,
        Rat64,
        BigInt,
        BigRat,
    };

    struct Rat32Data {
        int32_t num;  // non-zero, |num| <= INT32_MAX (may be unreduced with den)
        int32_t den;  // 1 <= den <= INT32_MAX
    };

    struct Rat64Data {
        int64_t num;   // non-zero, |num| <= INT64_MAX (may be unreduced with den)
        uint64_t den;  // >= 1
    };

private:
    union Storage {
        int32_t i32;
        Rat32Data r32;
        int64_t i64;
        Rat64Data r64;
        __mpz_struct z;
        __mpq_struct q;

        constexpr Storage() noexcept : i32(0) {}
    };

    Storage s;
    Tag tag = Tag::Int32;

    static uint32_t absI32(int32_t v) NOEXCEPT_IN_RELEASE {
        ASSERT(v != INT32_MIN);
        return static_cast<uint32_t>(v < 0 ? -v : v);
    }

    static uint64_t absI64(int64_t v) NOEXCEPT_IN_RELEASE {
        ASSERT(v != INT64_MIN);
        return static_cast<uint64_t>(v < 0 ? -v : v);
    }

    void destroyBig() noexcept {
        if(tag == Tag::BigInt) mpz_clear(&s.z);
        else if(tag == Tag::BigRat) mpq_clear(&s.q);
    }

    void setInt32(int32_t v) NOEXCEPT_IN_RELEASE {
        ASSERT(v != INT32_MIN);
        s.i32 = v;
        tag = Tag::Int32;
    }

    void setInt64(int64_t v) {
        ASSERT(tag != Tag::BigInt && tag != Tag::BigRat);
        if(v > INT32_MIN && v <= INT32_MAX) [[likely]] {
            s.i32 = static_cast<int32_t>(v);
            tag = Tag::Int32;
        }else if(v != INT64_MIN) [[likely]] {
            s.i64 = v;
            tag = Tag::Int64;
        }else{
            setBigIntFromI64(v);
        }
    }

    void setU64Signed(uint64_t mag, bool negative);
    void setRat64Unreduced(int64_t num, uint64_t den) NOEXCEPT_IN_RELEASE;
    void setRat64(int64_t num, uint64_t den) NOEXCEPT_IN_RELEASE;
    void setU128Signed(uint64_t hi, uint64_t lo, bool negative);
    void setBigIntFromI64(int64_t v);
    void promoteToBigInt();
    void promoteToBigRat();

    void addI64(int64_t rhs);
    void addU64Signed(uint64_t mag, bool negative);
    void addRat64(int64_t num, uint64_t den);
    void addRat32(int32_t num, int32_t den);
    void addBigInt(const __mpz_struct& rhs);
    void addBigRat(const __mpq_struct& rhs);
    void addRatU64Big(uint64_t num, uint64_t den, bool negative);
    void subBigIntFromRat(const __mpz_struct& rhs);

    void mulI64(int64_t rhs);
    void mulU64Signed(uint64_t mag, bool negative);
    void mulRat64(int64_t num, uint64_t den);
    void mulRat32(int32_t num, int32_t den);
    void mulBigInt(const __mpz_struct& rhs);
    void mulBigRat(const __mpq_struct& rhs);
    void mulRatU64Big(uint64_t num, uint64_t den, bool negative);

    void addNodeSlow(const Node::Metadata& node);
    void mulNodeSlow(const Node::Metadata& node);

public:
    constexpr ExactReal() noexcept = default;

    explicit ExactReal(int32_t v) noexcept {
        if(v != INT32_MIN) setInt32(v);
        else { s.i64 = v; tag = Tag::Int64; }
    }

    explicit ExactReal(int64_t v) { setInt64(v); }

    ExactReal(ExactReal&& other) noexcept : tag(other.tag) {
        switch(tag){
            case Tag::Int32:  s.i32 = other.s.i32; break;
            case Tag::Rat32:  s.r32 = other.s.r32; break;
            case Tag::Int64:  s.i64 = other.s.i64; break;
            case Tag::Rat64:  s.r64 = other.s.r64; break;
            case Tag::BigInt: s.z = other.s.z; break;
            case Tag::BigRat: s.q = other.s.q; break;
        }
        other.tag = Tag::Int32;
        other.s.i32 = 0;
    }

    ExactReal& operator=(ExactReal&& other) noexcept {
        if(this != &other){
            destroyBig();
            tag = other.tag;
            switch(tag){
                case Tag::Int32:  s.i32 = other.s.i32; break;
                case Tag::Rat32:  s.r32 = other.s.r32; break;
                case Tag::Int64:  s.i64 = other.s.i64; break;
                case Tag::Rat64:  s.r64 = other.s.r64; break;
                case Tag::BigInt: s.z = other.s.z; break;
                case Tag::BigRat: s.q = other.s.q; break;
            }
            other.tag = Tag::Int32;
            other.s.i32 = 0;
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
        return (tag == Tag::Int32 && s.i32 == 0) ||
               (tag == Tag::Int64 && s.i64 == 0) ||
               (tag == Tag::BigInt && mpz_sgn(&s.z) == 0) ||
               (tag == Tag::BigRat && mpq_sgn(&s.q) == 0);
    }

    bool isOne() const noexcept {
        switch(tag){
            case Tag::Int32:  return s.i32 == 1;
            case Tag::Rat32:  return s.r32.num == s.r32.den;
            case Tag::Int64:  return s.i64 == 1;
            case Tag::Rat64:  return s.r64.num > 0 && static_cast<uint64_t>(s.r64.num) == s.r64.den;
            case Tag::BigInt: return mpz_cmp_ui(&s.z, 1) == 0;
            case Tag::BigRat: return mpz_cmp(&s.q._mp_num, &s.q._mp_den) == 0;
        }
        return false;
    }

    bool isNegOne() const noexcept {
        switch(tag){
            case Tag::Int32:  return s.i32 == -1;
            case Tag::Rat32:  return s.r32.num == -s.r32.den;
            case Tag::Int64:  return s.i64 == -1;
            case Tag::Rat64:  return s.r64.num < 0 && absI64(s.r64.num) == s.r64.den;
            case Tag::BigInt: return mpz_cmp_si(&s.z, -1) == 0;
            case Tag::BigRat: return mpz_sgn(&s.q._mp_num) < 0 && mpz_cmpabs(&s.q._mp_num, &s.q._mp_den) == 0;
        }
        return false;
    }

    bool isNegative() const noexcept {
        switch(tag){
            case Tag::Int32:  return s.i32 < 0;
            case Tag::Rat32:  return s.r32.num < 0;
            case Tag::Int64:  return s.i64 < 0;
            case Tag::Rat64:  return s.r64.num < 0;
            case Tag::BigInt: return mpz_sgn(&s.z) < 0;
            case Tag::BigRat: return mpq_sgn(&s.q) < 0;
        }
        return false;
    }

    bool isInteger() const noexcept {
        switch(tag){
            case Tag::Int32:
            case Tag::Int64:
            case Tag::BigInt:
                return true;
            case Tag::Rat32:
                return s.r32.den == 1 || (s.r32.num % s.r32.den == 0);
            case Tag::Rat64:
                return s.r64.den == 1 || (absI64(s.r64.num) % s.r64.den == 0);
            case Tag::BigRat:
                return mpz_divisible_p(&s.q._mp_num, &s.q._mp_den) != 0;
        }
        return false;
    }

    /// Reduce an unreduced `Rat32` / `Rat64` to lowest terms (demoting to `Int32`/`Int64` if integral).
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
        if(tag == Tag::Int32) [[likely]] {
            if(node.type == Node::TypeIntNativePos){
                const uint64_t mag = Node::NativeIntegerNode::downcast(node).payload;
                if(mag <= static_cast<uint64_t>(INT32_MAX)) [[likely]] {
                    setInt64(static_cast<int64_t>(s.i32) + static_cast<int64_t>(mag));
                    return;
                }
            }else if(node.type == Node::TypeIntNativeNeg){
                const uint64_t mag = Node::NativeIntegerNode::downcast(node).payload;
                if(mag <= static_cast<uint64_t>(INT32_MAX)) [[likely]] {
                    setInt64(static_cast<int64_t>(s.i32) - static_cast<int64_t>(mag));
                    return;
                }
            }
        }
        addNodeSlow(node);
    }

    void mulNode(const Node::Metadata& node) {
        if(tag == Tag::Int32) [[likely]] {
            if(node.type == Node::TypeIntNativePos){
                const uint64_t mag = Node::NativeIntegerNode::downcast(node).payload;
                if(mag <= static_cast<uint64_t>(INT32_MAX)) [[likely]] {
                    setInt64(static_cast<int64_t>(s.i32) * static_cast<int64_t>(mag));
                    return;
                }
            }else if(node.type == Node::TypeIntNativeNeg){
                const uint64_t mag = Node::NativeIntegerNode::downcast(node).payload;
                if(mag <= static_cast<uint64_t>(INT32_MAX)) [[likely]] {
                    setInt64(static_cast<int64_t>(s.i32) * -static_cast<int64_t>(mag));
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
