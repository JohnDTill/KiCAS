#ifndef KI_CAS_EXACT_REAL_H
#define KI_CAS_EXACT_REAL_H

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
        int32_t num;  // non-zero, |num| <= INT32_MAX
        int32_t den;  // 2 <= den <= INT32_MAX, coprime with |num|
    };

    struct Rat64Data {
        int64_t num;   // non-zero, |num| <= INT64_MAX
        uint64_t den;  // >= 2, coprime with |num|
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

    void destroyBig() noexcept {
        if(tag == Tag::BigInt) mpz_clear(&s.z);
        else if(tag == Tag::BigRat) mpq_clear(&s.q);
    }

    void setInt32(int32_t v) NOEXCEPT_IN_RELEASE {
        ASSERT(v != INT32_MIN);
        s.i32 = v;
        tag = Tag::Int32;
    }

    void setInt64(int64_t v);
    void setU64Signed(uint64_t mag, bool negative);
    void setRat64Reduced(int64_t num, uint64_t den) NOEXCEPT_IN_RELEASE;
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

    void mulI64(int64_t rhs);
    void mulU64Signed(uint64_t mag, bool negative);
    void mulRat64(int64_t num, uint64_t den);
    void mulRat32(int32_t num, int32_t den);
    void mulBigInt(const __mpz_struct& rhs);
    void mulBigRat(const __mpq_struct& rhs);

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
        return (tag == Tag::Int32 && s.i32 == 1) ||
               (tag == Tag::Int64 && s.i64 == 1) ||
               (tag == Tag::BigInt && mpz_cmp_ui(&s.z, 1) == 0);
    }

    bool isNegOne() const noexcept {
        return (tag == Tag::Int32 && s.i32 == -1) ||
               (tag == Tag::Int64 && s.i64 == -1) ||
               (tag == Tag::BigInt && mpz_cmp_si(&s.z, -1) == 0);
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
        return tag == Tag::Int32 || tag == Tag::Int64 || tag == Tag::BigInt;
    }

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

    /// Single-switch direct node folding (no temporary ExactReal construction or GMP copies).
    void addNode(const Node::Metadata& node);
    void mulNode(const Node::Metadata& node);

    /// Canonicalise and memoise into `pool`. Consumes GMP ownership (resets `*this` to 0).
    const Node::Metadata& memoise(Node::NodePool& pool);
};

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_EXACT_REAL_H
