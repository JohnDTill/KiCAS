#ifndef KI_CAS_NATIVE_RATIONAL_H
#define KI_CAS_NATIVE_RATIONAL_H

#include "ki_cas_test_hooks.h"
#include "ki_cas_typesetting_flags.h"
#include <cinttypes>
#include <compare>
#include <stddef.h>
#include <string>

namespace KiCAS2 {

struct NativeRational {
    uint64_t num;
    uint64_t den;

    constexpr NativeRational() noexcept = default;

    constexpr NativeRational(uint64_t numerator, uint64_t denominator) NOEXCEPT_IN_RELEASE
        : num(numerator), den(denominator) {
        ASSERT(denominator != 0);
    }

    operator long double() const noexcept { return static_cast<long double>(num) / static_cast<long double>(den); }
    operator double() const noexcept { return static_cast<double>(num) / static_cast<double>(den); }
    operator float() const noexcept { return static_cast<float>(num) / static_cast<float>(den); }
    operator std::pair<uint64_t, uint64_t>() const noexcept { return {num, den}; }
    explicit operator uint64_t() const noexcept { return num / den; }

    friend bool operator==(NativeRational a, uint64_t b) noexcept;
    friend std::strong_ordering operator<=>(NativeRational a, uint64_t b) noexcept;

    friend bool operator==(NativeRational a, NativeRational b) noexcept;
    friend std::strong_ordering operator<=>(NativeRational a, NativeRational b) noexcept;

    /// Canonicalise by eliminating common factors in numerator and denominator
    void reduceInPlace() noexcept;

    NativeRational reciprocal() const NOEXCEPT_IN_RELEASE {
        ASSERT(num != 0);
        return NativeRational(den, num);
    }
};

/// Append a rational to the end of the string
template<bool typeset_fraction=false> void write_native_rational(std::string& str, NativeRational val);

/// Append a rational to the end of the string as a decimal.
/// Returns true on success; returns false if the value is not a finite decimal or if scaling would overflow.
bool write_native_rational_in_decimal_fmt(std::string& str, NativeRational val);

/// Set a NativeRational from a string of the form `(['0'-'9']+ '.' ['0'-'9']*) | ['0'-'9']* '.' ['0'-'9']+`.
/// The resulting NativeRational is fully reduced.
/// Returns true if an overflow could potentially occur, although the value may fit.
bool ckd_strdecimal2rat(NativeRational* result, std::string_view str) noexcept;

/// Set a NativeRational from a string of the form `(['0'-'9']+ '.' ['0'-'9']*) | ['0'-'9']* '.' ['0'-'9']+`.
/// The resulting NativeRational is fully reduced.
/// Returns true if an overflow could potentially occur, although the value may fit.
bool ckd_strdecimal2rat(NativeRational* result, std::string_view str, size_t decimal_index) noexcept;

/// Set a NativeRational from a string of the form:
/// `['0'-'9']+ ('.' ['0'-'9']*)? 'e' ('+' | '-')? ['0'-'9']+`.
/// or `'.' ['0'-'9']+ 'e' ('+' | '-')? ['0'-'9']+`
/// The resulting NativeRational is fully reduced.
/// Returns true if an overflow could potentially occur, although the value may fit.
bool ckd_strscientific2rat(NativeRational* result, std::string_view str) noexcept;

}  // namespace KiCAS2

#endif // KI_CAS_NATIVE_RATIONAL_H
