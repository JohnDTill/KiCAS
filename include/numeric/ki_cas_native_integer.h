#ifndef KI_CAS_NATIVE_INTEGER_H
#define KI_CAS_NATIVE_INTEGER_H

#include <cassert>
#include <stdint.h>
#include <stddef.h>
#include <string>

#if defined(_MSC_VER) && (defined(_M_X64) || defined(_M_ARM64))
#include <intrin.h>
#endif

namespace KiCAS2 {

/// Returns true if the calculation overflows
inline bool ckd_add(uint64_t* result, uint64_t a, uint64_t b) noexcept {
#if defined(__clang__) || defined(__GNUC__)
    return __builtin_add_overflow(a, b, result);
#else
    *result = a + b;
    return *result < a;
#endif
}

/// Returns true if the calculation overflows
inline bool ckd_mul(uint64_t* result, uint64_t a, uint64_t b) noexcept {
#if defined(__clang__) || defined(__GNUC__)
    return __builtin_mul_overflow(a, b, result);
#elif defined(_MSC_VER) && defined(_M_X64)
    uint64_t hi;
    *result = _umul128(a, b, &hi);
    return hi != 0;
#elif defined(_MSC_VER) && defined(_M_ARM64)
    *result = a * b;
    return __umulh(a, b) != 0;
#else
    *result = a * b;
    return a != 0 && (*result) / a != b;
#endif
}

/// Includes debug assertion that the calculation does not overflow
inline uint64_t knownfit_add(uint64_t a, uint64_t b) noexcept {
    assert(a + b >= a);
    return a + b;
}

/// Includes debug assertion that the calculation does not overflow
inline uint64_t knownfit_mul(uint64_t a, uint64_t b) noexcept {
    assert(a == 0 || (a * b) / a == b);
    return a * b;
}

/// Includes debug assertion that the calculation does not underflow
inline uint64_t knownfit_sub(uint64_t a, uint64_t b) noexcept {
    assert(a >= b);
    return a - b;
}

/// Returns true if no pure integer root exists
bool ckd_sqrt(uint64_t* result, uint64_t arg) noexcept;

/// Returns true if no pure integer root exists
bool ckd_cbrt(uint64_t* result, uint64_t arg) noexcept;

/// Returns true if no pure integer root exists
bool ckd_nrt(uint64_t* result, uint64_t arg, uint64_t power) noexcept;

/// Returns true if the calculation overflows
bool ckd_pow(uint64_t* result, uint64_t base, uint64_t power) noexcept;

/// Includes debug assertion that the calculation does not overflow
uint64_t knownfit_pow(uint64_t base, uint64_t power) noexcept;

/// Append an integer to the end of the string
void write_native_int(std::string& str, uint64_t val);

/// Set an integer from a string of the form `['0' - '9']+`. Returns true if the value is too large to fit.
bool ckd_str2int(uint64_t* result, std::string_view str) noexcept;

/// Set an integer from a string of the form `['0' - '9']+`.
/// Includes debug assertion that the conversion does not overflow.
uint64_t knownfit_str2int(std::string_view str) noexcept;

/// Set an integer from a string while ignoring a certain character.
/// Includes debug assertion that the conversion does not overflow.
uint64_t knownfit_str2int_ignore(std::string_view str, size_t ignored_index) noexcept;

/// Set an integer from a string of the form `('-'|'+')? ['0' - '9']+`.
/// Includes debug assertion that the conversion does not overflow.
int32_t knownfit_str2int_signed(std::string_view str) noexcept;

#ifdef __SIZEOF_INT128__
using WideType = __uint128_t;

struct DoubleInt {
    uint64_t low;
    uint64_t high;
};

/// Set an integer from a string of the form `['0' - '9']+`.
/// Includes debug assertion that the conversion does not overflow.
DoubleInt knownfit_str2wideint(std::string_view str) noexcept;
#endif

}  // namespace KiCAS2

#endif // KI_CAS_NATIVE_INTEGER_H
