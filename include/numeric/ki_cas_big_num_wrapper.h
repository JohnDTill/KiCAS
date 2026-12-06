#ifndef KI_CAS_BIG_NUM_WRAPPER_H
#define KI_CAS_BIG_NUM_WRAPPER_H

#ifdef _MSC_VER
#include <malloc.h>  // MSC dependencies for GMP
#endif

#include <gmp.h>
#include <flint/fmpq.h>
#include <flint/fmpz.h>

#include <bit>
#include <cassert>
#include <cinttypes>
#include <cstdlib>
#include <limits>
#include "ki_cas_test_hooks.h"
#include "ki_cas_typesetting_flags.h"
#include <string>
#include <string_view>

namespace KiCAS2 {

/// fmpz_t representing 1
inline constexpr fmpz_t FMPZ_ONE = {1};

/// fmpz_t representing 10
inline constexpr fmpz_t FMPZ_TEN = {10};

/// Determine if an mpz_t is strictly negative, value in [-∞, 0)
inline bool mpz_is_neg(const mpz_t op) noexcept {
    return op->_mp_size < 0;
}

/// Reverse the sign of an mpz_t in place
inline void mpz_neg_inplace(mpz_t rop) noexcept {
    rop->_mp_size *= -1;
}

/// Find 10 to the power of a size_t value
void fmpz_10_pow_ui(fmpz_t f, ulong rhs);

/// Find 10 to the power of an fmpz_t value
void fmpz_10_pow_fmpz(fmpz_t f, const fmpz_t rhs);

/// Return an overestimate of how many base10 digits are required to express the mpz_t
inline size_t mpz_sizeinbase10upperbound(const mpz_t val) noexcept {
    return (mpz_size(val)+1) * (std::numeric_limits<mp_limb_t>::digits10 + 1);
}

/// Return an overestimate of how many base10 digits are required to express the fmpz_t
inline size_t fmpz_sizeinbase10upperbound(const fmpz_t val) noexcept {
    return (fmpz_size(val)+1) * (std::numeric_limits<mp_limb_t>::digits10 + 1);
}

/// Take the absolute value of an fmpq_t in place
inline void fmpq_abs_inplace(fmpq_t val) noexcept {
    fmpq_abs(val, val);
}

/// Set an mpz_t from a string.
void mpz_init_set_strview(mpz_t f, std::string_view str);

/// Create an mpz_t from a string.
fmpz fmpz_from_strview(std::string_view str);

/// Set an fmpz_t from a string.
void fmpz_init_set_strview(fmpz_t f, std::string_view str);

/// Append an mpz_t to the end of the string
void write_big_int(std::string& str, const mpz_t val);

/// Append an fmpz_t to the end of the string
void write_big_int(std::string& str, const fmpz_t val);

/// Append an fmpz to the end of the string
void write_big_int(std::string& str, const fmpz val);

/// Append an mpz_t to the end of the string, handling the sign to write an addition term
void write_big_int_term(std::string& str, const mpz_t val);

/// Append an fmpz to the end of the string, handling the sign to write an addition term
void write_big_int_term(std::string& str, const fmpz val);

/// Append an mpq_t to the end of the string
template<bool typeset_fraction=false> void write_big_rational(std::string& str, const mpq_t val);

/// Append an fmpq_t to the end of the string
template<bool typeset_fraction=false> void write_big_rational(std::string& str, const fmpq_t val);

/// Append an fmpq to the end of the string
template<bool typeset_fraction=false> void write_big_rational(std::string& str, const fmpq val);

/// Append an mpq_t to the end of the string, handling the sign to write an addition term
template<bool typeset_fraction=false> void write_big_rational_term(std::string& str, const mpq_t val);

/// Append an fmpq to the end of the string, handling the sign to write an addition term
template<bool typeset_fraction=false> void write_big_rational_term(std::string& str, const fmpq val);

/// Create an fmpq_t from a string of the form `(['0'-'9']+ '.' ['0'-'9']*) | ['0'-'9']* '.' ['0'-'9']+`..
fmpq fmpq_from_decimal_str(std::string_view str);

/// Create an fmpq_t from a string of the form `(['0'-'9']+ '.' ['0'-'9']*) | ['0'-'9']* '.' ['0'-'9']+`..
fmpq fmpq_from_decimal_str(std::string_view str, size_t decimal_index);

// EVENTUALLY: the scientific functions should perhaps be optional, to indicate an error if memory use would be excessive

/// Create an fmpz from a string of the form `['0'-'9']+ 'e' ('+')? ['0'-'9']+`.
fmpz fmpz_from_scientific_str(std::string_view str);

/// Create an fmpq_t from a string of the form:
/// `['0'-'9']+ ('.' ['0'-'9']*)? 'e' ('+' | '-')? ['0'-'9']+`.
/// or `'.' ['0'-'9']+ 'e' ('+' | '-')? ['0'-'9']+`
fmpq fmpq_from_scientific_str(std::string_view str);

/// Initialise an mpz_t from a uint64_t (handles 64-bit Windows LLP64 and 32-bit targets)
inline void mpz_init_set_u64(mpz_t rop, uint64_t val) {
    if constexpr (sizeof(unsigned long) >= sizeof(uint64_t)) {
        mpz_init_set_ui(rop, static_cast<unsigned long>(val));
    } else if constexpr (sizeof(mp_limb_t) >= sizeof(uint64_t)) {
        mpz_init2(rop, 64);
        rop->_mp_d[0] = val;
        rop->_mp_size = (val != 0);
    } else {
        mpz_init2(rop, 64);
        rop->_mp_d[0] = static_cast<mp_limb_t>(val);
        const auto hi = static_cast<mp_limb_t>(val >> 32);
        rop->_mp_d[1] = hi;
        rop->_mp_size = hi ? 2 : (val != 0);
    }
}

inline uint64_t mpz_get_u64(const __mpz_struct& val) NOEXCEPT_IN_RELEASE {
    ASSERT(static_cast<size_t>(std::abs(val._mp_size)) <= (sizeof(uint64_t)/sizeof(mp_limb_t)));
    if(val._mp_size == 0) [[unlikely]] return 0;

    if constexpr (sizeof(mp_limb_t) == sizeof(uint64_t))
        return val._mp_d[0];
    else if(std::abs(val._mp_size) == 1)
        return val._mp_d[0];
    else
        return val._mp_d[0] | (static_cast<uint64_t>(val._mp_d[1]) << 32);
}

#if !defined(NDEBUG) && defined(TEST_GMP_LEAKS)
bool isAllGmpMemoryFreed() noexcept;  /// Return if all allocated GMP memory has been freed
bool isAllGmpMemoryFreed_resetIfNot() noexcept;  /// Return if freed and reset to avoid cascading test failures
#define LEAK_CHECK_REQUIRE(x) REQUIRE(x)
#define LEAK_CHECK_REQUIRE_FALSE(x) REQUIRE_FALSE(x)
#else
#define LEAK_CHECK_REQUIRE(x)
#define LEAK_CHECK_REQUIRE_FALSE(x)
#endif

}

#endif // KI_CAS_BIG_NUM_WRAPPER_H
