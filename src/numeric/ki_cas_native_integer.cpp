#include "ki_cas_native_integer.h"
#include "arch_macros.h"

#include <cassert>
#include <charconv>
#include <cmath>
#ifdef Word64
#include <flint/ulong_extras.h>
#endif

namespace KiCAS2 {

bool ckd_sqrt(uint64_t* result, uint64_t arg) noexcept {
    // Adequate precision confirmed for 64-bit numbers, see tests
    *result = static_cast<uint64_t>(std::sqrt(static_cast<double>(arg)));
    return (*result) * (*result) != arg;
}

bool ckd_cbrt(uint64_t* result, uint64_t arg) noexcept {
    // Adequate precision confirmed for 64-bit numbers, see tests
    #ifdef Word64
    *result = n_cbrt(arg);
    #else
    *result = static_cast<uint64_t>(std::cbrt(static_cast<double>(arg)) + 0.5);
    #endif
    return (*result) * (*result) * (*result) != arg;
}

bool ckd_nrt(uint64_t* result, uint64_t arg, uint64_t power) noexcept {
    assert(power >= 4);
    if(arg >= 2 && power >= 64) [[unlikely]] return true;

    const auto fp_result = std::pow(arg, 1.0/static_cast<double>(power));
    *result = static_cast<uint64_t>(fp_result + 0.5);

    constexpr double tol = 1e-11;
    const auto error = fp_result - *result;
    if(error > tol || error < -tol) [[likely]] return true;

    // EVENTUALLY: it would be nice if we could rely on the tolerance only,
    //             but the search space to confirm no impure roots is enormous.
    uint64_t check;

    return ckd_pow(&check, *result, power) || (check != arg);
}

bool ckd_pow(uint64_t* result, uint64_t base, uint64_t power) noexcept {
    assert(base != 0 || power != 0);  // 0^0 is not generally defined
    uint64_t acc = 1;
    while (power > 0) {
        if (power & 1) {
            if (ckd_mul(&acc, acc, base)) return true;
        }
        power >>= 1;
        if (power > 0) {
            if (ckd_mul(&base, base, base)) return true;
        }
    }
    *result = acc;
    return false;
}

uint64_t knownfit_pow(uint64_t base, uint64_t power) noexcept {
    #ifndef NDEBUG
    uint64_t result;
    const bool overflow = ckd_pow(&result, base, power);
    assert(overflow == false);
    return result;
    #elif defined(Word64)
    return n_pow(base, power);
    #else
    uint64_t result = 1;
    while (power > 0) {
        if (power & 1) result *= base;
        power >>= 1;
        if (power > 0) base *= base;
    }
    return result;
    #endif
}

void write_native_int(std::string& str, uint64_t val) {
    constexpr size_t max_digits = std::numeric_limits<uint64_t>::digits10 + 1;
    char buffer[max_digits];
    const std::to_chars_result result = std::to_chars(buffer, buffer + max_digits, val);
    assert(result.ec == std::errc());
    str.append(buffer, result.ptr - buffer);
}

bool ckd_str2int(uint64_t* result, std::string_view str) noexcept {
    assert(!str.empty());
    #ifndef NDEBUG
    for(const char ch : str) assert(ch >= '0' && ch <= '9');
    #endif

    const auto parse_result = std::from_chars(str.data(), str.data() + str.size(), *result);
    assert(parse_result.ec != std::errc::invalid_argument);
    assert(parse_result.ec == std::errc::result_out_of_range || parse_result.ptr == str.data()+str.size());

    return parse_result.ec == std::errc::result_out_of_range;
}

uint64_t knownfit_str2int(std::string_view str) noexcept {
    assert(!str.empty());
    #ifndef NDEBUG
    for(const char ch : str) assert(ch >= '0' && ch <= '9');
    #endif

    const char* iter = str.data();
    const char* end = iter + str.size();
    uint64_t ans = (*iter - '0');
    while(++iter != end) {
        const uint64_t digit = static_cast<uint64_t>(*iter - '0');
        #ifndef NDEBUG
        uint64_t next;
        assert(!ckd_mul(&next, ans, 10) && !ckd_add(&next, next, digit));
        #endif
        ans = ans * 10 + digit;
    }
    return ans;
}

uint64_t knownfit_str2int_ignore(std::string_view str, size_t ignored_index) noexcept {
    assert(str.size() >= 2);
    #ifndef NDEBUG
    for(size_t i = 0; i < str.size(); i++) assert((str[i] >= '0' && str[i] <= '9') || (i == ignored_index));
    #endif
    if(ignored_index == 0) [[unlikely]] return knownfit_str2int(str.substr(1));

    const char* iter = str.data();
    const char* first_end = iter + ignored_index;
    const char* second_end = iter + str.size();
    uint64_t ans = (*iter - '0');
    while(++iter != first_end) {
        const uint64_t digit = static_cast<uint64_t>(*iter - '0');
        #ifndef NDEBUG
        uint64_t next;
        assert(!ckd_mul(&next, ans, 10) && !ckd_add(&next, next, digit));
        #endif
        ans = ans * 10 + digit;
    }
    while(++iter != second_end) {
        const uint64_t digit = static_cast<uint64_t>(*iter - '0');
        #ifndef NDEBUG
        uint64_t next;
        assert(!ckd_mul(&next, ans, 10) && !ckd_add(&next, next, digit));
        #endif
        ans = ans * 10 + digit;
    }
    return ans;
}

int32_t knownfit_str2int_signed(std::string_view str) noexcept {
    assert(!str.empty());
    #ifndef NDEBUG
    assert((str[0] >= '0' && str[0] <= '9') || str[0] == '-' || str[0] == '+');
    for(size_t i = 1; i < str.size(); i++) assert(str[i] >= '0' && str[i] <= '9');
    #endif

    const bool leadingNegative = (str[0] == '-');
    const char* iter = str.data();
    const char* end = iter + str.size();
    iter += leadingNegative;
    iter += (str[0] == '+');
    assert(iter < end);
    #ifndef NDEBUG
    int64_t checked = (*iter - '0');
    #endif
    int32_t ans = (*iter - '0');
    while(++iter != end) {
        const int32_t digit = (*iter - '0');
        #ifndef NDEBUG
        checked = checked * 10 + digit;
        assert(leadingNegative ? (-checked >= INT32_MIN) : (checked <= INT32_MAX));
        #endif
        ans = ans * 10 + digit;
    }
    return ans * (leadingNegative ? -1 : 1);
}

#ifdef __SIZEOF_INT128__
DoubleInt knownfit_str2wideint(std::string_view str) noexcept {
    assert(!str.empty());
    #ifndef NDEBUG
    for(const char ch : str) assert(ch >= '0' && ch <= '9');
    #endif

    const char* iter = str.data();
    const char* end = iter + str.size();
    WideType ans = (*iter - '0');
    while(++iter != end) {
        const WideType digit = static_cast<WideType>(*iter - '0');
        assert(ans <= (~WideType{0} - digit) / 10);
        ans = ans * 10 + digit;
    }
    return DoubleInt{static_cast<uint64_t>(ans), static_cast<uint64_t>(ans >> 64)};
}
#endif

}  // namespace KiCAS2
