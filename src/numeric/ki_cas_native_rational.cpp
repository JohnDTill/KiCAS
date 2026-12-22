#include "ki_cas_native_rational.h"

#include "ki_cas_native_integer.h"
#include "ki_cas_native_powers_of_ten.h"
#include <bit>
#include <cassert>
#include <charconv>
#include <cstdint>
#include <cstring>
#include <limits>
#include <numeric>
#include <utility>

#if defined(_MSC_VER) && (defined(_M_X64) || defined(_M_ARM64))
#include <intrin.h>
#endif

namespace KiCAS2 {

static inline std::pair<uint64_t, uint64_t> mul64x64(uint64_t a, uint64_t b) noexcept {
#if defined(__SIZEOF_INT128__)
    const __uint128_t prod = static_cast<__uint128_t>(a) * b;
    return {static_cast<uint64_t>(prod >> 64), static_cast<uint64_t>(prod)};
#elif defined(_MSC_VER) && defined(_M_X64)
    uint64_t hi;
    const uint64_t lo = _umul128(a, b, &hi);
    return {hi, lo};
#elif defined(_MSC_VER) && defined(_M_ARM64)
    return {__umulh(a, b), a * b};
#else
    const uint64_t a_lo = static_cast<uint32_t>(a);
    const uint64_t a_hi = a >> 32;
    const uint64_t b_lo = static_cast<uint32_t>(b);
    const uint64_t b_hi = b >> 32;

    const uint64_t p0 = a_lo * b_lo;
    const uint64_t p1 = a_lo * b_hi;
    const uint64_t p2 = a_hi * b_lo;
    const uint64_t p3 = a_hi * b_hi;

    const uint64_t mid = (p0 >> 32) + static_cast<uint32_t>(p1) + static_cast<uint32_t>(p2);
    const uint64_t hi = p3 + (p1 >> 32) + (p2 >> 32) + (mid >> 32);
    const uint64_t lo = (p0 & 0xffffffffull) | (mid << 32);
    return {hi, lo};
#endif
}

bool operator==(NativeRational a, uint64_t b) noexcept {
    // n/d = b  ⇒  n = d*b
    // d*b overflow  ⇒  n ≠ d*b  (because n fits in uint64_t)
    uint64_t b_times_a_den;
    return !ckd_mul(&b_times_a_den, a.den, b) && (a.num == b_times_a_den);
}

std::strong_ordering operator<=>(NativeRational a, uint64_t b) noexcept {
    // n/d <=> b  ⇒  n <=> d*b
    // d*b overflow  ⇒  n < d*b  (because n fits in uint64_t)
    uint64_t b_times_a_den;
    if(ckd_mul(&b_times_a_den, a.den, b)) return std::strong_ordering::less;
    return a.num <=> b_times_a_den;
}

bool operator==(NativeRational a, NativeRational b) noexcept {
    // a/b == c/d  ⇒  a*d == c*b
    return mul64x64(a.num, b.den) == mul64x64(b.num, a.den);
}

std::strong_ordering operator<=>(NativeRational a, NativeRational b) noexcept {
    // a/b <=> c/d  ⇒  a*d <=> c*b
    return mul64x64(a.num, b.den) <=> mul64x64(b.num, a.den);
}

void NativeRational::reduceInPlace() noexcept {
    assert(den != 0);
    if(den == 1 || num == 1) [[unlikely]] return;
    if(num == 0) [[unlikely]] {
        den = 1;
        return;
    }
    if(((num | den) >> 32) == 0){
        const uint32_t n32 = static_cast<uint32_t>(num);
        const uint32_t d32 = static_cast<uint32_t>(den);
        const uint32_t gcd = std::gcd(n32, d32);
        assert(gcd != 0);
        if(gcd != 1) [[likely]] {
            num = n32 / gcd;
            den = d32 / gcd;
        }
    }else{
        const uint64_t gcd = std::gcd(num, den);
        assert(gcd != 0);
        if(gcd != 1) [[likely]] {
            num /= gcd;
            den /= gcd;
        }
    }
}

template<bool typeset_fraction>
void write_native_rational(std::string& str, NativeRational val) {
    if constexpr (typeset_fraction) str += "⁜frac⏴";
    write_native_int(str, val.num);
    if constexpr (typeset_fraction) str += "⏵⏴";
    else str += '/';
    write_native_int(str, val.den);
    if constexpr (typeset_fraction) str += "⏵";
}
template void write_native_rational<false>(std::string&, NativeRational);
template void write_native_rational<true>(std::string&, NativeRational);

constexpr uint64_t powers_of_five[] = {
    1,
    5,
    25,
    125,
    625,
    3125,
    15625,
    78125,
    390625,
    1953125,
    9765625uLL,
    48828125uLL,
    244140625uLL,
    1220703125uLL,
    6103515625uLL,
    30517578125uLL,
    152587890625uLL,
    762939453125uLL,
    3814697265625uLL,
    19073486328125uLL,
    95367431640625uLL,
    476837158203125uLL,
    2384185791015625uLL,
    11920928955078125uLL,
    59604644775390625uLL,
    298023223876953125uLL,
    1490116119384765625uLL,
    7450580596923828125uLL,
};
constexpr size_t MAX_NATIVE_POWERS_OF_FIVE = sizeof(powers_of_five)/sizeof(uint64_t) - 1;
constexpr uint64_t INV5_U64 = 0xcccccccccccccccdULL; // 5 * INV5_U64 == 1 (mod 2^64)
constexpr uint64_t MAX_DIV5_U64 = std::numeric_limits<uint64_t>::max() / 5;

bool write_native_rational_in_decimal_fmt(std::string& str, NativeRational val){
    uint64_t den = val.den;
    if(den == 1) return false;

    const uint8_t num_2_factors = std::countr_zero(den);
    den >>= num_2_factors;

    uint8_t num_5_factors = 0;
    for(;;){
        const uint64_t q = den * INV5_U64;
        if(q > MAX_DIV5_U64) break;
        den = q;
        num_5_factors++;
    }

    if(den != 1) return false;

    uint64_t scaling;
    size_t num_decimal_places;
    if(num_5_factors >= num_2_factors){
        scaling = (1uLL << (num_5_factors - num_2_factors));
        num_decimal_places = num_5_factors;
    }else{
        const size_t five_exponent = num_2_factors - num_5_factors;
        if(five_exponent > MAX_NATIVE_POWERS_OF_FIVE) return false;  // Technically writeable, but don't bother with big num expansion
        scaling = powers_of_five[five_exponent];
        num_decimal_places = num_2_factors;
    }

    uint64_t scaled_num;
    if(ckd_mul(&scaled_num, val.num, scaling)) return false;  // Technically writeable, but don't bother with big num expansion

    char buf[80];
    const std::to_chars_result res = std::to_chars(buf, buf + sizeof(buf), scaled_num);
    assert(res.ec == std::errc());
    const size_t digits_num = static_cast<size_t>(res.ptr - buf);

    if(digits_num <= num_decimal_places){
        const size_t pad = num_decimal_places - digits_num;
        const size_t total = 2 + num_decimal_places;
        assert(total <= sizeof(buf));
        std::memmove(buf + 2 + pad, buf, digits_num);
        buf[0] = '0';
        buf[1] = '.';
        std::memset(buf + 2, '0', pad);
        str.append(buf, total);
    }else{
        const size_t int_digits = digits_num - num_decimal_places;
        assert(digits_num + 1 <= sizeof(buf));
        std::memmove(buf + int_digits + 1, buf + int_digits, num_decimal_places);
        buf[int_digits] = '.';
        str.append(buf, digits_num + 1);
    }

    return true;
}

static void reduce(NativeRational* result, uint64_t num, uint32_t numDenTenFactors, bool numEndsInFive) noexcept {
    assert(num % 10 != 0 || num == 0);  // String manipulation used to remove trailing zeros, the numerator has no 10 factors
    assert(numEndsInFive == ((num % 5 == 0) && num != 0));  // Rather check trailing string character than do modulus, but confirm here
    assert(numDenTenFactors >= 1);

    // The denominator has factors (2 * 5)^numDenTenFactors.
    // Because we have eliminated all factors of 10 from the numerator,
    // the common factors are, mutually exclusively:
    //   Instances of 2
    //   Instances of 5

    if(numEndsInFive) {
        num *= INV5_U64;
        uint8_t cnt_den_5_factors = static_cast<uint8_t>(numDenTenFactors - 1);

        while(cnt_den_5_factors > 0){
            const uint64_t q = num * INV5_U64;
            if(q > MAX_DIV5_U64) break;
            num = q;
            cnt_den_5_factors--;
        }

        result->num = num;
        const uint64_t den_2_factors = (1uLL << numDenTenFactors);
        assert(cnt_den_5_factors <= MAX_NATIVE_POWERS_OF_FIVE);
        const uint64_t den_5_factors = powers_of_five[cnt_den_5_factors];

        result->den = knownfit_mul(den_2_factors, den_5_factors);
    }else if(num == 0) [[unlikely]]{
        result->num = 0;
        result->den = 1;
    }else{
        const uint8_t cnt_num_2_factors_removed =
            std::min<uint8_t>(static_cast<uint8_t>(std::countr_zero(num)), static_cast<uint8_t>(numDenTenFactors));
        num >>= cnt_num_2_factors_removed;

        const uint8_t cnt_den_2_factors = numDenTenFactors - cnt_num_2_factors_removed;

        result->num = num;
        const uint64_t den_2_factors = (1uLL << cnt_den_2_factors);
        assert(numDenTenFactors <= MAX_NATIVE_POWERS_OF_FIVE);
        const uint64_t den_5_factors = powers_of_five[numDenTenFactors];

        result->den = knownfit_mul(den_2_factors, den_5_factors);
    }
}

/// Parse a decimal string while ignoring the decimal, e.g. 12.030 => 12030
static uint64_t parseDecimalAsInt(std::string_view str, size_t decimal_index) noexcept {
    assert(str.at(decimal_index) == '.');
    #ifndef NDEBUG
    for(size_t i = 0; i < str.size(); i++) assert((str[i] >= '0' && str[i] <= '9') || (i == decimal_index));
    #endif
    if(str.size() == 1) [[unlikely]] return 0;

    return knownfit_str2int_ignore(str, decimal_index);
}

inline static void shaveTrailingZeros(std::string_view& str) noexcept {
    assert(!str.empty());

    // Shave trailing '0' characters (stops at '.' or the first character)
    size_t lastDigitIndex = str.size()-1;
    if(str[lastDigitIndex] == '0') [[unlikely]] {
        while(lastDigitIndex > 0 && str[--lastDigitIndex] == '0');
        str.remove_suffix(str.size()-(lastDigitIndex+1));
    }
}

inline static void shaveLeadingZeros(std::string_view& str) noexcept {
    assert(!str.empty());

    // Shave leading zeros
    size_t firstDigitIndex = 0;
    if(str[firstDigitIndex] == '0') [[unlikely]] {
        while(firstDigitIndex+1 < str.size() && str[++firstDigitIndex] == '0');
        str.remove_prefix(firstDigitIndex);
    }
}

inline static void validateDecimal(std::string_view& str, size_t decimal_index) noexcept {
    assert(str.at(decimal_index) == '.');
    #ifndef NDEBUG
    for(size_t i = 0; i < str.size(); i++) assert((str[i] >= '0' && str[i] <= '9') || (i == decimal_index));
    #endif
}

bool ckd_strdecimal2rat(NativeRational* result, std::string_view str) noexcept {
    assert(!str.empty());
    return ckd_strdecimal2rat(result, str, str.find('.'));
}

bool ckd_strdecimal2rat(NativeRational* result, std::string_view str, size_t decimal_index) noexcept {
    validateDecimal(str, decimal_index);
    shaveTrailingZeros(str);

    if (str.size() > MAX_NATIVE_POWER_OF_TEN + 1) [[unlikely]] return true;

    const uint64_t valIgnoringDecimal = parseDecimalAsInt(str, decimal_index);
    const uint32_t numDenTenFactors = static_cast<uint32_t>(str.size()-(decimal_index+1));
    if(numDenTenFactors > 0) [[likely]]
        reduce(result, valIgnoringDecimal, numDenTenFactors, str.back()=='5');
    else
        *result = NativeRational(valIgnoringDecimal, 1);

    return false;
}

bool ckd_strscientific2rat(NativeRational* result, std::string_view str) noexcept {
    const size_t e_index = str.rfind('e');
    assert(e_index != std::string::npos);
    const size_t e_start = e_index+1;
    if(str.size()-e_index > 8) [[unlikely]] return true;  // Threshold above which will likely overflow later, and below which will parse now
    int64_t numTenFactors = knownfit_str2int_signed(str.substr(e_start));
    std::string_view pre_exponent = str.substr(0, e_index);
    size_t decimal_index = pre_exponent.find('.');
    bool has_decimal = (decimal_index != std::string_view::npos);

    if(has_decimal){
        validateDecimal(pre_exponent, decimal_index);
        shaveTrailingZeros(pre_exponent);
        if(pre_exponent.back() == '.'){
            pre_exponent.remove_suffix(1);
            if(pre_exponent.empty()) [[unlikely]] {
                *result = NativeRational(0, 1);
                return false;
            }
            has_decimal = false;
        }
    }

    uint64_t num;
    if(has_decimal){
        const size_t size_before_shaving_leading_zeros = pre_exponent.size();
        shaveLeadingZeros(pre_exponent);
        decimal_index -= (size_before_shaving_leading_zeros - pre_exponent.size());
        if(pre_exponent.size() > MAX_NATIVE_POWER_OF_TEN + 1) [[unlikely]] return true;
        num = parseDecimalAsInt(pre_exponent, decimal_index);
        numTenFactors -= static_cast<int64_t>(pre_exponent.size()-(decimal_index+1));
    }else{
        shaveLeadingZeros(pre_exponent);
        const size_t size_before_shaving_tail = pre_exponent.size();
        shaveTrailingZeros(pre_exponent);
        if(pre_exponent.empty()) [[unlikely]] {
            *result = NativeRational(0, 1);
            return false;
        }
        if(pre_exponent.size() > MAX_NATIVE_POWER_OF_TEN) [[unlikely]] return true;
        const size_t trailing_zeros = size_before_shaving_tail - pre_exponent.size();
        if(trailing_zeros > static_cast<size_t>(std::numeric_limits<int64_t>::max() / 2)) [[unlikely]] return true;
        num = knownfit_str2int(pre_exponent);
        numTenFactors += static_cast<int64_t>(trailing_zeros);
    }

    if(num == 0) [[unlikely]] {
        *result = NativeRational(0, 1);
        return false;
    }

    if(numTenFactors >= 0){
        if(numTenFactors > MAX_NATIVE_POWER_OF_TEN) [[unlikely]] return true;
        result->den = 1;
        return ckd_mul(&result->num, num, powers_of_ten[numTenFactors]);
    }else{
        if(numTenFactors < -static_cast<int64_t>(MAX_NATIVE_POWER_OF_TEN)) [[unlikely]] return true;
        const uint32_t numDenTenFactors = static_cast<uint32_t>(-numTenFactors);
        reduce(result, num, numDenTenFactors, pre_exponent.back()=='5');
        return false;
    }
}

}  // namespace KiCAS2
