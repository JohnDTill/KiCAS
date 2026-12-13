#include "ki_cas_native_float.h"

#include <cassert>
#include <charconv>
#include <cmath>

namespace KiCAS2 {

static constexpr size_t max_precision = 32;
static size_t precision = 6;

void set_float_string_precision(size_t precision_val) noexcept {
    assert(precision_val <= max_precision);
    precision = std::min(precision_val, max_precision);
}

size_t get_float_string_precision() noexcept {
    return precision;
}

void write_float(std::string& str, FloatingPoint val) {
    constexpr size_t buffer_sze = max_precision + 8;
    char buffer[buffer_sze];
    const std::to_chars_result result = std::to_chars(buffer, buffer+buffer_sze, val, std::chars_format::general, static_cast<int>(precision));
    assert(result.ec == std::errc());
    str.append(buffer, result.ptr - buffer);
}

void write_float_term(std::string& str, FloatingPoint val){
    assert(str[str.size()-2] == '+');
    assert(str[str.size()-1] == ' ');

    if(std::isnan(val)) [[unlikely]] {
        str += "NaN";
    }else if(val >= 0) [[likely]] {
        write_float(str, val);
    }else{
        str[str.size()-2] = '-';
        write_float(str, -val);
    }
}

std::optional<FloatingPoint> strdecimal2floatingpoint(std::string_view str) noexcept {
    long double result;

    const auto parse_result = std::from_chars(str.data(), str.data() + str.size(), result, std::chars_format::fixed);
    if(parse_result.ec == std::errc::result_out_of_range) return {};
    assert(parse_result.ec == std::errc());
    assert(parse_result.ptr == str.data()+str.size());

    return result;
}

std::optional<FloatingPoint> strscientific2floatingpoint(std::string_view str) noexcept {
    long double result;

    const auto parse_result = std::from_chars(str.data(), str.data() + str.size(), result, std::chars_format::scientific);
    if(parse_result.ec == std::errc::result_out_of_range) return {};
    assert(parse_result.ec == std::errc());
    assert(parse_result.ptr == str.data()+str.size());

    return result;
}

}
