#include "ki_cas_big_num_wrapper.h"

#include <flint/flint.h>
#include <mimalloc.h>

#include <cassert>
#include <cstring>
#include "ki_cas_native_integer.h"
#include "ki_cas_native_powers_of_ten.h"
#include "ki_cas_native_rational.h"
#include <limits>

#ifndef NDEBUG
#include <cstdlib>
#include <iostream>
#include <mutex>
#include <unordered_set>
#endif

/// Number of digits possible in a 128 bit number
#define WIDE_TYPE_DIGITS10 38

namespace KiCAS2 {

void fmpz_10_pow_ui(fmpz_t f, ulong rhs) {
    if(rhs <= std::numeric_limits<uint64_t>::digits10) [[likely]] {
        const uint64_t val = powers_of_ten[rhs];
        if constexpr (sizeof(uint64_t) == sizeof(mp_limb_t)){
            fmpz_set_ui(f, val);
        }else{
            fmpz_set_uiui(f, static_cast<mp_limb_t>(val >> 32), static_cast<mp_limb_t>(val));
        }
    }else{
        fmpz_pow_ui(f, FMPZ_TEN, rhs);
    }
}

void fmpz_10_pow_fmpz(fmpz_t f, const fmpz_t rhs) {
    fmpz_pow_fmpz(f, FMPZ_TEN, rhs);
}

void mpz_init_set_strview(mpz_t f, std::string_view str) {
    assert(!str.empty());
    #ifndef NDEBUG
    for(const char ch : str) assert(ch >= '0' && ch <= '9');
    #endif

    if(str.size() <= std::numeric_limits<uint64_t>::digits10) [[likely]] {
        mpz_init_set_u64(f, knownfit_str2int(str));
    #ifdef __SIZEOF_INT128__
    }else if(str.size() <= WIDE_TYPE_DIGITS10){
        static_assert(sizeof(mp_limb_t) == sizeof(uint64_t));
        const DoubleInt val = knownfit_str2wideint(str);
        mpz_init2(f, 128);
        f->_mp_d[0] = val.low;
        f->_mp_d[1] = val.high;
        f->_mp_size = val.high ? 2 : (val.low != 0);
    #endif
    }else{
        std::string copy(str);
        mpz_init(f);
        const auto code = mpz_set_str(f, copy.data(), 10);
        assert(code == 0);
    }
}

static constexpr size_t base10Digits(size_t number) noexcept {
    size_t digits = 1;
    while((number /= 10) != 0) digits++;
    return digits;
}
static constexpr size_t COEFF_MAX_DIGITS = base10Digits(COEFF_MAX);

fmpz fmpz_from_strview(std::string_view str) {
    assert(!str.empty());
    #ifndef NDEBUG
    for(const char ch : str) assert(ch >= '0' && ch <= '9');
    #endif

    if(str.size() < COEFF_MAX_DIGITS) [[likely]] {
        return knownfit_str2int(str);
#ifdef __SIZEOF_INT128__
    }else if(str.size() <= WIDE_TYPE_DIGITS10){
        const DoubleInt val = knownfit_str2wideint(str);
        fmpz f = 0;
        fmpz_set_uiui(&f, val.high, val.low);
        return f;
#endif
    }else{
        std::string copy(str);
        fmpz f = 0;
        const auto code = fmpz_set_str(&f, copy.data(), 10);
        assert(code == 0);
        return f;
    }
}

void fmpz_init_set_strview(fmpz_t f, std::string_view str) {
    *f = fmpz_from_strview(str);
}

template<class Writer>
static void appendFormatted(std::string& str, size_t max_chars, Writer&& write, size_t skip_prefix = 0) {
    constexpr size_t STACK_BUF_SIZE = 256;
    if(max_chars <= STACK_BUF_SIZE) [[likely]] {
        char buf[STACK_BUF_SIZE];
        write(buf);
        const size_t len = std::strlen(buf + skip_prefix);
        str.append(buf + skip_prefix, len);
    }else{
        const size_t start = str.size();
        str.resize(start + max_chars);
        write(str.data() + start);
        if(skip_prefix > 0){
            const size_t len = std::strlen(str.data() + start + skip_prefix);
            std::memmove(str.data() + start, str.data() + start + skip_prefix, len);
            str.resize(start + len);
        }else{
            str.resize(start + std::strlen(str.data() + start));
        }
    }
}

void write_big_int(std::string& str, const mpz_t val) {
    static constexpr size_t base = 10;
    static constexpr size_t PLUS_ONE_FOR_SIGN = 1;
    static constexpr size_t PLUS_ONE_FOR_NULL_TERMINATOR = 1;

    const size_t max_digits = mpz_sizeinbase10upperbound(val) + (PLUS_ONE_FOR_SIGN + PLUS_ONE_FOR_NULL_TERMINATOR);
    appendFormatted(str, max_digits, [&](char* dst) { mpz_get_str(dst, base, val); });
}

void write_big_int(std::string& str, const fmpz_t val) {
    static constexpr size_t base = 10;
    static constexpr size_t PLUS_ONE_FOR_SIGN = 1;
    static constexpr size_t PLUS_ONE_FOR_NULL_TERMINATOR = 1;

    const size_t max_digits = fmpz_sizeinbase(val, base) + (PLUS_ONE_FOR_SIGN + PLUS_ONE_FOR_NULL_TERMINATOR);
    appendFormatted(str, max_digits, [&](char* dst) { fmpz_get_str(dst, base, val); });
}

void write_big_int(std::string &str, const fmpz val) {
    write_big_int(str, &val);
}

void write_big_int_term(std::string& str, const mpz_t val) {
    assert(str[str.size()-2] == '+');
    assert(str[str.size()-1] == ' ');

    MP_INT big_int = *val;
    if(big_int._mp_size < 0){
        str[str.size()-2] = '-';
        big_int._mp_size = -big_int._mp_size;
        write_big_int(str, &big_int);
    }else{
        write_big_int(str, &big_int);
    }
}

void write_big_int_term(std::string& str, const fmpz val) {
    assert(str[str.size()-2] == '+');
    assert(str[str.size()-1] == ' ');

    if(COEFF_IS_MPZ(val)){
        write_big_int_term(str, COEFF_TO_PTR(val));
    }else{
        str[str.size()-2] = (val >= 0) ? '+' : '-';
        write_native_int(str, std::abs(val));
    }
}

static void write_big_int(std::string& str, const fmpz_t val, bool is_negative) {
    static constexpr size_t base = 10;
    static constexpr size_t PLUS_ONE_FOR_SIGN = 1;
    static constexpr size_t PLUS_ONE_FOR_NULL_TERMINATOR = 1;

    const size_t max_digits = fmpz_sizeinbase(val, base) + (PLUS_ONE_FOR_SIGN + PLUS_ONE_FOR_NULL_TERMINATOR);
    appendFormatted(str, max_digits, [&](char* dst) { fmpz_get_str(dst, base, val); }, is_negative ? 1 : 0);
}

template<bool typeset_fraction> void write_big_rational(std::string& str, const mpq_t val) {
    const __mpz_struct& num = *mpq_numref(val);
    const __mpz_struct& den = *mpq_denref(val);

    if constexpr (typeset_fraction){
        const bool is_negative = (num._mp_size < 0);
        if(is_negative){
            str += '-';
            str += "⁜frac⏴";
            __mpz_struct num_unsigned = num;
            num_unsigned._mp_size = -num_unsigned._mp_size;
            write_big_int(str, &num_unsigned);
        }else{
            str += "⁜frac⏴";
            write_big_int(str, &num);
        }
        str += "⏵⏴";
        write_big_int(str, &den);
        str += "⏵";
    }else{
        static constexpr size_t base = 10;
        static constexpr size_t PLUS_ONE_FOR_SIGN = 1;
        static constexpr size_t PLUS_ONE_FOR_NULL_TERMINATOR = 1;
        static constexpr size_t PLUS_ONE_FOR_DIVISION = 1;
        const size_t max_digits = mpz_sizeinbase10upperbound(&num) + mpz_sizeinbase10upperbound(&den)
                                  + (PLUS_ONE_FOR_SIGN + PLUS_ONE_FOR_NULL_TERMINATOR + PLUS_ONE_FOR_DIVISION);
        appendFormatted(str, max_digits, [&](char* dst) { mpq_get_str(dst, base, val); });
    }
}
template void write_big_rational<false>(std::string& str, const mpq_t val);
template void write_big_rational<true>(std::string& str, const mpq_t val);

template<bool typeset_fraction> void write_big_rational(std::string& str, const fmpq_t val) {
    const fmpz* num = fmpq_numref(val);
    const fmpz* den = fmpq_denref(val);

    if constexpr (typeset_fraction){
        const bool is_negative = (fmpz_sgn(num) == -1);
        if(is_negative) str += '-';
        str += "⁜frac⏴";
        write_big_int(str, num, is_negative);
        str += "⏵⏴";
        write_big_int(str, den, false);
        str += "⏵";
    }else{
        static constexpr size_t base = 10;
        static constexpr size_t PLUS_ONE_FOR_SIGN = 1;
        static constexpr size_t PLUS_ONE_FOR_NULL_TERMINATOR = 1;
        static constexpr size_t PLUS_ONE_FOR_DIVISION = 1;
        const size_t max_digits = fmpz_sizeinbase10upperbound(num) + fmpz_sizeinbase10upperbound(den)
                                  + (PLUS_ONE_FOR_SIGN + PLUS_ONE_FOR_NULL_TERMINATOR + PLUS_ONE_FOR_DIVISION);
        appendFormatted(str, max_digits, [&](char* dst) { _fmpq_get_str(dst, base, num, den); });
    }
}
template void write_big_rational<false>(std::string&, const fmpq_t);
template void write_big_rational<true>(std::string&, const fmpq_t);

template<bool typeset_fraction> void write_big_rational(std::string& str, const fmpq val){
    write_big_rational<typeset_fraction>(str, &val);
}
template void write_big_rational<false>(std::string&, const fmpq);
template void write_big_rational<true>(std::string&, const fmpq);

template<bool typeset_fraction> void write_big_rational_term(std::string& str, const mpq_t val){
    assert(str[str.size()-2] == '+');
    assert(str[str.size()-1] == ' ');

    if(val->_mp_num._mp_size >= 0){
        write_big_rational<typeset_fraction>(str, val);
    }else{
        str.pop_back();
        str.back() = '-';
        const size_t incorrect_sign_index = str.size();
        write_big_rational<typeset_fraction>(str, val);
        str[incorrect_sign_index] = ' ';
    }
}
template void write_big_rational_term<false>(std::string&, const mpq_t);
template void write_big_rational_term<true>(std::string&, const mpq_t);

template<bool typeset_fraction> void write_big_rational_term(std::string& str, const fmpq val){
    assert(str[str.size()-2] == '+');
    assert(str[str.size()-1] == ' ');

    if(fmpq_sgn(&val) >= 0){
        write_big_rational<typeset_fraction>(str, val);
    }else{
        str.pop_back();
        str.back() = '-';
        const size_t incorrect_sign_index = str.size();
        write_big_rational<typeset_fraction>(str, val);
        str[incorrect_sign_index] = ' ';
    }
}
template void write_big_rational_term<false>(std::string&, const fmpq);
template void write_big_rational_term<true>(std::string&, const fmpq);

inline static fmpq conv(NativeRational val) {
    fmpq ans {0, 0};
    if constexpr (sizeof(val.num) == sizeof(mp_limb_t)){
        fmpz_set_ui(&ans.num, val.num);
        fmpz_set_ui(&ans.den, val.den);
    }else{
        fmpz_set_uiui(&ans.num, static_cast<mp_limb_t>(val.num >> 32), static_cast<mp_limb_t>(val.num));
        fmpz_set_uiui(&ans.den, static_cast<mp_limb_t>(val.den >> 32), static_cast<mp_limb_t>(val.den));
    }

    return ans;
}

fmpq fmpq_from_decimal_str(std::string_view str) {
    assert(!str.empty());
    const auto decimal_index = str.find('.');
    if(decimal_index == std::string::npos) return {fmpz_from_strview(str), *FMPZ_ONE};
    else return fmpq_from_decimal_str(str, decimal_index);
}

fmpq fmpq_from_decimal_str(std::string_view str, size_t decimal_index) {
    assert(str.at(decimal_index) == '.');
    NativeRational result;
    if(ckd_strdecimal2rat(&result, str, decimal_index) == false)
        return conv(result);

    fmpz lead = (decimal_index > 0) ? fmpz_from_strview(str.substr(0, decimal_index)) : 0;

    std::string_view frac = str.substr(decimal_index + 1);
    while(!frac.empty() && frac.back() == '0') frac.remove_suffix(1);
    if(frac.empty()) return {lead, *FMPZ_ONE};

    fmpz num = fmpz_from_strview(frac);
    fmpz den = 0;
    fmpz_10_pow_ui(&den, frac.size());
    fmpq_t tail {{num, den}};
    fmpq_canonicalise(tail);

    fmpq_add_fmpz(tail, tail, &lead);
    fmpz_clear(&lead);

    return *tail;
}

fmpq fmpq_from_scientific_str(std::string_view str) {
    assert(!str.empty());

    NativeRational result;
    if(ckd_strscientific2rat(&result, str) == false)
        return conv(result);

    const size_t e_index = str.find('e');
    assert(e_index != std::string::npos);

    fmpq lhs = fmpq_from_decimal_str(str.substr(0, e_index));
    if(fmpq_is_zero(&lhs)) [[unlikely]] return lhs;

    size_t exp_start = e_index + 1;

    const bool hasNegativePrefix = (str[exp_start] == '-');
    const bool hasPositivePrefix = (str[exp_start] == '+');
    exp_start += (hasNegativePrefix || hasPositivePrefix);
    const std::string_view exp_digits = str.substr(exp_start);

    fmpz tenPower = 0;

    uint64_t native_exp;
    if(ckd_str2int(&native_exp, exp_digits) == false && native_exp <= std::numeric_limits<ulong>::max()){
        fmpz_10_pow_ui(&tenPower, static_cast<ulong>(native_exp));
    }else{
        fmpz exp = fmpz_from_strview(exp_digits);
        fmpz_10_pow_fmpz(&tenPower, &exp);
        fmpz_clear(&exp);
    }

    const auto op = hasNegativePrefix ? &fmpq_div_fmpz : &fmpq_mul_fmpz;
    (*op)(&lhs, &lhs, &tenPower);
    fmpz_clear(&tenPower);

    return lhs;
}

fmpz fmpz_from_scientific_str(std::string_view str) {
    const size_t e_index = str.find('e');
    assert(e_index != std::string::npos);

    fmpz lhs = fmpz_from_strview(str.substr(0, e_index));
    if(lhs == 0) [[unlikely]] return 0;

    size_t exp_start = e_index + 1;

    assert(str[exp_start] != '-');
    const bool hasPositivePrefix = (str[exp_start] == '+');
    exp_start += hasPositivePrefix;
    const std::string_view exp_digits = str.substr(exp_start);

    fmpz exp = fmpz_from_strview(exp_digits);
    if(COEFF_IS_MPZ(exp)){
        fmpz tenPower = 0;
        fmpz_10_pow_fmpz(&tenPower, &exp);
        fmpz_clear(&exp);
        fmpz_mul(&lhs, &lhs, &tenPower);
        fmpz_clear(&tenPower);

        // EVENTUALLY: this branch should return an error code
    }else if(exp > std::numeric_limits<size_t>::digits10){
        // EVENTUALLY: return an error code for excessive values

        fmpz tenPower = 0;
        assert(fmpz_sgn(&exp) == 1);
        fmpz_10_pow_ui(&tenPower, exp);
        fmpz_mul(&lhs, &lhs, &tenPower);
        fmpz_clear(&tenPower);
    }else{
        fmpz_mul_ui(&lhs, &lhs, static_cast<ulong>(powers_of_ten[exp]));
    }

    return lhs;
}

static void* miGmpRealloc(void* p, size_t /*old_size*/, size_t new_size) noexcept {
    return mi_realloc(p, new_size);
}

static void miGmpFree(void* p, size_t old_size) noexcept {
    mi_free_size(p, old_size);
}

#if !defined(NDEBUG) && defined(TEST_GMP_LEAKS)
static std::unordered_set<const void*> allocated_memory;
static std::mutex allocation_mutex;

static void* leakTrackingAlloc(size_t n) {
    void* allocated = mi_malloc(n);
    if(allocated){
        std::lock_guard<std::mutex> lock(allocation_mutex);
        const auto result = allocated_memory.insert(allocated);
        assert(result.second);
    }
    return allocated;
}

static void leakTrackingFree(void* p, size_t old_size) noexcept {
    if(!p) return;
    std::lock_guard<std::mutex> lock(allocation_mutex);
    allocated_memory.erase(p);
    mi_free_size(p, old_size);
}

static void* leakTrackingRealloc(void* p, size_t old, size_t n) {
    void* reallocated = nullptr;
    if(n != 0){
        reallocated = leakTrackingAlloc(n);
        if(reallocated && p) std::memcpy(reallocated, p, std::min(old, n));
    }
    leakTrackingFree(p, old);
    return reallocated;
}

struct Init {
    Init(){
        mp_set_memory_functions(leakTrackingAlloc, leakTrackingRealloc, leakTrackingFree);
        __flint_set_memory_functions(mi_malloc, mi_calloc, mi_realloc, mi_free);
        std::cout << "GMP leak checking is active" << std::endl;
    }
};

static Init memoryTrackingInit;

bool isAllGmpMemoryFreed() noexcept {
    std::lock_guard<std::mutex> lock(allocation_mutex);
    return allocated_memory.empty();
}

bool isAllGmpMemoryFreed_resetIfNot() noexcept {
    flint_cleanup();
    std::lock_guard<std::mutex> lock(allocation_mutex);
    const bool all_freed = allocated_memory.empty();
    if(!all_freed) allocated_memory.clear();
    return all_freed;
}

#else

struct Init {
    Init(){
        mp_set_memory_functions(mi_malloc, miGmpRealloc, miGmpFree);
        __flint_set_memory_functions(mi_malloc, mi_calloc, mi_realloc, mi_free);
    }
};

static Init fastAllocatorInit;

#endif

}
