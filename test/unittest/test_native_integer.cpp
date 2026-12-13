#include <catch2/catch_test_macros.hpp>

#include "ki_cas_native_integer.h"

#include <bit>
#include <cmath>
#include <limits>
#include <optional>

using namespace KiCAS2;

static constexpr uint64_t MAX = std::numeric_limits<uint64_t>::max();

#ifdef CONFIRM_32BIT_COMPILATION
#include <iostream>
TEST_CASE( "confirm_32bit" ) {
    REQUIRE(sizeof(size_t)*8 == 32);
    std::cout << "Confirmed program under test is 32-bit." << std::endl;
}
#endif

#ifdef CONFIRM_BIG_ENDIAN_COMPILATION
static_assert(std::endian::native == std::endian::big);
#endif

TEST_CASE( "ckd_add" ) {
    uint64_t result;

    REQUIRE_FALSE(ckd_add(&result, 0, 0));
    REQUIRE(result == 0);

    REQUIRE_FALSE(ckd_add(&result, 1, 1));
    REQUIRE(result == 2);

    REQUIRE_FALSE(ckd_add(&result, 0, MAX));
    REQUIRE(result == MAX);

    REQUIRE(true == ckd_add(&result, 1, MAX));

    REQUIRE_FALSE(ckd_add(&result, MAX/2, MAX/2));
    REQUIRE(result == MAX-1);

    REQUIRE(true == ckd_add(&result, 1+MAX/2, 1+MAX/2));
}

TEST_CASE( "ckd_mul" ) {
    uint64_t result;

    REQUIRE_FALSE(ckd_mul(&result, 0, 0));
    REQUIRE(result == 0);

    REQUIRE_FALSE(ckd_mul(&result, 1, 1));
    REQUIRE(result == 1);

    REQUIRE_FALSE(ckd_mul(&result, 2, 2));
    REQUIRE(result == 4);

    REQUIRE_FALSE(ckd_mul(&result, 1, MAX));
    REQUIRE(result == MAX);

    REQUIRE(true == ckd_mul(&result, 2, MAX));

    REQUIRE_FALSE(ckd_mul(&result, 2, MAX/2));
    REQUIRE(result == MAX-1);

    REQUIRE(true == ckd_mul(&result, 3, MAX/2));
}

TEST_CASE( "ckd_sqrt" ) {
    uint64_t result;

    REQUIRE_FALSE(ckd_sqrt(&result, 0));
    REQUIRE(result == 0);

    REQUIRE_FALSE(ckd_sqrt(&result, 1));
    REQUIRE(result == 1);

    REQUIRE_FALSE(ckd_sqrt(&result, 4));
    REQUIRE(result == 2);

    REQUIRE(true == ckd_sqrt(&result, 2));
    REQUIRE(true == ckd_sqrt(&result, 3));

    constexpr uint64_t max_squarable_number = MAX >> (sizeof(uint64_t)*8/2);
    REQUIRE_FALSE(ckd_sqrt(&result, max_squarable_number * max_squarable_number));
    REQUIRE(result == max_squarable_number);

    for(uint64_t i = max_squarable_number - 10; i < max_squarable_number; i++){
        REQUIRE_FALSE(ckd_sqrt(&result, i * i));
        REQUIRE(result == i);
    }
}

/* This is feasible for 64-bit uint64_t, but a ~1hr runtime. */
// TEST_CASE( "ckd_sqrt (Exhaustive)" ) {
//     uint64_t result;
//     constexpr uint64_t max_squarable_number = MAX >> (sizeof(uint64_t)*8/2);
//     for (uint64_t i = 0; i <= max_squarable_number; i++){
//         const uint64_t square = i * i;
//         REQUIRE_FALSE(ckd_sqrt(&result, square));
//         REQUIRE(result == i);
//     }
// }

TEST_CASE( "ckd_cbrt" ) {
    uint64_t result;

    REQUIRE_FALSE(ckd_cbrt(&result, 0));
    REQUIRE(result == 0);

    REQUIRE_FALSE(ckd_cbrt(&result, 1));
    REQUIRE(result == 1);

    REQUIRE_FALSE(ckd_cbrt(&result, 8));
    REQUIRE(result == 2);

    REQUIRE_FALSE(ckd_cbrt(&result, 27));
    REQUIRE(result == 3);

    REQUIRE(true == ckd_cbrt(&result, 2));
    REQUIRE(true == ckd_cbrt(&result, 3));
    REQUIRE(true == ckd_cbrt(&result, 4));

    const uint64_t max_cubeable_number = static_cast<uint64_t>(std::cbrtl(static_cast<long double>(MAX)));
    REQUIRE_FALSE(ckd_cbrt(&result, max_cubeable_number * max_cubeable_number * max_cubeable_number));
    REQUIRE(result == max_cubeable_number);

    for(uint64_t i = max_cubeable_number - 10; i < max_cubeable_number; i++){
        REQUIRE_FALSE(ckd_cbrt(&result, i * i * i));
        REQUIRE(result == i);
    }
}

TEST_CASE( "ckd_cbrt (Exhaustive)" ) {
    uint64_t result;
    const uint64_t max_cubeable_number = static_cast<uint64_t>(std::cbrtl(static_cast<long double>(MAX)));
    std::optional<uint64_t> failing_number = std::nullopt;

    for (uint64_t i = 0; i <= max_cubeable_number; i++){
        const bool no_int_root = ckd_cbrt(&result, i*i*i);
        const bool incorrect = (result != i);

        if(no_int_root || incorrect){
            failing_number = i;
            break;
        }
    }

    REQUIRE(!failing_number.has_value());
}

TEST_CASE( "ckd_nrt" ) {
    uint64_t result;

    REQUIRE_FALSE(ckd_nrt(&result, 0, 4));
    REQUIRE(result == 0);

    REQUIRE_FALSE(ckd_nrt(&result, 1, 4));
    REQUIRE(result == 1);

    REQUIRE_FALSE(ckd_nrt(&result, 16, 4));
    REQUIRE(result == 2);

    REQUIRE_FALSE(ckd_nrt(&result, 81, 4));
    REQUIRE(result == 3);

    REQUIRE(true == ckd_nrt(&result, 2, 4));
    REQUIRE(true == ckd_nrt(&result, 3, 4));
    REQUIRE(true == ckd_nrt(&result, 4, 4));

    constexpr uint64_t max_exponent = sizeof(uint64_t)*8 - 1;
    REQUIRE_FALSE(ckd_nrt(&result, 1uLL << max_exponent, max_exponent));
    REQUIRE(result == 2);

    REQUIRE(true == ckd_nrt(&result, 1uLL << max_exponent, max_exponent-1));
}

TEST_CASE( "ckd_nrt (Exhaustive)" ) {
    uint64_t result;
    constexpr uint64_t max_exponent = sizeof(uint64_t)*8 - 1;
    std::optional<std::pair<uint64_t, uint64_t>> failing_nrt = std::nullopt;

    for(uint64_t exp = 4; exp <= max_exponent; exp++){
        constexpr double fudge_factor = 1e-6;  // This keeps solving as 2^64, which is out of range
        const uint64_t max_base = static_cast<uint64_t>(std::pow(MAX, 1.0/exp) - fudge_factor);

        for(uint64_t base = 0; base <= max_base; base++){
            const uint64_t arg = knownfit_pow(base, exp);

            const bool no_int_root = ckd_nrt(&result, arg, exp);
            const bool incorrect = (result != base);

            if(no_int_root || incorrect){
                failing_nrt = std::make_pair(base, exp);
                break;
            }
        }

        if(failing_nrt.has_value()) break;
    }

    REQUIRE(!failing_nrt.has_value());
}

TEST_CASE( "ckd_pow" ) {
    uint64_t result;

    REQUIRE_FALSE(ckd_pow(&result, 2, 3));
    REQUIRE(result == 8);

    REQUIRE_FALSE(ckd_pow(&result, 2, sizeof(uint64_t)*8-1));
    REQUIRE(result == (1uLL << (sizeof(uint64_t)*8-1)));

    REQUIRE(true == ckd_pow(&result, 2, sizeof(uint64_t)*8));
}

TEST_CASE( "ckd_pow (More thorough)" ) {
    uint64_t result;
    constexpr uint64_t max_exp = sizeof(uint64_t)*8-1;
    std::optional<std::pair<uint64_t, uint64_t>> failing_pow = std::nullopt;

    for(uint64_t exp = 2; exp <= max_exp; exp++){
        constexpr double fudge_factor = 1e-6;  // This keeps solving as 2^64, which is out of range
        const uint64_t max_base = static_cast<uint64_t>(std::pow(MAX, 1.0/exp) - fudge_factor);

        const bool overflow = ckd_pow(&result, max_base, exp);
        const bool incorrect = !overflow && knownfit_pow(max_base, exp) != result;

        if(overflow || incorrect){
            failing_pow = std::make_pair(max_base, exp);
            break;
        }
    }

    REQUIRE(!failing_pow.has_value());
}

TEST_CASE( "write_native_int" ) {
    std::string str;

    str.clear();
    write_native_int(str, 0uLL);
    REQUIRE(str == "0");

    str.clear();
    write_native_int(str, 42uLL);
    REQUIRE(str == "42");

    str.clear();
    write_native_int(str, 1234uLL);
    REQUIRE(str == "1234");

    str.clear();
    write_native_int(str, MAX);
    REQUIRE(str == std::to_string(MAX));
}

TEST_CASE( "ckd_str2int" ) {
    uint64_t result;

    REQUIRE_FALSE(ckd_str2int(&result, "0"));
    REQUIRE(result == 0);

    REQUIRE_FALSE(ckd_str2int(&result, "42"));
    REQUIRE(result == 42);

    REQUIRE_FALSE(ckd_str2int(&result, "4321"));
    REQUIRE(result == 4321);

    REQUIRE_FALSE(ckd_str2int(&result, std::to_string(MAX)));
    REQUIRE(result == MAX);

    std::string too_large_int = std::to_string(MAX);
    too_large_int.back()++;
    assert(too_large_int.back() >= '0' && too_large_int.back() <= '9');
    REQUIRE(true == ckd_str2int(&result, too_large_int));
}

TEST_CASE( "ckd_str2int_valid_region" ) {
    uint64_t result;

    std::string str("1234");
    std::string_view view(str.data()+1, 2);

    REQUIRE_FALSE(ckd_str2int(&result, view));
    REQUIRE(result == 23);
}
