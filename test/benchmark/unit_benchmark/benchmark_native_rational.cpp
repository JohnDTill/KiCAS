#include <catch2/catch_test_macros.hpp>
#include <catch2/benchmark/catch_benchmark.hpp>

#include "ki_cas_native_rational.h"
#include "ki_cas_big_num_wrapper.h"

using namespace KiCAS2;

TEST_CASE("ckd_strdecimal2rat (tiny)") {
    const std::string str = "42.64";

    BENCHMARK_ADVANCED( "ckd_strdecimal2rat" )(Catch::Benchmark::Chronometer meter) {
        NativeRational result;
        meter.measure([&](){ckd_strdecimal2rat(&result, str);});
    };
}

TEST_CASE("ckd_strdecimal2rat (tiny, 5 factor)") {
    const std::string str = "42.25";

    BENCHMARK_ADVANCED( "ckd_strdecimal2rat" )(Catch::Benchmark::Chronometer meter) {
        NativeRational result;
        meter.measure([&](){ckd_strdecimal2rat(&result, str);});
    };
}

TEST_CASE("ckd_strdecimal2rat (many 5 factors)") {
    const std::string str = "0.00015625";

    BENCHMARK_ADVANCED( "ckd_strdecimal2rat (6x5)" )(Catch::Benchmark::Chronometer meter) {
        NativeRational result;
        meter.measure([&](){ckd_strdecimal2rat(&result, str);});
    };
}

TEST_CASE("write_native_rational_in_decimal_fmt") {
    SECTION("Leading zeros (many 5 factors)") {
        const NativeRational val(3, 15625); // 3 / 5^6 = 0.000192
        BENCHMARK_ADVANCED("write_native_rational_in_decimal_fmt (0.000192)")(Catch::Benchmark::Chronometer meter) {
            std::string out;
            out.reserve(64);
            meter.measure([&]() {
                out.clear();
                return write_native_rational_in_decimal_fmt(out, val);
            });
        };
    }

    SECTION("Interior decimal point") {
        const NativeRational val(1234567, 625); // 1975.3072
        BENCHMARK_ADVANCED("write_native_rational_in_decimal_fmt (1975.3072)")(Catch::Benchmark::Chronometer meter) {
            std::string out;
            out.reserve(64);
            meter.measure([&]() {
                out.clear();
                return write_native_rational_in_decimal_fmt(out, val);
            });
        };
    }
}

TEST_CASE("ckd_strscientific2rat") {
    SECTION("Integer result"){
        const std::string str = "2.998e8";
        NativeRational result;
        REQUIRE_FALSE(ckd_strscientific2rat(&result, str));
        REQUIRE(result.num == 299800000);
        REQUIRE(result.den == 1);

        BENCHMARK_ADVANCED( "ckd_strscientific2rat (integer)" )(Catch::Benchmark::Chronometer meter) {
            meter.measure([&](){ ckd_strscientific2rat(&result, str); });
        };
    }

    SECTION("Rational result"){
        const std::string str = "25.4e-3";
        NativeRational result;
        REQUIRE_FALSE(ckd_strscientific2rat(&result, str));
        REQUIRE(result.num == 127);
        REQUIRE(result.den == 5000);

        BENCHMARK_ADVANCED( "ckd_strscientific2rat (rational)" )(Catch::Benchmark::Chronometer meter) {
            meter.measure([&](){ ckd_strscientific2rat(&result, str); });
        };
    }
}

TEST_CASE("delayed normalisation") {
    const std::pair<size_t, size_t> fibonacci_and_prime_sequences[] = {
    //    Fib.|Prime
        {   1,   1 },
        {   2,   2 },
        {   3,   3 },
        {   5,   5 },
        {   8,   7 },
        {  13,  11 },
        {  21,  13 },
        {  34,  17 },
        {  55,  19 },
        {  89,  23 },
        { 144,  29 },
        { 233,  31 },
    };

    // EVENTUALLY: re-enable this with rational arithmetic
    // BENCHMARK_ADVANCED( "native" )(Catch::Benchmark::Chronometer meter) {
    //     bool overflow = false;

    //     meter.measure([&](){
    //         NativeRational result(1, 1);

    //         for(const auto entry : fibonacci_and_prime_sequences)
    //             overflow |= ckd_mul(&result, result, NativeRational(entry.first, entry.second));
    //         result.reduceInPlace();
    //     });

    //     REQUIRE_FALSE(overflow);
    // };

    BENCHMARK_ADVANCED( "fmpq_t" )(Catch::Benchmark::Chronometer meter) {
        meter.measure([&](){
            fmpq_t result;
            fmpq_init(result);
            fmpq_set_ui(result, 1, 1);

            for(const auto entry : fibonacci_and_prime_sequences){
                fmpq_t other;
                fmpq_init(other);
                fmpq_set_ui(other, entry.first, entry.second);
                fmpq_mul(result, result, other);
                fmpq_clear(other);
            }

            fmpq_clear(result);
        });
    };
}
