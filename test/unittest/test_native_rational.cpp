#include <catch2/catch_test_macros.hpp>

#include "ki_cas_native_rational.h"

#include "ki_cas_native_integer.h"

using namespace KiCAS2;

static constexpr uint64_t MAX = std::numeric_limits<uint64_t>::max();

TEST_CASE( "NativeRational conversions" ) {
    NativeRational num(5, 2);
    REQUIRE(static_cast<long double>(num) == 2.5l);
    REQUIRE(static_cast<double>(num) == 2.5);
    REQUIRE(static_cast<float>(num) == 2.5f);
    REQUIRE(static_cast<uint64_t>(num) == 2);
}

static void compareHelper(NativeRational rat, uint64_t floor, bool is_floor) {
    assert(floor < MAX);

    REQUIRE((rat == floor) == is_floor);
    REQUIRE((floor == rat) == is_floor);
    REQUIRE((rat != floor) == !is_floor);
    REQUIRE((floor != rat) == !is_floor);

    REQUIRE( !(rat == floor+1) );
    REQUIRE( !(floor+1 == rat) );
    REQUIRE( rat != floor+1 );
    REQUIRE( floor+1 != rat );

    REQUIRE(rat >= floor);
    REQUIRE(floor <= rat);
    REQUIRE((rat <= floor) == is_floor);
    REQUIRE((floor >= rat) == is_floor);

    REQUIRE((rat > floor) == !is_floor);
    REQUIRE((floor < rat) == !is_floor);
    REQUIRE(!(rat < floor));
    REQUIRE(!(floor > rat));

    REQUIRE(!(rat >= floor+1));
    REQUIRE(!(floor+1 <= rat));
    REQUIRE(rat <= floor+1);
    REQUIRE(floor+1 >= rat);

    REQUIRE(!(rat > floor+1));
    REQUIRE(!(floor+1 < rat));
    REQUIRE(rat < floor+1);
    REQUIRE(floor+1 > rat);
}

TEST_CASE( "NativeRational vs. size_t comparisons" ) {
    compareHelper(NativeRational(3,2), 1, false);
    compareHelper(NativeRational(10,5), 2, true);
    compareHelper(NativeRational(MAX, MAX-1), 1, false);
    compareHelper(NativeRational(MAX-1, MAX-1), 1, true);
}

TEST_CASE( "NativeRational vs. NativeRational comparisons" ) {
    REQUIRE(!(NativeRational(1,3) == NativeRational(1,5)));
    REQUIRE(NativeRational(1,3) != NativeRational(1,5));
    REQUIRE(NativeRational(1,3) > NativeRational(1,5));
    REQUIRE(NativeRational(1,3) >= NativeRational(1,5));
    REQUIRE(NativeRational(1,5) < NativeRational(1,3));
    REQUIRE(NativeRational(1,5) <= NativeRational(1,3));

    REQUIRE(NativeRational(7,3) == NativeRational(14,6));
    REQUIRE(!(NativeRational(7,3) != NativeRational(14,6)));
    REQUIRE(!(NativeRational(7,3) > NativeRational(14,6)));
    REQUIRE(NativeRational(7,3) >= NativeRational(14,6));
    REQUIRE(!(NativeRational(7,3) < NativeRational(14,6)));
    REQUIRE(NativeRational(7,3) <= NativeRational(14,6));

    REQUIRE(!(NativeRational(2, MAX-2) == NativeRational(2, MAX)));
    REQUIRE(NativeRational(2, MAX-2) != NativeRational(2, MAX));
    REQUIRE(NativeRational(2, MAX-2) >= NativeRational(2, MAX));
    REQUIRE(NativeRational(2, MAX-2) > NativeRational(2, MAX));
    REQUIRE(NativeRational(2, MAX) <= NativeRational(2, MAX-2));
    REQUIRE(NativeRational(2, MAX) < NativeRational(2, MAX-2));

    REQUIRE(NativeRational(6, MAX-1) == NativeRational(3, (MAX-1)/2));
    REQUIRE(!(NativeRational(6, MAX-1) != NativeRational(3, (MAX-1)/2)));
    REQUIRE(NativeRational(6, MAX-1) >= NativeRational(3, (MAX-1)/2));
    REQUIRE(!(NativeRational(6, MAX-1) > NativeRational(3, (MAX-1)/2)));
    REQUIRE(NativeRational(6, MAX-1) <= NativeRational(3, (MAX-1)/2));
    REQUIRE(!(NativeRational(6, MAX-1) < NativeRational(3, (MAX-1)/2)));
}

TEST_CASE( "NativeRational::reduceInPlace" ) {
    NativeRational one_half(2, 4);
    one_half.reduceInPlace();
    REQUIRE(one_half.num == 1);
    REQUIRE(one_half.den == 2);

    NativeRational one(MAX, MAX);
    one.reduceInPlace();
    REQUIRE(one.num == 1);
    REQUIRE(one.den == 1);

    NativeRational zero(0, 10);
    zero.reduceInPlace();
    REQUIRE(zero.num == 0);
    REQUIRE(zero.den == 1);

    NativeRational irreducible(MAX-1, MAX);
    irreducible.reduceInPlace();
    REQUIRE(irreducible.num == MAX-1);
    REQUIRE(irreducible.den == MAX);
}

TEST_CASE( "write_native_rational" ) {
    std::string str = "x + ";
    NativeRational num(3,2);

    SECTION("plaintext"){
        write_native_rational<PLAINTEXT_OUTPUT>(str, num);
        REQUIRE(str == "x + 3/2");
    }

    SECTION("typeset"){
        write_native_rational<TYPESET_OUTPUT>(str, num);
        REQUIRE(str == "x + ⁜frac⏴3⏵⏴2⏵");
    }
}

TEST_CASE( "write_native_rational_in_decimal_fmt" ) {
    std::string str = "x = ";

    SECTION(""){
        REQUIRE(write_native_rational_in_decimal_fmt(str, NativeRational(1,5)));
        REQUIRE(str == "x = 0.2");
    }

    SECTION(""){
        REQUIRE(write_native_rational_in_decimal_fmt(str, NativeRational(1,50)));
        REQUIRE(str == "x = 0.02");
    }

    SECTION(""){
        REQUIRE(write_native_rational_in_decimal_fmt(str, NativeRational(16,5)));
        REQUIRE(str == "x = 3.2");
    }

    SECTION(""){
        REQUIRE(write_native_rational_in_decimal_fmt(str, NativeRational(1,2)));
        REQUIRE(str == "x = 0.5");
    }

    SECTION(""){
        REQUIRE(write_native_rational_in_decimal_fmt(str, NativeRational(1,20)));
        REQUIRE(str == "x = 0.05");
    }

    SECTION(""){
        REQUIRE(write_native_rational_in_decimal_fmt(str, NativeRational(7,2)));
        REQUIRE(str == "x = 3.5");
    }

    SECTION(""){
        REQUIRE(write_native_rational_in_decimal_fmt(str, NativeRational(3,10)));
        REQUIRE(str == "x = 0.3");
    }

    SECTION(""){
        REQUIRE(write_native_rational_in_decimal_fmt(str, NativeRational(3,1000)));
        REQUIRE(str == "x = 0.003");
    }

    SECTION(""){
        REQUIRE(write_native_rational_in_decimal_fmt(str, NativeRational(169,100)));
        REQUIRE(str == "x = 1.69");
    }

    SECTION(""){
        REQUIRE(write_native_rational_in_decimal_fmt(str, NativeRational(169,10)));
        REQUIRE(str == "x = 16.9");
    }

    SECTION("Approximation less than 1"){
        REQUIRE_FALSE(write_native_rational_in_decimal_fmt(str, NativeRational(1,3)));
    }

    SECTION("Approximation greater than 1"){
        REQUIRE_FALSE(write_native_rational_in_decimal_fmt(str, NativeRational(103,13)));
    }

    SECTION("Integer"){
        REQUIRE_FALSE(write_native_rational_in_decimal_fmt(str, NativeRational(7,1)));
    }

    SECTION("Largest power of five in 64-bit range"){
        REQUIRE(write_native_rational_in_decimal_fmt(str, NativeRational(1, 1uLL << 27)));
        REQUIRE(str == "x = 0.000000007450580596923828125");
    }

    SECTION("Largest power of two in denominator"){
        REQUIRE_FALSE(write_native_rational_in_decimal_fmt(str, NativeRational(1, 1uLL << 63)));
        // REQUIRE(str == "x = 0.000000000000000000108420217248550443400745280086994171142578125");
    }
}

TEST_CASE( "ckd_strdecimal2rat" ) {
    NativeRational result;

    SECTION("No factors"){
        REQUIRE_FALSE(ckd_strdecimal2rat(&result, "1.3"));
        REQUIRE(result.num == 13);
        REQUIRE(result.den == 10);

        REQUIRE_FALSE(ckd_strdecimal2rat(&result, "127.589"));
        REQUIRE(result.num == 127589);
        REQUIRE(result.den == 1000);

        REQUIRE_FALSE(ckd_strdecimal2rat(&result, ".7"));
        REQUIRE(result.num == 7);
        REQUIRE(result.den == 10);

        REQUIRE_FALSE(ckd_strdecimal2rat(&result, ".017"));
        REQUIRE(result.num == 17);
        REQUIRE(result.den == 1000);

        std::string overflow_fit = '.' + std::to_string(MAX);
        overflow_fit.back() = '1';
        REQUIRE(true == ckd_strdecimal2rat(&result, overflow_fit));
    }

    SECTION("Factor of 2"){
        REQUIRE_FALSE(ckd_strdecimal2rat(&result, "2.2"));
        REQUIRE(result.num == 11);
        REQUIRE(result.den == 5);

        REQUIRE_FALSE(ckd_strdecimal2rat(&result, "123.4"));
        REQUIRE(result.num == 617);
        REQUIRE(result.den == 5);

        REQUIRE_FALSE(ckd_strdecimal2rat(&result, ".2"));
        REQUIRE(result.num == 1);
        REQUIRE(result.den == 5);

        REQUIRE_FALSE(ckd_strdecimal2rat(&result, ".04"));
        REQUIRE(result.num == 1);
        REQUIRE(result.den == 25);

        REQUIRE_FALSE(ckd_strdecimal2rat(&result, ".64"));
        REQUIRE(result.num == 16);
        REQUIRE(result.den == 25);

        constexpr uint64_t nonfitting_num = (MAX / 2) * 2;  // Reduces, but still doesn't fit
        const std::string nonfit = '.' + std::to_string(nonfitting_num);
        REQUIRE(true == ckd_strdecimal2rat(&result, nonfit));
    }

    SECTION("Factor of 5"){
        REQUIRE_FALSE(ckd_strdecimal2rat(&result, "2.5"));
        REQUIRE(result.num == 5);
        REQUIRE(result.den == 2);

        REQUIRE_FALSE(ckd_strdecimal2rat(&result, ".5"));
        REQUIRE(result.num == 1);
        REQUIRE(result.den == 2);

        REQUIRE_FALSE(ckd_strdecimal2rat(&result, ".25"));
        REQUIRE(result.num == 1);
        REQUIRE(result.den == 4);

        REQUIRE_FALSE(ckd_strdecimal2rat(&result, ".625"));
        REQUIRE(result.num == 5);
        REQUIRE(result.den == 8);

        constexpr uint64_t nonfitting_num = (MAX / 5) * 5;  // Reduces, but still doesn't fit
        const std::string nonfit = '.' + std::to_string(nonfitting_num);
        REQUIRE(true == ckd_strdecimal2rat(&result, nonfit));
    }

    SECTION("Multiple factors of 5"){
        REQUIRE_FALSE(ckd_strdecimal2rat(&result, "1.125"));
        REQUIRE(result.num == 9);
        REQUIRE(result.den == 8);
    }

    SECTION("Trimmed zeros"){
        REQUIRE_FALSE(ckd_strdecimal2rat(&result, "1.30"));
        REQUIRE(result.num == 13);
        REQUIRE(result.den == 10);

        REQUIRE_FALSE(ckd_strdecimal2rat(&result, "3.00"));
        REQUIRE(result.num == 3);
        REQUIRE(result.den == 1);

        REQUIRE_FALSE(ckd_strdecimal2rat(&result, "3."));
        REQUIRE(result.num == 3);
        REQUIRE(result.den == 1);

        REQUIRE_FALSE(ckd_strdecimal2rat(&result, ".000000"));
        REQUIRE(result.num == 0);
        REQUIRE(result.den == 1);

        REQUIRE_FALSE(ckd_strdecimal2rat(&result, ".70000000000000000000000000000000000000000000000"));
        REQUIRE(result.num == 7);
        REQUIRE(result.den == 10);

        REQUIRE_FALSE(ckd_strdecimal2rat(&result, ".3"));
        REQUIRE(result.num == 3);
        REQUIRE(result.den == 10);

        REQUIRE_FALSE(ckd_strdecimal2rat(&result, "0.3"));
        REQUIRE(result.num == 3);
        REQUIRE(result.den == 10);

        REQUIRE_FALSE(ckd_strdecimal2rat(&result, "000.3"));
        REQUIRE(result.num == 3);
        REQUIRE(result.den == 10);

        REQUIRE_FALSE(ckd_strdecimal2rat(&result, "001.3"));
        REQUIRE(result.num == 13);
        REQUIRE(result.den == 10);

        REQUIRE_FALSE(ckd_strdecimal2rat(&result, "00.00"));
        REQUIRE(result.num == 0);
        REQUIRE(result.den == 1);

        REQUIRE_FALSE(ckd_strdecimal2rat(&result, ".00"));
        REQUIRE(result.num == 0);
        REQUIRE(result.den == 1);

        REQUIRE_FALSE(ckd_strdecimal2rat(&result, "00."));
        REQUIRE(result.num == 0);
        REQUIRE(result.den == 1);

        REQUIRE_FALSE(ckd_strdecimal2rat(&result, "."));
        REQUIRE(result.num == 0);
        REQUIRE(result.den == 1);
    }

    SECTION("Leading zeros boundary and overflow"){
        // Ends in '5': exceeds powers_of_five table (28 factors of 5 after /5)
        REQUIRE(true == ckd_strdecimal2rat(&result, '.' + std::string(28, '0') + '5'));
        // Ends in '5': >= 64 digits (would shift 1uLL << 64)
        REQUIRE(true == ckd_strdecimal2rat(&result, '.' + std::string(63, '0') + '5'));
        // Ends in '5': >= 256 digits (would wrap uint8_t to 1 and falsely return 1/2)
        REQUIRE(true == ckd_strdecimal2rat(&result, '.' + std::string(256, '0') + '5'));
        // Non-'5': exceeds powers_of_five table (28 digits)
        REQUIRE(true == ckd_strdecimal2rat(&result, '.' + std::string(27, '0') + '1'));
    }

    SECTION("Overflow"){
        std::string test_str;

        // Test the shortest 0.9999999... which does not fit
        test_str = "0." + std::string(std::numeric_limits<uint64_t>::digits10+1, '9');
        REQUIRE(true == ckd_strdecimal2rat(&result, test_str));

        // Test a combination of leading and trailing values which does not fit
        test_str = "999." + std::string(std::numeric_limits<uint64_t>::digits10, '9');
        REQUIRE(true == ckd_strdecimal2rat(&result, test_str));

        // Test a leading value which does not fit
        REQUIRE(true == ckd_strdecimal2rat(&result, "265252859812191058636308480000000.1"));
    }
}

TEST_CASE( "ckd_strscientific2rat" ) {
    NativeRational result;

    SECTION("Integer Positive Exponent"){
        REQUIRE_FALSE(ckd_strscientific2rat(&result, "1e2"));
        REQUIRE(result.num == 100);
        REQUIRE(result.den == 1);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "0e2"));
        REQUIRE(result.num == 0);
        REQUIRE(result.den == 1);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "23e1"));
        REQUIRE(result.num == 230);
        REQUIRE(result.den == 1);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "0000000000000000000000000000000000000000000000001234e5"));
        REQUIRE(result.num == 123400000);
        REQUIRE(result.den == 1);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "000000000000000000000000000000000000000000000000e5"));
        REQUIRE(result.num == 0);
        REQUIRE(result.den == 1);

        REQUIRE(true == ckd_strscientific2rat(&result, "1e100"));
    }

    SECTION("Integer Negative Exponent"){
        REQUIRE_FALSE(ckd_strscientific2rat(&result, "1e-2"));
        REQUIRE(result.num == 1);
        REQUIRE(result.den == 100);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "4e-2"));
        REQUIRE(result.num == 1);
        REQUIRE(result.den == 25);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "0e-2"));
        REQUIRE(result.num == 0);
        REQUIRE(result.den == 1);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "23e-1"));
        REQUIRE(result.num == 23);
        REQUIRE(result.den == 10);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "0000000000000000000000000000000000000000000000004321e-5"));
        REQUIRE(result.num == 4321);
        REQUIRE(result.den == 100000);

        REQUIRE(true == ckd_strscientific2rat(&result, "1e-100"));
    }

    SECTION("Decimal Positive Exponent To Integer"){
        REQUIRE_FALSE(ckd_strscientific2rat(&result, "1.2e3"));
        REQUIRE(result.num == 1200);
        REQUIRE(result.den == 1);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "0.2e3"));
        REQUIRE(result.num == 200);
        REQUIRE(result.den == 1);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "000000000000000000000000000000000000000000000000.2e3"));
        REQUIRE(result.num == 200);
        REQUIRE(result.den == 1);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "0.200000000000000000000000000000000000000000000000e3"));
        REQUIRE(result.num == 200);
        REQUIRE(result.den == 1);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "0.0e3"));
        REQUIRE(result.num == 0);
        REQUIRE(result.den == 1);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "20.0e1"));
        REQUIRE(result.num == 200);
        REQUIRE(result.den == 1);

        REQUIRE(true == ckd_strscientific2rat(&result, "1.2e100"));
    }

    SECTION("Decimal Positive Exponent To Rational"){
        REQUIRE_FALSE(ckd_strscientific2rat(&result, "1.23e1"));
        REQUIRE(result.num == 123);
        REQUIRE(result.den == 10);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "0.002e2"));
        REQUIRE(result.num == 1);
        REQUIRE(result.den == 5);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "0000000000000000000000000000000000000000000000000.005e2"));
        REQUIRE(result.num == 1);
        REQUIRE(result.den == 2);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, ".0050000000000000000000000000000000000000000000000000e2"));
        REQUIRE(result.num == 1);
        REQUIRE(result.den == 2);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "0.00000e1"));
        REQUIRE(result.num == 0);
        REQUIRE(result.den == 1);

        REQUIRE(true == ckd_strscientific2rat(&result, "1.2345678901234567890123456789e5"));
    }

    SECTION("Decimal Negative Exponent Of Greater Magnitude"){
        REQUIRE_FALSE(ckd_strscientific2rat(&result, "1.23e-1"));
        REQUIRE(result.num == 123);
        REQUIRE(result.den == 1000);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "0.1e-2"));
        REQUIRE(result.num == 1);
        REQUIRE(result.den == 1000);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "0.4e-1"));
        REQUIRE(result.num == 1);
        REQUIRE(result.den == 25);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "6.25e-2"));
        REQUIRE(result.num == 1);
        REQUIRE(result.den == 16);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "0000000000000000000000000000000000000000000000000.5e-1"));
        REQUIRE(result.num == 1);
        REQUIRE(result.den == 20);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, ".50000000000000000000000000000000000000000000000000e-1"));
        REQUIRE(result.num == 1);
        REQUIRE(result.den == 20);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "0.00000e-2"));
        REQUIRE(result.num == 0);
        REQUIRE(result.den == 1);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, ".0e-2"));
        REQUIRE(result.num == 0);
        REQUIRE(result.den == 1);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "20.0e-1"));
        REQUIRE(result.num == 2);
        REQUIRE(result.den == 1);

        REQUIRE(true == ckd_strscientific2rat(&result, "1.2345678901234567890123456789e-30"));
    }

    SECTION("Decimal Negative Exponent Of Lesser Magnitude"){
        REQUIRE_FALSE(ckd_strscientific2rat(&result, "12.3e-1"));
        REQUIRE(result.num == 123);
        REQUIRE(result.den == 100);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "123.4e-2"));
        REQUIRE(result.num == 617);
        REQUIRE(result.den == 500);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "0000000000000000000000000000000000000000000000012.3e-1"));
        REQUIRE(result.num == 123);
        REQUIRE(result.den == 100);

        REQUIRE_FALSE(ckd_strscientific2rat(&result, "12.300000000000000000000000000000000000000000000000e-1"));
        REQUIRE(result.num == 123);
        REQUIRE(result.den == 100);

        REQUIRE(true == ckd_strscientific2rat(&result, "123456789012345.67890123456789e-3"));
    }
}
