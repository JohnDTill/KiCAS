#include <catch2/catch_test_macros.hpp>

#include "ki_cas_big_num_wrapper.h"

using namespace KiCAS2;

static constexpr size_t MAX = std::numeric_limits<mp_limb_t>::max();

TEST_CASE( "GMP memory leak detection mechanism" ) {
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());

    mpz_t gmp_int;
    mpz_init_set_u64(gmp_int, 42);
    LEAK_CHECK_REQUIRE_FALSE(isAllGmpMemoryFreed());
    mpz_clear(gmp_int);
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());

    mpq_t gmp_rat;
    mpq_init(gmp_rat);
    mpq_set_ui(gmp_rat, 1, 42);
    // LEAK_CHECK_REQUIRE_FALSE(isAllGmpMemoryFreed());  // GMP does not allocate here on all environments.
                                                         // It may be an accident that this check generally works.
    mpq_clear(gmp_rat);
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());

    fmpz_t flint_int;
    fmpz_init_set_ui(flint_int, 42);
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());  // No allocation for Flint since word sized
    fmpz_fac_ui(flint_int, 30);
    LEAK_CHECK_REQUIRE_FALSE(isAllGmpMemoryFreed());
    fmpz_clear(flint_int);
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());

    fmpq_t flint_rat;
    fmpq_init(flint_rat);
    fmpq_set_ui(flint_rat, 1337, 3407);
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());  // No allocation for Flint since word sized
    fmpz_fac_ui(fmpq_denominator_ptr(flint_rat), 30);
    LEAK_CHECK_REQUIRE_FALSE(isAllGmpMemoryFreed());
    fmpq_clear(flint_rat);
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "constants" ) {
    REQUIRE(fmpz_get_si(FMPZ_ONE) == 1);
    REQUIRE(fmpz_get_si(FMPZ_TEN) == 10);
}

TEST_CASE( "mpz_neg_inplace" ) {
    mpz_t val;
    mpz_init_set_u64(val, 42);
    REQUIRE(mpz_get_si(val) == 42);
    mpz_neg_inplace(val);
    REQUIRE(mpz_get_si(val) == -42);
    mpz_neg_inplace(val);
    REQUIRE(mpz_get_si(val) == 42);
    mpz_clear(val);

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "mpz_is_neg" ) {
    mpz_t val;
    mpz_init_set_si(val, 42);
    REQUIRE_FALSE(mpz_is_neg(val));
    mpz_neg_inplace(val);
    REQUIRE(mpz_is_neg(val));
    mpz_clear(val);

    mpz_init_set_si(val, 0);
    REQUIRE_FALSE(mpz_is_neg(val));
    mpz_neg_inplace(val);
    REQUIRE_FALSE(mpz_is_neg(val));
    mpz_clear(val);

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "fmpz_10_pow_ui" ) {
    fmpz_t val;
    fmpz_init(val);

    fmpz_10_pow_ui(val, 3);
    REQUIRE(fmpz_get_ui(val) == 1'000);

    fmpz_10_pow_ui(val, 9);
    REQUIRE(fmpz_get_ui(val) == 1'000'000'000);

    fmpz_10_pow_ui(val, 30);
    char* str = fmpz_get_str(nullptr, 10, val);
    REQUIRE(str == std::string("1000000000000000000000000000000"));
    flint_free(str);

    fmpz_clear(val);

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "mpz_sizeinbase10upperbound" ) {
    mpz_t val;

    mpz_init_set_si(val, 42);
    REQUIRE(mpz_sizeinbase10upperbound(val) >= mpz_sizeinbase(val, 10));
    mpz_clear(val);

    mpz_init_set_u64(val, MAX);
    REQUIRE(mpz_sizeinbase10upperbound(val) >= mpz_sizeinbase(val, 10));
    mpz_clear(val);

    mpz_init_set_str(val, "265252859812191058636308480000000", 10);
    REQUIRE(mpz_sizeinbase10upperbound(val) >= mpz_sizeinbase(val, 10));
    mpz_clear(val);

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "fmpz_sizeinbase10upperbound" ) {
    fmpz_t val;

    fmpz_init_set_si(val, 42);
    REQUIRE(fmpz_sizeinbase10upperbound(val) >= fmpz_sizeinbase(val, 10));
    fmpz_clear(val);

    fmpz_init_set_ui(val, MAX);
    REQUIRE(fmpz_sizeinbase10upperbound(val) >= fmpz_sizeinbase(val, 10));
    fmpz_clear(val);

    fmpz_init(val);
    fmpz_set_str(val, "265252859812191058636308480000000", 10);
    REQUIRE(fmpz_sizeinbase10upperbound(val) >= fmpz_sizeinbase(val, 10));
    fmpz_clear(val);

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "fmpq_abs_inplace" ) {
    fmpq_t val;
    fmpz_init_set_si(fmpq_numref(val), -1);
    fmpz_init_set_ui(fmpq_denref(val), 4);
    char* s = fmpq_get_str(NULL, 10, val);
    REQUIRE(std::string(s) == "-1/4");
    flint_free(s);

    fmpq_abs_inplace(val);
    s = fmpq_get_str(NULL, 10, val);
    REQUIRE(std::string(s) == "1/4");
    flint_free(s);

    fmpz_set_si(fmpq_numref(val), COEFF_MIN);
    fmpq_abs_inplace(val);
    REQUIRE(fmpz_get_ui(fmpq_numref(val)) == COEFF_MAX);
    fmpq_clear(val);

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "mpz_init_set_strview" ) {
    mpz_t big_int;

    mpz_init_set_strview(big_int, "0");
    REQUIRE(mpz_get_si(big_int) == 0);
    mpz_clear(big_int);
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());

    mpz_init_set_strview(big_int, "42");
    REQUIRE(mpz_get_si(big_int) == 42);
    mpz_clear(big_int);
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());

    mpz_init_set_strview(big_int, std::to_string(MAX));
    char buffer[128];
    REQUIRE(mpz_get_str(buffer, 10, big_int) == std::to_string(MAX));
    mpz_clear(big_int);
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());

    mpz_t factorial_of_30;
    mpz_init(factorial_of_30);
    mpz_fac_ui(factorial_of_30, 30);
    mpz_init_set_strview(big_int, "265252859812191058636308480000000");
    REQUIRE(mpz_cmp(big_int, factorial_of_30) == 0);

    mpz_clear(big_int);
    mpz_clear(factorial_of_30);
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "fmpz_init_set_strview" ) {
    fmpz_t big_int;

    fmpz_init_set_strview(big_int, "0");
    REQUIRE(fmpz_get_si(big_int) == 0);
    fmpz_clear(big_int);
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());

    fmpz_init_set_strview(big_int, "42");
    REQUIRE(fmpz_get_si(big_int) == 42);
    fmpz_clear(big_int);
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());

    fmpz_init_set_strview(big_int, std::to_string(MAX));
    REQUIRE(fmpz_get_ui(big_int) == MAX);
    fmpz_clear(big_int);
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());

    fmpz_t factorial_of_30;
    fmpz_init(factorial_of_30);
    fmpz_fac_ui(factorial_of_30, 30);
    fmpz_init_set_strview(big_int, "265252859812191058636308480000000");
    REQUIRE(fmpz_cmp(big_int, factorial_of_30) == 0);

    fmpz_clear(big_int);
    fmpz_clear(factorial_of_30);
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "write_big_int (mpz_t)" ) {
    std::string str = "x + ";
    mpz_t big_num;

    SECTION("Basic"){
        mpz_init_set_u64(big_num, 42);
        write_big_int(str, big_num);
        REQUIRE(str == "x + 42");
    }

    SECTION("Negative"){
        mpz_init_set_si(big_num, -42);
        write_big_int(str, big_num);
        REQUIRE(str == "x + -42");
    }

    SECTION("Big number"){
        mpz_init(big_num);
        mpz_fac_ui(big_num, 30);
        write_big_int(str, big_num);
        REQUIRE(str == "x + 265252859812191058636308480000000");
    }

    SECTION("Big number negative"){
        mpz_init(big_num);
        mpz_fac_ui(big_num, 30);
        big_num->_mp_size *= -1;
        write_big_int(str, big_num);
        REQUIRE(str == "x + -265252859812191058636308480000000");
    }

    mpz_clear(big_num);

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "write_big_int (fmpz_t)" ) {
    std::string str = "x + ";
    fmpz_t big_num;

    SECTION("Basic"){
        fmpz_init_set_ui(big_num, 42);
        write_big_int(str, big_num);
        REQUIRE(str == "x + 42");
    }

    SECTION("Negative"){
        fmpz_init_set_si(big_num, -42);
        write_big_int(str, big_num);
        REQUIRE(str == "x + -42");
    }

    SECTION("Big number"){
        fmpz_init(big_num);
        fmpz_fac_ui(big_num, 30);
        write_big_int(str, big_num);
        REQUIRE(str == "x + 265252859812191058636308480000000");
    }

    SECTION("Big number negative"){
        fmpz_init(big_num);
        fmpz_fac_ui(big_num, 30);
        fmpz_mul_si(big_num, big_num, -1);
        write_big_int(str, big_num);
        REQUIRE(str == "x + -265252859812191058636308480000000");
    }

    fmpz_clear(big_num);

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "write_big_int_term" ) {
    std::string str = "x + ";
    fmpz big_num = 0;

    SECTION("Basic"){
        big_num = 42;
        write_big_int_term(str, big_num);
        REQUIRE(str == "x + 42");
    }

    SECTION("Negative"){
        big_num = -42;
        write_big_int_term(str, big_num);
        REQUIRE(str == "x - 42");
    }

    SECTION("Big number"){
        fmpz_init(&big_num);
        fmpz_fac_ui(&big_num, 30);
        write_big_int_term(str, big_num);
        REQUIRE(str == "x + 265252859812191058636308480000000");
    }

    SECTION("Big number negative"){
        fmpz_init(&big_num);
        fmpz_fac_ui(&big_num, 30);
        fmpz_mul_si(&big_num, &big_num, -1);
        write_big_int_term(str, big_num);
        REQUIRE(str == "x - 265252859812191058636308480000000");
    }

    SECTION("Negative One"){
        big_num = -1;
        write_big_int_term(str, big_num);
        REQUIRE(str == "x - 1");
    }

    fmpz_clear(&big_num);

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "write_big_rational" ) {
    std::string str = "x + ";
    fmpq_t big_num;
    fmpq_init(big_num);
    fmpz* num = fmpq_numref(big_num);
    fmpz* den = fmpq_denref(big_num);

    SECTION("plaintext basic"){
        fmpq_set_ui(big_num, 3, 2);
        write_big_rational<PLAINTEXT_OUTPUT>(str, big_num);
        REQUIRE(str == "x + 3/2");
    }

    SECTION("typeset basic"){
        fmpq_set_ui(big_num, 3, 2);
        write_big_rational<TYPESET_OUTPUT>(str, big_num);
        REQUIRE(str == "x + ⁜frac⏴3⏵⏴2⏵");
    }

    SECTION("plaintext basic negative"){
        fmpq_set_si(big_num, -3, 2);
        write_big_rational<PLAINTEXT_OUTPUT>(str, big_num);
        REQUIRE(str == "x + -3/2");
    }

    SECTION("typeset basic negative"){
        fmpq_set_si(big_num, -3, 2);
        write_big_rational<TYPESET_OUTPUT>(str, big_num);
        REQUIRE(str == "x + -⁜frac⏴3⏵⏴2⏵");
    }

    SECTION("plaintext big"){
        fmpz_set_ui(num, 1);
        fmpz_fac_ui(den, 30);
        write_big_rational<PLAINTEXT_OUTPUT>(str, big_num);
        REQUIRE(str == "x + 1/265252859812191058636308480000000");
    }

    SECTION("typeset big"){
        fmpz_set_ui(num, 1);
        fmpz_fac_ui(den, 30);
        write_big_rational<TYPESET_OUTPUT>(str, big_num);
        REQUIRE(str == "x + ⁜frac⏴1⏵⏴265252859812191058636308480000000⏵");
    }

    SECTION("plaintext big negative"){
        fmpz_set_si(num, -1);
        fmpz_fac_ui(den, 30);
        write_big_rational<PLAINTEXT_OUTPUT>(str, big_num);
        REQUIRE(str == "x + -1/265252859812191058636308480000000");
    }

    SECTION("typeset big negative"){
        fmpz_set_si(num, -1);
        fmpz_fac_ui(den, 30);
        write_big_rational<TYPESET_OUTPUT>(str, big_num);
        REQUIRE(str == "x + -⁜frac⏴1⏵⏴265252859812191058636308480000000⏵");
    }

    fmpq_clear(big_num);

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "write_big_rational_term" ) {
    std::string str = "x + ";
    fmpq_t big_num;
    fmpq_init(big_num);
    fmpz* num = fmpq_numref(big_num);
    fmpz* den = fmpq_denref(big_num);

    SECTION("plaintext basic"){
        fmpq_set_ui(big_num, 3, 2);
        write_big_rational_term<PLAINTEXT_OUTPUT>(str, *big_num);
        REQUIRE(str == "x + 3/2");
    }

    SECTION("typeset basic"){
        fmpq_set_ui(big_num, 3, 2);
        write_big_rational_term<TYPESET_OUTPUT>(str, *big_num);
        REQUIRE(str == "x + ⁜frac⏴3⏵⏴2⏵");
    }

    SECTION("plaintext basic negative"){
        fmpq_set_si(big_num, -3, 2);
        write_big_rational_term<PLAINTEXT_OUTPUT>(str, *big_num);
        REQUIRE(str == "x - 3/2");
    }

    SECTION("typeset basic negative"){
        fmpq_set_si(big_num, -3, 2);
        write_big_rational_term<TYPESET_OUTPUT>(str, *big_num);
        REQUIRE(str == "x - ⁜frac⏴3⏵⏴2⏵");
    }

    SECTION("plaintext big"){
        fmpz_set_ui(num, 1);
        fmpz_fac_ui(den, 30);
        write_big_rational_term<PLAINTEXT_OUTPUT>(str, *big_num);
        REQUIRE(str == "x + 1/265252859812191058636308480000000");
    }

    SECTION("typeset big"){
        fmpz_set_ui(num, 1);
        fmpz_fac_ui(den, 30);
        write_big_rational_term<TYPESET_OUTPUT>(str, *big_num);
        REQUIRE(str == "x + ⁜frac⏴1⏵⏴265252859812191058636308480000000⏵");
    }

    SECTION("plaintext big negative"){
        fmpz_set_si(num, -1);
        fmpz_fac_ui(den, 30);
        write_big_rational_term<PLAINTEXT_OUTPUT>(str, *big_num);
        REQUIRE(str == "x - 1/265252859812191058636308480000000");
    }

    SECTION("typeset big negative"){
        fmpz_set_si(num, -1);
        fmpz_fac_ui(den, 30);
        write_big_rational_term<TYPESET_OUTPUT>(str, *big_num);
        REQUIRE(str == "x - ⁜frac⏴1⏵⏴265252859812191058636308480000000⏵");
    }

    fmpq_clear(big_num);

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "fmpq_from_decimal_str" ) {
    fmpq_t big_rat;

    *big_rat = fmpq_from_decimal_str("2.2");
    REQUIRE(fmpz_get_ui(fmpq_numref(big_rat)) == 11);
    REQUIRE(fmpz_get_ui(fmpq_denref(big_rat)) == 5);
    fmpq_clear(big_rat);

    *big_rat = fmpq_from_decimal_str("2.5");
    REQUIRE(fmpz_get_ui(fmpq_numref(big_rat)) == 5);
    REQUIRE(fmpz_get_ui(fmpq_denref(big_rat)) == 2);
    fmpq_clear(big_rat);

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "fmpq_from_scientific_str" ){
    fmpq_t big_rat;

    SECTION("Integer Positive Exponent"){
        *big_rat = fmpq_from_scientific_str("1e2");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 100);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 1);
        fmpq_clear(big_rat);

        *big_rat = fmpq_from_scientific_str("0e2");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 0);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 1);
        fmpq_clear(big_rat);

        *big_rat = fmpq_from_scientific_str("23e1");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 230);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 1);
        fmpq_clear(big_rat);

        *big_rat = fmpq_from_scientific_str("0000000000000000000000000000000000000000000000001234e5");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 123400000);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 1);
        fmpq_clear(big_rat);
    }

    SECTION("Integer Negative Exponent"){
        *big_rat = fmpq_from_scientific_str("1e-2");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 1);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 100);
        fmpq_clear(big_rat);

        *big_rat = fmpq_from_scientific_str("0e-2");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 0);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 1);
        fmpq_clear(big_rat);

        *big_rat = fmpq_from_scientific_str("23e-1");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 23);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 10);
        fmpq_clear(big_rat);

        *big_rat = fmpq_from_scientific_str("0000000000000000000000000000000000000000000000004321e-5");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 4321);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 100000);
        fmpq_clear(big_rat);
    }

    SECTION("Decimal Positive Exponent To Integer"){
        *big_rat = fmpq_from_scientific_str("1.2e3");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 1200);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 1);
        fmpq_clear(big_rat);

        *big_rat = fmpq_from_scientific_str("0.2e3");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 200);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 1);
        fmpq_clear(big_rat);

        *big_rat = fmpq_from_scientific_str("000000000000000000000000000000000000000000000000.2e3");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 200);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 1);
        fmpq_clear(big_rat);

        *big_rat = fmpq_from_scientific_str("0.200000000000000000000000000000000000000000000000e3");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 200);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 1);
        fmpq_clear(big_rat);

        *big_rat = fmpq_from_scientific_str("0.0e3");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 0);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 1);
        fmpq_clear(big_rat);
    }

    SECTION("Decimal Positive Exponent To Rational"){
        *big_rat = fmpq_from_scientific_str("1.23e1");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 123);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 10);
        fmpq_clear(big_rat);

        *big_rat = fmpq_from_scientific_str("0.002e2");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 1);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 5);
        fmpq_clear(big_rat);

        *big_rat = fmpq_from_scientific_str("0000000000000000000000000000000000000000000000000.005e2");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 1);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 2);
        fmpq_clear(big_rat);

        *big_rat = fmpq_from_scientific_str(".0050000000000000000000000000000000000000000000000000e2");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 1);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 2);
        fmpq_clear(big_rat);

        *big_rat = fmpq_from_scientific_str("0.00000e1");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 0);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 1);
        fmpq_clear(big_rat);
    }

    SECTION("Decimal Negative Exponent Of Greater Magnitude"){
        *big_rat = fmpq_from_scientific_str("1.23e-1");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 123);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 1000);
        fmpq_clear(big_rat);

        *big_rat = fmpq_from_scientific_str("0.1e-2");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 1);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 1000);
        fmpq_clear(big_rat);

        *big_rat = fmpq_from_scientific_str("0000000000000000000000000000000000000000000000000.5e-1");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 1);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 20);
        fmpq_clear(big_rat);

        *big_rat = fmpq_from_scientific_str(".50000000000000000000000000000000000000000000000000e-1");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 1);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 20);
        fmpq_clear(big_rat);

        *big_rat = fmpq_from_scientific_str("0.00000e-2");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 0);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 1);
        fmpq_clear(big_rat);
    }

    SECTION("Decimal Negative Exponent Of Lesser Magnitude"){
        *big_rat = fmpq_from_scientific_str("12.3e-1");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 123);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 100);
        fmpq_clear(big_rat);

        *big_rat = fmpq_from_scientific_str("123.4e-2");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 617);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 500);
        fmpq_clear(big_rat);

        *big_rat = fmpq_from_scientific_str("0000000000000000000000000000000000000000000000012.3e-1");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 123);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 100);
        fmpq_clear(big_rat);

        *big_rat = fmpq_from_scientific_str("12.300000000000000000000000000000000000000000000000e-1");
        REQUIRE(fmpz_get_si(fmpq_numref(big_rat)) == 123);
        REQUIRE(fmpz_get_si(fmpq_denref(big_rat)) == 100);
        fmpq_clear(big_rat);
    }

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "mpz_get_u64" ) {
    __mpz_struct big_int;
    static constexpr int LIMBS_PER_WORD = sizeof(uint64_t)/sizeof(mp_limb_t);

    SECTION("0"){
        mpz_init_set_u64(&big_int, 0);
        REQUIRE(big_int._mp_size == 0);
        REQUIRE(mpz_get_u64(big_int) == 0);
    }

    SECTION("1"){
        mpz_init_set_u64(&big_int, 1);
        REQUIRE(big_int._mp_size == 1);
        REQUIRE(mpz_get_u64(big_int) == 1);
    }

    SECTION("-1"){
        mpz_init_set_si(&big_int, -1);
        REQUIRE(big_int._mp_size == -1);
        REQUIRE(mpz_get_u64(big_int) == 1);
    }

    SECTION("U32_MAX + 1"){
        mpz_init2(&big_int, 64);
        constexpr uint64_t u32max_plus_1 = 1uLL + static_cast<uint64_t>(std::numeric_limits<uint32_t>::max());
        if constexpr (sizeof(mp_limb_t) == sizeof(uint64_t)){
            big_int._mp_d[0] = u32max_plus_1;
        }else{
            big_int._mp_d[0] = 0;
            big_int._mp_d[1] = 1;
        }
        big_int._mp_size = LIMBS_PER_WORD;
        REQUIRE(mpz_get_u64(big_int) == u32max_plus_1);
    }

    SECTION("U64_MAX"){
        mpz_init2(&big_int, 64);
        for(size_t i = 0; i < LIMBS_PER_WORD; i++)
            big_int._mp_d[i] = std::numeric_limits<mp_limb_t>::max();
        big_int._mp_size = LIMBS_PER_WORD;
        REQUIRE(mpz_get_u64(big_int) == std::numeric_limits<uint64_t>::max());
    }

    SECTION("-U64_MAX"){
        mpz_init2(&big_int, 64);
        for(size_t i = 0; i < LIMBS_PER_WORD; i++)
            big_int._mp_d[i] = std::numeric_limits<mp_limb_t>::max();
        big_int._mp_size = -LIMBS_PER_WORD;
        REQUIRE(mpz_get_u64(big_int) == std::numeric_limits<uint64_t>::max());
    }

    #ifndef NDEBUG
    SECTION(">U64_MAX"){
        mpz_init2(&big_int, 128);
        big_int._mp_size = 2*LIMBS_PER_WORD;
        REQUIRE_THROWS(mpz_get_u64(big_int));
    }
    #endif

    mpz_clear(&big_int);

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}
