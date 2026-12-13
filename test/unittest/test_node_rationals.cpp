#include <catch2/catch_test_macros.hpp>

#include "ki_cas_node_rationals.h"

#include "ki_cas_node_integers.h"
#include "ki_cas_node_pool.h"
#include <numeric>

#include "ki_cas_big_num_wrapper.h"

using namespace KiCAS2;
using namespace KiCAS2::Node;

constexpr uint32_t max = RationalTestAccessor::staticMemoisedTermMax;

template<bool is_positive>
void verifyStaticMemoisedRational(uint32_t num, uint32_t den) {
    const Metadata& node = RationalTestAccessor::getStaticMemoised<is_positive>(num, den);

    const uint32_t gcd = std::gcd(num, den);
    const uint32_t reduced_num = num/gcd;
    const uint32_t reduced_den = den/gcd;

    if(reduced_num == 0){
        REQUIRE_NO_COUNT(node.type == TypeZero);
        REQUIRE_NO_COUNT(NativeIntegerNode::downcast(node).payload == 0);
    }else if(reduced_den == 1){
        REQUIRE_NO_COUNT(node.type == (is_positive ? TypeIntNativePos : TypeIntNativeNeg));
        REQUIRE_NO_COUNT(NativeIntegerNode::downcast(node).payload == reduced_num);
    }else{
        REQUIRE_NO_COUNT(node.type == (is_positive ? TypeRatNativePos : TypeRatNativeNeg));
        REQUIRE_NO_COUNT(NativeRationalNode::downcast(node).payload.num == reduced_num);
        REQUIRE_NO_COUNT(NativeRationalNode::downcast(node).payload.den == reduced_den);
    }
}

TEST_CASE( "Static memoised rationals" ) {
    for(uint32_t num = 0; num <= max; num++){
        for(uint32_t den = 1; den <= max; den++){
            verifyStaticMemoisedRational<true>(num, den);
            verifyStaticMemoisedRational<false>(num, den);
        }
    }
}

#ifndef NDEBUG
TEST_CASE( "Invalid request for static memoised rational" ) {
    REQUIRE_THROWS(Rational::getStaticMemoisedPositive(2, 0));
    REQUIRE_THROWS(Rational::getStaticMemoisedNegative(3, 0));

    REQUIRE_THROWS(Rational::getStaticMemoisedPositive(max+1, 2));
    REQUIRE_THROWS(Rational::getStaticMemoisedNegative(max+1, 3));
    REQUIRE_THROWS(Rational::getStaticMemoisedPositive(4, max+1));
    REQUIRE_THROWS(Rational::getStaticMemoisedNegative(5, max+1));
}
#endif

static const NativeRational rat(uint64_t num, uint64_t den) {
    return NativeRational(num, den);
}

static const auto getRatWithBigDenominator(mp_limb_t low = 0, uint64_t num = 1) {
    constexpr int num_limbs = static_cast<int>(sizeof(uint64_t) / sizeof(mp_limb_t)) + 1;
    __mpq_struct val;
    mpz_init_set_u64(mpq_numref(&val), num);
    mpz_init2(mpq_denref(&val), num_limbs * (8 * sizeof(mp_limb_t)));
    mpq_denref(&val)->_mp_size = num_limbs;
    for(int i = 1; i < num_limbs - 1; i++) mpq_denref(&val)->_mp_d[i] = 0;
    mpq_denref(&val)->_mp_d[num_limbs - 1] = 1;
    mpq_denref(&val)->_mp_d[0] = low;

    return val;
}

#ifndef NDEBUG
TEST_CASE( "Invalid request for dynamically allocated rational" ) {
    NodePool pool;
    REQUIRE_THROWS(RationalTestAccessor::createRationalNoMemoise<true>(NativeRational(max, 2), pool));
    REQUIRE_THROWS(RationalTestAccessor::createRationalNoMemoise<false>(NativeRational(max, 2), pool));
    REQUIRE_THROWS(RationalTestAccessor::createRationalNoMemoise<true>(NativeRational(2, max), pool));
    REQUIRE_THROWS(RationalTestAccessor::createRationalNoMemoise<false>(NativeRational(2, max), pool));

    REQUIRE_THROWS(RationalTestAccessor::createRationalNoMemoise<true>(NativeRational(max+1, 0), pool));
}
#endif

TEST_CASE( "Range of static memoised rationals" ) {
    NodePool pool;
    for(uint64_t num = 0; num <= max; num++){
        for(uint64_t den = 1; den <= max; den++){
            NativeRational val(num, den);
            const Metadata& expected = Rational::getStaticMemoisedPositive(
                static_cast<uint32_t>(val.num), static_cast<uint32_t>(val.den));
            const Metadata& neg_expected = Rational::getStaticMemoisedNegative(
                static_cast<uint32_t>(val.num), static_cast<uint32_t>(val.den));
            REQUIRE_NO_COUNT(&Rational::createRationalPositive(val, pool) == &expected);
            REQUIRE_NO_COUNT(&Rational::createRationalNegative(val, pool) == &neg_expected);
            REQUIRE_NO_COUNT(&Rational::memoiseRationalPositive(val, pool) == &expected);
            REQUIRE_NO_COUNT(&Rational::memoiseRationalNegative(val, pool) == &neg_expected);

            if(expected.type == TypeRatNativePos){
                const NativeRationalNode& r = NativeRationalNode::downcast(expected);
                REQUIRE_NO_COUNT(&Rational::memoisePositiveRatNodeWithCopy(r, pool) == &expected);
                REQUIRE_NO_COUNT(&Rational::memoisePositiveRatNodeFromSamePoolWithOwnership(r, pool) == &expected);
            }else{
                const NativeIntegerNode& z = NativeIntegerNode::downcast(expected);
                REQUIRE_NO_COUNT(&Integer::memoisePositiveIntNodeWithCopy(z, pool).metadata == &expected);
            }
        }
    }
}

#ifndef NDEBUG
TEST_CASE( "Invalid uncanonical rational" ) {
    NodePool pool;

    // Value could be reduced
    REQUIRE_THROWS(Rational::memoiseRationalPositiveAlreadyReduced(rat(2, 4), pool));

    // Value canonical representation is an integer
    REQUIRE_THROWS(Rational::memoiseRationalPositiveAlreadyReduced(rat(2, 1), pool));

    // Created node is not canonical
    const NativeRationalNode& node = NativeRationalNode::downcast(
        Rational::createRationalPositive(rat(111'111, 333'333), pool));
    REQUIRE(node.payload.num == 111'111);  // Verify test: no reduction
    REQUIRE(std::gcd(node.payload.num, node.payload.den) != 1);  // Verify test: reduction is possible

    REQUIRE_THROWS(Rational::memoisePositiveRatNodeWithCopyAlreadyReduced(node, pool));
    REQUIRE_THROWS(Rational::memoisePositiveRatNodeFromSamePoolWithOwnershipAlreadyReduced(node, pool));
}
#endif

TEST_CASE( "Range of dynamically memoised word rationals" ) {
    NodePool pool;

    const uint32_t dynamic_term = (std::gcd(max + 1, 3u) == 1) ? max + 1 : max + 2;
    NativeRational val1 = rat(dynamic_term, 3);
    val1.reduceInPlace();
    REQUIRE(!RationalTestAccessor::isStaticallyMemoised(val1));  // Verify test: in dynamic allocation range

    const auto& node1 = Rational::memoiseRationalPositive(val1, pool);
    REQUIRE(&Rational::memoiseRationalPositive(val1, pool) == &node1);
    REQUIRE(&Rational::memoiseRationalPositiveAlreadyReduced(val1, pool) == &node1);
    REQUIRE(&Rational::memoiseRationalNegative(val1, pool) != &node1);
    const auto& node1a = NativeRationalNode::downcast(Rational::createRationalPositive(val1, pool));
    REQUIRE(&static_cast<const Metadata&>(node1a) != &node1);
    REQUIRE(&Rational::memoisePositiveRatNodeWithCopy(node1a, pool) == &node1);
    REQUIRE(&Rational::memoisePositiveRatNodeFromSamePoolWithOwnership(node1a, pool) == &node1);
    REQUIRE(&Rational::memoisePositiveRatNodeWithCopyAlreadyReduced(node1a, pool) == &node1);
    REQUIRE(&Rational::memoisePositiveRatNodeFromSamePoolWithOwnershipAlreadyReduced(node1a, pool) == &node1);

    NativeRational val2 = rat(3, dynamic_term);
    val2.reduceInPlace();
    REQUIRE(!RationalTestAccessor::isStaticallyMemoised(val2));  // Verify test: in dynamic allocation range

    const auto& node2 = Rational::memoiseRationalNegative(val2, pool);
    REQUIRE(&Rational::memoiseRationalNegative(val2, pool) == &node2);
    REQUIRE(&Rational::memoiseRationalNegativeAlreadyReduced(val2, pool) == &node2);
    REQUIRE(&Rational::memoiseRationalPositive(val2, pool) != &node2);
    const auto& node2a = NativeRationalNode::downcast(Rational::createRationalNegative(val2, pool));
    REQUIRE(&static_cast<const Metadata&>(node2a) != &node2);
    REQUIRE(&Rational::memoiseNegativeRatNodeWithCopy(node2a, pool) == &node2);
    REQUIRE(&Rational::memoiseNegativeRatNodeFromSamePoolWithOwnership(node2a, pool) == &node2);
    REQUIRE(&Rational::memoiseNegativeRatNodeWithCopyAlreadyReduced(node2a, pool) == &node2);
    REQUIRE(&Rational::memoiseNegativeRatNodeFromSamePoolWithOwnershipAlreadyReduced(node2a, pool) == &node2);
}

TEST_CASE( "createRatWithCopy - big" ) {
    __mpq_struct val = getRatWithBigDenominator(5);
    __mpq_struct val2 = getRatWithBigDenominator(5);

    {
        NodePool pool;
        const auto& node_with_copy = BigRationalNode::downcast(
            Rational::createRatWithCopy(val, pool));
        REQUIRE(node_with_copy.payload._mp_den._mp_d != val._mp_den._mp_d);

        // Value can be read when lifetime of original expires
        mpq_clear(&val);
        REQUIRE(mpq_denref(&node_with_copy.payload)->_mp_d[0] == 5);

        // Same value still results in node creation
        REQUIRE(&Rational::createRatWithCopy(val2, pool) != &node_with_copy);
    }

    // External value is still valid after NodePool is freed
    REQUIRE(mpq_denref(&val2)->_mp_d[0] == 5);
    mpq_clear(&val2);

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "createRationalWithOwnership - big" ) {
    __mpq_struct val = getRatWithBigDenominator(5);

    {
        NodePool pool;
        const auto& node_with_orig = BigRationalNode::downcast(
            Rational::createRatWithOwnership(val, pool));
        REQUIRE(node_with_orig.payload._mp_den._mp_d == val._mp_den._mp_d);

        // Same value still results in node creation
        __mpq_struct val2 = getRatWithBigDenominator(5);
        REQUIRE(&Rational::createRatWithOwnership(val2, pool) != &node_with_orig);
    }

    // Allocated big num memory was claimed by the NodePool and freed on deletion
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "memoiseRationalWithCopy - big" ) {
    __mpq_struct val = getRatWithBigDenominator(5);
    __mpq_struct val2 = getRatWithBigDenominator(5);
    __mpq_struct val3 = getRatWithBigDenominator(4);

    {
        NodePool pool;
        const auto& node_with_copy = BigRationalNode::downcast(
            Rational::memoiseRatWithCopy(val, pool));
        REQUIRE(node_with_copy.payload._mp_den._mp_d != val._mp_den._mp_d);

        // Value can be read when lifetime of original expires
        mpq_clear(&val);
        REQUIRE(mpq_denref(&node_with_copy.payload)->_mp_d[0] == 5);

        // Memoised value is retrieved for subsequent lookups
        REQUIRE(&BigRationalNode::downcast(Rational::memoiseRatWithCopy(val2, pool)) == &node_with_copy);
        mpq_clear(&val2);

        // Different value is memoised
        REQUIRE(&BigRationalNode::downcast(Rational::memoiseRatWithCopy(val3, pool)) != &node_with_copy);
    }

    // External value is still valid after NodePool is freed
    REQUIRE(mpq_denref(&val3)->_mp_d[0] == 4);
    mpq_clear(&val3);

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "memoiseRationalWithOwnership - big" ) {
    __mpq_struct val = getRatWithBigDenominator(5);

    {
        NodePool pool;
        const auto& node_with_copy = BigRationalNode::downcast(
            Rational::memoiseRatWithOwnership(val, pool));
        REQUIRE(node_with_copy.payload._mp_den._mp_d == val._mp_den._mp_d);

        // Memoised value is retrieved for subsequent lookups
        __mpq_struct val2 = getRatWithBigDenominator(5);
        REQUIRE(&BigRationalNode::downcast(Rational::memoiseRatWithOwnership(val2, pool)) == &node_with_copy);

        // Different value is memoised
        __mpq_struct val3 = getRatWithBigDenominator(4);
        REQUIRE(&BigRationalNode::downcast(Rational::memoiseRatWithOwnership(val3, pool)) != &node_with_copy);
    }

    // Allocated big int memory was claimed by the NodePool and freed on deletion
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "memoiseRatNodeWithCopy - big" ) {
    __mpq_struct val = getRatWithBigDenominator(5);
    const BigRationalNode* node_with_copy = nullptr;

    {
        NodePool outer_pool;
        {
            NodePool inner_pool;
            const auto& node = BigRationalNode::downcast(
                Rational::memoiseRatWithOwnership(val, inner_pool));
            node_with_copy = &BigRationalNode::downcast(Rational::memoiseRatNodeWithCopy(node, outer_pool));
            REQUIRE(node_with_copy != &node);

            // Memoised value is retrieved for subsequent lookups
            REQUIRE(&BigRationalNode::downcast(Rational::memoiseRatWithCopy(val, outer_pool)) == node_with_copy);
        }

        // Value can be read when lifetime of original expires because
        // it was copied to outer context
        REQUIRE(mpq_denref(&node_with_copy->payload)->_mp_d[0] == 5);
    }

    // All memory is freed
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "memoiseRatNodeWithCopy - input remains valid after canonicalisation" ) {
    __mpq_struct val = getRatWithBigDenominator(0, 2);

    {
        NodePool pool;
        const NativeRationalNode* node_with_copy = &NativeRationalNode::downcast(Rational::memoiseRatWithCopy(val, pool));
        REQUIRE(mpz_get_ui(&val._mp_num) == 2);
        REQUIRE(node_with_copy->payload.num == 1);
    }

    REQUIRE(mpz_get_ui(&val._mp_num) == 2);
    mpq_clear(&val);

    // All memory is freed
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "memoiseRatNodeFromSamePoolWithOwnership - big" ) {
    __mpq_struct val = getRatWithBigDenominator(5);
    const Metadata* node_with_copy = nullptr;

    {
        NodePool pool;
        const auto& not_node = Rational::createRatWithCopy(val, pool).metadata;
        const auto& node = Rational::memoiseRatWithCopy(val, pool);
        REQUIRE(&node != &not_node);

        node_with_copy = &Rational::memoiseRatNodeFromSamePoolWithOwnership(
            BigRationalNode::downcast(node), pool);
        REQUIRE(node_with_copy == &node);

        // Memoised value is retrieved for subsequent lookups
        REQUIRE(&Rational::memoiseRatWithCopy(val, pool) == node_with_copy);
    }

    // All memory is freed
    mpq_clear(&val);
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

#ifndef NDEBUG
TEST_CASE( "memoiseRatNodeFromSamePoolWithOwnership... - different pool" ) {
    __mpq_struct val = getRatWithBigDenominator(5);

    NodePool pool1;
    const auto& node = BigRationalNode::downcast(Rational::createRatWithOwnership(val, pool1));

    NodePool pool2;
    REQUIRE_THROWS(Rational::memoiseRatNodeFromSamePoolWithOwnership(node, pool2));
    REQUIRE_THROWS(Rational::memoiseRatNodeFromSamePoolWithOwnershipAlreadyReduced(node, pool2));
}
#endif

static const auto getRatWithBigNumerator(mp_limb_t low = 0) {
    constexpr int num_limbs = static_cast<int>(sizeof(uint64_t) / sizeof(mp_limb_t)) + 1;
    __mpq_struct val;
    mpz_init_set_u64(mpq_denref(&val), 1);
    mpz_init2(mpq_numref(&val), num_limbs * (8 * sizeof(mp_limb_t)));
    mpq_numref(&val)->_mp_size = num_limbs;
    for(int i = 1; i < num_limbs - 1; i++) mpq_numref(&val)->_mp_d[i] = 0;
    mpq_numref(&val)->_mp_d[num_limbs - 1] = 1;
    mpq_numref(&val)->_mp_d[0] = low;

    return val;
}

TEST_CASE( "Conversion to big int" ) {
    __mpq_struct val = getRatWithBigNumerator(5);
    __mpq_struct val2 = getRatWithBigNumerator(5);

    {
        NodePool pool;
        const auto& node_with_copy = BigRationalNode::downcast(
            Rational::createRatWithCopy(val, pool));
        REQUIRE(node_with_copy.payload._mp_num._mp_d != val._mp_num._mp_d);

        // Copied value can be read when lifetime of original expires
        mpq_clear(&val);
        REQUIRE(mpq_numref(&node_with_copy.payload)->_mp_d[0] == 5);

        // Verify no-copy methods and later cleanup
        const auto& node_with_orig = BigRationalNode::downcast(
            Rational::createRatWithOwnership(val2, pool));
        REQUIRE(node_with_orig.payload._mp_num._mp_d == val2._mp_num._mp_d);

        const auto& copied_node_with_copy = Rational::memoiseRatNodeFromSamePoolWithOwnership(node_with_orig, pool);
        REQUIRE(&copied_node_with_copy == &Integer::memoiseIntWithCopy(val2._mp_num, pool));
    }

    // All memory is freed
    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}

TEST_CASE( "memoiseRat - big mpq reducing to integer or zero" ) {
    {
        NodePool pool;

        // 0 / (2^64 + 5) -> TypeZero
        __mpq_struct zero_rat = getRatWithBigDenominator(5, 0);
        const Metadata& zero_node = Rational::memoiseRatWithCopy(zero_rat, pool);
        REQUIRE(&zero_node == &Integer::getStaticMemoisedPositive(0).metadata);
        REQUIRE(&Rational::memoiseRatWithOwnership(zero_rat, pool) == &zero_node);

        // (3 * (2^64 + 1)) / (2^64 + 1) -> statically memoised integer 3
        __mpq_struct small_int_rat = getRatWithBigDenominator(1);
        mpz_mul_ui(mpq_numref(&small_int_rat), mpq_denref(&small_int_rat), 3);
        const Metadata& small_node = Rational::memoiseRatWithCopy(small_int_rat, pool);
        REQUIRE(&small_node == &Integer::getStaticMemoisedPositive(3).metadata);
        REQUIRE(&Rational::memoiseRatWithOwnership(small_int_rat, pool) == &small_node);

        // (100000 * (2^64 + 1)) / (2^64 + 1) -> dynamically memoised NativeIntegerNode 100000
        constexpr uint64_t large_val = 100000;
        __mpq_struct large_int_rat = getRatWithBigDenominator(1);
        mpz_mul_ui(mpq_numref(&large_int_rat), mpq_denref(&large_int_rat), static_cast<unsigned long>(large_val));
        const Metadata& large_node = Rational::memoiseRatWithCopy(large_int_rat, pool);
        REQUIRE(large_node.type == TypeIntNativePos);
        REQUIRE(&large_node == &Integer::memoiseIntPositive(large_val, pool).metadata);
        REQUIRE(&Rational::memoiseRatWithOwnership(large_int_rat, pool) == &large_node);

        // (-100000 * (2^64 + 1)) / (2^64 + 1) -> dynamically memoised NativeIntegerNode -100000
        __mpq_struct neg_large_int_rat = getRatWithBigDenominator(1);
        mpz_mul_ui(mpq_numref(&neg_large_int_rat), mpq_denref(&neg_large_int_rat), static_cast<unsigned long>(large_val));
        mpz_neg(mpq_numref(&neg_large_int_rat), mpq_numref(&neg_large_int_rat));
        const Metadata& neg_large_node = Rational::memoiseRatWithCopy(neg_large_int_rat, pool);
        REQUIRE(neg_large_node.type == TypeIntNativeNeg);
        REQUIRE(&neg_large_node == &Integer::memoiseIntNegative(large_val, pool).metadata);
        REQUIRE(&Rational::memoiseRatWithOwnership(neg_large_int_rat, pool) == &neg_large_node);
    }

    LEAK_CHECK_REQUIRE(isAllGmpMemoryFreed_resetIfNot());
}
