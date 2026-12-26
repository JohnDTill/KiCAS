#include <catch2/catch_test_macros.hpp>

#include "ki_cas_node_template.h"

using namespace KiCAS2;
using namespace KiCAS2::Node;

// Expected functions can be evaluated at compile time
static_assert(FALSE.type == TypeLiteralFalse);
static_assert(TRUE.type == TypeLiteralTrue);
static_assert(PI.type == TypeLiteralPi);

#ifndef NDEBUG
#include "ki_cas_node_pool.h"
#include "ki_cas_test_hooks.h"
TEST_CASE( "Constants are registered" ) {
    NodePool pool;
    REQUIRE(pool.containsNode(FALSE));
    REQUIRE(pool.containsNode(TRUE));
    REQUIRE(pool.containsNode(PI));
}

TEST_CASE( "Static memoised nodes have matching indices" ) {
    NodePool pool;
    for(uint32_t i = 0; i < pool.num_nodes; i++){
        REQUIRE_NO_COUNT(pool.getNode(i).index == i);
    }
}
#endif

#include "ki_cas.h"

TEST_CASE( "NodePool importNode copies DAGs across pools" ) {
    NodePool src;
    NodePool dst;
    NodeStack stack;

    // Statically memoised nodes return the exact same pointer
    REQUIRE(&importNode(PI, dst) == &PI);
    REQUIRE(&importNode(Integer::getStaticMemoisedPositive(42).metadata, dst)
            == &Integer::getStaticMemoisedPositive(42).metadata);

    // Big int, big rational, float, symbol, and compound DAG with shared symbol
    mpz_t big_z;
    mpz_init_set_str(big_z, "123456789012345678901234567890", 10);
    const Metadata& src_big = Integer::memoiseIntWithOwnership(*big_z, src);

    mpq_t big_q;
    mpq_init(big_q);
    mpq_set_str(big_q, "123456789012345678901234567891/987654321098765432109876543211", 10);
    mpq_canonicalize(big_q);
    const Metadata& src_rat = Rational::memoiseRatWithOwnership(*big_q, src);

    const Metadata& src_flt = Float::memoiseFloat(3.25, src);
    const Metadata& src_x = Symbol::createSymbol("x", src);
    const Metadata& src_sin_x = scalarSin(src_x, stack, src);
    const Metadata& src_expr = scalarAdd(src_x, src_sin_x, stack, src);

    std::unordered_map<const Metadata*, const Metadata*> cache;
    const Metadata& dst_big = importNode(src_big, dst, cache);
    const Metadata& dst_rat = importNode(src_rat, dst, cache);
    const Metadata& dst_flt = importNode(src_flt, dst, cache);
    const Metadata& dst_expr = importNode(src_expr, dst, cache);
    const Metadata& dst_x = importNode(src_x, dst, cache);

    // Shared symbol identity preserved across the cache
    const Metadata& dst_sum = scalarAdd(dst_expr, dst_x, stack, dst);
    const Metadata& expected = scalarAdd(
        scalarAdd(dst_x, dst_x, stack, dst),
        scalarSin(dst_x, stack, dst),
        stack, dst);
    REQUIRE(&dst_sum == &expected);

    std::string big_str;
    appendStringTypeset(big_str, dst_big);
    REQUIRE(big_str == "123456789012345678901234567890");

    std::string flt_str;
    appendStringTypeset(flt_str, dst_flt);
    REQUIRE(flt_str == "3.25");

    REQUIRE(dst_rat.type == TypeRatBig);
}
