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
