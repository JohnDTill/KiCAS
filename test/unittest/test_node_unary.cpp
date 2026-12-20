#include <catch2/catch_test_macros.hpp>

#include "ki_cas_node_unary.h"
#include "ki_cas_node_pool.h"

using namespace KiCAS2;
using namespace KiCAS2::Node;

static constexpr auto TEST_OP = TypeMatrixTranspose;
static constexpr auto TEST_ALTERNATE_OP = TypeMatrixPsuedoInverse;

TEST_CASE( "Unary - create" ) {
    NodePool pool;
    const UnaryNode& node = Unary::createUnary<TEST_OP>(FALSE, pool);
    REQUIRE(node.child == &FALSE);
    REQUIRE(node.metadata.type == TEST_OP);
}

TEST_CASE( "Unary - memoise" ) {
    NodePool pool;
    const UnaryNode& node = Unary::memoiseUnary<TEST_OP>(FALSE, pool);
    REQUIRE(&Unary::memoiseUnary<TEST_OP>(FALSE, pool) == &node);
    REQUIRE(&Unary::memoiseUnaryNodeFromSamePoolNoCopy<TEST_OP>(node, pool) == &node);

    const UnaryNode& node2 = Unary::createUnary<TEST_OP>(TRUE, pool);
    REQUIRE(&Unary::memoiseUnaryNodeFromSamePoolNoCopy<TEST_OP>(node2, pool) == &node2);
    REQUIRE(&Unary::memoiseUnary<TEST_OP>(TRUE, pool) == &node2);

    REQUIRE(&node != &node2);
}

#ifndef NDEBUG
TEST_CASE( "Unary - invalid ops" ) {
    NodePool pool;
    const UnaryNode& node = Unary::createUnary<TEST_OP>(FALSE, pool);
    REQUIRE_THROWS(Unary::memoiseUnaryNodeFromSamePoolNoCopy<TEST_ALTERNATE_OP>(node, pool));  // Different op

    NodePool pool1;
    REQUIRE_THROWS(Unary::memoiseUnaryNodeFromSamePoolNoCopy<TEST_OP>(node, pool1));  // Different pool
}
#endif
