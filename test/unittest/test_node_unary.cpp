#include <catch2/catch_test_macros.hpp>

#include "ki_cas_node_unary.h"
#include "ki_cas_node_pool.h"

using namespace KiCAS2;
using namespace KiCAS2::Node;

TEST_CASE( "Unary - create" ) {
    NodePool pool;
    const UnaryNode& node = Unary::createUnary<TypeLogicalNot>(FALSE, pool);
    REQUIRE(node.child == &FALSE);
    REQUIRE(node.metadata.type == TypeLogicalNot);
}

TEST_CASE( "Unary - memoise" ) {
    NodePool pool;
    const UnaryNode& node = Unary::memoiseUnary<TypeLogicalNot>(FALSE, pool);
    REQUIRE(&Unary::memoiseUnary<TypeLogicalNot>(FALSE, pool) == &node);
    REQUIRE(&Unary::memoiseUnaryNodeFromSamePoolNoCopy<TypeLogicalNot>(node, pool) == &node);

    const UnaryNode& node2 = Unary::createUnary<TypeLogicalNot>(TRUE, pool);
    REQUIRE(&Unary::memoiseUnaryNodeFromSamePoolNoCopy<TypeLogicalNot>(node2, pool) == &node2);
    REQUIRE(&Unary::memoiseUnary<TypeLogicalNot>(TRUE, pool) == &node2);

    REQUIRE(&node != &node2);
}

#ifndef NDEBUG
TEST_CASE( "Unary - invalid ops" ) {
    NodePool pool;
    const UnaryNode& node = Unary::createUnary<TypeLogicalNot>(FALSE, pool);
    REQUIRE_THROWS(Unary::memoiseUnaryNodeFromSamePoolNoCopy<TypeMatrixTranspose>(node, pool));

    NodePool pool1;
    REQUIRE_THROWS(Unary::memoiseUnaryNodeFromSamePoolNoCopy<TypeLogicalNot>(node, pool1));
}
#endif
