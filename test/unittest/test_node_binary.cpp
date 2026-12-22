#include <catch2/catch_test_macros.hpp>

#include "ki_cas_node_binary.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_static_compound_nodes.h"

#include "ki_cas_node_integers.h"

using namespace KiCAS2;
using namespace KiCAS2::Node;

static constexpr const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
static constexpr const Metadata& _3 = Integer::getStaticMemoisedPositive(3);

TEST_CASE( "Binary - create" ) {
    NodePool pool;
    const BinaryNode& node = Binary::createBinary<TypeScalarPower>(_2, _3, pool);
    REQUIRE(node.lhs == &_2);
    REQUIRE(node.rhs == &_3);
    REQUIRE(node.metadata.type == TypeScalarPower);
}

TEST_CASE( "Binary - memoise" ) {
    NodePool pool;
    const BinaryNode& node = Binary::memoiseBinary<TypeScalarPower>(_2, _3, pool);
    REQUIRE(&Binary::memoiseBinary<TypeScalarPower>(_2, _3, pool) == &node);
    REQUIRE(&Binary::memoiseBinaryNodeFromSamePoolNoCopy<TypeScalarPower>(node, pool) == &node);

    const BinaryNode& node2 = Binary::createBinary<TypeScalarPower>(_3, _2, pool);
    REQUIRE(&Binary::memoiseBinaryNodeFromSamePoolNoCopy<TypeScalarPower>(node2, pool) == &node2);
    REQUIRE(&Binary::memoiseBinary<TypeScalarPower>(_3, _2, pool) == &node2);

    REQUIRE(&node != &node2);
}

TEST_CASE( "Binary - static pre-memoised nodes" ) {
    NodePool pool;
    const uint32_t initial_nodes = pool.num_nodes;

    auto verifyAll = [&]() {
        for(const BinaryNode* node : kStaticBinaryNodes){
            const BinaryNode* found = nullptr;
            switch(node->metadata.type){
                case TypeScalarPower:
                    found = &Binary::memoiseBinary<TypeScalarPower>(*node->lhs, *node->rhs, pool);
                    break;
                default:
                    FAIL("Unhandled static binary node type in test");
            }
            REQUIRE(found == node);
        }
    };

    // Hit the read-only constexpr table with zero dynamic allocations
    verifyAll();
    REQUIRE(pool.num_nodes == initial_nodes);

    // Trigger copy-on-write and a subsequent rehash past the static table capacity
    for(uint32_t i = 2; i < 40; ++i){
        const Metadata& base = Integer::getStaticMemoisedPositive(i);
        const Metadata& exp = Integer::getStaticMemoisedPositive(i + 1);
        Binary::memoiseBinary<TypeScalarPower>(base, exp, pool);
    }

    // Every static node must still resolve to its exact canonical pointer after growth
    verifyAll();
}

#ifndef NDEBUG
TEST_CASE( "Binary - invalid ops" ) {
    NodePool pool;
    const BinaryNode& node = Binary::createBinary<TypeScalarPower>(_2, _3, pool);
    REQUIRE_THROWS(Binary::memoiseBinaryNodeFromSamePoolNoCopy<TypeMatrixPower>(node, pool));

    NodePool pool1;
    REQUIRE_THROWS(Binary::memoiseBinaryNodeFromSamePoolNoCopy<TypeScalarPower>(node, pool1));
}
#endif
