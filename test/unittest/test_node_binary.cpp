#include <catch2/catch_test_macros.hpp>

#include "ki_cas_node_binary.h"
#include "ki_cas_node_pool.h"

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

#ifndef NDEBUG
TEST_CASE( "Binary - invalid ops" ) {
    NodePool pool;
    const BinaryNode& node = Binary::createBinary<TypeScalarPower>(_2, _3, pool);
    REQUIRE_THROWS(Binary::memoiseBinaryNodeFromSamePoolNoCopy<TypeMatrixPower>(node, pool));

    NodePool pool1;
    REQUIRE_THROWS(Binary::memoiseBinaryNodeFromSamePoolNoCopy<TypeScalarPower>(node, pool1));
}
#endif
