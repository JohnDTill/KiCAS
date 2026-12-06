#include <catch2/catch_test_macros.hpp>

#include "ki_cas_node_nary.h"
#include "ki_cas_node_pool.h"

#include "ki_cas_node_integers.h"

using namespace KiCAS2;
using namespace KiCAS2::Node;

static constexpr const Metadata* _1 = &IntegerTestAccessor::getStaticMemoised(1).metadata;
static constexpr const Metadata* _2 = &IntegerTestAccessor::getStaticMemoised(2).metadata;
static constexpr const Metadata* _3 = &IntegerTestAccessor::getStaticMemoised(3).metadata;
static constexpr const Metadata* _4 = &IntegerTestAccessor::getStaticMemoised(4).metadata;
static constexpr const Metadata* _5 = &IntegerTestAccessor::getStaticMemoised(5).metadata;
static constexpr const Metadata* _6 = &IntegerTestAccessor::getStaticMemoised(6).metadata;

static constexpr std::array<const Metadata*, 5> test_array {
    _1, _2, _3, _4, _5 };

static constexpr std::array<const Metadata*, 5> test_array_flipped {
    _5, _4, _3, _2, _1 };

static constexpr std::array<const Metadata*, 5> test_array_incr {
    _2, _3, _4, _5, _6 };

static constexpr std::array<const Metadata*, 6> test_array_extra {
    _1, _2, _3, _4, _5, _6 };

static constexpr std::array<const Metadata*, 5> test_array_dup {
    _1, _2, _3, _2, _1 };

static constexpr std::array<const Metadata*, 5> test_array_dup_sorted {
    _1, _1, _2, _2, _3 };

template<Type type = TypeMatrixMul>
NaryNodeKey orderedKey(std::span<const Metadata* const> kids) {
    return NaryNodeKey{type, kids};
}

template<Type type = TypeScalarMul>
NaryNodeKey unorderedKey(std::span<const Metadata* const> kids) {
    return NaryNodeKey{type, kids};
}

TEST_CASE( "N-ary equality ordered" ){
    REQUIRE(NaryEqualityOrdered{}(
        orderedKey(test_array), orderedKey(test_array)));

    // Elements in different order are not equal
    REQUIRE_FALSE(NaryEqualityOrdered{}(
        orderedKey(test_array), orderedKey(test_array_flipped)));
    REQUIRE(NaryHashOrdered{}(orderedKey(test_array)) !=
            NaryHashOrdered{}(orderedKey(test_array_flipped)));  // Technically could collide

    // Different number of elements are not equal
    REQUIRE_FALSE(NaryEqualityOrdered{}(
        orderedKey(test_array), orderedKey(test_array_extra)));

    #ifndef NDEBUG
    // Non n-ary type throws
    REQUIRE_THROWS(NaryHashOrdered{}(orderedKey<TypeScalarPower>(test_array)));

    // Commutative type throws
    REQUIRE_THROWS(NaryHashOrdered{}(orderedKey<TypeScalarMul>(test_array)));
    #endif
}

TEST_CASE( "N-ary equality unordered" ){
    NodePool p;
    NaryEqualityUnordered eq(p.scratchSpace(), p.num_nodes);

    REQUIRE(eq(unorderedKey(test_array), unorderedKey(test_array)));

    // Results are equal despite order
    REQUIRE(eq(unorderedKey(test_array), unorderedKey(test_array_flipped)));
    REQUIRE(NaryHashUnordered{}(unorderedKey(test_array)) ==
            NaryHashUnordered{}(unorderedKey(test_array_flipped)));

    // Different contents are not equal
    REQUIRE_FALSE(eq(unorderedKey(test_array), unorderedKey(test_array_incr)));

    // Different types are not equal
    REQUIRE_FALSE(eq(unorderedKey(test_array), unorderedKey<TypeScalarAdd>(test_array)));

    // Different number of elements are not equal
    REQUIRE_FALSE(eq(unorderedKey(test_array), unorderedKey(test_array_extra)));

    #ifndef NDEBUG
    // Precondition: no duplicates in lists
    REQUIRE_THROWS(eq(unorderedKey(test_array), unorderedKey(test_array_dup)));

    // Non n-ary type throws
    REQUIRE_THROWS(NaryHashUnordered{}(unorderedKey<TypeScalarPower>(test_array)));

    // Anti-commutative type throws
    REQUIRE_THROWS(NaryHashUnordered{}(unorderedKey<TypeMatrixMul>(test_array)));
    #endif
}

#ifdef SUPPORT_NONUNIQUE_UNSORTED
TEST_CASE( "N-ary equality unordered non-unique" ){
    NodePool p;
    NaryEqualityUnorderedNonunique eq(p.scratchSpace(), p.num_nodes);

    REQUIRE(eq(unorderedKey(test_array), unorderedKey(test_array)));

    // Results are equal despite order
    REQUIRE(eq(unorderedKey(test_array), unorderedKey(test_array_flipped)));

    // Different contents are not equal
    REQUIRE_FALSE(eq(unorderedKey(test_array), unorderedKey(test_array_incr)));

    // Different types are not equal
    REQUIRE_FALSE(eq(unorderedKey(test_array), unorderedKey<TypeScalarAdd>(test_array)));

    // Different number of elements are not equal
    REQUIRE_FALSE(eq(unorderedKey(test_array), unorderedKey(test_array_extra)));

    // Duplicates are okay
    REQUIRE_FALSE(eq(unorderedKey(test_array), unorderedKey(test_array_dup)));
    REQUIRE(eq(unorderedKey(test_array_dup), unorderedKey(test_array_dup)));
    REQUIRE(eq(unorderedKey(test_array_dup), unorderedKey(test_array_dup_sorted)));
}
#endif

TEST_CASE( "N-ary - create" ) {
    NodePool pool;
    const NaryNode& node = Nary::createNary<TypeScalarMul>(test_array, pool);
    REQUIRE(node.metadata.type == TypeScalarMul);
    REQUIRE(node.nargs == test_array.size());
    REQUIRE(std::equal(node.args, node.args + node.nargs, test_array.cbegin(), test_array.cend()));
}

TEST_CASE( "N-ary - memoise - ordered" ) {
    NodePool pool;

    const NaryNode& node = Nary::memoiseNaryOrdered<TypeMatrixMul>(test_array, pool);
    REQUIRE(&Nary::memoiseNaryOrdered<TypeMatrixMul>(test_array, pool) == &node);
    REQUIRE(&Nary::memoiseNaryNodeFromSamePoolNoCopyOrdered<TypeMatrixMul>(node, pool) == &node);

    const NaryNode& node2 = Nary::createNary<TypeMatrixMul>(test_array_flipped, pool);
    REQUIRE(&Nary::memoiseNaryNodeFromSamePoolNoCopyOrdered<TypeMatrixMul>(node2, pool) == &node2);
    REQUIRE(&Nary::memoiseNaryOrdered<TypeMatrixMul>(test_array_flipped, pool) == &node2);

    REQUIRE(&node != &node2);

    #ifndef NDEBUG
    // Memory from different pool
    NodePool pool2;
    std::vector<const Metadata*> args = {&node.metadata, &node2.metadata};
    REQUIRE_NOTHROW(Nary::memoiseNaryOrdered<TypeMatrixMul>(args, pool));
    REQUIRE_THROWS(Nary::memoiseNaryOrdered<TypeMatrixMul>(args, pool2));

    // Node from different pool
    REQUIRE_THROWS(Nary::memoiseNaryNodeFromSamePoolNoCopyOrdered<TypeMatrixMul>(node, pool2));
    #endif
}

TEST_CASE( "N-ary - memoise - unordered" ) {
    NodePool pool;

    const NaryNode& node = Nary::memoiseNaryUnordered<TypeScalarMul>(test_array, pool);
    REQUIRE(&Nary::memoiseNaryUnordered<TypeScalarMul>(test_array, pool) == &node);
    REQUIRE(&Nary::memoiseNaryUnordered<TypeScalarMul>(test_array_flipped, pool) == &node);
    REQUIRE(&Nary::memoiseNaryNodeFromSamePoolNoCopyUnordered<TypeScalarMul>(node, pool) == &node);

    const NaryNode& node2 = Nary::createNary<TypeScalarMul>(test_array_incr, pool);
    REQUIRE(&Nary::memoiseNaryNodeFromSamePoolNoCopyUnordered<TypeScalarMul>(node2, pool) == &node2);
    REQUIRE(&Nary::memoiseNaryUnordered<TypeScalarMul>(test_array_incr, pool) == &node2);

    REQUIRE(&node != &node2);

    #ifndef NDEBUG
    // Duplicates
    REQUIRE_THROWS(Nary::memoiseNaryUnordered<TypeScalarMul>(test_array_dup, pool));

    // Memory from different pool
    NodePool pool2;
    std::vector<const Metadata*> args = {&node.metadata, &node2.metadata};
    REQUIRE_NOTHROW(Nary::memoiseNaryUnordered<TypeScalarMul>(args, pool));
    REQUIRE_THROWS(Nary::memoiseNaryUnordered<TypeScalarMul>(args, pool2));

    // Node from different pool
    REQUIRE_THROWS(Nary::memoiseNaryNodeFromSamePoolNoCopyUnordered<TypeScalarMul>(node, pool2));
    #endif
}

#ifdef SUPPORT_NONUNIQUE_UNSORTED
TEST_CASE( "N-ary - memoise - unordered, non-unique" ) {
    NodePool pool;

    const NaryNode& node = Nary::memoiseNaryUnorderedNonunique<TypeScalarMul>(test_array_dup, pool);
    REQUIRE(&Nary::memoiseNaryUnorderedNonunique<TypeScalarMul>(test_array_dup, pool) == &node);
    REQUIRE(&Nary::memoiseNaryUnorderedNonunique<TypeScalarMul>(test_array_dup_sorted, pool) == &node);
    REQUIRE(&Nary::memoiseNaryNodeFromSamePoolNoCopyUnorderedNonunique<TypeScalarMul>(node, pool) == &node);

    const NaryNode& node2 = Nary::createNary<TypeScalarMul>(test_array_incr, pool);
    REQUIRE(&Nary::memoiseNaryNodeFromSamePoolNoCopyUnorderedNonunique<TypeScalarMul>(node2, pool) == &node2);
    REQUIRE(&Nary::memoiseNaryUnorderedNonunique<TypeScalarMul>(test_array_incr, pool) == &node2);

    REQUIRE(&node != &node2);

    #ifndef NDEBUG
    // Memory from different pool
    NodePool pool2;
    std::vector<const Metadata*> args = {&node.metadata, &node2.metadata};
    REQUIRE_NOTHROW(Nary::memoiseNaryUnorderedNonunique<TypeScalarMul>(args, pool));
    REQUIRE_THROWS(Nary::memoiseNaryUnorderedNonunique<TypeScalarMul>(args, pool2));

    // Node from different pool
    REQUIRE_THROWS(Nary::memoiseNaryNodeFromSamePoolNoCopyUnorderedNonunique<TypeScalarMul>(node, pool2));
    #endif
}
#endif  // #ifdef SUPPORT_NONUNIQUE_UNSORTED

#ifndef NDEBUG
TEST_CASE( "N-ary - ops require ≥2 children" ) {
    NodePool pool;
    REQUIRE_THROWS(Nary::createNary<TypeScalarMul>(std::span<const Metadata* const>(test_array.data(), 1), pool));
    REQUIRE_THROWS(Nary::memoiseNaryUnordered<TypeScalarMul>(std::span<const Metadata* const>(test_array.data(), 1), pool));
    REQUIRE_THROWS(Nary::memoiseNaryOrdered<TypeMatrixMul>(std::span<const Metadata* const>(test_array.data(), 1), pool));
}
#endif
