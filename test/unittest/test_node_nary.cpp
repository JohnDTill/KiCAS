#include <catch2/catch_test_macros.hpp>

#include "ki_cas_node_nary.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_static_compound_nodes.h"
#include "ki_cas_node_stack.h"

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

    // 3-element and prefix+2/3-element multiset permutations (with and without duplicates)
    const std::array<const Metadata*, 3> tri_a{_1, _2, _3};
    const std::array<const Metadata*, 3> tri_b{_3, _1, _2};
    const std::array<const Metadata*, 3> tri_c{_2, _3, _1};
    const std::array<const Metadata*, 3> tri_dup1{_1, _1, _2};
    const std::array<const Metadata*, 3> tri_dup2{_2, _1, _1};
    const std::array<const Metadata*, 3> tri_dup_bad{_2, _2, _1};
    REQUIRE(eq(unorderedKey(tri_a), unorderedKey(tri_b)));
    REQUIRE(eq(unorderedKey(tri_a), unorderedKey(tri_c)));
    REQUIRE(eq(unorderedKey(tri_dup1), unorderedKey(tri_dup2)));
    REQUIRE_FALSE(eq(unorderedKey(tri_dup1), unorderedKey(tri_dup_bad)));

    NaryEqualityUnordered eq_unique(p.scratchSpace(), p.num_nodes);
    REQUIRE(eq_unique(unorderedKey(tri_a), unorderedKey(tri_b)));
    REQUIRE(eq_unique(unorderedKey(tri_a), unorderedKey(tri_c)));

    const std::array<const Metadata*, 5> pref2_a{_1, _2, _3, _4, _5};
    const std::array<const Metadata*, 5> pref2_b{_1, _2, _3, _5, _4};
    const std::array<const Metadata*, 5> pref3_b{_1, _2, _5, _3, _4};
    REQUIRE(eq_unique(unorderedKey(pref2_a), unorderedKey(pref2_b)));
    REQUIRE(eq_unique(unorderedKey(pref2_a), unorderedKey(pref3_b)));

    // NodeStack inline->heap spill (> 64 pointers) and self-aliasing span push across reallocation
    NodeStack stack;
    {
        auto f1 = stack.frame();
        for(size_t i = 0; i < 50; ++i) f1.push(*_1);
        auto f2 = stack.frame();
        f2.push(f1.span());  // Crosses 64-pointer inline buffer while aliasing stack!
        REQUIRE(f2.size() == 50);
        for(size_t i = 0; i < 50; ++i) REQUIRE(f2[i] == _1);
    }
    REQUIRE(stack.size() == 0);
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

TEST_CASE( "N-ary - static pre-memoised unordered nodes" ) {
    NodePool pool;
    const uint32_t initial_nodes = pool.num_nodes;

    auto verifyAll = [&]() {
        for(const StaticNaryNode<2>* node : kStaticNaryUnorderedNodes){
            const Metadata* forward[2] = {node->args[0], node->args[1]};
            const Metadata* reversed[2] = {node->args[1], node->args[0]};
            const NaryNode* found_fwd = nullptr;
            const NaryNode* found_rev = nullptr;
            switch(node->metadata.type){
                case TypeScalarMul:
                    found_fwd = &Nary::memoiseNaryUnordered<TypeScalarMul>(forward, pool);
                    found_rev = &Nary::memoiseNaryUnordered<TypeScalarMul>(reversed, pool);
                    break;
                case TypeScalarAdd:
                    found_fwd = &Nary::memoiseNaryUnordered<TypeScalarAdd>(forward, pool);
                    found_rev = &Nary::memoiseNaryUnordered<TypeScalarAdd>(reversed, pool);
                    break;
                default:
                    FAIL("Unhandled static n-ary node type in test");
            }
            REQUIRE(&found_fwd->metadata == &node->metadata);
            REQUIRE(&found_rev->metadata == &node->metadata);
        }
    };

    // Hit the pre-built static table in both child orders with zero dynamic allocations
    verifyAll();
    REQUIRE(pool.num_nodes == initial_nodes);

    // Trigger copy-on-write and a subsequent rehash past the 64-slot static table capacity
    for(uint32_t i = 2; i < 80; ++i){
        const Metadata* pair[2] = {
            &Integer::getStaticMemoisedPositive(i).metadata,
            &Integer::getStaticMemoisedPositive(i + 100).metadata,
        };
        Nary::memoiseNaryUnordered<TypeScalarAdd>(pair, pool);
    }

    // Every static node must still resolve to its exact canonical pointer after growth
    verifyAll();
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
