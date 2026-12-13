#include "ki_cas_node_unary.h"

#include "ki_cas_node_pool.h"

namespace KiCAS2 {

namespace Node {

template<Type type>
const UnaryNode& Unary::createUnary(const Metadata& child, NodePool& pool) {
    ASSERT(isUnary(type));

    void* ptr = pool.mem.allocate(sizeof(UnaryNode), alignof(UnaryNode));
    const UnaryNode& node = *new (ptr) UnaryNode(pool.claimNodeIndex(), type, child);
    REGISTER_NODE(pool, node);

    return node;
}

template<Type type>
const UnaryNode& Unary::memoiseUnary(const Metadata& child, NodePool& pool) {
    ASSERT(isUnary(type));

    return pool.unary_manager.memoised.getOrCreate(
        UnaryNodeKey(type, child),
        [&]() -> const UnaryNode& { return createUnary<type>(child, pool); });
}

template<Type type>
const UnaryNode& Unary::memoiseUnaryNodeFromSamePoolNoCopy(
        const UnaryNode& node,
        NodePool& pool) {
    ASSERT(isUnary(type));
    ASSERT(node.metadata.type == type);
    ASSERT(pool.containsNode(node));

    return pool.unary_manager.memoised.emplace(node);
}

#include "ki_cas_constexpr_memoised_node_codegen_unary_instantiations.inc"

}  // namespace Node

}  // namespace KiCAS2
