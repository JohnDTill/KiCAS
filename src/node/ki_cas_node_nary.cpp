#include "ki_cas_node_nary.h"

#include "ki_cas_node_pool.h"

namespace KiCAS2 {

namespace Node {

#ifndef NDEBUG
static bool areKidsInPool(std::span<const Metadata* const> kids, NodePool& pool){
    for(auto kid : kids) if(!pool.containsNode(*kid)) return false;
    return true;
}
#endif

NaryNode::NaryNode(
    uint32_t node_index, Type type, std::span<const Metadata* const> kids) NOEXCEPT_IN_RELEASE
    : metadata(Metadata(node_index, type)), nargs(kids.size()) {
    ASSERT(isNary(type));
    for(size_t i = nargs; i-->0;) args[i] = kids[i];
}

template<Type type>
const NaryNode& Nary::createNary(std::span<const Metadata* const> kids, NodePool& pool) {
    ASSERT(isNary(type));
    ASSERT(kids.size() >= 2);

    void* ptr = pool.mem.allocate(
        sizeof(NaryNode) + sizeof(const Metadata*)*kids.size(), alignof(NaryNode));
    const NaryNode& node = *new (ptr) NaryNode(pool.claimNodeIndex(), type, kids);
    REGISTER_NODE(pool, node);

    return node;
}

template<Type type>
const NaryNode& Nary::memoiseNaryOrdered(std::span<const Metadata* const> kids, NodePool& pool) {
    ASSERT(isNaryOrdered(type));
    ASSERT(kids.size() >= 2);
    ASSERT(areKidsInPool(kids, pool));

    return pool.nary_manager.memoised_ordered.getOrCreate(
        NaryNodeKey{type, kids},
        [&]() -> const NaryNode& { return createNary<type>(kids, pool); });
}

template<Type type>
const NaryNode& Nary::memoiseNaryUnordered(std::span<const Metadata* const> kids, NodePool& pool) {
    ASSERT(isNaryUnordered(type));
    ASSERT(kids.size() >= 2);
    ASSERT(areKidsInPool(kids, pool));
    ASSERT(areArgsUnique(kids, pool.scratchSpace()));

    return pool.nary_manager.memoised_unordered.getOrCreate(
        NaryNodeKey{type, kids},
        [&]() -> const NaryNode& { return createNary<type>(kids, pool); });
}

template<Type type>
const NaryNode& Nary::memoiseNaryNodeFromSamePoolNoCopyOrdered(
    const NaryNode& node,
    NodePool& pool) {
    ASSERT(isNaryOrdered(type));
    ASSERT(node.metadata.type == type);
    ASSERT(pool.containsNode(node));
    ASSERT(areKidsInPool(node.kids(), pool));

    return pool.nary_manager.memoised_ordered.emplace(node);
}

template<Type type>
const NaryNode& Nary::memoiseNaryNodeFromSamePoolNoCopyUnordered(
    const NaryNode& node,
    NodePool& pool) {
    ASSERT(isNaryUnordered(type));
    ASSERT(node.metadata.type == type);
    ASSERT(pool.containsNode(node));
    ASSERT(areKidsInPool(node.kids(), pool));
    ASSERT(areArgsUnique(node.kids(), pool.scratchSpace()));

    return pool.nary_manager.memoised_unordered.emplace(node);
}

#ifdef SUPPORT_NONUNIQUE_UNSORTED
template<Type type>
const NaryNode& Nary::memoiseNaryUnorderedNonunique(std::span<const Metadata* const> kids, NodePool& pool) {
    ASSERT(isNaryUnordered(type));
    ASSERT(kids.size() >= 2);
    ASSERT(areKidsInPool(kids, pool));

    // EVENTUALLY: shouldn't these be type restricted as appropriate, so you don't mix
    // up unique and non-unique canonicalisation for a type?
    return pool.nary_manager.memoised_unordered_nonunique.getOrCreate(
        NaryNodeKey{type, kids},
        [&]() -> const NaryNode& { return createNary<type>(kids, pool); });
}

template<Type type>
const NaryNode& Nary::memoiseNaryNodeFromSamePoolNoCopyUnorderedNonunique(
    const NaryNode& node,
    NodePool& pool) {
    ASSERT(isNaryUnordered(type));
    ASSERT(node.metadata.type == type);
    ASSERT(pool.containsNode(node));
    ASSERT(areKidsInPool(node.kids(), pool));

    return pool.nary_manager.memoised_unordered_nonunique.emplace(node);
}

#endif

#include "ki_cas_constexpr_memoised_node_codegen_nary_instantiations.inc"

}  // namespace Node

}  // namespace KiCAS2
