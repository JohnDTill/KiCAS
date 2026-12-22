#ifndef KI_CAS_NODE_BINARY_POOL_H
#define KI_CAS_NODE_BINARY_POOL_H

#include "ki_cas_node_binary.h"
#include "ki_cas_node_set.h"
#include "ki_cas_static_compound_nodes.h"
#include "ki_cas_test_hooks.h"

#include <array>

namespace KiCAS2 {

namespace Node {

struct BinaryNodeKey {
    Type type;
    const Metadata& lhs;
    const Metadata& rhs;

    BinaryNodeKey(Type type, const Metadata& lhs, const Metadata& rhs) NOEXCEPT_IN_RELEASE
        : type(type), lhs(lhs), rhs(rhs) {
        ASSERT(isBinary(type));
    }
};

struct BinaryHash {
    static constexpr size_t hashParts(Type type, const Metadata& lhs, const Metadata& rhs) noexcept {
        return hashU64((static_cast<uint64_t>(lhs.index) << 32) | rhs.index) ^ type;
    }

    size_t operator()(const BinaryNode* a) const noexcept {
        return hashParts(a->metadata.type, *a->lhs, *a->rhs);
    }

    size_t operator()(BinaryNodeKey a) const noexcept {
        return hashParts(a.type, a.lhs, a.rhs);
    }
};

struct BinaryEquality {
    bool operator()(const BinaryNode* a, const BinaryNode* b) const noexcept {
        return a->metadata.type == b->metadata.type && a->lhs == b->lhs && a->rhs == b->rhs;
    }

    bool operator()(const BinaryNode* a, BinaryNodeKey b) const noexcept {
        return a->metadata.type == b.type && a->lhs == &b.lhs && a->rhs == &b.rhs;
    }
};

using BinaryNodeSet = NodeSet<BinaryNode, BinaryHash, BinaryEquality>;

template<size_t Cap, size_t K>
consteval std::array<BinaryNodeSet::Slot, Cap> buildStaticBinaryTable(
    const std::array<const BinaryNode*, K>& nodes) {
    static_assert((Cap & (Cap - 1)) == 0, "Static table capacity must be a power of 2");
    static_assert(K < Cap - (Cap >> 2), "Static table load factor too high");
    std::array<BinaryNodeSet::Slot, Cap> table{};
    constexpr size_t mask = Cap - 1;
    for(const BinaryNode* node : nodes){
        const size_t h = BinaryHash::hashParts(node->metadata.type, *node->lhs, *node->rhs);
        size_t i = h & mask;
        while(table[i] != nullptr) i = (i + 1) & mask;
        table[i] = node;
    }
    return table;
}

inline constexpr auto kStaticBinaryTable = buildStaticBinaryTable<16>(kStaticBinaryNodes);

/// Memory management specifically for binary nodes, to be included in wider pool
struct NodePoolBinaryManager {
    BinaryNodeSet memoised{BinaryNodeSet::StaticTableView{
        kStaticBinaryTable.data(),
        kStaticBinaryNodes.size(),
        kStaticBinaryTable.size() - 1}};
};

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_BINARY_POOL_H
