#ifndef KI_CAS_NODE_UNARY_POOL_H
#define KI_CAS_NODE_UNARY_POOL_H

#include "ki_cas_node_set.h"
#include "ki_cas_node_unary.h"
#include "ki_cas_test_hooks.h"

namespace KiCAS2 {

namespace Node {

struct UnaryNodeKey {
    Type type;
    const Metadata& child;

    UnaryNodeKey(Type type, const Metadata& child) NOEXCEPT_IN_RELEASE
        : type(type), child(child) {
        ASSERT(isUnary(type));
    }
};

struct UnaryHash {
    static size_t hashParts(Type type, const Metadata& child) noexcept {
        return hashU64((static_cast<uint64_t>(type) << 32) | child.index);
    }

    size_t operator()(const UnaryNode* a) const noexcept {
        return hashParts(a->metadata.type, *a->child);
    }

    size_t operator()(UnaryNodeKey a) const noexcept {
        return hashParts(a.type, a.child);
    }
};

struct UnaryEquality {
    bool operator()(const UnaryNode* a, const UnaryNode* b) const noexcept {
        return a->metadata.type == b->metadata.type && a->child == b->child;
    }

    bool operator()(const UnaryNode* a, UnaryNodeKey b) const noexcept {
        return a->metadata.type == b.type && a->child == &b.child;
    }
};

/// Memory management specifically for unary nodes, to be included in wider pool
struct NodePoolUnaryManager {
    NodeSet<UnaryNode, UnaryHash, UnaryEquality> memoised;
};

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_UNARY_POOL_H
