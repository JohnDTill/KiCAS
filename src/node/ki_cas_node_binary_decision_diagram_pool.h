#ifndef KI_CAS_NODE_BINARY_DECISION_DIAGRAM_POOL_H
#define KI_CAS_NODE_BINARY_DECISION_DIAGRAM_POOL_H

#include "ki_cas_node_binary_decision_diagram.h"
#include "ki_cas_node_set.h"
#include "ki_cas_test_hooks.h"

#include <cstdint>
#include <cstring>

namespace KiCAS2 {

namespace Node {

struct BinaryDecisionDiagramNodeKey {
    const Metadata* var;
    const Metadata* hi;
    const Metadata* lo;
};

struct BinaryDecisionDiagramHash {
    static size_t hashParts(const Metadata* var, const Metadata* hi, const Metadata* lo) noexcept {
        const uint64_t a = (static_cast<uint64_t>(var->index) << 32) | hi->index;
        return hashU64(a ^ (static_cast<uint64_t>(lo->index) * 0x9e3779b97f4a7c15ULL));
    }

    size_t operator()(const BinaryDecisionDiagramNode* n) const noexcept {
        return hashParts(n->var, n->hi, n->lo);
    }

    size_t operator()(BinaryDecisionDiagramNodeKey k) const noexcept {
        return hashParts(k.var, k.hi, k.lo);
    }
};

struct BinaryDecisionDiagramEquality {
    bool operator()(const BinaryDecisionDiagramNode* a, const BinaryDecisionDiagramNode* b) const noexcept {
        return a->var == b->var && a->hi == b->hi && a->lo == b->lo;
    }

    bool operator()(const BinaryDecisionDiagramNode* a, BinaryDecisionDiagramNodeKey b) const noexcept {
        return a->var == b.var && a->hi == b.hi && a->lo == b.lo;
    }
};

enum class BinaryDecisionDiagramCacheOp : uint8_t {
    None = 0,
    Not,
    And,
    Or,
    Xor,
    RestrictTrue,
    RestrictFalse,
};

/// Direct-mapped computed table for recursive ROBDD operations.
/// Lazily allocated so NodePools that never touch Boolean algebra pay zero memory.
class BinaryDecisionDiagramOpCache {
    static constexpr size_t kCacheSize = 256;
    static constexpr size_t kCacheMask = kCacheSize - 1;

    struct Entry {
        const Metadata* a;
        const Metadata* b;
        const Metadata* result;
        BinaryDecisionDiagramCacheOp op;
    };
    static_assert(std::is_trivial_v<Entry>);

    Entry* entries = nullptr;

    static size_t slotIndex(BinaryDecisionDiagramCacheOp op, const Metadata* a, const Metadata* b) noexcept {
        const uint64_t key = (static_cast<uint64_t>(a->index) << 32) | b->index;
        return hashU64(key ^ (static_cast<uint64_t>(op) * 0x9e3779b97f4a7c15ULL)) & kCacheMask;
    }

public:
    BinaryDecisionDiagramOpCache() = default;
    BinaryDecisionDiagramOpCache(const BinaryDecisionDiagramOpCache&) = delete;
    BinaryDecisionDiagramOpCache& operator=(const BinaryDecisionDiagramOpCache&) = delete;

    ~BinaryDecisionDiagramOpCache() noexcept {
        if(entries) detail::nodeSetFree(entries, kCacheSize * sizeof(Entry));
    }

    const Metadata* lookup(BinaryDecisionDiagramCacheOp op, const Metadata* a, const Metadata* b) const noexcept {
        if(!entries) return nullptr;
        const Entry& e = entries[slotIndex(op, a, b)];
        if(e.op == op && e.a == a && e.b == b) return e.result;
        return nullptr;
    }

    void store(BinaryDecisionDiagramCacheOp op, const Metadata* a, const Metadata* b, const Metadata* result) {
        if(!entries) [[unlikely]]
            entries = static_cast<Entry*>(detail::nodeSetCalloc(kCacheSize, sizeof(Entry)));
        entries[slotIndex(op, a, b)] = Entry{a, b, result, op};
    }

    void clear() noexcept {
        if(entries) std::memset(entries, 0, kCacheSize * sizeof(Entry));
    }
};

/// Memory and cache management for ROBDD nodes, included in NodePool.
struct NodePoolBinaryDecisionDiagramManager {
    NodeSet<BinaryDecisionDiagramNode, BinaryDecisionDiagramHash, BinaryDecisionDiagramEquality> memoised;
    BinaryDecisionDiagramOpCache op_cache;
};

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_BINARY_DECISION_DIAGRAM_POOL_H
