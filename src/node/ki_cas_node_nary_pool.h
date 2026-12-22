#ifndef KI_CAS_NODE_NARY_POOL_H
#define KI_CAS_NODE_NARY_POOL_H

#include "ki_cas_node_nary.h"
#include "ki_cas_node_scratch_space.h"
#include "ki_cas_node_set.h"
#include "ki_cas_static_compound_nodes.h"
#include "ki_cas_test_hooks.h"

#include <array>
#include <bit>
#include <span>

namespace KiCAS2 {

namespace Node {

#ifndef NDEBUG
bool areArgsUnique(
    std::span<const Metadata* const> kids,
    NodeScratchBuffer& scratch) noexcept;
#endif

struct NaryNodeKey {
    Type type;
    std::span<const Metadata* const> kids;
};

struct NaryHashOrdered {
    size_t operator()(NaryNodeKey a) const NOEXCEPT_IN_RELEASE {
        ASSERT(isNaryOrdered(a.type));
        size_t hash = hashU64(a.type);
        for(auto kid : a.kids){
            hash = std::rotl(hash, 7);
            hash ^= hashPtr(kid);
        }
        return hash;
    }

    size_t operator()(const NaryNode* a) const NOEXCEPT_IN_RELEASE {
        return (*this)(NaryNodeKey{a->metadata.type, a->kids()});
    }
};

struct NaryEqualityOrdered {
    bool operator()(NaryNodeKey a, NaryNodeKey b) const NOEXCEPT_IN_RELEASE {
        ASSERT(a.kids.size() >= 2);
        ASSERT(b.kids.size() >= 2);
        return a.type == b.type &&
               a.kids.size() == b.kids.size() &&
               a.kids[0] == b.kids[0] &&
               a.kids[1] == b.kids[1] &&
               std::equal(a.kids.begin()+2, a.kids.end(), b.kids.begin()+2);
    }

    bool operator()(const NaryNode* a, const NaryNode* b) const NOEXCEPT_IN_RELEASE {
        return (*this)(NaryNodeKey{a->metadata.type, a->kids()},
                       NaryNodeKey{b->metadata.type, b->kids()});
    }
    bool operator()(const NaryNode* a, NaryNodeKey b) const NOEXCEPT_IN_RELEASE {
        return (*this)(NaryNodeKey{a->metadata.type, a->kids()}, b);
    }
};

struct NaryHashUnordered {
    static size_t hashParts(Type type, std::span<const Metadata* const> kids) noexcept {
        size_t hash = hashU64(type);
        for(auto child : kids)
            hash += hashPtr(child);
        return hash;
    }

    size_t operator()(NaryNodeKey a) const NOEXCEPT_IN_RELEASE {
        ASSERT(isNaryUnordered(a.type));
        return hashParts(a.type, a.kids);
    }

    size_t operator()(const NaryNode* a) const NOEXCEPT_IN_RELEASE {
        return (*this)(NaryNodeKey{a->metadata.type, a->kids()});
    }
};

struct NaryEqualityUnordered {
    NodeScratchBuffer* scratch;
    const uint32_t* num_nodes;

    NaryEqualityUnordered(NodeScratchBuffer& s, const uint32_t& n) noexcept
        : scratch(&s), num_nodes(&n) {}

    bool operator()(NaryNodeKey a, NaryNodeKey b) const;
    bool operator()(const NaryNode* a, const NaryNode* b) const {
        return (*this)(NaryNodeKey{a->metadata.type, a->kids()},
                       NaryNodeKey{b->metadata.type, b->kids()});
    }
    bool operator()(const NaryNode* a, NaryNodeKey b) const {
        return (*this)(NaryNodeKey{a->metadata.type, a->kids()}, b);
    }
};

#ifdef SUPPORT_NONUNIQUE_UNSORTED
struct NaryEqualityUnorderedNonunique {
    NodeScratchBuffer* scratch;
    const uint32_t* num_nodes;

    NaryEqualityUnorderedNonunique(NodeScratchBuffer& s, const uint32_t& n) noexcept
        : scratch(&s), num_nodes(&n) {}

    bool operator()(NaryNodeKey a, NaryNodeKey b) const;
    bool operator()(const NaryNode* a, const NaryNode* b) const {
        return (*this)(NaryNodeKey{a->metadata.type, a->kids()},
                       NaryNodeKey{b->metadata.type, b->kids()});
    }
    bool operator()(const NaryNode* a, NaryNodeKey b) const {
        return (*this)(NaryNodeKey{a->metadata.type, a->kids()}, b);
    }
};
#endif

using NaryUnorderedSet = NodeSet<NaryNode, NaryHashUnordered, NaryEqualityUnordered, true, Metadata>;

template<size_t Cap, size_t K>
inline std::array<NaryUnorderedSet::Slot, Cap> buildStaticNaryUnorderedTable(
    const std::array<const StaticNaryNode<2>*, K>& nodes) noexcept {
    static_assert((Cap & (Cap - 1)) == 0, "Static table capacity must be a power of 2");
    static_assert(K < Cap - (Cap >> 2), "Static table load factor too high");
    std::array<NaryUnorderedSet::Slot, Cap> table{};
    constexpr size_t mask = Cap - 1;
    for(const StaticNaryNode<2>* node : nodes){
        const size_t h = NaryHashUnordered::hashParts(node->metadata.type, node->args);
        size_t i = h & mask;
        while(table[i].node != nullptr) i = (i + 1) & mask;
        table[i] = NaryUnorderedSet::Slot{&node->metadata, h};
    }
    return table;
}

/// Built once per process (hashes use pointer addresses via hashPtr for zero-dereference hot-path hashing).
/// Every NodePool attaches to this table in O(1) with zero hashing or heap allocation.
inline const auto kStaticNaryUnorderedTable =
    buildStaticNaryUnorderedTable<64>(kStaticNaryUnorderedNodes);

/// Memory management specifically for n-ary nodes, to be included in wider pool
struct NodePoolNaryManager {
    NodeSet<NaryNode, NaryHashOrdered, NaryEqualityOrdered, true> memoised_ordered;
    NaryUnorderedSet memoised_unordered;

    #ifdef SUPPORT_NONUNIQUE_UNSORTED
    NodeSet<NaryNode, NaryHashUnordered, NaryEqualityUnorderedNonunique, true> memoised_unordered_nonunique;
    #endif

    NodePoolNaryManager(NodeScratchBuffer& scratch, const uint32_t& num_nodes)
        : memoised_unordered(
              NaryUnorderedSet::StaticTableView{
                  kStaticNaryUnorderedTable.data(),
                  kStaticNaryUnorderedNodes.size(),
                  kStaticNaryUnorderedTable.size() - 1},
              NaryHashUnordered{},
              NaryEqualityUnordered{scratch, num_nodes})
    #ifdef SUPPORT_NONUNIQUE_UNSORTED
        , memoised_unordered_nonunique(NaryHashUnordered{}, NaryEqualityUnorderedNonunique{scratch, num_nodes})
    #endif
    {}
};

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_NARY_POOL_H
