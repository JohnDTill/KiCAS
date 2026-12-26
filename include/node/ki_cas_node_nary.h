#ifndef KI_CAS_NODE_NARY_H
#define KI_CAS_NODE_NARY_H

#include "ki_cas_node_template.h"
#include "ki_cas_test_hooks.h"
#include <span>
#include <unordered_map>

namespace KiCAS2 {

namespace Node {

/// A node with arbitrarily many children
struct NaryNode {
    Metadata metadata;
    size_t nargs;
#if defined(_MSC_VER)
#pragma warning(push)
#pragma warning(disable : 4200)
    const Metadata* args[];
#pragma warning(pop)
#elif defined(__GNUC__) || defined(__clang__)
    __extension__ const Metadata* args[];
#else
    const Metadata* args[];
#endif

private:
    friend class Nary;
    friend const Metadata& importNode(
        const Metadata& node,
        NodePool& dst_pool,
        std::unordered_map<const Metadata*, const Metadata*>& cache);

    /// Must be created in memory where the args space is owned.
    NaryNode(uint32_t node_index, Type type, std::span<const Metadata* const> kids) NOEXCEPT_IN_RELEASE;

public:
    /// Cannot create NaryNode on stack given trailing memory ownership
    NaryNode(const NaryNode&) = delete;

    constexpr operator Metadata&() noexcept { return metadata; }

    constexpr operator const Metadata&() const noexcept { return metadata; }

    static NaryNode& downcast(Metadata& metadata) NOEXCEPT_IN_RELEASE {
        ASSERT(isNary(metadata.type));
        return reinterpret_cast<NaryNode&>(metadata);
    }

    static const NaryNode& downcast(const Metadata& metadata) NOEXCEPT_IN_RELEASE {
        ASSERT(isNary(metadata.type));
        return reinterpret_cast<const NaryNode&>(metadata);
    }

    /// Get a span object with all children
    std::span<const Metadata* const> kids() const noexcept {
        return std::span(args, nargs);
    }

    /// Get the first child
    const Metadata& front() const NOEXCEPT_IN_RELEASE {
        ASSERT(nargs >= 1);
        return *args[0];
    }

    /// Get a span object with all children except the first child
    std::span<const Metadata* const> kidsFrom2nd() const NOEXCEPT_IN_RELEASE {
        ASSERT(nargs >= 1);
        return std::span(args + 1, nargs - 1);
    }

    /// Get the second child
    const Metadata& second() const NOEXCEPT_IN_RELEASE {
        ASSERT(nargs >= 2);
        return *args[1];
    }

    /// Get a span object with all children except the first and second children
    std::span<const Metadata* const> kidsFrom3rd() const NOEXCEPT_IN_RELEASE {
        ASSERT(nargs >= 2);
        return std::span(args + 2, nargs - 2);
    }
};
static_assert(std::is_standard_layout_v<NaryNode>);

/// Standard-layout compile-time NaryNode with fixed arity `N`.
/// Layout-compatible with NaryNode so `&node.metadata` can be downcast to `const NaryNode&`.
template<size_t N>
struct StaticNaryNode {
    Metadata metadata;
    size_t nargs;
    const Metadata* args[N];

    template<Type type, class... Args>
    static constexpr StaticNaryNode constexprConstruct(uint32_t node_index, const Args&... kids) noexcept {
        static_assert(sizeof...(Args) == N);
        DEBUG_ONLY( static_assert(isNary(type)); )
        return StaticNaryNode{Metadata(node_index, type), N, {&kids...}};
    }

    constexpr operator const Metadata&() const noexcept { return metadata; }
};
static_assert(std::is_standard_layout_v<StaticNaryNode<2>>);
static_assert(offsetof(StaticNaryNode<2>, metadata) == offsetof(NaryNode, metadata));
static_assert(offsetof(StaticNaryNode<2>, nargs) == offsetof(NaryNode, nargs));
static_assert(offsetof(StaticNaryNode<2>, args) == sizeof(NaryNode));

/// Class for interacting with n-ary nodes
class Nary {
public:
    template<Type type>
    static const NaryNode& createNary(std::span<const Metadata* const> kids, NodePool& pool);

    template<Type type>
    static const NaryNode& memoiseNaryOrdered(std::span<const Metadata* const> kids, NodePool& pool);

    template<Type type>
    static const NaryNode& memoiseNaryUnordered(std::span<const Metadata* const> kids, NodePool& pool);

    template<Type type>
    static const NaryNode& memoiseNaryNodeFromSamePoolNoCopyOrdered(const NaryNode& node, NodePool& pool);

    template<Type type>
    static const NaryNode& memoiseNaryNodeFromSamePoolNoCopyUnordered(const NaryNode& node, NodePool& pool);

    #ifdef SUPPORT_NONUNIQUE_UNSORTED
    template<Type type>
    static const NaryNode& memoiseNaryUnorderedNonunique(std::span<const Metadata* const> kids, NodePool& pool);

    template<Type type>
    static const NaryNode& memoiseNaryNodeFromSamePoolNoCopyUnorderedNonunique(const NaryNode& node, NodePool& pool);
    #endif
};

}

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_NARY_H
