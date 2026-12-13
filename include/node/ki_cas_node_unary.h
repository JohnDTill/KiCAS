#ifndef KI_CAS_NODE_UNARY_H
#define KI_CAS_NODE_UNARY_H

#include "ki_cas_node_template.h"
#include "ki_cas_test_hooks.h"

#include <type_traits>

namespace KiCAS2 {

namespace Node {

/// A node with 1 child
struct UnaryNode {
    Metadata metadata;
    const Metadata* child;

    private: constexpr UnaryNode(Metadata metadata, const Metadata& child) noexcept
        : metadata(metadata), child(&child) {}

    public: template<Type type> static constexpr UnaryNode constexprConstruct(
            uint32_t node_index, const Metadata& child) noexcept {
        DEBUG_ONLY( static_assert(isUnary(type)); )
        return UnaryNode(Metadata(node_index, type), child);
    }

    UnaryNode(uint32_t node_index, Type type, const Metadata& child) NOEXCEPT_IN_RELEASE
        : metadata(Metadata(node_index, type)), child(&child) {
        ASSERT(isUnary(type));
    }

    constexpr operator Metadata&() noexcept { return metadata; }

    constexpr operator const Metadata&() const noexcept { return metadata; }

    static UnaryNode& downcast(Metadata& metadata) NOEXCEPT_IN_RELEASE {
        ASSERT(isUnary(metadata.type));
        return reinterpret_cast<UnaryNode&>(metadata);
    }

    static const UnaryNode& downcast(const Metadata& metadata) NOEXCEPT_IN_RELEASE {
        ASSERT(isUnary(metadata.type));
        return reinterpret_cast<const UnaryNode&>(metadata);
    }

    static const Metadata& getChild(const Metadata& metadata) NOEXCEPT_IN_RELEASE {
        return *downcast(metadata).child;
    }
};
static_assert(std::is_standard_layout_v<UnaryNode>);

/// Class for interacting with unary nodes
class Unary {
private:

public:
    template<Type type>
    static const UnaryNode& createUnary(const Metadata& child, NodePool& pool);

    template<Type type>
    static const UnaryNode& memoiseUnary(const Metadata& child, NodePool& pool);

    template<Type type>
    static const UnaryNode& memoiseUnaryNodeFromSamePoolNoCopy(const UnaryNode& node, NodePool& pool);
};

}

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_UNARY_H
