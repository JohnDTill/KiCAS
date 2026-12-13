#ifndef KI_CAS_NODE_BINARY_H
#define KI_CAS_NODE_BINARY_H

#include "ki_cas_node_template.h"
#include "ki_cas_test_hooks.h"

#include <type_traits>

namespace KiCAS2 {

namespace Node {

/// A node with 2 children
struct BinaryNode {
    Metadata metadata;
    const Metadata* lhs;
    const Metadata* rhs;

    private: constexpr BinaryNode(Metadata metadata, const Metadata& lhs, const Metadata& rhs) noexcept
        : metadata(metadata), lhs(&lhs), rhs(&rhs) {}

    public: template<Type type> static constexpr BinaryNode constexprConstruct(
            uint32_t node_index, const Metadata& lhs, const Metadata& rhs) noexcept {
        DEBUG_ONLY( static_assert(isBinary(type)); )
        return BinaryNode(Metadata(node_index, type), lhs, rhs);
    }

    BinaryNode(uint32_t node_index, Type type, const Metadata& lhs, const Metadata& rhs) NOEXCEPT_IN_RELEASE
        : metadata(Metadata(node_index, type)), lhs(&lhs), rhs(&rhs) {
        ASSERT(isBinary(type));
    }

    constexpr operator Metadata&() noexcept { return metadata; }

    constexpr operator const Metadata&() const noexcept { return metadata; }

    static BinaryNode& downcast(Metadata& metadata) NOEXCEPT_IN_RELEASE {
        ASSERT(isBinary(metadata.type));
        return reinterpret_cast<BinaryNode&>(metadata);
    }

    static const BinaryNode& downcast(const Metadata& metadata) NOEXCEPT_IN_RELEASE {
        ASSERT(isBinary(metadata.type));
        return reinterpret_cast<const BinaryNode&>(metadata);
    }

    static const Metadata& getLhs(const Metadata& metadata) NOEXCEPT_IN_RELEASE {
        return *downcast(metadata).lhs;
    }

    static const Metadata& getRhs(const Metadata& metadata) NOEXCEPT_IN_RELEASE {
        return *downcast(metadata).rhs;
    }
};
static_assert(std::is_standard_layout_v<BinaryNode>);

/// Class for interacting with binary nodes
class Binary {
private:

public:
    template<Type type>
    static const BinaryNode& createBinary(const Metadata& lhs, const Metadata& rhs, NodePool& pool);

    template<Type type>
    static const BinaryNode& memoiseBinary(const Metadata& lhs, const Metadata& rhs, NodePool& pool);

    template<Type type>
    static const BinaryNode& memoiseBinaryNodeFromSamePoolNoCopy(const BinaryNode& node, NodePool& pool);
};

}

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_BINARY_H
