#ifndef KI_CAS_NODE_FLOAT_H
#define KI_CAS_NODE_FLOAT_H

#include "ki_cas_node_template.h"
#include "ki_cas_test_hooks.h"

#include "ki_cas_native_float.h"

namespace KiCAS2 {

namespace Node {

/// A node representing a floating point value
struct FloatNode {
    Metadata metadata;
    FloatingPoint payload;

    constexpr FloatNode(uint32_t node_index, FloatingPoint payload) noexcept
        : metadata(Metadata(node_index, TypeFloat)), payload(payload) {}

    constexpr operator Metadata&() noexcept { return metadata; }

    constexpr operator const Metadata&() const noexcept { return metadata; }

    constexpr operator FloatingPoint() const noexcept { return payload; }

    static FloatNode& downcast(Metadata& metadata) NOEXCEPT_IN_RELEASE {
        ASSERT(metadata.type == TypeFloat);
        return reinterpret_cast<FloatNode&>(metadata);
    }

    static const FloatNode& downcast(const Metadata& metadata) NOEXCEPT_IN_RELEASE {
        ASSERT(metadata.type == TypeFloat);
        return reinterpret_cast<const FloatNode&>(metadata);
    }
};
static_assert(std::is_standard_layout_v<FloatNode>);

/// Class for interacting with floats
class Float {
public:
    static const FloatNode& createFloat(FloatingPoint val, NodePool& pool);
    static const Metadata& memoiseFloat(FloatingPoint val, NodePool& pool);
    static const Metadata& memoiseFloatNodeWithCopy(const FloatNode& node, NodePool& pool);
    static const Metadata& memoiseFloatNodeFromSamePoolWithOwnership(const FloatNode& node, NodePool& pool);
};

}

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_FLOAT_H
