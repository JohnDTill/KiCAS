#ifndef KI_CAS_NODE_SYMBOL_H
#define KI_CAS_NODE_SYMBOL_H

#include "ki_cas_node_template.h"
#include "ki_cas_test_hooks.h"

#include <string_view>

namespace KiCAS2 {

namespace Node {

/// A node representing a symbol
struct SymbolNode {
    Metadata metadata;
    const std::string_view str;
    size_t id;

    constexpr SymbolNode(uint32_t node_index, const std::string_view& str, size_t id=0) noexcept
        : metadata(Metadata(node_index, TypeSymbol)), str(str), id(id) {}

    constexpr operator Metadata&() noexcept { return metadata; }

    constexpr operator const Metadata&() const noexcept { return metadata; }

    static SymbolNode& downcast(Metadata& metadata) NOEXCEPT_IN_RELEASE {
        ASSERT(metadata.type == TypeSymbol);
        return reinterpret_cast<SymbolNode&>(metadata);
    }

    static const SymbolNode& downcast(const Metadata& metadata) NOEXCEPT_IN_RELEASE {
        ASSERT(metadata.type == TypeSymbol);
        return reinterpret_cast<const SymbolNode&>(metadata);
    }
};
static_assert(std::is_standard_layout_v<SymbolNode>);

/// Class for interacting with symbols
class Symbol {
public:
    static const SymbolNode& createSymbol(const std::string_view& str, NodePool& pool, size_t id=0);
};

}

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_SYMBOL_H
