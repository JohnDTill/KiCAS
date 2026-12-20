#ifndef KI_CAS_NODE_BDD_H
#define KI_CAS_NODE_BDD_H

#include "ki_cas_node_template.h"
#include "ki_cas_test_hooks.h"

namespace KiCAS2 {

namespace Node {

/// A Reduced Ordered Binary Decision Diagram (ROBDD) decision node:
/// represents `if (var) then hi else lo` (ITE(var, hi, lo)).
///
/// Invariants:
/// - `var` is a Boolean atom (neither `TypeBddIte` nor `TRUE`/`FALSE`).
/// - `hi != lo` (reduced: redundant tests are eliminated).
/// - `!(hi == &TRUE && lo == &FALSE)` (positive atoms are represented directly as `var`).
/// - Ordered: any non-terminal child has a strictly larger top-variable `index` than `var->index`.
struct BddNode {
    Metadata metadata;
    const Metadata* var;
    const Metadata* hi;
    const Metadata* lo;

private:
    static bool isTerminal(const Metadata& n) noexcept {
        return n.type == TypeLiteralFalse || n.type == TypeLiteralTrue;
    }

    static uint32_t topVarIndex(const Metadata& n) noexcept {
        return n.type == TypeBddIte ? downcast(n).var->index : n.index;
    }

public:
    constexpr BddNode(uint32_t node_index, const Metadata& var, const Metadata& hi, const Metadata& lo) NOEXCEPT_IN_RELEASE
        : metadata(Metadata(node_index, TypeBddIte)), var(&var), hi(&hi), lo(&lo) {
        ASSERT(var.type != TypeBddIte && !isTerminal(var));
        ASSERT(&hi != &lo);
        ASSERT(!(&hi == &TRUE && &lo == &FALSE));
        ASSERT(isTerminal(hi) || topVarIndex(hi) > var.index);
        ASSERT(isTerminal(lo) || topVarIndex(lo) > var.index);
    }

    constexpr operator Metadata&() noexcept { return metadata; }
    constexpr operator const Metadata&() const noexcept { return metadata; }

    static BddNode& downcast(Metadata& metadata) NOEXCEPT_IN_RELEASE {
        ASSERT(metadata.type == TypeBddIte);
        return reinterpret_cast<BddNode&>(metadata);
    }

    static const BddNode& downcast(const Metadata& metadata) NOEXCEPT_IN_RELEASE {
        ASSERT(metadata.type == TypeBddIte);
        return reinterpret_cast<const BddNode&>(metadata);
    }
};
static_assert(std::is_standard_layout_v<BddNode>);

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_BDD_H
