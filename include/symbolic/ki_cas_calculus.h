#ifndef KI_CAS_CALCULUS_H
#define KI_CAS_CALCULUS_H

#include "ki_cas_node_stack.h"
#include "ki_cas_node_template.h"

#include <initializer_list>
#include <span>
#include <string_view>

namespace KiCAS2 {

namespace Node {

/// Create a symbolic function node `name(args...)` (first child is a SymbolNode for `name`).
const Metadata& createFunction(
    std::string_view name, std::span<const Metadata* const> args, NodeStack& stack, NodePool& pool);

inline const Metadata& createFunction(
    std::string_view name, std::initializer_list<const Metadata*> args, NodeStack& stack, NodePool& pool) {
    return createFunction(name, std::span<const Metadata* const>(args.begin(), args.size()), stack, pool);
}

/// Return true if `expr` syntactically depends on `var`.
bool scalarDependsOn(const Metadata& expr, const Metadata& var);

/// Substitute every occurrence of `target` in `expr` with `replacement`, re-canonicalising the result.
/// DAG-memoised in O(|V|), re-entrant, and thread-safe.
const Metadata& scalarReplace(
    const Metadata& expr, const Metadata& target, const Metadata& replacement,
    NodeStack& stack, NodePool& pool);

/// Symbolic differentiation `∂(expr)/∂(wrt)`.
const Metadata& scalarDerive(const Metadata& expr, const Metadata& wrt, NodeStack& stack, NodePool& pool);

/// Symbolic indefinite integration `∫ expr d(wrt)` (omits constant of integration `+ C`).
const Metadata& scalarIntegrate(const Metadata& expr, const Metadata& wrt, NodeStack& stack, NodePool& pool);

/// Symbolic definite integration `∫_{lower}^{upper} expr d(wrt)`.
const Metadata& scalarDefiniteIntegral(
    const Metadata& expr, const Metadata& wrt, const Metadata& lower, const Metadata& upper,
    NodeStack& stack, NodePool& pool);

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_CALCULUS_H
