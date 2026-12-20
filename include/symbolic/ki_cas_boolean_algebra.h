#ifndef KI_CAS_BOOLEAN_ALGEBRA_H
#define KI_CAS_BOOLEAN_ALGEBRA_H

#include "ki_cas_node_stack.h"
#include "ki_cas_node_template.h"

namespace KiCAS2 {

namespace Node {

/// Canonical ROBDD Boolean operations.
/// Every Boolean expression is represented canonically as `FALSE`, `TRUE`,
/// a bare atom (e.g. a symbol or predicate node), or a `BddNode` (`TypeBddIte`).
/// Two logically equivalent formulas always produce the exact same node pointer.

const Metadata& logicalNot(const Metadata& arg, NodePool& pool);
const Metadata& logicalAnd(const Metadata& lhs, const Metadata& rhs, NodePool& pool);
const Metadata& logicalOr(const Metadata& lhs, const Metadata& rhs, NodePool& pool);
const Metadata& logicalXor(const Metadata& lhs, const Metadata& rhs, NodePool& pool);
const Metadata& logicalImplies(const Metadata& lhs, const Metadata& rhs, NodePool& pool);

/// N-ary folds consuming the top frame of `stack`.
const Metadata& logicalAnd(NodeStack& stack, NodePool& pool);
const Metadata& logicalOr(NodeStack& stack, NodePool& pool);

/// Cofactor / restrict `expr` by substituting `var = value` (true or false).
const Metadata& logicalRestrict(const Metadata& expr, const Metadata& var, bool value, NodePool& pool);

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_BOOLEAN_ALGEBRA_H
