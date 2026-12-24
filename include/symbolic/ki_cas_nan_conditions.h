#ifndef KI_CAS_NAN_CONDITIONS_H
#define KI_CAS_NAN_CONDITIONS_H

#include "ki_cas_node_stack.h"
#include "ki_cas_node_template.h"

namespace KiCAS2 {

namespace Node {

struct NodePool;

/// Canonical boolean predicate `node = 0` (statically folds constants, exponentials, products, powers).
const Metadata& predIsZero(const Metadata& node, NodeStack& stack, NodePool& pool);

/// Canonical boolean predicate `node ≤ 0` (statically folds constants, exponentials, even/odd powers).
const Metadata& predIsNonPositive(const Metadata& node, NodeStack& stack, NodePool& pool);

/// Derived boolean predicates built on top of `predIsZero` and `predIsNonPositive`.
const Metadata& predIsNonZero(const Metadata& node, NodeStack& stack, NodePool& pool);
const Metadata& predIsPositive(const Metadata& node, NodeStack& stack, NodePool& pool);
const Metadata& predIsNegative(const Metadata& node, NodeStack& stack, NodePool& pool);

/// Canonical boolean predicate `det(mat) = 0` (non-invertibility of a square matrix).
const Metadata& predMatrixSingular(const Metadata& mat, NodeStack& stack, NodePool& pool);

/// Record a NaN condition and its cause on `stack` (no-op when `cond == FALSE`).
inline void registerNanCondition(const Metadata& cond, NanReason reason, NodeStack& stack) {
    if(&cond != &FALSE)
        stack.pushNanCondition(cond, reason);
}

/// Disjoin all recorded NaN conditions on `stack` into a single canonical ROBDD and clear the buffer.
/// Returns `FALSE` if no NaN conditions were recorded, or `TRUE` if definitely NaN.
const Metadata& finaliseNanConditions(NodeStack& stack, NodePool& pool);

/// Non-destructive version of `finaliseNanConditions` (leaves `stack.nanConditions()` intact).
const Metadata& peekNanConditions(NodeStack& stack, NodePool& pool);

/// Disjoin only the recorded NaN conditions matching `reason` (non-destructive).
const Metadata& nanConditionsForReason(NanReason reason, NodeStack& stack, NodePool& pool);

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NAN_CONDITIONS_H
