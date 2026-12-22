#ifndef KI_CAS_TRIGONOMETRY_H
#define KI_CAS_TRIGONOMETRY_H

#include "ki_cas_node_stack.h"
#include "ki_cas_node_template.h"

namespace KiCAS2 {

namespace Node {

/// Forward trigonometric functions (canonicalised to `TypeCos` with phase in [0, π)).
const Metadata& scalarCos(const Metadata& arg, NodeStack& stack, NodePool& pool);
const Metadata& scalarSin(const Metadata& arg, NodeStack& stack, NodePool& pool);
const Metadata& scalarTan(const Metadata& arg, NodeStack& stack, NodePool& pool);
const Metadata& scalarSec(const Metadata& arg, NodeStack& stack, NodePool& pool);
const Metadata& scalarCsc(const Metadata& arg, NodeStack& stack, NodePool& pool);
const Metadata& scalarCot(const Metadata& arg, NodeStack& stack, NodePool& pool);

/// Inverse trigonometric functions (`TypeArccos` and `TypeArctan` primitives + wrappers).
const Metadata& scalarArccos(const Metadata& arg, NodeStack& stack, NodePool& pool);
const Metadata& scalarArcsin(const Metadata& arg, NodeStack& stack, NodePool& pool);
const Metadata& scalarArctan(const Metadata& arg, NodeStack& stack, NodePool& pool);
const Metadata& scalarArccot(const Metadata& arg, NodeStack& stack, NodePool& pool);
const Metadata& scalarArcsec(const Metadata& arg, NodeStack& stack, NodePool& pool);
const Metadata& scalarArccsc(const Metadata& arg, NodeStack& stack, NodePool& pool);

/// Cosine power reduction: `cos(arg)^n` for positive integer `n >= 2`.
const Metadata& scalarCosPowerReduction(
    const Metadata& cos_arg, uint64_t n, NodeStack& stack, NodePool& pool);

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_TRIGONOMETRY_H
