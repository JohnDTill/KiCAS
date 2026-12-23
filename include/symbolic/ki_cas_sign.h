#ifndef KI_CAS_SIGN_H
#define KI_CAS_SIGN_H

#include "ki_cas_node_stack.h"
#include "ki_cas_node_template.h"

namespace KiCAS2 {

namespace Node {

/// Signum function `sgn(x)` (primitive `TypeSgn`) and absolute value `|x| = x * sgn(x)`.
const Metadata& scalarSgn(const Metadata& arg, NodeStack& stack, NodePool& pool);
const Metadata& scalarAbs(const Metadata& arg, NodeStack& stack, NodePool& pool);

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_SIGN_H
