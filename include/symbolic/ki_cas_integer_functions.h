#ifndef KI_CAS_INTEGER_FUNCTIONS_H
#define KI_CAS_INTEGER_FUNCTIONS_H

#include "ki_cas_node_stack.h"
#include "ki_cas_node_template.h"

namespace KiCAS2 {

namespace Node {

struct NodePool;

/// Miscellaneous integer & rounding functions: factorial `n!`, binomial `(n|k)`, `ceil`, `floor`, `mod`.
const Metadata& scalarFactorial(const Metadata& arg, NodePool& pool);
const Metadata& scalarBinomial(const Metadata& n, const Metadata& k, NodePool& pool);
const Metadata& scalarCeil(const Metadata& arg, NodePool& pool);
const Metadata& scalarFloor(const Metadata& arg, NodePool& pool);
const Metadata& scalarMod(const Metadata& lhs, const Metadata& rhs, NodePool& pool);
const Metadata& scalarMod(const Metadata& lhs, const Metadata& rhs, NodeStack& stack, NodePool& pool);

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_INTEGER_FUNCTIONS_H
