#ifndef KI_CAS_STATIC_COMPOUND_NODES_H
#define KI_CAS_STATIC_COMPOUND_NODES_H

#include "ki_cas_node_binary.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_nary.h"
#include "ki_cas_node_rationals.h"

#include <array>

namespace KiCAS2 {

namespace Node {

#include "ki_cas_constexpr_memoised_node_codegen_static_binary_decl.inc"
#include "ki_cas_constexpr_memoised_node_codegen_static_nary_decl.inc"

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_STATIC_COMPOUND_NODES_H
