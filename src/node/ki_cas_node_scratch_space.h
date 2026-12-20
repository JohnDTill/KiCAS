#ifndef KI_CAS_NODE_SCRATCH_SPACE_H
#define KI_CAS_NODE_SCRATCH_SPACE_H

#include <cstdint>

namespace KiCAS2 {

namespace Node {

/// A space to write on for each node.
struct NodeScratchSpace {
    bool is_visited;  // Intentionally uninitialised, algorithms must account for this

#ifdef SUPPORT_NONUNIQUE_UNSORTED
    uint16_t count;  // Intentionally uninitialised, algorithms must account for this
#endif
};

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_SCRATCH_SPACE_H
