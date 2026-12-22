#ifndef KI_CAS_NODE_SCRATCH_SPACE_H
#define KI_CAS_NODE_SCRATCH_SPACE_H

#include "ki_cas_test_hooks.h"

#include <cstddef>
#include <cstdint>

namespace KiCAS2 {

namespace Node {

/// A space to write on for each node.
struct NodeScratchSpace {
    bool is_visited;  // Intentionally uninitialised, algorithms must account for this

#ifdef SUPPORT_NONUNIQUE_UNSORTED
    uint16_t count;  // Intentionally uninitialised, algorithms must account for this
#endif

    uint32_t link;  // Intentionally uninitialised, algorithms must account for this
};

/// Uninitialised, power-of-2 mimalloc-backed buffer indexed by `Metadata::index`.
/// Preserves `[0 .. old_cap)` across growth without zero-initialising newly grown capacity.
class NodeScratchBuffer {
    NodeScratchSpace* ptr = nullptr;
    uint32_t cap = 0;

    void grow(uint32_t min_cap);

public:
    NodeScratchBuffer() noexcept = default;
    NodeScratchBuffer(const NodeScratchBuffer&) = delete;
    NodeScratchBuffer& operator=(const NodeScratchBuffer&) = delete;
    ~NodeScratchBuffer() noexcept;

    void ensureCapacity(uint32_t required) {
        if(required > cap) [[unlikely]] grow(required);
    }

    NodeScratchSpace& operator[](size_t index) NOEXCEPT_IN_RELEASE {
        ASSERT(index < cap);
        return ptr[index];
    }

    const NodeScratchSpace& operator[](size_t index) const NOEXCEPT_IN_RELEASE {
        ASSERT(index < cap);
        return ptr[index];
    }
};

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_SCRATCH_SPACE_H
