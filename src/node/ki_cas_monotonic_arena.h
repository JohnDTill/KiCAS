#ifndef KI_CAS_MONOTONIC_ARENA_H
#define KI_CAS_MONOTONIC_ARENA_H

#include "ki_cas_test_hooks.h"

#include <cstddef>
#include <cstdint>
#include <new>

namespace KiCAS2 {

namespace Node {

/// Fast, inline bump-pointer arena allocator for expression nodes.
/// Avoids virtual/cross-DLL calls on the hot allocation path.
class MonotonicArena {
    struct Block {
        Block* prev;
        size_t alloc_align;
    };

    uintptr_t cur = 0;
    uintptr_t end = 0;
    Block* head = nullptr;
    size_t next_block_size;

    void* allocateSlow(size_t bytes, size_t alignment);

public:
    explicit MonotonicArena(size_t initial_buffer_size = 64 * 1024) noexcept
        : next_block_size(initial_buffer_size < 256 ? 256 : initial_buffer_size) {}

    MonotonicArena(const MonotonicArena&) = delete;
    MonotonicArena& operator=(const MonotonicArena&) = delete;

    ~MonotonicArena() noexcept {
        Block* b = head;
        while(b){
            Block* prev = b->prev;
            const size_t align = b->alloc_align;
            ::operator delete(b, std::align_val_t{align});
            b = prev;
        }
    }

    void* allocate(size_t bytes, size_t alignment = alignof(std::max_align_t)) {
        ASSERT(alignment != 0 && (alignment & (alignment - 1)) == 0);
        if(alignment > alignof(std::max_align_t)) [[unlikely]]
            return allocateSlow(bytes, alignment);

        const size_t req = bytes ? bytes : 1;
        const uintptr_t mask = alignment - 1;
        const uintptr_t aligned = (cur + mask) & ~mask;
        if(end - aligned < req) [[unlikely]]
            return allocateSlow(req, alignment);

        cur = aligned + req;
        return reinterpret_cast<void*>(aligned);
    }
};

}  // namespace Node

}  // namespace KiCAS2

#endif  // KI_CAS_MONOTONIC_ARENA_H
