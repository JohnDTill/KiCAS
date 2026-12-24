#include "ki_cas_node_pool.h"
#include "ki_cas_node_stack.h"

#include <mimalloc.h>

#include <algorithm>
#include <cstring>
#include <limits>
#include <new>

#ifndef NDEBUG
#include "ki_cas_node_integers.h"
#include "ki_cas_node_rationals.h"
#include "ki_cas_node_template.h"
#include "ki_cas_static_compound_nodes.h"
#include <array>
#include <cassert>
#endif

namespace KiCAS2 {

namespace Node {

namespace detail {

void* nodeSetCalloc(size_t count, size_t elem_size) {
    void* p = mi_calloc(count, elem_size);
    if(!p) [[unlikely]] throw std::bad_alloc();
    return p;
}

void nodeSetFree(void* ptr, size_t bytes) noexcept {
    mi_free_size(ptr, bytes);
}

}  // namespace detail

void* MonotonicArena::allocateSlow(size_t bytes, size_t alignment) {
    constexpr size_t kBlockAlign = alignof(std::max_align_t);
    const size_t alloc_align = std::max(alignment, kBlockAlign);
    const size_t header_size = (sizeof(Block) + alloc_align - 1) & ~(alloc_align - 1);

    size_t payload_cap = std::max(bytes, next_block_size);
    payload_cap = (payload_cap + kBlockAlign - 1) & ~(kBlockAlign - 1);
    const size_t total_bytes = header_size + payload_cap;

    void* raw = mi_malloc_aligned(total_bytes, alloc_align);
    if(!raw) [[unlikely]] throw std::bad_alloc();
    auto* block = static_cast<Block*>(raw);
    block->prev = head;
    block->total_bytes = total_bytes;
    block->alloc_align = alloc_align;
    head = block;

    if(next_block_size <= (std::numeric_limits<size_t>::max() / 2))
        next_block_size *= 2;

    const uintptr_t base = reinterpret_cast<uintptr_t>(raw);
    const uintptr_t start = base + header_size;
    cur = start + bytes;
    end = base + total_bytes;
    return reinterpret_cast<void*>(start);
}

void MonotonicArena::freeBlocks() noexcept {
    Block* b = head;
    while(b){
        Block* prev = b->prev;
        mi_free_size_aligned(b, b->total_bytes, b->alloc_align);
        b = prev;
    }
    head = nullptr;
    cur = 0;
    end = 0;
}

void NodeScratchBuffer::grow(uint32_t min_cap) {
    size_t new_cap = cap ? static_cast<size_t>(cap) * 2 : 4096;
    while(new_cap < min_cap) new_cap *= 2;
    if(new_cap > std::numeric_limits<uint32_t>::max()) [[unlikely]]
        new_cap = std::numeric_limits<uint32_t>::max();
    void* raw = mi_realloc(ptr, new_cap * sizeof(NodeScratchSpace));
    if(!raw) [[unlikely]] throw std::bad_alloc();
    ptr = static_cast<NodeScratchSpace*>(raw);
    cap = static_cast<uint32_t>(new_cap);
}

NodeScratchBuffer::~NodeScratchBuffer() noexcept {
    if(ptr) mi_free_size(ptr, static_cast<size_t>(cap) * sizeof(NodeScratchSpace));
}

void NodeStack::grow(size_t min_cap) {
    size_t new_cap = cap * 2;
    while(new_cap < min_cap) new_cap *= 2;
    const size_t new_bytes = new_cap * sizeof(const Metadata*);
    void* raw;
    if(ptr == inline_buf){
        raw = mi_malloc(new_bytes);
        if(!raw) [[unlikely]] throw std::bad_alloc();
        if(sz != 0) std::memcpy(raw, inline_buf, sz * sizeof(const Metadata*));
    }else{
        raw = mi_realloc(ptr, new_bytes);
        if(!raw) [[unlikely]] throw std::bad_alloc();
    }
    ptr = static_cast<const Metadata**>(raw);
    cap = new_cap;
}

void NodeStack::freeHeap() noexcept {
    mi_free_size(ptr, cap * sizeof(const Metadata*));
}

void NodeStack::growNan(size_t min_cap) {
    size_t new_cap = nan_cap * 2;
    while(new_cap < min_cap) new_cap *= 2;
    const size_t new_bytes = new_cap * sizeof(NanConditionEntry);
    void* raw;
    if(nan_ptr == inline_nan_buf){
        raw = mi_malloc(new_bytes);
        if(!raw) [[unlikely]] throw std::bad_alloc();
        if(nan_sz != 0) std::memcpy(raw, inline_nan_buf, nan_sz * sizeof(NanConditionEntry));
    }else{
        raw = mi_realloc(nan_ptr, new_bytes);
        if(!raw) [[unlikely]] throw std::bad_alloc();
    }
    nan_ptr = static_cast<NanConditionEntry*>(raw);
    nan_cap = new_cap;
}

void NodeStack::freeNanHeap() noexcept {
    mi_free_size(nan_ptr, nan_cap * sizeof(NanConditionEntry));
}

NodePool::NodePool(size_t initial_buffer_size) NOEXCEPT_IN_RELEASE
    : mem(initial_buffer_size), nary_manager(scratch_space, num_nodes) {
    #ifndef NDEBUG
    static constexpr std::array<
        const Metadata*,
        #include "ki_cas_constexpr_memoised_node_codegen_cnt_static_memoised.inc"
    > statically_memoised_nodes = {
        #include "ki_cas_constexpr_memoised_node_codegen_static_memoised_nodes.inc"
    };

    index_to_node.insert(
        index_to_node.begin(),
        statically_memoised_nodes.cbegin(),
        statically_memoised_nodes.cend());
    #endif
}

#ifndef NDEBUG
void NodePool::registerNode(const Metadata& node) {
    assert(node.index == index_to_node.size());
    index_to_node.push_back(&node);
}

const Metadata& NodePool::getNode(size_t index) noexcept {
    return *index_to_node[index];
}

bool NodePool::containsNode(const Metadata& node) noexcept {
    return (node.index < index_to_node.size()) && (&getNode(node.index) == &node);
}
#endif

}  // namespace Node

}  // namespace KiCAS2
