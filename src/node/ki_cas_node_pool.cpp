#include "ki_cas_boolean_algebra.h"
#include "ki_cas_matrix_algebra.h"
#include "ki_cas_node_binary.h"
#include "ki_cas_node_binary_decision_diagram.h"
#include "ki_cas_node_floats.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_matrix.h"
#include "ki_cas_node_nary.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_rationals.h"
#include "ki_cas_node_stack.h"
#include "ki_cas_node_symbol.h"
#include "ki_cas_node_template.h"
#include "ki_cas_node_unary.h"

#include <mimalloc.h>

#include <algorithm>
#include <cstring>
#include <limits>
#include <new>
#include <vector>

#ifndef NDEBUG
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

const Metadata& importNode(
    const Metadata& node,
    NodePool& dst_pool,
    std::unordered_map<const Metadata*, const Metadata*>& cache) {
    static constexpr uint32_t kStaticMemoisedCount =
        #include "ki_cas_constexpr_memoised_node_codegen_cnt_static_memoised.inc"
    ;
    if(node.index < kStaticMemoisedCount) return node;

    if(auto it = cache.find(&node); it != cache.end()) return *it->second;

    const Metadata* result = nullptr;
    switch(node.type){
        case TypeSymbol: {
            const auto& sym = SymbolNode::downcast(node);
            result = &Symbol::createSymbol(sym.str, dst_pool, sym.id).metadata;
            break;
        }
        case TypeIntNativePos:
            result = &Integer::memoiseIntPositive(NativeIntegerNode::downcast(node).payload, dst_pool).metadata;
            break;
        case TypeIntNativeNeg:
            result = &Integer::memoiseIntNegative(NativeIntegerNode::downcast(node).payload, dst_pool).metadata;
            break;
        case TypeIntBig:
            result = &Integer::memoiseIntNodeWithCopy(BigIntegerNode::downcast(node), dst_pool);
            break;
        case TypeRatNativePos:
            result = &Rational::memoisePositiveRatNodeWithCopyAlreadyReduced(
                NativeRationalNode::downcast(node), dst_pool);
            break;
        case TypeRatNativeNeg:
            result = &Rational::memoiseNegativeRatNodeWithCopyAlreadyReduced(
                NativeRationalNode::downcast(node), dst_pool);
            break;
        case TypeRatBig:
            result = &Rational::memoiseRatNodeWithCopyAlreadyReduced(
                BigRationalNode::downcast(node), dst_pool);
            break;
        case TypeFloat:
            result = &Float::memoiseFloatNodeWithCopy(FloatNode::downcast(node), dst_pool);
            break;
        case TypeBinaryDecisionDiagram: {
            const auto& bdd = BinaryDecisionDiagramNode::downcast(node);
            const Metadata& var = importNode(*bdd.var, dst_pool, cache);
            const Metadata& hi = importNode(*bdd.hi, dst_pool, cache);
            const Metadata& lo = importNode(*bdd.lo, dst_pool, cache);
            result = &logicalOr(
                logicalAnd(var, hi, dst_pool),
                logicalAnd(logicalNot(var, dst_pool), lo, dst_pool),
                dst_pool);
            break;
        }
        case TypeMatrix: {
            const auto& mat = MatrixNode::downcast(node);
            std::vector<const Metadata*> entries;
            entries.reserve(mat.size());
            for(const Metadata* entry : mat.entries())
                entries.push_back(&importNode(*entry, dst_pool, cache));
            result = &createMatrix(mat.rows, mat.cols, entries, dst_pool);
            break;
        }
        default:
            if(isUnary(node.type)){
                const Metadata& child = importNode(UnaryNode::getChild(node), dst_pool, cache);
                const Type type = node.type;
                result = &dst_pool.unary_manager.memoised.getOrCreate(
                    UnaryNodeKey(type, child),
                    [&]() -> const UnaryNode& {
                        void* ptr = dst_pool.mem.allocate(sizeof(UnaryNode), alignof(UnaryNode));
                        const UnaryNode& created = *new (ptr) UnaryNode(dst_pool.claimNodeIndex(), type, child);
                        REGISTER_NODE(dst_pool, created);
                        return created;
                    }).metadata;
            }else if(isBinary(node.type)){
                const Metadata& lhs = importNode(BinaryNode::getLhs(node), dst_pool, cache);
                const Metadata& rhs = importNode(BinaryNode::getRhs(node), dst_pool, cache);
                const Type type = node.type;
                result = &dst_pool.binary_manager.memoised.getOrCreate(
                    BinaryNodeKey(type, lhs, rhs),
                    [&]() -> const BinaryNode& {
                        void* ptr = dst_pool.mem.allocate(sizeof(BinaryNode), alignof(BinaryNode));
                        const BinaryNode& created = *new (ptr) BinaryNode(dst_pool.claimNodeIndex(), type, lhs, rhs);
                        REGISTER_NODE(dst_pool, created);
                        return created;
                    }).metadata;
            }else if(isNaryUnordered(node.type)){
                const auto& nary = NaryNode::downcast(node);
                std::vector<const Metadata*> kids;
                kids.reserve(nary.nargs);
                for(const Metadata* kid : nary.kids())
                    kids.push_back(&importNode(*kid, dst_pool, cache));
                const Type type = node.type;
                std::span<const Metadata* const> kids_span(kids);
                result = &dst_pool.nary_manager.memoised_unordered.getOrCreate(
                    NaryNodeKey{type, kids_span},
                    [&]() -> const NaryNode& {
                        void* ptr = dst_pool.mem.allocate(
                            sizeof(NaryNode) + sizeof(const Metadata*) * kids_span.size(),
                            alignof(NaryNode));
                        const NaryNode& created = *new (ptr) NaryNode(dst_pool.claimNodeIndex(), type, kids_span);
                        REGISTER_NODE(dst_pool, created);
                        return created;
                    }).metadata;
            }else if(isNaryOrdered(node.type)){
                const auto& nary = NaryNode::downcast(node);
                std::vector<const Metadata*> kids;
                kids.reserve(nary.nargs);
                for(const Metadata* kid : nary.kids())
                    kids.push_back(&importNode(*kid, dst_pool, cache));
                const Type type = node.type;
                std::span<const Metadata* const> kids_span(kids);
                result = &dst_pool.nary_manager.memoised_ordered.getOrCreate(
                    NaryNodeKey{type, kids_span},
                    [&]() -> const NaryNode& {
                        void* ptr = dst_pool.mem.allocate(
                            sizeof(NaryNode) + sizeof(const Metadata*) * kids_span.size(),
                            alignof(NaryNode));
                        const NaryNode& created = *new (ptr) NaryNode(dst_pool.claimNodeIndex(), type, kids_span);
                        REGISTER_NODE(dst_pool, created);
                        return created;
                    }).metadata;
            }else{
                ASSERT(false);
                result = &node;
            }
            break;
    }

    cache.emplace(&node, result);
    return *result;
}

const Metadata& importNode(const Metadata& node, NodePool& dst_pool) {
    std::unordered_map<const Metadata*, const Metadata*> cache;
    return importNode(node, dst_pool, cache);
}

}  // namespace Node

}  // namespace KiCAS2
