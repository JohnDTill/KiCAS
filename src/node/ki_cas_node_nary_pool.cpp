#include "ki_cas_node_nary_pool.h"

#include "ki_cas_node_scratch_space.h"

#include <cassert>
#include <limits>

namespace KiCAS2 {

namespace Node {

#ifndef NDEBUG
bool areArgsUnique(
    std::span<const Metadata* const> kids,
    NodeScratchBuffer& scratch) noexcept {
    for(auto kid : kids) scratch[kid->index].is_visited = false;

    for(auto kid : kids){
        bool& is_visited = scratch[kid->index].is_visited;
        if(is_visited) return false;
        is_visited = true;
    }

    return true;
}
#endif

namespace {

/// Exact multiset equality for 3 mismatched elements where `a0 != b0`.
inline bool equalMultiset3(
    const Metadata* a0, const Metadata* a1, const Metadata* a2,
    const Metadata* b0, const Metadata* b1, const Metadata* b2) noexcept {
    if(a0 == b1) return (a1 == b0 && a2 == b2) || (a1 == b2 && a2 == b0);
    if(a0 == b2) return (a1 == b0 && a2 == b1) || (a1 == b1 && a2 == b0);
    return false;
}

}  // namespace

bool NaryEqualityUnordered::operator()(
    NaryNodeKey a, NaryNodeKey b) const {
    const size_t n = a.kids.size();
    if(a.type != b.type || n != b.kids.size()) return false;
    if(n == 2)
        return (a.kids[0] == b.kids[0] && a.kids[1] == b.kids[1])
            || (a.kids[0] == b.kids[1] && a.kids[1] == b.kids[0]);

    auto& s = *scratch;
    #ifndef NDEBUG
    s.ensureCapacity(*num_nodes);
    ASSERT(areArgsUnique(a.kids, s));
    ASSERT(areArgsUnique(b.kids, s));
    #endif

    // Fast contiguous L1 prefix scan: avoids `kid->index` chasing and scratch writes on order-matching hits.
    size_t diff = 0;
    while(diff < n && a.kids[diff] == b.kids[diff]) ++diff;
    const size_t rem = n - diff;
    if(rem == 0) return true;
    if(rem == 1) return false;
    if(rem == 2) return a.kids[diff] == b.kids[diff + 1] && a.kids[diff + 1] == b.kids[diff];
    if(rem == 3)
        return equalMultiset3(
            a.kids[diff], a.kids[diff + 1], a.kids[diff + 2],
            b.kids[diff], b.kids[diff + 1], b.kids[diff + 2]);

    s.ensureCapacity(*num_nodes);
    const auto a_rem = a.kids.subspan(diff);
    const auto b_rem = b.kids.subspan(diff);
    for(auto kid : a_rem) s[kid->index].is_visited = true;
    for(auto kid : b_rem) s[kid->index].is_visited = false;
    for(auto kid : a_rem) if(s[kid->index].is_visited) return false;
    return true;
}

#ifdef SUPPORT_NONUNIQUE_UNSORTED
bool NaryEqualityUnorderedNonunique::operator()(
    NaryNodeKey a, NaryNodeKey b) const {
    const size_t n = a.kids.size();
    if(a.type != b.type || n != b.kids.size()) return false;
    if(n == 2)
        return (a.kids[0] == b.kids[0] && a.kids[1] == b.kids[1])
            || (a.kids[0] == b.kids[1] && a.kids[1] == b.kids[0]);

    // No overflow concerns because we'll never have that many child nodes
    assert(n < std::numeric_limits<uint16_t>::max());

    size_t diff = 0;
    while(diff < n && a.kids[diff] == b.kids[diff]) ++diff;
    const size_t rem = n - diff;
    if(rem == 0) return true;
    if(rem == 1) return false;
    if(rem == 2) return a.kids[diff] == b.kids[diff + 1] && a.kids[diff + 1] == b.kids[diff];
    if(rem == 3)
        return equalMultiset3(
            a.kids[diff], a.kids[diff + 1], a.kids[diff + 2],
            b.kids[diff], b.kids[diff + 1], b.kids[diff + 2]);

    auto& s = *scratch;
    s.ensureCapacity(*num_nodes);
    const auto a_rem = a.kids.subspan(diff);
    const auto b_rem = b.kids.subspan(diff);
    for(auto kid : a_rem) s[kid->index].count = 0;
    for(auto kid : a_rem) s[kid->index].count++;
    for(auto kid : b_rem) s[kid->index].count--;
    for(auto kid : a_rem) if(s[kid->index].count != 0) return false;
    return true;
}

// EVENTUALLY: I am struggling to figure out the new paradigm
// You want things to be as general as possible, e.g. removing duplicates can operate on a span
// However, flattening needs some capacity to grow (to make existing items adjacent)

/// Modify a list inplace to remove duplicates.
/// This invalidates `args`, with the return value assuming its lifetime.
std::span<const Metadata*> removeDuplicatesInPlace(
    std::span<const Metadata*> args, NodeScratchBuffer& scratch) noexcept {

    for(const Metadata* const node : args) scratch[node->index].is_visited = false;

    size_t num_removed = 0;
    for(size_t i = args.size(); i-->0;){
        const Metadata* const node = args[i];
        if(scratch[node->index].is_visited){
            num_removed++;
        }else{
            scratch[node->index].is_visited = true;
            args[i - num_removed] = node;
        }
    }

    return std::span(args.data(), args.size() - num_removed);
}

// EVENTUALLY: this list grows! This isn't just a span
// void Ctx::flatten(Op op, StackIndex frame_start) alloc_except {
//     for(StackIndex i = frameEndIndex(); i-->frame_start;){
//         NodeIndex child = stack[i];
//         if(getOp(child) != op) continue;
//         const auto child_args_begin = store.cbegin() + child + naryFirstChildOffset;
//         const auto child_args_end = child_args_begin + getNumChildren(child);
//         stack.erase(stack.begin() + i);
//         stack.insert(stack.begin() + i, child_args_begin, child_args_end);
//     }
// }

// void Ctx::flattenCommutative(Op op, StackIndex frame_start) alloc_except {
//     assert(isCommutative(op));
//     assert(frame_start <= stack.size());

//     for(StackIndex i = frameEndIndex(); i-->frame_start;){
//         NodeIndex child = stack[i];
//         if(getOp(child) != op) continue;
//         const auto child_args_begin = store.cbegin() + child + naryFirstChildOffset;
//         const auto child_args_end = child_args_begin + getNumChildren(child);
//         assert(getNumChildren(child) > 0);
//         stack[i] = *child_args_begin;  // Replace the flattened node with the first child
//         stack.insert(stack.end(), child_args_begin+1, child_args_end);  // Append subsequent children
//     }
// }

// template<size_t initial_val, void(ExactNumber::*op)(const ExactNumber&)>
// NodeIndex Ctx::numberFold(StackIndex frame_start) alloc_except {
//     ExactNumber product = initial_val;

//     for(StackIndex i = frameEndIndex(); i-->frame_start;){
//         NodeIndex n = stack[i];
//         if(!isNumber(getOp(n))) continue;

//         ExactNumber rhs;
//         setExactNumber(rhs, n);
//         removeArg(i);
//         (product.*op)(rhs);

//         // DO THIS: examining the op, populating the number, and doing the multiplication
//         // has us switching 3x more than we need to!
//     }

//     return memoiseExactNum(product);
// }

// NodeIndex Ctx::foldMulNumbers(StackIndex frame_start) alloc_except {
//     return numberFold<1, &ExactNumber::operator*=>(frame_start);
// }

// NodeIndex Ctx::foldAddNumbers(StackIndex frame_start) alloc_except {
//     return numberFold<0, &ExactNumber::operator+=>(frame_start);
// }

#endif

}  // namespace Node

}  // namespace KiCAS2
