#ifndef KI_CAS_NODE_STACK_H
#define KI_CAS_NODE_STACK_H

#include "ki_cas_test_hooks.h"

#include <span>
#include <stddef.h>
#include <vector>

namespace KiCAS2 {

namespace Node {

struct Metadata;

struct NodeStack {
    std::vector<const Metadata*> data;
    std::vector<size_t> frames;

    void createFrame() {
        frames.push_back(data.size());
    }

    void popFrame() NOEXCEPT_IN_RELEASE {
        ASSERT(!frames.empty());
        data.resize(frames.back());
        frames.pop_back();
    }

    std::span<const Metadata* const> lastFrame() const NOEXCEPT_IN_RELEASE {
        ASSERT(!frames.empty());
        return std::span<const Metadata* const>(data.data() + frames.back(), data.size() - frames.back());
    }

    void removeFromLastFrame(const Metadata& val) NOEXCEPT_IN_RELEASE {
        ASSERT(!frames.empty());

        size_t num_removed = 0;
        const size_t frame_end = data.size();
        for(size_t i = frames.back(); i < frame_end; i++){
            if(data[i] == &val){
                num_removed++;
            }else if(num_removed != 0){
                data[i-num_removed] = data[i];
            }
        }

        data.resize(frame_end - num_removed);
    }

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
};

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_STACK_H
