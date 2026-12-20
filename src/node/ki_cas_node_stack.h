#ifndef KI_CAS_NODE_STACK_H
#define KI_CAS_NODE_STACK_H

#include "ki_cas_test_hooks.h"

#include <span>
#include <stddef.h>
#include <vector>

namespace KiCAS2 {

namespace Node {

struct Metadata;

/// Reusable contiguous buffer for passing and mutating n-ary operator argument lists
/// without per-call heap allocations.
struct NodeStack {
    std::vector<const Metadata*> data;

    /// RAII frame guard representing a contiguous slice at the top of a NodeStack.
    /// Automatically restores the stack size on scope exit (eliminating manual pops
    /// and a separate frame-offset vector).
    class Frame {
        NodeStack& stack;
        size_t start;

    public:
        explicit Frame(NodeStack& stack) noexcept
            : stack(stack), start(stack.data.size()) {}

        ~Frame() noexcept {
            ASSERT(stack.data.size() >= start);
            stack.data.resize(start);
        }

        Frame(const Frame&) = delete;
        Frame& operator=(const Frame&) = delete;

        void push(const Metadata& node) {
            stack.data.push_back(&node);
        }

        void push(std::span<const Metadata* const> nodes) {
            stack.data.insert(stack.data.end(), nodes.begin(), nodes.end());
        }

        size_t size() const noexcept {
            return stack.data.size() - start;
        }

        bool empty() const noexcept {
            return stack.data.size() == start;
        }

        std::span<const Metadata*> span() noexcept {
            return {stack.data.data() + start, stack.data.size() - start};
        }

        std::span<const Metadata* const> span() const noexcept {
            return {stack.data.data() + start, stack.data.size() - start};
        }

        void shrinkTo(size_t new_size) NOEXCEPT_IN_RELEASE {
            ASSERT(start + new_size <= stack.data.size());
            stack.data.resize(start + new_size);
        }

        void remove(const Metadata& val) noexcept {
            size_t write = start;
            const size_t end = stack.data.size();
            for(size_t read = start; read < end; ++read){
                if(stack.data[read] != &val)
                    stack.data[write++] = stack.data[read];
            }
            stack.data.resize(write);
        }
    };

    Frame frame() noexcept { return Frame(*this); }
};

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_STACK_H
