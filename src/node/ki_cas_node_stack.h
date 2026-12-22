#ifndef KI_CAS_NODE_STACK_H
#define KI_CAS_NODE_STACK_H

#include "ki_cas_test_hooks.h"

#include <cassert>
#include <cstring>
#include <span>
#include <stddef.h>

namespace KiCAS2 {

namespace Node {

struct Metadata;

/// Reusable contiguous buffer for passing and mutating n-ary operator argument lists.
/// Uses an uninitialised inline 64-pointer buffer for common expressions and spills to mimalloc.
struct NodeStack {
private:
    static constexpr size_t kInlineCap = 64;
    const Metadata** ptr = inline_buf;
    size_t sz = 0;
    size_t cap = kInlineCap;
    const Metadata* inline_buf[kInlineCap];

    void grow(size_t min_cap);
    void freeHeap() noexcept;

public:
    // User-provided empty constructor avoids zero-initialising `inline_buf` on `NodeStack{}`.
    NodeStack() noexcept {}
    NodeStack(const NodeStack&) = delete;
    NodeStack& operator=(const NodeStack&) = delete;

    ~NodeStack() noexcept {
        if(ptr != inline_buf) [[unlikely]] freeHeap();
    }

    const Metadata** data() noexcept { return ptr; }
    const Metadata* const* data() const noexcept { return ptr; }
    size_t size() const noexcept { return sz; }

    void reserve(size_t min_cap) {
        if(min_cap > cap) [[unlikely]] grow(min_cap);
    }

    /// RAII frame guard representing a contiguous slice at the top of a NodeStack.
    /// Automatically restores the stack size on scope exit with a single branchless store.
    class Frame {
        NodeStack& stack;
        size_t start;

    public:
        explicit Frame(NodeStack& stack) noexcept
            : stack(stack), start(stack.sz) {}

        ~Frame() noexcept {
            assert(stack.sz >= start);
            stack.sz = start;
        }

        Frame(const Frame&) = delete;
        Frame& operator=(const Frame&) = delete;

        void push(const Metadata& node) {
            if(stack.sz == stack.cap) [[unlikely]] stack.grow(stack.sz + 1);
            stack.ptr[stack.sz++] = &node;
        }

        void push(std::span<const Metadata* const> nodes) {
            const size_t n = nodes.size();
            if(n == 0) return;
            const Metadata* const* src = nodes.data();
            if(stack.sz + n > stack.cap) [[unlikely]] {
                const bool aliases = (src >= stack.ptr && src < stack.ptr + stack.sz);
                const size_t offset = aliases ? static_cast<size_t>(src - stack.ptr) : 0;
                stack.grow(stack.sz + n);
                if(aliases) src = stack.ptr + offset;
            }
            std::memcpy(stack.ptr + stack.sz, src, n * sizeof(const Metadata*));
            stack.sz += n;
        }

        const Metadata*& operator[](size_t i) NOEXCEPT_IN_RELEASE {
            ASSERT(start + i < stack.sz);
            return stack.ptr[start + i];
        }

        const Metadata* const& operator[](size_t i) const NOEXCEPT_IN_RELEASE {
            ASSERT(start + i < stack.sz);
            return stack.ptr[start + i];
        }

        size_t size() const noexcept {
            return stack.sz - start;
        }

        bool empty() const noexcept {
            return stack.sz == start;
        }

        std::span<const Metadata*> span() noexcept {
            return {stack.ptr + start, stack.sz - start};
        }

        std::span<const Metadata* const> span() const noexcept {
            return {stack.ptr + start, stack.sz - start};
        }

        void shrinkTo(size_t new_size) NOEXCEPT_IN_RELEASE {
            ASSERT(start + new_size <= stack.sz);
            stack.sz = start + new_size;
        }

        void remove(const Metadata& val) noexcept {
            size_t write = start;
            const size_t end = stack.sz;
            for(size_t read = start; read < end; ++read){
                if(stack.ptr[read] != &val)
                    stack.ptr[write++] = stack.ptr[read];
            }
            stack.sz = write;
        }
    };

    Frame frame() noexcept { return Frame(*this); }
};

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_STACK_H
