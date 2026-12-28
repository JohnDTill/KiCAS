#ifndef KI_CAS_NODE_STACK_H
#define KI_CAS_NODE_STACK_H

#include "ki_cas_node_template.h"
#include "ki_cas_test_hooks.h"

#include <cassert>
#include <cstdint>
#include <cstring>
#include <span>
#include <stddef.h>

namespace KiCAS2 {

namespace Node {

struct Metadata;

/// Cause of a recorded NaN / domain-singularity condition.
enum class NanReason : uint8_t {
    DivisionByZero,
    ZeroToNonPositivePower,
    ModuloByZero,
    NonPositiveLogarithm,
    DerivativeAtDiscontinuity,
    SingularMatrix,
};

struct NanConditionEntry {
    const Metadata* condition;
    NanReason reason;
};

/// Reusable contiguous buffer for passing and mutating n-ary operator argument lists,
/// plus a zero-allocation-on-common-path side buffer for NaN / domain conditions.
/// Uses an uninitialised inline 64-pointer buffer for common expressions and spills to mimalloc.
struct NodeStack {
private:
    static constexpr size_t kInlineCap = 64;
    static constexpr size_t kInlineNanCap = 8;
    const Metadata** ptr = inline_buf;
    size_t sz = 0;
    size_t cap = kInlineCap;
    RationalPolicy rational_policy = RationalPolicy::ArbitraryPrecision;
    const Metadata* inline_buf[kInlineCap];

    NanConditionEntry* nan_ptr = inline_nan_buf;
    size_t nan_sz = 0;
    size_t nan_cap = kInlineNanCap;
    NanConditionEntry inline_nan_buf[kInlineNanCap];

    void grow(size_t min_cap);
    void freeHeap() noexcept;
    void growNan(size_t min_cap);
    void freeNanHeap() noexcept;

public:
    // User-provided empty constructor avoids zero-initialising inline buffers on `NodeStack{}`.
    NodeStack() noexcept {}
    NodeStack(const NodeStack&) = delete;
    NodeStack& operator=(const NodeStack&) = delete;

    ~NodeStack() noexcept {
        if(ptr != inline_buf) [[unlikely]] freeHeap();
        if(nan_ptr != inline_nan_buf) [[unlikely]] freeNanHeap();
    }

    const Metadata** data() noexcept { return ptr; }
    const Metadata* const* data() const noexcept { return ptr; }
    size_t size() const noexcept { return sz; }

    RationalPolicy rationalPolicy() const noexcept { return rational_policy; }
    void setRationalPolicy(RationalPolicy policy) noexcept { rational_policy = policy; }

    class ScopedRationalPolicy {
        NodeStack& stack;
        RationalPolicy prev;
    public:
        ScopedRationalPolicy(NodeStack& stack, RationalPolicy policy) noexcept
            : stack(stack), prev(stack.rational_policy) {
            stack.rational_policy = policy;
        }
        ~ScopedRationalPolicy() noexcept { stack.rational_policy = prev; }
        ScopedRationalPolicy(const ScopedRationalPolicy&) = delete;
        ScopedRationalPolicy& operator=(const ScopedRationalPolicy&) = delete;
    };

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

    /// Record a non-FALSE NaN condition with its cause (O(1) dedup against inline entries).
    void pushNanCondition(const Metadata& condition, NanReason reason) {
        const size_t check = (nan_sz < kInlineNanCap) ? nan_sz : kInlineNanCap;
        for(size_t i = 0; i < check; ++i){
            if(nan_ptr[i].condition == &condition && nan_ptr[i].reason == reason) return;
        }
        if(nan_sz == nan_cap) [[unlikely]] growNan(nan_sz + 1);
        nan_ptr[nan_sz++] = {&condition, reason};
    }

    bool hasNanConditions() const noexcept { return nan_sz != 0; }

    std::span<const NanConditionEntry> nanConditions() const noexcept {
        return {nan_ptr, nan_sz};
    }

    void clearNanConditions() noexcept { nan_sz = 0; }

    size_t nanCheckpoint() const noexcept { return nan_sz; }

    void rollbackNanConditions(size_t checkpoint) noexcept {
        assert(checkpoint <= nan_sz);
        nan_sz = checkpoint;
    }

    /// RAII checkpoint that discards speculative NaN conditions on scope exit unless committed.
    class NanScope {
        NodeStack& stack;
        size_t mark;
        bool committed = false;

    public:
        explicit NanScope(NodeStack& stack) noexcept
            : stack(stack), mark(stack.nan_sz) {}

        ~NanScope() noexcept {
            if(!committed) stack.nan_sz = mark;
        }

        NanScope(const NanScope&) = delete;
        NanScope& operator=(const NanScope&) = delete;

        void commit() noexcept { committed = true; }
    };

    NanScope nanScope() noexcept { return NanScope(*this); }
};

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_STACK_H
