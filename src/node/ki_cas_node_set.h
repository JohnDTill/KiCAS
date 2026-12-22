#ifndef KI_CAS_NODE_SET_H
#define KI_CAS_NODE_SET_H

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <type_traits>
#include <utility>

#if defined(_MSC_VER) && (defined(_M_X64) || defined(_M_ARM64))
#include <intrin.h>
#endif

namespace KiCAS2 {

namespace Node {

/// SplitMix64 finalizer for fast, high-quality avalanching hashes.
inline constexpr size_t hashU64(uint64_t x) noexcept {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return static_cast<size_t>(x);
}

/// Fast non-linear (wyhash-style 128-bit folded multiply) pointer mixer.
/// Destroys fixed-stride linear correlations under commutative addition in single-multiply latency.
inline size_t hashPtr(const void* p) noexcept {
    const uint64_t x = reinterpret_cast<uintptr_t>(p);
#if defined(__SIZEOF_INT128__)
    const __uint128_t prod = static_cast<__uint128_t>(x ^ 0x9e3779b97f4a7c15ULL)
                           * static_cast<__uint128_t>((x >> 3) ^ 0xbf58476d1ce4e5b9ULL);
    return static_cast<size_t>(static_cast<uint64_t>(prod) ^ static_cast<uint64_t>(prod >> 64));
#elif defined(_MSC_VER) && defined(_M_X64)
    uint64_t hi;
    const uint64_t lo = _umul128(x ^ 0x9e3779b97f4a7c15ULL, (x >> 3) ^ 0xbf58476d1ce4e5b9ULL, &hi);
    return static_cast<size_t>(lo ^ hi);
#elif defined(_MSC_VER) && defined(_M_ARM64)
    const uint64_t a = x ^ 0x9e3779b97f4a7c15ULL;
    const uint64_t b = (x >> 3) ^ 0xbf58476d1ce4e5b9ULL;
    return static_cast<size_t>((a * b) ^ __umulh(a, b));
#else
    return hashU64(x);
#endif
}

namespace detail {
void* nodeSetCalloc(size_t count, size_t elem_size);
void nodeSetFree(void* ptr, size_t bytes) noexcept;
}  // namespace detail

/// Append-only open-addressed hash set for canonical node pointers.
/// Supports single-hash, single-probe getOrCreate on both hits and misses.
/// When CacheHash is false, each slot stores only a pointer (half the cache footprint)
/// and re-hashes on grow; set CacheHash = true for variable-length nodes with expensive
/// hashing or equality (BigInteger, BigRational, Nary).
template<class NodeT, class Hash, class Equal, bool CacheHash = false, class SlotNodeT = NodeT>
class NodeSet {
public:
    struct CachedSlot {
        const SlotNodeT* node = nullptr;
        size_t hash = 0;
    };
    using Slot = std::conditional_t<CacheHash, CachedSlot, const SlotNodeT*>;
    static_assert(std::is_trivially_copyable_v<Slot>);

    /// Read-only view of a pre-built (e.g. constexpr) open-addressed slot table.
    /// Attached to a NodeSet with zero hashing or allocation; copied to the heap on first insert.
    struct StaticTableView {
        const Slot* slots = nullptr;
        size_t count = 0;
        size_t mask = 0;
    };

private:
    static const SlotNodeT* slotNode(const Slot& s) noexcept {
        if constexpr (CacheHash) return s.node;
        else return s;
    }

    static const NodeT* slotToNode(const SlotNodeT* p) noexcept {
        if constexpr (std::is_same_v<SlotNodeT, NodeT>) return p;
        else return p ? &NodeT::downcast(*p) : nullptr;
    }

    static const SlotNodeT* nodeToSlot(const NodeT& n) noexcept {
        if constexpr (std::is_same_v<SlotNodeT, NodeT>) return &n;
        else return &n.metadata;
    }

    Slot* slots = nullptr;
    size_t count = 0;
    size_t mask = 0;
    size_t max_load = 0;
    bool owns_slots = false;
    Hash hasher;
    Equal equal;

    void grow() {
        const size_t old_cap = slots ? (mask + 1) : 0;
        size_t new_cap = old_cap ? old_cap : 16;
        if(count >= new_cap - (new_cap >> 2)) new_cap *= 2;
        const size_t new_mask = new_cap - 1;
        Slot* const next = static_cast<Slot*>(detail::nodeSetCalloc(new_cap, sizeof(Slot)));
        if(!owns_slots && old_cap != 0 && new_cap == old_cap){
            std::memcpy(next, slots, old_cap * sizeof(Slot));
        }else{
            for(size_t k = 0; k < old_cap; ++k){
                const Slot& s = slots[k];
                const SlotNodeT* const raw = slotNode(s);
                if(!raw) continue;
                size_t h;
                if constexpr (CacheHash) h = s.hash;
                else h = hasher(slotToNode(raw));
                size_t i = h & new_mask;
                while(slotNode(next[i])) i = (i + 1) & new_mask;
                next[i] = s;
            }
        }
        if(owns_slots && slots) detail::nodeSetFree(slots, old_cap * sizeof(Slot));
        slots = next;
        mask = new_mask;
        max_load = new_cap - (new_cap >> 2);
        owns_slots = true;
    }

public:
    NodeSet() = default;
    NodeSet(Hash h, Equal e) : hasher(std::move(h)), equal(std::move(e)) {}
    explicit NodeSet(StaticTableView initial, Hash h = {}, Equal e = {}) noexcept
        : slots(const_cast<Slot*>(initial.slots)),
          count(initial.count),
          mask(initial.mask),
          max_load(initial.count),
          owns_slots(false),
          hasher(std::move(h)),
          equal(std::move(e)) {}
    NodeSet(const NodeSet&) = delete;
    NodeSet& operator=(const NodeSet&) = delete;

    ~NodeSet() noexcept {
        if(owns_slots && slots) detail::nodeSetFree(slots, (mask + 1) * sizeof(Slot));
    }

    template<class Key, class Factory>
    std::pair<const NodeT&, bool> tryEmplace(const Key& key, Factory&& create) {
        const size_t h = hasher(key);
        size_t i = 0;
        if(max_load != 0) [[likely]] {
            const Slot* const data = slots;
            i = h & mask;
            while(const SlotNodeT* const raw = slotNode(data[i])){
                if constexpr (CacheHash) {
                    if(data[i].hash == h){
                        const NodeT* const existing = slotToNode(raw);
                        if(equal(existing, key))
                            return {*existing, false};
                    }
                } else {
                    const NodeT* const existing = slotToNode(raw);
                    if(equal(existing, key))
                        return {*existing, false};
                }
                i = (i + 1) & mask;
            }
        }

        const NodeT& created = create();
        if(count >= max_load) [[unlikely]] {
            grow();
            const Slot* const data = slots;
            i = h & mask;
            while(slotNode(data[i])) i = (i + 1) & mask;
        }
        const SlotNodeT* const created_slot = nodeToSlot(created);
        if constexpr (CacheHash) {
            slots[i] = CachedSlot{created_slot, h};
        } else {
            slots[i] = created_slot;
        }
        ++count;
        return {created, true};
    }

    template<class Key, class Factory>
    const NodeT& getOrCreate(const Key& key, Factory&& create) {
        return tryEmplace(key, std::forward<Factory>(create)).first;
    }

    const NodeT& emplace(const NodeT& node) {
        return tryEmplace(&node, [&]() -> const NodeT& { return node; }).first;
    }

    void clear() noexcept {
        if(owns_slots && slots){
            std::memset(slots, 0, (mask + 1) * sizeof(Slot));
            count = 0;
        }
    }
};

}  // namespace Node

}  // namespace KiCAS2

#endif  // KI_CAS_NODE_SET_H
