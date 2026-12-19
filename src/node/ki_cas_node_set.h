#ifndef KI_CAS_NODE_SET_H
#define KI_CAS_NODE_SET_H

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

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

/// Append-only open-addressed hash set for canonical node pointers.
/// Supports single-hash, single-probe getOrCreate on both hits and misses.
template<class NodeT, class Hash, class Equal>
class NodeSet {
    struct Slot {
        const NodeT* node = nullptr;
        size_t hash = 0;
    };

    std::vector<Slot> slots;
    size_t count = 0;
    Hash hasher;
    Equal equal;

    void grow() {
        const size_t new_cap = slots.empty() ? 16 : slots.size() * 2;
        const size_t new_mask = new_cap - 1;
        std::vector<Slot> next(new_cap);
        for(const Slot& s : slots){
            if(!s.node) continue;
            size_t i = s.hash & new_mask;
            while(next[i].node) i = (i + 1) & new_mask;
            next[i] = s;
        }
        slots.swap(next);
    }

public:
    NodeSet() = default;
    NodeSet(Hash h, Equal e) : hasher(std::move(h)), equal(std::move(e)) {}

    template<class Key, class Factory>
    std::pair<const NodeT&, bool> tryEmplace(const Key& key, Factory&& create) {
        const size_t h = hasher(key);
        size_t i = 0;
        if(!slots.empty()){
            const size_t mask = slots.size() - 1;
            i = h & mask;
            while(slots[i].node){
                if(slots[i].hash == h && equal(slots[i].node, key))
                    return {*slots[i].node, false};
                i = (i + 1) & mask;
            }
        }

        const NodeT& created = create();
        if((count + 1) * 4 >= slots.size() * 3){
            grow();
            const size_t mask = slots.size() - 1;
            i = h & mask;
            while(slots[i].node) i = (i + 1) & mask;
        }
        slots[i] = Slot{&created, h};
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
        std::fill(slots.begin(), slots.end(), Slot{});
        count = 0;
    }
};

}  // namespace Node

}  // namespace KiCAS2

#endif  // KI_CAS_NODE_SET_H
