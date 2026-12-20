#ifndef KI_CAS_NODE_INTEGERS_POOL_H
#define KI_CAS_NODE_INTEGERS_POOL_H

#include "ki_cas_node_integers.h"
#include "ki_cas_node_set.h"
#include "ki_cas_test_hooks.h"

#include <cinttypes>
#include <cstdlib>
#include <gmp.h>
#include <vector>

namespace KiCAS2 {

namespace Node {

struct NativeIntKey {
    uint64_t payload;
    Type type;
};

struct NativeIntHash {
    size_t operator()(const NativeIntegerNode* a) const noexcept {
        return hashU64(a->payload ^ (static_cast<uint64_t>(a->metadata.type) << 48));
    }

    size_t operator()(NativeIntKey a) const noexcept {
        return hashU64(a.payload ^ (static_cast<uint64_t>(a.type) << 48));
    }
};

struct NativeIntEquality {
    bool operator()(const NativeIntegerNode* a, const NativeIntegerNode* b) const noexcept {
        return a->payload == b->payload && a->metadata.type == b->metadata.type;
    }

    bool operator()(const NativeIntegerNode* a, NativeIntKey b) const noexcept {
        return a->payload == b.payload && a->metadata.type == b.type;
    }
};

struct mpzHash {
    size_t operator()(const __mpz_struct* a) const NOEXCEPT_IN_RELEASE {
        const int num_limbs = std::abs(a->_mp_size);
        ASSERT(num_limbs * sizeof(mp_limb_t) > sizeof(uint64_t));
        return hashU64(
            static_cast<uint64_t>(a->_mp_d[0]) ^
            (static_cast<uint64_t>(a->_mp_d[num_limbs - 1]) * 0x9e3779b97f4a7c15ULL) ^
            static_cast<uint64_t>(a->_mp_size));
    }
    size_t operator()(const BigIntegerNode* a) const NOEXCEPT_IN_RELEASE {
        return (*this)(&a->payload);
    }
};

struct mpzEquality {
    bool operator()(const __mpz_struct* a, const __mpz_struct* b) const NOEXCEPT_IN_RELEASE {
        ASSERT(std::abs(a->_mp_size) * sizeof(mp_limb_t) > sizeof(uint64_t));
        ASSERT(std::abs(b->_mp_size) * sizeof(mp_limb_t) > sizeof(uint64_t));
        return mpz_cmp(a, b) == 0;
    }
    bool operator()(const BigIntegerNode* a, const BigIntegerNode* b) const NOEXCEPT_IN_RELEASE {
        return (*this)(&a->payload, &b->payload);
    }
    bool operator()(const BigIntegerNode* a, const __mpz_struct* b) const NOEXCEPT_IN_RELEASE {
        return (*this)(&a->payload, b);
    }
};

/// Memory management specifically for integers, to be included in wider pool
struct NodePoolIntManager {
    std::vector<__mpz_struct*> to_free;  // Big numbers which have been dynamically allocated
    NodeSet<NativeIntegerNode, NativeIntHash, NativeIntEquality> memoised_native;
    NodeSet<BigIntegerNode, mpzHash, mpzEquality, true> memoised_big;

    NodePoolIntManager() = default;
    NodePoolIntManager(const NodePoolIntManager&) = delete;
    NodePoolIntManager& operator=(const NodePoolIntManager&) = delete;
    ~NodePoolIntManager() noexcept;  // Free the big numbers
};

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_INTEGERS_POOL_H
