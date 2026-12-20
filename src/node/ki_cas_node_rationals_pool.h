#ifndef KI_CAS_NODE_RATIONALS_POOL_H
#define KI_CAS_NODE_RATIONALS_POOL_H

#include "ki_cas_node_rationals.h"
#include "ki_cas_node_set.h"
#include "ki_cas_test_hooks.h"

#include <cstdlib>

namespace KiCAS2 {

namespace Node {

struct NativeRatKey {
    NativeRational payload;
    Type type;
};

struct NativeRatHash {
    static size_t hashParts(uint64_t num, uint64_t den, Type type) noexcept {
        return hashU64(num ^ (den * 0x9e3779b97f4a7c15ULL) ^ (static_cast<uint64_t>(type) << 48));
    }

    size_t operator()(const NativeRationalNode* a) const noexcept {
        return hashParts(a->payload.num, a->payload.den, a->metadata.type);
    }

    size_t operator()(NativeRatKey a) const noexcept {
        return hashParts(a.payload.num, a.payload.den, a.type);
    }
};

struct NativeRatEquality {
    bool operator()(const NativeRationalNode* a, const NativeRationalNode* b) const noexcept {
        return a->payload.num == b->payload.num && a->payload.den == b->payload.den
            && a->metadata.type == b->metadata.type;
    }

    bool operator()(const NativeRationalNode* a, NativeRatKey b) const noexcept {
        return a->payload.num == b.payload.num && a->payload.den == b.payload.den
            && a->metadata.type == b.type;
    }
};

struct mpqHash {
    size_t operator()(const __mpq_struct* a) const NOEXCEPT_IN_RELEASE {
        const int num_limbs = std::abs(a->_mp_num._mp_size);
        const int den_limbs = a->_mp_den._mp_size;
        ASSERT(num_limbs * sizeof(mp_limb_t) > sizeof(uint64_t) ||
               den_limbs * sizeof(mp_limb_t) > sizeof(uint64_t));
        ASSERT(num_limbs >= 1 && den_limbs >= 1);
        const uint64_t h_num = static_cast<uint64_t>(a->_mp_num._mp_d[0]) ^
            (static_cast<uint64_t>(a->_mp_num._mp_d[num_limbs - 1]) * 0x9e3779b97f4a7c15ULL) ^
            static_cast<uint64_t>(a->_mp_num._mp_size);
        const uint64_t h_den = static_cast<uint64_t>(a->_mp_den._mp_d[0]) ^
            (static_cast<uint64_t>(a->_mp_den._mp_d[den_limbs - 1]) * 0x9e3779b97f4a7c15ULL) ^
            static_cast<uint64_t>(den_limbs);
        return hashU64(h_num ^ (h_den << 12));
    }
    size_t operator()(const BigRationalNode* a) const NOEXCEPT_IN_RELEASE {
        return (*this)(&a->payload);
    }
};

struct mpqEquality {
    bool operator()(const __mpq_struct* a, const __mpq_struct* b) const NOEXCEPT_IN_RELEASE {
        return mpq_equal(a, b);
    }
    bool operator()(const BigRationalNode* a, const BigRationalNode* b) const NOEXCEPT_IN_RELEASE {
        return (*this)(&a->payload, &b->payload);
    }
    bool operator()(const BigRationalNode* a, const __mpq_struct* b) const NOEXCEPT_IN_RELEASE {
        return (*this)(&a->payload, b);
    }
};

/// Memory management specifically for rationals, to be included in wider pool
struct NodePoolRationalManager {
    NodeSet<NativeRationalNode, NativeRatHash, NativeRatEquality> memoised_native;
    NodeSet<BigRationalNode, mpqHash, mpqEquality, true> memoised_big;
};

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_RATIONALS_POOL_H
