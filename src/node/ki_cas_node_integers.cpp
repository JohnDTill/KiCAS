#include "ki_cas_node_integers.h"

#include "ki_cas_big_num_wrapper.h"
#include "ki_cas_node_pool.h"

#include <algorithm>
#include <bit>

namespace KiCAS2 {

namespace Node {

template<bool is_positive>
const NativeIntegerNode& Integer::createIntNoMemoise(uint64_t val, NodePool& pool) {
    // Do not bypass static memoisation range
    ASSERT(!(is_positive ? isStaticallyMemoisedPos(val) : isStaticallyMemoisedNeg(val)));

    void* ptr = pool.mem.allocate(sizeof(NativeIntegerNode), alignof(NativeIntegerNode));
    const Type type = is_positive ? TypeIntNativePos : TypeIntNativeNeg;
    const NativeIntegerNode& node = *new (ptr) NativeIntegerNode(pool.claimNodeIndex(), val, type);
    REGISTER_NODE(pool, node);

    return node;
}
template const NativeIntegerNode& Integer::createIntNoMemoise<false>(uint64_t val, NodePool& pool);
template const NativeIntegerNode& Integer::createIntNoMemoise<true>(uint64_t val, NodePool& pool);

template<bool make_copy, bool owns_lifetime>
const BigIntegerNode& Integer::createInt(const __mpz_struct& val, NodePool& pool) {
    static_assert(owns_lifetime || !make_copy);  // Copy w/out tracking is invalid

    __mpz_struct stored;
    if constexpr (make_copy){
        mpz_init_set(&stored, &val);
    }else{
        stored = val;
    }

    void* ptr = pool.mem.allocate(sizeof(BigIntegerNode), alignof(BigIntegerNode));
    BigIntegerNode& node = *new (ptr) BigIntegerNode(pool.claimNodeIndex(), stored);
    REGISTER_NODE(pool, node);

    if constexpr (owns_lifetime) pool.int_manager.to_free.push_back(&node.payload);

    return node;
}
template const BigIntegerNode& Integer::createInt<false,false>(const __mpz_struct& val, NodePool& pool);
template const BigIntegerNode& Integer::createInt<false,true>(const __mpz_struct& val, NodePool& pool);
template const BigIntegerNode& Integer::createInt<true,true>(const __mpz_struct& val, NodePool& pool);

template<bool is_positive>
const NativeIntegerNode& Integer::memoiseIntDynamic(uint64_t val, NodePool& pool) {
    ASSERT(!isStaticallyMemoised<is_positive>(val));

    constexpr Type type = is_positive ? TypeIntNativePos : TypeIntNativeNeg;
    return pool.int_manager.memoised_native.getOrCreate(
        NativeIntKey{val, type},
        [&]() -> const NativeIntegerNode& { return createIntNoMemoise<is_positive>(val, pool); });
}
template const NativeIntegerNode& Integer::memoiseIntDynamic<false>(uint64_t val, NodePool& pool);
template const NativeIntegerNode& Integer::memoiseIntDynamic<true>(uint64_t val, NodePool& pool);

template<bool make_copy, bool owns_lifetime>
const Metadata& Integer::memoiseInt(const __mpz_struct& val, NodePool& pool) {
    static_assert(owns_lifetime || !make_copy);  // Copy w/out tracking is invalid

    constexpr int WORDS_PER_64BITS = sizeof(uint64_t)/sizeof(mp_limb_t);
    const bool is_native_range =
        (val._mp_size <= WORDS_PER_64BITS && val._mp_size >= -WORDS_PER_64BITS);
    if(is_native_range) [[unlikely]] {
        const bool is_positive = (val._mp_size >= 0);

        const uint64_t v = mpz_get_u64(val);

        if constexpr (!make_copy && owns_lifetime){
            // Free value since we are the owner
            __mpz_struct tmp = val;
            mpz_clear(&tmp);
        }

        return is_positive ? memoiseInt<true>(v, pool) : memoiseInt<false>(v, pool);
    }

    return memoiseIntNoReduce<make_copy, owns_lifetime>(val, pool);
}
template const Metadata& Integer::memoiseInt<false,true>(const __mpz_struct& val, NodePool& pool);
template const Metadata& Integer::memoiseInt<true,true>(const __mpz_struct& val, NodePool& pool);
template const Metadata& Integer::memoiseInt<false,false>(const __mpz_struct& val, NodePool& pool);

template<bool make_copy, bool owns_lifetime>
const Metadata& Integer::memoiseIntNoReduce(const __mpz_struct& val, NodePool& pool) {
    static_assert(owns_lifetime || !make_copy);  // Copy w/out tracking is invalid

    constexpr int WORDS_PER_64BITS = sizeof(uint64_t)/sizeof(mp_limb_t);
    ASSERT(std::abs(val._mp_size) > WORDS_PER_64BITS);

    const auto [node, inserted] = pool.int_manager.memoised_big.tryEmplace(
        &val, [&]() -> const BigIntegerNode& { return createInt<make_copy, owns_lifetime>(val, pool); });
    if constexpr (!make_copy && owns_lifetime){
        if(!inserted){
            __mpz_struct tmp = val;
            mpz_clear(&tmp);
        }
    }
    return node;
}
template const Metadata& Integer::memoiseIntNoReduce<false,true>(const __mpz_struct& val, NodePool& pool);
template const Metadata& Integer::memoiseIntNoReduce<true,true>(const __mpz_struct& val, NodePool& pool);
template const Metadata& Integer::memoiseIntNoReduce<false,false>(const __mpz_struct& val, NodePool& pool);

template<bool is_positive>
const NativeIntegerNode& Integer::memoiseIntNodeWithCopy(const NativeIntegerNode& node, NodePool& pool) {
    ASSERT(node.metadata.type == (is_positive ? TypeIntNativePos : TypeIntNativeNeg)
           || (node.metadata.type == TypeZero));
    return memoiseInt<is_positive>(node.payload, pool);
}
template const NativeIntegerNode& Integer::memoiseIntNodeWithCopy<false>(const NativeIntegerNode& node, NodePool& pool);
template const NativeIntegerNode& Integer::memoiseIntNodeWithCopy<true>(const NativeIntegerNode& node, NodePool& pool);

template<bool is_positive>
const NativeIntegerNode& Integer::memoiseIntNodeFromSamePoolWithOwnership(const NativeIntegerNode& node, NodePool& pool) {
    ASSERT(pool.containsNode(node));
    ASSERT(node.metadata.type == (is_positive ? TypeIntNativePos : TypeIntNativeNeg)
           || (node.metadata.type == TypeZero));
    if(isStaticallyMemoised<is_positive>(node.payload)) [[likely]]
        return node;

    return pool.int_manager.memoised_native.emplace(node);
}
template const NativeIntegerNode& Integer::memoiseIntNodeFromSamePoolWithOwnership<false>(const NativeIntegerNode& node, NodePool& pool);
template const NativeIntegerNode& Integer::memoiseIntNodeFromSamePoolWithOwnership<true>(const NativeIntegerNode& node, NodePool& pool);

template<bool make_copy>
const Metadata& Integer::memoiseIntNode(const BigIntegerNode& node, NodePool& pool) {
    constexpr int WORDS_PER_64BITS = sizeof(uint64_t)/sizeof(mp_limb_t);
    const bool is_native_range =
        (node.payload._mp_size <= WORDS_PER_64BITS
         && node.payload._mp_size >= -WORDS_PER_64BITS);
    if(is_native_range) [[unlikely]] {
        const bool is_positive = (node.payload._mp_size >= 0);
        const uint64_t v = mpz_get_u64(node.payload);

        if constexpr (!make_copy){
            // Free value since we are the owner
            __mpz_struct deletable = node.payload;
            mpz_clear(&deletable);
        }

        return is_positive ? memoiseInt<true>(v, pool) : memoiseInt<false>(v, pool);
    }

    return memoiseIntNodeNoReduce<make_copy>(node, pool);
}

template<bool make_copy>
const Metadata& Integer::memoiseIntNodeNoReduce(const BigIntegerNode& node, NodePool& pool) {
    constexpr int WORDS_PER_64BITS = sizeof(uint64_t)/sizeof(mp_limb_t);
    ASSERT(std::abs(node.payload._mp_size) > WORDS_PER_64BITS);

    const auto [stored, inserted] = pool.int_manager.memoised_big.tryEmplace(
        &node.payload, [&]() -> const BigIntegerNode& {
            if constexpr (make_copy) return createInt<true>(node.payload, pool);
            else return node;
        });
    return stored;
}

const Metadata& Integer::memoiseIntNodeWithCopy(const BigIntegerNode& node, NodePool& pool) {
    return memoiseIntNode<true>(node, pool);
}

}  // namespace Node

}  // namespace KiCAS2
