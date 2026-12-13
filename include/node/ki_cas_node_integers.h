#ifndef KI_CAS_NODE_INTEGERS_H
#define KI_CAS_NODE_INTEGERS_H

#include "ki_cas_node_template.h"
#include "ki_cas_test_hooks.h"

#include <array>
#include <cinttypes>
#include <cstring>
#include <gmp.h>

namespace KiCAS2 {

namespace Node {

/// A node representing a native integer
struct NativeIntegerNode {
    Metadata metadata;
    uint64_t payload;

    constexpr NativeIntegerNode(uint32_t node_index, uint64_t payload, Type type) NOEXCEPT_IN_RELEASE
        : metadata(Metadata(node_index, type)), payload(payload) {
        ASSERT(metadata.type == TypeIntNativePos
               || metadata.type == TypeIntNativeNeg
               || metadata.type == TypeZero);
    }

    constexpr operator Metadata&() noexcept { return metadata; }

    constexpr operator const Metadata&() const noexcept { return metadata; }

    static NativeIntegerNode& downcast(Metadata& metadata) NOEXCEPT_IN_RELEASE {
        ASSERT(metadata.type == TypeIntNativePos
               || metadata.type == TypeIntNativeNeg
               || metadata.type == TypeZero);
        return reinterpret_cast<NativeIntegerNode&>(metadata);
    }

    static const NativeIntegerNode& downcast(const Metadata& metadata) NOEXCEPT_IN_RELEASE {
        ASSERT(metadata.type == TypeIntNativePos
               || metadata.type == TypeIntNativeNeg
               || metadata.type == TypeZero);
        return reinterpret_cast<const NativeIntegerNode&>(metadata);
    }
};
static_assert(std::is_standard_layout_v<NativeIntegerNode>);

/// A node representing a big integer
struct BigIntegerNode {
    Metadata metadata;
    __mpz_struct payload;

    constexpr BigIntegerNode(uint32_t node_index, __mpz_struct payload) NOEXCEPT_IN_RELEASE
        : metadata(Metadata(node_index, TypeIntBig)), payload(payload) {}

    constexpr operator Metadata&() noexcept { return metadata; }

    constexpr operator const Metadata&() const noexcept { return metadata; }

    static BigIntegerNode& downcast(Metadata& metadata) NOEXCEPT_IN_RELEASE {
        ASSERT(metadata.type == TypeIntBig);
        return reinterpret_cast<BigIntegerNode&>(metadata);
    }

    static const BigIntegerNode& downcast(const Metadata& metadata) NOEXCEPT_IN_RELEASE {
        ASSERT(metadata.type == TypeIntBig);
        return reinterpret_cast<const BigIntegerNode&>(metadata);
    }
};
static_assert(std::is_standard_layout_v<BigIntegerNode>);

/// Class for interacting with integers
class Integer {
#ifdef TEST_BUILD
    friend struct IntegerTestAccessor;
#endif

private:
    static constexpr uint32_t staticMemoisedMin =
        #include "ki_cas_constexpr_memoised_node_codegen_int_min.inc"
    ;

    static constexpr uint32_t staticMemoisedMax =
        #include "ki_cas_constexpr_memoised_node_codegen_int_max.inc"
    ;

    static constexpr std::array<
        NativeIntegerNode, 1 + staticMemoisedMax + staticMemoisedMin
        > staticMemoisedInts = {
        #include "ki_cas_constexpr_memoised_node_codegen_integer_data.inc"
    };

    static constexpr const NativeIntegerNode& _0 = staticMemoisedInts[staticMemoisedMin];
    static_assert(_0.payload == 0);
    static_assert(_0.metadata.type == TypeZero);

    static constexpr bool isStaticallyMemoisedPos(uint64_t val) noexcept {
        return val <= staticMemoisedMax;
    }

    static constexpr bool isStaticallyMemoisedNeg(uint64_t val) noexcept {
        return val <= staticMemoisedMin;
    }

    template<bool is_positive=true>
    static constexpr bool isStaticallyMemoised(uint64_t val) noexcept {
        return is_positive ? isStaticallyMemoisedPos(val) : isStaticallyMemoisedNeg(val);
    }

    template<bool is_positive=true>
    static const NativeIntegerNode& createIntNoMemoise(uint64_t val, NodePool& pool);

    /// Get a reference to a compile-time integer node
    template<bool is_positive=true>
    static constexpr const NativeIntegerNode& getStaticMemoised(uint64_t val) NOEXCEPT_IN_RELEASE {
        ASSERT(isStaticallyMemoised<is_positive>(val));
        return staticMemoisedInts[is_positive ? staticMemoisedMin + val : staticMemoisedMin - val];
    }

    template<bool is_positive=true>
    static const NativeIntegerNode& createInt(uint64_t val, NodePool& pool) {
        if(isStaticallyMemoised<is_positive>(val)) [[likely]]
            return getStaticMemoised<is_positive>(val);
        return createIntNoMemoise<is_positive>(val, pool);
    }

    template<bool is_positive=true>
    static const NativeIntegerNode& memoiseIntDynamic(uint64_t val, NodePool& pool);

    template<bool is_positive=true>
    static const NativeIntegerNode& memoiseInt(uint64_t val, NodePool& pool) {
        if(isStaticallyMemoised<is_positive>(val)) [[likely]]
            return getStaticMemoised<is_positive>(val);
        return memoiseIntDynamic<is_positive>(val, pool);
    }

    template<bool is_positive>
    static const NativeIntegerNode& memoiseIntNodeWithCopy(const NativeIntegerNode& node, NodePool& pool);

    template<bool is_positive>
    static const NativeIntegerNode& memoiseIntNodeFromSamePoolWithOwnership(const NativeIntegerNode& node, NodePool& pool);

    template<bool make_copy=true, bool owns_lifetime=true>
    static const BigIntegerNode& createInt(const __mpz_struct& val, NodePool& pool);

    template<bool make_copy=true, bool owns_lifetime=true>
    static const Metadata& memoiseInt(const __mpz_struct& val, NodePool& pool);

    template<bool make_copy=true, bool owns_lifetime=true>
    static const Metadata& memoiseIntNoReduce(const __mpz_struct& val, NodePool& pool);

    template<bool make_copy=true>
    static const Metadata& memoiseIntNode(const BigIntegerNode& node, NodePool& pool);

    template<bool make_copy=true>
    static const Metadata& memoiseIntNodeNoReduce(const BigIntegerNode& node, NodePool& pool);

public:
    /// Get a reference to a compile-time positive integer node, including 0
    static constexpr const NativeIntegerNode& getStaticMemoisedPositive(uint64_t val) NOEXCEPT_IN_RELEASE {
        return getStaticMemoised<true>(val);
    }

    /// Get a reference to a compile-time negative integer node, including 0
    static constexpr const NativeIntegerNode& getStaticMemoisedNegative(uint64_t val) NOEXCEPT_IN_RELEASE {
        return getStaticMemoised<false>(val);
    }

    /// Create a positive native-size integer node
    static const NativeIntegerNode& createIntPositive(uint64_t val, NodePool& pool) {
        return createInt<true>(val, pool);
    }

    /// Create a negative native-size integer node
    static const NativeIntegerNode& createIntNegative(uint64_t val, NodePool& pool) {
        return createInt<false>(val, pool);
    }

    /// Retrieve or create a unique positive native-size integer node
    static const NativeIntegerNode& memoiseIntPositive(uint64_t val, NodePool& pool) {
        return memoiseInt<true>(val, pool);
    }

    /// Retrieve or create a unique negative native-size integer node
    static const NativeIntegerNode& memoiseIntNegative(uint64_t val, NodePool& pool) {
        return memoiseInt<false>(val, pool);
    }

    /// Create an integer node, owning a copy of data
    static const BigIntegerNode& createIntWithCopy(const __mpz_struct& val, NodePool& pool) {
        return createInt<true>(val, pool);
    }

    /// Create an integer node, taking ownership of supplied data
    static const BigIntegerNode& createIntWithOwnership(const __mpz_struct& val, NodePool& pool) {
        return createInt<false>(val, pool);
    }

    /// Retrieve or create a unique integer node, owning a copy of data
    static const Metadata& memoiseIntWithCopy(const __mpz_struct& val, NodePool& pool) {
        return memoiseInt<true>(val, pool);
    }

    /// Retrieve or create a unique integer node, taking ownership of supplied data
    static const Metadata& memoiseIntWithOwnership(const __mpz_struct& val, NodePool& pool) {
        return memoiseInt<false>(val, pool);
    }

    /// Retrieve or create a unique integer node, using reference of supplied data
    /// Data owner must guarantee that lifetime exceeds node lifetime.
    static const Metadata& memoiseIntWithReference(const __mpz_struct& val, NodePool& pool) {
        return memoiseInt<false, false>(val, pool);
    }

    /// Memoise a positive integer node, making a copy if the node is not already memoised.
    /// This is useful if the original node is not part of the pool.
    static const NativeIntegerNode& memoisePositiveIntNodeWithCopy(const NativeIntegerNode& node, NodePool& pool) {
        return memoiseIntNodeWithCopy<true>(node, pool);
    }

    /// Memoise a negative integer node, making a copy if the node is not already memoised.
    /// This is useful if the original node is not part of the pool.
    static const NativeIntegerNode& memoiseNegativeIntNodeWithCopy(const NativeIntegerNode& node, NodePool& pool) {
        return memoiseIntNodeWithCopy<false>(node, pool);
    }

    /// Memoise a positive integer node, making the node canonical if is not already memoised.
    /// The node should be owned by the pool.
    static const NativeIntegerNode& memoisePositiveIntNodeFromSamePoolWithOwnership(const NativeIntegerNode& node, NodePool& pool) {
        return memoiseIntNodeFromSamePoolWithOwnership<true>(node, pool);
    }

    /// Memoise a negative integer node, making the node canonical if is not already memoised.
    /// The node should be owned by the pool.
    static const NativeIntegerNode& memoiseNegativeIntNodeFromSamePoolWithOwnership(const NativeIntegerNode& node, NodePool& pool) {
        return memoiseIntNodeFromSamePoolWithOwnership<false>(node, pool);
    }

    /// Memoise an integer node, making a copy if the node is not already memoised.
    /// This is useful if the original node is not part of the pool.
    static const Metadata& memoiseIntNodeWithCopy(const BigIntegerNode& node, NodePool& pool);
};

static_assert(Integer::getStaticMemoisedPositive(3).payload == 3);
static_assert(Integer::getStaticMemoisedNegative(7).payload == 7);

#ifdef TEST_BUILD
struct IntegerTestAccessor {
    static constexpr uint32_t staticMemoisedMin = Integer::staticMemoisedMin;
    static constexpr uint32_t staticMemoisedMax = Integer::staticMemoisedMax;
    static constexpr const NativeIntegerNode& _0 = Integer::_0;

    template<bool is_positive = true>
    static constexpr const NativeIntegerNode& getStaticMemoised(uint64_t val) NOEXCEPT_IN_RELEASE {
        return Integer::getStaticMemoised<is_positive>(val);
    }

    template<bool is_positive = true>
    static const NativeIntegerNode& createIntNoMemoise(uint64_t val, NodePool& pool) {
        return Integer::createIntNoMemoise<is_positive>(val, pool);
    }

    template<bool is_positive = true>
    static const NativeIntegerNode& createInt(uint64_t val, NodePool& pool) {
        return Integer::createInt<is_positive>(val, pool);
    }

    template<bool is_positive = true>
    static const NativeIntegerNode& memoiseInt(uint64_t val, NodePool& pool) {
        return Integer::memoiseInt<is_positive>(val, pool);
    }

    template<bool is_positive>
    static const NativeIntegerNode& memoiseIntNodeWithCopy(const NativeIntegerNode& node, NodePool& pool) {
        return Integer::memoiseIntNodeWithCopy<is_positive>(node, pool);
    }

    template<bool is_positive>
    static const NativeIntegerNode& memoiseIntNodeFromSamePoolWithOwnership(const NativeIntegerNode& node, NodePool& pool) {
        return Integer::memoiseIntNodeFromSamePoolWithOwnership<is_positive>(node, pool);
    }
};
#endif  // #ifdef TEST_BUILD

}

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_INTEGERS_H
