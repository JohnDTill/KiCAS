#ifndef KI_CAS_NODE_RATIONALS_H
#define KI_CAS_NODE_RATIONALS_H

#include "ki_cas_native_rational.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_template.h"
#include "ki_cas_test_hooks.h"

#include <array>
#ifndef NDEBUG
#include <numeric>
#endif
#include <gmp.h>

namespace KiCAS2 {

namespace Node {

/// A node representing a native rational
struct NativeRationalNode {
    Metadata metadata;
    NativeRational payload;

    constexpr NativeRationalNode(uint32_t node_index, NativeRational payload, Type type) NOEXCEPT_IN_RELEASE
        : metadata(Metadata(node_index, type)), payload(payload) {
        ASSERT(metadata.type == TypeRatNativePos || metadata.type == TypeRatNativeNeg);
        ASSERT(payload.den != 0);
    }

    constexpr NativeRationalNode(uint32_t node_index, uint64_t num, uint64_t den, Type type) NOEXCEPT_IN_RELEASE
        : metadata(Metadata(node_index, type)), payload(num, den) {
        ASSERT(metadata.type == TypeRatNativePos || metadata.type == TypeRatNativeNeg);
        ASSERT(den != 0);
    }

    constexpr operator Metadata&() noexcept { return metadata; }

    constexpr operator const Metadata&() const noexcept { return metadata; }

    static NativeRationalNode& downcast(Metadata& metadata) NOEXCEPT_IN_RELEASE {
        ASSERT(metadata.type == TypeRatNativePos || metadata.type == TypeRatNativeNeg);
        return reinterpret_cast<NativeRationalNode&>(metadata);
    }

    static const NativeRationalNode& downcast(const Metadata& metadata) NOEXCEPT_IN_RELEASE {
        ASSERT(metadata.type == TypeRatNativePos || metadata.type == TypeRatNativeNeg);
        return reinterpret_cast<const NativeRationalNode&>(metadata);
    }
};
static_assert(std::is_standard_layout_v<NativeRationalNode>);

/// A node representing a big rational
struct BigRationalNode {
    Metadata metadata;
    __mpq_struct payload;

    constexpr BigRationalNode(uint32_t node_index, __mpq_struct payload) NOEXCEPT_IN_RELEASE
        : metadata(Metadata(node_index, TypeRatBig)), payload(payload) {}

    constexpr operator Metadata&() noexcept { return metadata; }

    constexpr operator const Metadata&() const noexcept { return metadata; }

    static BigRationalNode& downcast(Metadata& metadata) NOEXCEPT_IN_RELEASE {
        ASSERT(metadata.type == TypeRatBig);
        return reinterpret_cast<BigRationalNode&>(metadata);
    }

    static const BigRationalNode& downcast(const Metadata& metadata) NOEXCEPT_IN_RELEASE {
        ASSERT(metadata.type == TypeRatBig);
        return reinterpret_cast<const BigRationalNode&>(metadata);
    }
};
static_assert(std::is_standard_layout_v<BigRationalNode>);

/// Class for interacting with rationals
class Rational {
#ifdef TEST_BUILD
    friend struct RationalTestAccessor;
#endif

private:
    /// The maximum magnitude of a statically memoised fraction term (numerator or denominator).
    /// This range is inclusive. Numbers with terms outside this range must be dynamically memoised.
    static constexpr uint32_t staticMemoisedTermMax =
        #include "ki_cas_constexpr_memoised_node_codegen_rational_max_term.inc"
    ;

    /// Total number of statically memoised rational numbers
    static constexpr uint32_t cntStaticMemoised =
        #include "ki_cas_constexpr_memoised_node_codegen_rational_count.inc"
    ;

    /// Rationals which are statically memoised
    static constexpr std::array<NativeRationalNode, cntStaticMemoised> staticMemoisedRationals = {
        #include "ki_cas_constexpr_memoised_node_codegen_rational_data.inc"
    };

    /// The total number of values a term could take
    static constexpr uint32_t termRange = staticMemoisedTermMax + 1;

    // Flat map from raw num/den to the canonical node for all
    // terms in the static memoisation range
    static constexpr std::array<
        const Metadata*, 2*termRange*termRange - 1
    > staticMemoisedRationalMap = {
        #include "ki_cas_constexpr_memoised_node_codegen_rational_map.inc"
    };

    static constexpr uint32_t mapCentreIdx = termRange * termRange - 1;

    template<bool is_positive>
    static constexpr const Metadata& getStaticMemoised(uint32_t num, uint32_t den) NOEXCEPT_IN_RELEASE {
        ASSERT(num <= staticMemoisedTermMax);
        ASSERT(den <= staticMemoisedTermMax);
        ASSERT(den != 0);

        return *staticMemoisedRationalMap[is_positive
            ? mapCentreIdx + den + termRange * num
            : mapCentreIdx - den - termRange * num];
    }

    template<bool is_positive>
    static constexpr const Metadata& getStaticMemoised(const NativeRational& __restrict val) NOEXCEPT_IN_RELEASE {
        return getStaticMemoised<is_positive>(static_cast<uint32_t>(val.num), static_cast<uint32_t>(val.den));
    }

    template<bool is_positive>
    static const NativeRationalNode& createRationalNoMemoise(NativeRational val, NodePool& pool);

    template<bool is_positive>
    static const Metadata& createRational(NativeRational val, NodePool& pool) {
        if(isStaticallyMemoised(val)) [[likely]]
            return getStaticMemoised<is_positive>(static_cast<uint32_t>(val.num), static_cast<uint32_t>(val.den));
        return createRationalNoMemoise<is_positive>(val, pool);
    }

    template<bool make_copy=true>
    static const BigRationalNode& createRat(const __mpq_struct& val, NodePool& pool);

    static constexpr bool isStaticallyMemoised(const NativeRational& __restrict val) noexcept {
        return val.num <= staticMemoisedTermMax && val.den <= staticMemoisedTermMax;
    }

    template<bool is_positive, bool is_val_reduced>
    static const Metadata& memoiseRationalDynamic(NativeRational val, NodePool& pool);

    template<bool is_positive, bool is_val_reduced>
    static const Metadata& memoiseRational(NativeRational val, NodePool& pool) {
        if constexpr (is_val_reduced){
            ASSERT(std::gcd(val.num, val.den) == 1);
            ASSERT(val.den >= 2);
        }
        if(isStaticallyMemoised(val)) [[likely]]
            return getStaticMemoised<is_positive>(val);
        return memoiseRationalDynamic<is_positive, is_val_reduced>(val, pool);
    }

    template<bool make_copy=true>
    static const Metadata& memoiseRat(const __mpq_struct& val, NodePool& pool);

    template<bool make_copy=true>
    static const BigRationalNode& memoiseRatNoReduce(const __mpq_struct& val, NodePool& pool);

    template<bool is_positive, bool is_val_reduced>
    static const Metadata& memoiseRatNodeWithCopy(const NativeRationalNode& node, NodePool& pool) {
        ASSERT(node.metadata.type == (is_positive ? TypeRatNativePos : TypeRatNativeNeg));
        return memoiseRational<is_positive, is_val_reduced>(node.payload, pool);
    }

    template<bool is_positive, bool is_val_reduced>
    static const Metadata& memoiseRatNodeFromSamePoolWithOwnership(const NativeRationalNode& node, NodePool& pool);

    template<bool is_val_reduced>
    static const Metadata& memoiseRatNodeFromSamePoolWithOwnership(const BigRationalNode& node, NodePool& pool);

public:
    static constexpr const Metadata& getStaticMemoisedPositive(uint32_t num, uint32_t den) NOEXCEPT_IN_RELEASE {
        return getStaticMemoised<true>(num, den);
    }

    static constexpr const Metadata& getStaticMemoisedNegative(uint32_t num, uint32_t den) NOEXCEPT_IN_RELEASE {
        return getStaticMemoised<false>(num, den);
    }

    static const Metadata& createRationalPositive(NativeRational val, NodePool& pool) {
        return createRational<true>(val, pool);
    }

    static const Metadata& createRationalNegative(NativeRational val, NodePool& pool) {
        return createRational<false>(val, pool);
    }

    static const BigRationalNode& createRatWithCopy(const __mpq_struct& val, NodePool& pool) {
        return createRat<true>(val, pool);
    }

    static const BigRationalNode& createRatWithOwnership(const __mpq_struct& val, NodePool& pool) {
        return createRat<false>(val, pool);
    }

    static const Metadata& memoiseRationalPositive(NativeRational val, NodePool& pool) {
        return memoiseRational<true, false>(val, pool);
    }

    static const Metadata& memoiseRationalNegative(NativeRational val, NodePool& pool) {
        return memoiseRational<false, false>(val, pool);
    }

    static const Metadata& memoiseRationalPositiveAlreadyReduced(NativeRational val, NodePool& pool) {
        return memoiseRational<true, true>(val, pool);
    }

    static const Metadata& memoiseRationalNegativeAlreadyReduced(NativeRational val, NodePool& pool) {
        return memoiseRational<false, true>(val, pool);
    }

    static const Metadata& memoiseRatWithCopy(const __mpq_struct& val, NodePool& pool) {
        return memoiseRat<true>(val, pool);
    }

    static const Metadata& memoiseRatWithOwnership(const __mpq_struct& val, NodePool& pool) {
        return memoiseRat<false>(val, pool);
    }

    static const Metadata& memoiseRatWithCopyAlreadyReduced(const __mpq_struct& val, NodePool& pool) {
        return memoiseRatNoReduce<true>(val, pool);
    }

    static const Metadata& memoiseRatWithOwnershipAlreadyReduced(const __mpq_struct& val, NodePool& pool) {
        return memoiseRatNoReduce<false>(val, pool);
    }

    static const Metadata& memoisePositiveRatNodeWithCopy(const NativeRationalNode& node, NodePool& pool) {
        return memoiseRatNodeWithCopy<true, false>(node, pool);
    }

    static const Metadata& memoiseNegativeRatNodeWithCopy(const NativeRationalNode& node, NodePool& pool) {
        return memoiseRatNodeWithCopy<false, false>(node, pool);
    }

    static const Metadata& memoisePositiveRatNodeWithCopyAlreadyReduced(const NativeRationalNode& node, NodePool& pool) {
        return memoiseRatNodeWithCopy<true, true>(node, pool);
    }

    static const Metadata& memoiseNegativeRatNodeWithCopyAlreadyReduced(const NativeRationalNode& node, NodePool& pool) {
        return memoiseRatNodeWithCopy<false, true>(node, pool);
    }

    static const Metadata& memoisePositiveRatNodeFromSamePoolWithOwnership(const NativeRationalNode& node, NodePool& pool) {
        return memoiseRatNodeFromSamePoolWithOwnership<true, false>(node, pool);
    }

    static const Metadata& memoiseNegativeRatNodeFromSamePoolWithOwnership(const NativeRationalNode& node, NodePool& pool) {
        return memoiseRatNodeFromSamePoolWithOwnership<false, false>(node, pool);
    }

    static const Metadata& memoisePositiveRatNodeFromSamePoolWithOwnershipAlreadyReduced(const NativeRationalNode& node, NodePool& pool) {
        return memoiseRatNodeFromSamePoolWithOwnership<true, true>(node, pool);
    }

    static const Metadata& memoiseNegativeRatNodeFromSamePoolWithOwnershipAlreadyReduced(const NativeRationalNode& node, NodePool& pool) {
        return memoiseRatNodeFromSamePoolWithOwnership<false, true>(node, pool);
    }

    static const Metadata& memoiseRatNodeWithCopy(const BigRationalNode& node, NodePool& pool) {
        return memoiseRat<true>(node.payload, pool);
    }

    static const Metadata& memoiseRatNodeWithCopyAlreadyReduced(const BigRationalNode& node, NodePool& pool) {
        return memoiseRatNoReduce<true>(node.payload, pool);
    }

    static const Metadata& memoiseRatNodeFromSamePoolWithOwnership(const BigRationalNode& node, NodePool& pool){
        return memoiseRatNodeFromSamePoolWithOwnership<false>(node, pool);
    }

    static const Metadata& memoiseRatNodeFromSamePoolWithOwnershipAlreadyReduced(const BigRationalNode& node, NodePool& pool){
        return memoiseRatNodeFromSamePoolWithOwnership<true>(node, pool);
    }
};

/// Quick checks to make sure the map scheme worked
static_assert(&Rational::getStaticMemoisedPositive(0, 1) == &Integer::getStaticMemoisedPositive(0).metadata);
static_assert(&Rational::getStaticMemoisedNegative(4, 2) == &Integer::getStaticMemoisedNegative(2).metadata);
static_assert(&Rational::getStaticMemoisedPositive(2, 4) == &Rational::getStaticMemoisedPositive(1, 2));

#ifdef TEST_BUILD
struct RationalTestAccessor {
    static constexpr uint32_t staticMemoisedTermMax = Rational::staticMemoisedTermMax;

    template<bool is_positive>
    static constexpr const Metadata& getStaticMemoised(uint32_t num, uint32_t den) NOEXCEPT_IN_RELEASE {
        return Rational::getStaticMemoised<is_positive>(num, den);
    }

    template<bool is_positive>
    static const NativeRationalNode& createRationalNoMemoise(NativeRational val, NodePool& pool) {
        return Rational::createRationalNoMemoise<is_positive>(val, pool);
    }

    static constexpr bool isStaticallyMemoised(const NativeRational& val) noexcept {
        return Rational::isStaticallyMemoised(val);
    }
};
#endif  // #ifdef TEST_BUILD

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_RATIONALS_H
