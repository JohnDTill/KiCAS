#include "ki_cas_node_rationals.h"

#include "ki_cas_big_num_wrapper.h"
#include "ki_cas_node_pool.h"

#include <numeric>

namespace KiCAS2 {

namespace Node {

template<bool is_positive>
const NativeRationalNode& Rational::createRationalNoMemoise(NativeRational val, NodePool& pool) {
    ASSERT(!isStaticallyMemoised(val));
    ASSERT(val.den != 0);

    void* ptr = pool.mem.allocate(sizeof(NativeRationalNode), alignof(NativeRationalNode));
    constexpr Type type = is_positive ? TypeRatNativePos : TypeRatNativeNeg;
    const NativeRationalNode& node = *new (ptr) NativeRationalNode(pool.claimNodeIndex(), val, type);
    REGISTER_NODE(pool, node);

    return node;
}
template const NativeRationalNode& Rational::createRationalNoMemoise<true>(NativeRational val, NodePool& pool);
template const NativeRationalNode& Rational::createRationalNoMemoise<false>(NativeRational val, NodePool& pool);

template<bool make_copy>
const BigRationalNode& Rational::createRat(const __mpq_struct& val, NodePool& pool) {
    ASSERT(mpz_cmp_ui(&val._mp_den, 0) != 0);

    __mpq_struct stored;
    if constexpr (make_copy){
        mpz_init_set(&stored._mp_num, &val._mp_num);
        mpz_init_set(&stored._mp_den, &val._mp_den);
    }else{
        stored = val;
    }

    void* ptr = pool.mem.allocate(sizeof(BigRationalNode), alignof(BigRationalNode));
    BigRationalNode& node = *new (ptr) BigRationalNode(pool.claimNodeIndex(), stored);
    REGISTER_NODE(pool, node);

    pool.int_manager.to_free.push_back(&node.payload._mp_num);
    pool.int_manager.to_free.push_back(&node.payload._mp_den);

    return node;
}
template const BigRationalNode& Rational::createRat<true>(const __mpq_struct& val, NodePool& pool);
template const BigRationalNode& Rational::createRat<false>(const __mpq_struct& val, NodePool& pool);

template<bool is_positive, bool is_val_reduced>
const Metadata& Rational::memoiseRationalDynamic(NativeRational val, NodePool& pool) {
    ASSERT(!isStaticallyMemoised(val));

    if constexpr (!is_val_reduced){
        if(val.den != 1 && val.num != 1) [[likely]] {
            if(((val.num | val.den) >> 32) == 0){
                const uint32_t n32 = static_cast<uint32_t>(val.num);
                const uint32_t d32 = static_cast<uint32_t>(val.den);
                const uint32_t gcd = std::gcd(n32, d32);
                if(gcd != 1) [[unlikely]] {
                    val.num = n32 / gcd;
                    val.den = d32 / gcd;
                    if(isStaticallyMemoised(val)) [[likely]]
                        return getStaticMemoised<is_positive>(val);
                }
            }else{
                const uint64_t gcd = std::gcd(val.num, val.den);
                if(gcd != 1) [[unlikely]] {
                    val.num /= gcd;
                    val.den /= gcd;
                    if(isStaticallyMemoised(val)) [[likely]]
                        return getStaticMemoised<is_positive>(val);
                }
            }
        }
        if(val.den == 1) [[unlikely]]
            return is_positive ? Integer::memoiseIntPositive(val.num, pool)
                               : Integer::memoiseIntNegative(val.num, pool);
    }

    constexpr Type type = is_positive ? TypeRatNativePos : TypeRatNativeNeg;
    return pool.rational_manager.memoised_native.getOrCreate(
        NativeRatKey{val, type},
        [&]() -> const NativeRationalNode& { return createRationalNoMemoise<is_positive>(val, pool); });
}
template const Metadata& Rational::memoiseRationalDynamic<true,true>(NativeRational val, NodePool& pool);
template const Metadata& Rational::memoiseRationalDynamic<false,true>(NativeRational val, NodePool& pool);
template const Metadata& Rational::memoiseRationalDynamic<true,false>(NativeRational val, NodePool& pool);
template const Metadata& Rational::memoiseRationalDynamic<false,false>(NativeRational val, NodePool& pool);

static constexpr int mp_limbs_in_u64 = static_cast<int>(sizeof(uint64_t) / sizeof(mp_limb_t));

template<bool make_copy>
const Metadata& Rational::memoiseRat(const __mpq_struct& val, NodePool& pool) {
    ASSERT(mpz_cmp_ui(&val._mp_den, 0) != 0);
    ASSERT(mpz_sgn(&val._mp_den) >= 0);  // Canonical sign

    if(std::abs(val._mp_num._mp_size) <= mp_limbs_in_u64 &&
       val._mp_den._mp_size <= mp_limbs_in_u64){
        const NativeRational nat(mpz_get_u64(val._mp_num), mpz_get_u64(val._mp_den));
        const bool is_positive = (val._mp_num._mp_size >= 0);
        if constexpr (!make_copy){
            __mpq_struct tmp = val;
            mpq_clear(&tmp);
        }
        return is_positive
            ? memoiseRational<true, false>(nat, pool)
            : memoiseRational<false, false>(nat, pool);
    }

    if(val._mp_den._mp_size == 1 && val._mp_den._mp_d[0] == 1) [[unlikely]] {
        if constexpr (make_copy){
            return Integer::memoiseIntWithCopy(val._mp_num, pool);
        }else{
            __mpz_struct tmp_den = val._mp_den;
            mpz_clear(&tmp_den);
            return Integer::memoiseIntWithOwnership(val._mp_num, pool);
        }
    }

    __mpq_struct owned;
    if constexpr (make_copy){
        // Copy the data now so canonicalisation does not mutate caller data, all paths have ownership hereafter
        mpz_init_set(&owned._mp_num, &val._mp_num);
        mpz_init_set(&owned._mp_den, &val._mp_den);
    }else{
        owned = val;
    }
    mpq_canonicalize(&owned);

    if(owned._mp_den._mp_size == 1 && owned._mp_den._mp_d[0] == 1) [[unlikely]] {
        mpz_clear(&owned._mp_den);
        return Integer::memoiseIntWithOwnership(owned._mp_num, pool);
    }

    if(std::abs(owned._mp_num._mp_size) <= mp_limbs_in_u64 &&
        owned._mp_den._mp_size <= mp_limbs_in_u64){
        const bool is_pos = (owned._mp_num._mp_size >= 0);
        const NativeRational nat(mpz_get_u64(owned._mp_num), mpz_get_u64(owned._mp_den));
        mpq_clear(&owned);
        return is_pos
           ? memoiseRational<true, true>(nat, pool)
           : memoiseRational<false, true>(nat, pool);
    }

    return memoiseRatNoReduce<false>(owned, pool);
}
template const Metadata& Rational::memoiseRat<true>(const __mpq_struct& val, NodePool& pool);
template const Metadata& Rational::memoiseRat<false>(const __mpq_struct& val, NodePool& pool);

#ifndef NDEBUG
static void assertBigRatCanonical(const __mpq_struct& val) {
    mpz_t gcd;
    mpz_init(gcd);
    mpz_gcd(gcd, mpq_numref(&val), mpq_denref(&val));
    const bool is_coprime = (mpz_cmp_ui(gcd, 1) == 0);
    mpz_clear(gcd);
    ASSERT(is_coprime);
    ASSERT(mpz_sgn(mpq_denref(&val)) > 0);
    ASSERT(std::abs(val._mp_num._mp_size) > mp_limbs_in_u64 ||
           std::abs(val._mp_den._mp_size) > mp_limbs_in_u64);
    ASSERT(val._mp_den._mp_size != 1 || val._mp_den._mp_d[0] != 1);
}
#endif

template<bool make_copy>
const BigRationalNode& Rational::memoiseRatNoReduce(const __mpq_struct& val, NodePool& pool) {
    #ifndef NDEBUG
    assertBigRatCanonical(val);
    #endif

    const auto [node, inserted] = pool.rational_manager.memoised_big.tryEmplace(
        &val, [&]() -> const BigRationalNode& { return createRat<make_copy>(val, pool); });
    if constexpr (!make_copy){
        if(!inserted){
            __mpq_struct tmp = val;
            mpq_clear(&tmp);
        }
    }
    return node;
}
template const BigRationalNode& Rational::memoiseRatNoReduce<true>(const __mpq_struct& val, NodePool& pool);
template const BigRationalNode& Rational::memoiseRatNoReduce<false>(const __mpq_struct& val, NodePool& pool);

template<bool is_positive, bool is_val_reduced>
const Metadata& Rational::memoiseRatNodeFromSamePoolWithOwnership(const NativeRationalNode& node, NodePool& pool) {
    ASSERT(pool.containsNode(node));
    ASSERT(node.metadata.type == (is_positive ? TypeRatNativePos : TypeRatNativeNeg));

    if constexpr (!is_val_reduced)
        return memoiseRatNodeWithCopy<is_positive, false>(node, pool);

    ASSERT(std::gcd(node.payload.num, node.payload.den) == 1);
    ASSERT(node.payload.den >= 2);

    if(isStaticallyMemoised(node.payload)) [[likely]]
        return node;

    return pool.rational_manager.memoised_native.emplace(node);
}
template const Metadata& Rational::memoiseRatNodeFromSamePoolWithOwnership<true, false>(const NativeRationalNode& node, NodePool& pool);
template const Metadata& Rational::memoiseRatNodeFromSamePoolWithOwnership<false, false>(const NativeRationalNode& node, NodePool& pool);
template const Metadata& Rational::memoiseRatNodeFromSamePoolWithOwnership<true, true>(const NativeRationalNode& node, NodePool& pool);
template const Metadata& Rational::memoiseRatNodeFromSamePoolWithOwnership<false, true>(const NativeRationalNode& node, NodePool& pool);

template<bool is_val_reduced>
const Metadata& Rational::memoiseRatNodeFromSamePoolWithOwnership(const BigRationalNode& node, NodePool& pool) {
    ASSERT(pool.containsNode(node));

    if constexpr (!is_val_reduced) return memoiseRatNodeWithCopy(node, pool);

    #ifndef NDEBUG
    assertBigRatCanonical(node.payload);
    #endif

    return pool.rational_manager.memoised_big.emplace(node);
}
template const Metadata& Rational::memoiseRatNodeFromSamePoolWithOwnership<true>(const BigRationalNode& node, NodePool& pool);
template const Metadata& Rational::memoiseRatNodeFromSamePoolWithOwnership<false>(const BigRationalNode& node, NodePool& pool);

}  // namepsace Node

}  // namespace KiCAS2
