#ifndef KI_CAS_SCALAR_ALGEBRA_H
#define KI_CAS_SCALAR_ALGEBRA_H

#include "ki_cas_node_stack.h"
#include "ki_cas_node_template.h"

#include <span>

namespace KiCAS2 {

namespace Node {

/// Return true if `type` is an exact numeric node (zero, native/big integer, native/big rational).
inline constexpr bool isExactNumber(Type type) noexcept {
    static_assert(TypeIntNativePos == TypeZero + 1 &&
                  TypeIntNativeNeg == TypeZero + 2 &&
                  TypeIntBig       == TypeZero + 3 &&
                  TypeRatNativePos == TypeZero + 4 &&
                  TypeRatNativeNeg == TypeZero + 5 &&
                  TypeRatBig       == TypeZero + 6);
    return static_cast<uint32_t>(type) - static_cast<uint32_t>(TypeZero)
        <= static_cast<uint32_t>(TypeRatBig - TypeZero);
}

/// Return true if `type` is any numeric node (exact number or floating-point).
inline constexpr bool isNumber(Type type) noexcept {
    static_assert(TypeFloat == TypeZero + 7);
    return static_cast<uint32_t>(type) - static_cast<uint32_t>(TypeZero)
        <= static_cast<uint32_t>(TypeFloat - TypeZero);
}

/// Core elementary scalar algebra operations (canonical sum-of-products + hoisted fraction form).
/// Rational overflow/conversion behaviour is controlled by `stack.rationalPolicy()`.
const Metadata& scalarNeg(const Metadata& arg, NodeStack& stack, NodePool& pool);
const Metadata& scalarAdd(const Metadata& lhs, const Metadata& rhs, NodeStack& stack, NodePool& pool);
const Metadata& scalarSub(const Metadata& lhs, const Metadata& rhs, NodeStack& stack, NodePool& pool);
const Metadata& scalarMul(const Metadata& lhs, const Metadata& rhs, NodeStack& stack, NodePool& pool);
const Metadata& scalarReciprocal(const Metadata& arg, NodeStack& stack, NodePool& pool);
const Metadata& scalarDiv(const Metadata& num, const Metadata& den, NodeStack& stack, NodePool& pool);
const Metadata& scalarPow(const Metadata& base, const Metadata& exp, NodeStack& stack, NodePool& pool);
const Metadata& scalarSqrt(const Metadata& arg, NodeStack& stack, NodePool& pool);

/// N-ary scalar addition and multiplication over a span or RAII NodeStack::Frame.
const Metadata& scalarAdd(std::span<const Metadata* const> args, NodeStack& stack, NodePool& pool);
const Metadata& scalarMul(std::span<const Metadata* const> args, NodeStack& stack, NodePool& pool);

inline const Metadata& scalarAdd(const NodeStack::Frame& frame, NodeStack& stack, NodePool& pool) {
    return scalarAdd(frame.span(), stack, pool);
}

inline const Metadata& scalarMul(const NodeStack::Frame& frame, NodeStack& stack, NodePool& pool) {
    return scalarMul(frame.span(), stack, pool);
}

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_SCALAR_ALGEBRA_H
