#ifndef KI_CAS_MATRIX_ALGEBRA_H
#define KI_CAS_MATRIX_ALGEBRA_H

#include "ki_cas_node_stack.h"
#include "ki_cas_node_template.h"

#include <span>

namespace KiCAS2 {

namespace Node {

/// Create a canonical 2D dense matrix node (simplifies all-zero to MATRIXZERO and square identity to MATRIXIDENTITY).
const Metadata& createMatrix(
    uint32_t rows, uint32_t cols, std::span<const Metadata* const> entries, NodePool& pool);

template<uint32_t ROWS, uint32_t COLS>
inline const Metadata& createMatrix(const Metadata* const (&items)[ROWS][COLS], NodePool& pool) {
    return createMatrix(ROWS, COLS, std::span<const Metadata* const>(&items[0][0], static_cast<size_t>(ROWS) * COLS), pool);
}

/// Matrix algebra operations (non-commutative multiplication, canonical cyclic trace, exact symbolic det).
const Metadata& matrixScalarMul(const Metadata& scalar, const Metadata& mat, NodeStack& stack, NodePool& pool);
const Metadata& matrixNeg(const Metadata& mat, NodeStack& stack, NodePool& pool);
const Metadata& matrixAdd(const Metadata& lhs, const Metadata& rhs, NodeStack& stack, NodePool& pool);
const Metadata& matrixAdd(std::span<const Metadata* const> args, NodeStack& stack, NodePool& pool);
const Metadata& matrixSub(const Metadata& lhs, const Metadata& rhs, NodeStack& stack, NodePool& pool);
const Metadata& matrixMul(const Metadata& lhs, const Metadata& rhs, NodeStack& stack, NodePool& pool);
const Metadata& matrixMul(std::span<const Metadata* const> args, NodeStack& stack, NodePool& pool);
const Metadata& matrixPow(const Metadata& base, const Metadata& exp, NodeStack& stack, NodePool& pool);
const Metadata& matrixInv(const Metadata& mat, NodeStack& stack, NodePool& pool);
const Metadata& matrixTranspose(const Metadata& mat, NodeStack& stack, NodePool& pool);
const Metadata& matrixDet(const Metadata& mat, NodeStack& stack, NodePool& pool);
const Metadata& matrixTrace(const Metadata& mat, NodeStack& stack, NodePool& pool);
const Metadata& matrixPseudoInverse(const Metadata& mat, NodeStack& stack, NodePool& pool);

inline const Metadata& matrixAdd(const NodeStack::Frame& frame, NodeStack& stack, NodePool& pool) {
    return matrixAdd(frame.span(), stack, pool);
}

inline const Metadata& matrixMul(const NodeStack::Frame& frame, NodeStack& stack, NodePool& pool) {
    return matrixMul(frame.span(), stack, pool);
}

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_MATRIX_ALGEBRA_H
