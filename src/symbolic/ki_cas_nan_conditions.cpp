#include "ki_cas_nan_conditions.h"

#include "ki_cas_boolean_algebra.h"
#include "ki_cas_matrix_algebra.h"
#include "ki_cas_node_binary.h"
#include "ki_cas_node_floats.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_nary.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_rationals.h"
#include "ki_cas_node_unary.h"
#include "ki_cas_scalar_algebra.h"

#include <gmp.h>

namespace KiCAS2 {

namespace Node {

namespace {

/// Returns +1 if strictly positive numeric constant, -1 if strictly negative, 0 if zero or non-numeric.
inline int numericConstantSign(const Metadata& n) noexcept {
    switch(n.type){
        case TypeIntNativePos:
        case TypeRatNativePos:
        case TypeLiteralPi:
        case TypeLiteralE:
            return 1;
        case TypeIntNativeNeg:
        case TypeRatNativeNeg:
            return -1;
        case TypeIntBig:
            return mpz_sgn(&BigIntegerNode::downcast(n).payload);
        case TypeRatBig:
            return mpq_sgn(&BigRationalNode::downcast(n).payload);
        case TypeFloat: {
            const double v = FloatNode::downcast(n).payload;
            return (v > 0.0) ? 1 : ((v < 0.0) ? -1 : 0);
        }
        default:
            return 0;
    }
}

}  // namespace

const Metadata& predIsZero(const Metadata& node, NodeStack& stack, NodePool& pool) {
    switch(node.type){
        case TypeZero:
        case TypeLiteralMatrixZero:
            return TRUE;

        case TypeIntNativePos:
        case TypeIntNativeNeg:
        case TypeIntBig:
        case TypeRatNativePos:
        case TypeRatNativeNeg:
        case TypeRatBig:
        case TypeLiteralPi:
        case TypeLiteralE:
        case TypeLiteralMatrixIdentity:
        case TypeFactorial:
            return FALSE;

        case TypeFloat:
            return (FloatNode::downcast(node).payload == 0.0) ? TRUE : FALSE;

        case TypeScalarPower: {
            const BinaryNode& p = BinaryNode::downcast(node);
            if(p.lhs == &E) return FALSE;
            const int exp_sgn = numericConstantSign(*p.rhs);
            if(exp_sgn > 0) return predIsZero(*p.lhs, stack, pool);
            if(exp_sgn < 0) return FALSE;
            break;
        }

        case TypeScalarMul: {
            const NaryNode& mul = NaryNode::downcast(node);
            auto f = stack.frame();
            for(const Metadata* kid : mul.kids()){
                const Metadata& kz = predIsZero(*kid, stack, pool);
                if(&kz == &TRUE) return TRUE;
                if(&kz != &FALSE) f.push(kz);
            }
            if(f.empty()) return FALSE;
            return logicalOr(f, pool);
        }

        case TypeScalarFrac: {
            const BinaryNode& fr = BinaryNode::downcast(node);
            return predIsZero(*fr.lhs, stack, pool);
        }

        case TypeMatrixScalarMul: {
            const BinaryNode& sm = BinaryNode::downcast(node);
            return logicalOr(predIsZero(*sm.lhs, stack, pool), predIsZero(*sm.rhs, stack, pool), pool);
        }

        default:
            break;
    }

    return Unary::memoiseUnary<TypePredEqZero>(node, pool);
}

const Metadata& predIsNonPositive(const Metadata& node, NodeStack& stack, NodePool& pool) {
    switch(node.type){
        case TypeZero:
            return TRUE;

        case TypeIntNativePos:
        case TypeRatNativePos:
        case TypeLiteralPi:
        case TypeLiteralE:
        case TypeFactorial:
            return FALSE;

        case TypeIntNativeNeg:
        case TypeRatNativeNeg:
            return TRUE;

        case TypeIntBig:
            return (mpz_sgn(&BigIntegerNode::downcast(node).payload) <= 0) ? TRUE : FALSE;

        case TypeRatBig:
            return (mpq_sgn(&BigRationalNode::downcast(node).payload) <= 0) ? TRUE : FALSE;

        case TypeFloat:
            return (FloatNode::downcast(node).payload <= 0.0) ? TRUE : FALSE;

        case TypeScalarPower: {
            const BinaryNode& p = BinaryNode::downcast(node);
            if(p.lhs == &E) return FALSE;
            if(p.rhs->type == TypeIntNativePos){
                const uint64_t k = NativeIntegerNode::downcast(*p.rhs).payload;
                return (k % 2 == 0)
                    ? predIsZero(*p.lhs, stack, pool)
                    : predIsNonPositive(*p.lhs, stack, pool);
            }
            break;
        }

        case TypeScalarMul: {
            // Strip strictly positive numeric constant factors: (2*x <= 0) <=> (x <= 0)
            const NaryNode& mul = NaryNode::downcast(node);
            if(mul.nargs >= 2 && numericConstantSign(*mul.args[0]) > 0){
                if(mul.nargs == 2)
                    return predIsNonPositive(*mul.args[1], stack, pool);
                auto f = stack.frame();
                for(size_t i = 1; i < mul.nargs; ++i) f.push(*mul.args[i]);
                return predIsNonPositive(scalarMul(f, stack, pool), stack, pool);
            }
            break;
        }

        default:
            break;
    }

    return Unary::memoiseUnary<TypePredLeZero>(node, pool);
}

const Metadata& predIsNonZero(const Metadata& node, NodeStack& stack, NodePool& pool) {
    return logicalNot(predIsZero(node, stack, pool), pool);
}

const Metadata& predIsPositive(const Metadata& node, NodeStack& stack, NodePool& pool) {
    return logicalNot(predIsNonPositive(node, stack, pool), pool);
}

const Metadata& predIsNegative(const Metadata& node, NodeStack& stack, NodePool& pool) {
    const Metadata& le = predIsNonPositive(node, stack, pool);
    if(&le == &FALSE) return FALSE;
    const Metadata& eq = predIsZero(node, stack, pool);
    if(&eq == &TRUE) return FALSE;
    return logicalAnd(le, logicalNot(eq, pool), pool);
}

const Metadata& predMatrixSingular(const Metadata& mat, NodeStack& stack, NodePool& pool) {
    if(&mat == &MATRIXZERO) return TRUE;
    if(&mat == &MATRIXIDENTITY) return FALSE;
    return predIsZero(matrixDet(mat, stack, pool), stack, pool);
}

const Metadata& peekNanConditions(NodeStack& stack, NodePool& pool) {
    const auto entries = stack.nanConditions();
    if(entries.empty()) return FALSE;
    if(entries.size() == 1) return *entries[0].condition;

    auto f = stack.frame();
    for(const NanConditionEntry& e : entries){
        if(e.condition == &TRUE) return TRUE;
        f.push(*e.condition);
    }
    return logicalOr(f, pool);
}

const Metadata& finaliseNanConditions(NodeStack& stack, NodePool& pool) {
    const Metadata& res = peekNanConditions(stack, pool);
    stack.clearNanConditions();
    return res;
}

const Metadata& nanConditionsForReason(NanReason reason, NodeStack& stack, NodePool& pool) {
    const auto entries = stack.nanConditions();
    if(entries.empty()) return FALSE;

    auto f = stack.frame();
    for(const NanConditionEntry& e : entries){
        if(e.reason != reason) continue;
        if(e.condition == &TRUE) return TRUE;
        f.push(*e.condition);
    }
    if(f.empty()) return FALSE;
    if(f.size() == 1) return *f[0];
    return logicalOr(f, pool);
}

}  // namespace Node

}  // namespace KiCAS2
