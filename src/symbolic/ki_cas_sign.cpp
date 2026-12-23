#include "ki_cas_sign.h"

#include "ki_cas_node_binary.h"
#include "ki_cas_node_floats.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_nary.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_rationals.h"
#include "ki_cas_node_unary.h"
#include "ki_cas_scalar_algebra.h"

#include <cmath>

namespace KiCAS2 {

namespace Node {

const Metadata& scalarSgn(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    const Metadata& zero = Integer::getStaticMemoisedPositive(0);
    const Metadata& one = Integer::getStaticMemoisedPositive(1);
    const Metadata& neg_one = Integer::getStaticMemoisedNegative(1);

    switch(arg.type){
        case TypeZero:
            return zero;
        case TypeIntNativePos:
        case TypeRatNativePos:
        case TypeLiteralPi:
        case TypeLiteralE:
        case TypeFactorial:
            return one;
        case TypeIntNativeNeg:
        case TypeRatNativeNeg:
            return neg_one;
        case TypeIntBig: {
            const int s = mpz_sgn(&BigIntegerNode::downcast(arg).payload);
            return (s > 0) ? one : ((s < 0) ? neg_one : zero);
        }
        case TypeRatBig: {
            const int s = mpq_sgn(&BigRationalNode::downcast(arg).payload);
            return (s > 0) ? one : ((s < 0) ? neg_one : zero);
        }
        case TypeFloat: {
            const FloatingPoint v = FloatNode::downcast(arg).payload;
            if(std::isnan(v)) return arg;
            return (v > 0.0) ? one : ((v < 0.0) ? neg_one : zero);
        }
        case TypeSgn:
            return arg;  // Idempotent: sgn(sgn(x)) = sgn(x)
        case TypeScalarMul: {
            // Multiplicative: sgn(a * b) = sgn(a) * sgn(b)
            const NaryNode& mul = NaryNode::downcast(arg);
            auto prod_frame = stack.frame();
            for(const Metadata* factor : mul.kids())
                prod_frame.push(scalarSgn(*factor, stack, pool));
            return scalarMul(prod_frame, stack, pool);
        }
        case TypeScalarFrac: {
            // sgn(a / b) = sgn(a) * sgn(b)  (for b != 0)
            const BinaryNode& f = BinaryNode::downcast(arg);
            return scalarMul(scalarSgn(*f.lhs, stack, pool), scalarSgn(*f.rhs, stack, pool), stack, pool);
        }
        case TypeScalarPower: {
            const BinaryNode& bp = BinaryNode::downcast(arg);
            if(bp.lhs == &E) return one;  // e^x > 0 for real x
            if(bp.rhs->type == TypeIntNativePos || bp.rhs->type == TypeIntNativeNeg || bp.rhs->type == TypeIntBig){
                // sgn(x^n) = sgn(x)^n for integer n
                return scalarPow(scalarSgn(*bp.lhs, stack, pool), *bp.rhs, stack, pool);
            }
            if(bp.rhs->type == TypeRatNativePos || bp.rhs->type == TypeRatNativeNeg){
                const Metadata& base_sgn = scalarSgn(*bp.lhs, stack, pool);
                if(&base_sgn == &one) return one;
                const NativeRational r = NativeRationalNode::downcast(*bp.rhs).payload;
                if((r.den & 1ULL) != 0){
                    // Odd root of real number: sgn(x^(p/q)) = sgn(x)^p
                    return ((r.num & 1ULL) != 0)
                        ? base_sgn
                        : scalarPow(base_sgn, Integer::getStaticMemoisedPositive(2), stack, pool);
                }
            }
            break;
        }
        default:
            break;
    }

    return Unary::memoiseUnary<TypeSgn>(arg, pool);
}

const Metadata& scalarAbs(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(std::fabs(FloatNode::downcast(arg).payload), pool);
    return scalarMul(arg, scalarSgn(arg, stack, pool), stack, pool);
}

}  // namespace Node

}  // namespace KiCAS2
