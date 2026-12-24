#include "ki_cas_exponential.h"

#include "ki_cas_big_num_wrapper.h"
#include "ki_cas_integer_factor.h"
#include "ki_cas_nan_conditions.h"
#include "ki_cas_node_binary.h"
#include "ki_cas_node_floats.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_nary.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_rationals.h"
#include "ki_cas_node_unary.h"
#include "ki_cas_polynomial_flint.h"
#include "ki_cas_scalar_algebra.h"

#include <flint/fmpz.h>
#include <flint/fmpz_factor.h>

#include <cmath>
#include <numeric>
#include <vector>

namespace KiCAS2 {

namespace Node {

namespace {

/// Expand `ln(n)` for a positive 64-bit integer `n` via prime factorisation.
const Metadata& naturalLogU64(uint64_t n, NodeStack& stack, NodePool& pool) {
    ASSERT(n >= 1);
    if(n == 1) return Integer::getStaticMemoisedPositive(0);

    // Zero-allocation fast path for n <= 255 using the compile-time SPF table.
    if(n < kSmallestPrimeFactor.size()){
        const uint32_t first_p = kSmallestPrimeFactor[n];
        if(first_p == n)
            return Unary::memoiseUnary<TypeLn>(Integer::memoiseIntPositive(n, pool), pool);

        auto sum_frame = stack.frame();
        uint32_t cur = static_cast<uint32_t>(n);
        while(cur > 1){
            const uint32_t p = kSmallestPrimeFactor[cur];
            uint32_t count = 0;
            do {
                cur /= p;
                ++count;
            } while(kSmallestPrimeFactor[cur] == p);
            const Metadata& ln_p = Unary::memoiseUnary<TypeLn>(Integer::memoiseIntPositive(p, pool), pool);
            if(count == 1){
                sum_frame.push(ln_p);
            }else{
                sum_frame.push(scalarMul(Integer::memoiseIntPositive(count, pool), ln_p, stack, pool));
            }
        }
        return scalarAdd(sum_frame, stack, pool);
    }

    PrimePower factors[kMaxU64PrimeFactors];
    const size_t nfac = factorU64(n, factors);
    if(nfac == 1 && factors[0].exp == 1)
        return Unary::memoiseUnary<TypeLn>(Integer::memoiseIntPositive(n, pool), pool);

    auto sum_frame = stack.frame();
    for(size_t i = 0; i < nfac; ++i){
        const auto [prime, count] = factors[i];
        const Metadata& ln_p = Unary::memoiseUnary<TypeLn>(Integer::memoiseIntPositive(prime, pool), pool);
        if(count == 1){
            sum_frame.push(ln_p);
        }else{
            sum_frame.push(scalarMul(Integer::memoiseIntPositive(count, pool), ln_p, stack, pool));
        }
    }
    return scalarAdd(sum_frame, stack, pool);
}

/// Expand `ln(n)` for a positive arbitrary-precision integer `n` via FLINT `fmpz_factor`.
const Metadata& naturalLogMpz(const mpz_t n, NodeStack& stack, NodePool& pool) {
    ASSERT(mpz_sgn(n) > 0);
    if(mpz_fits_ulong_p(n))
        return naturalLogU64(static_cast<uint64_t>(mpz_get_ui(n)), stack, pool);

    fmpz_t fn;
    fmpz_init(fn);
    fmpz_set_mpz(fn, n);

    fmpz_factor_t factors;
    fmpz_factor_init(factors);
    fmpz_factor(factors, fn);
    fmpz_clear(fn);

    auto sum_frame = stack.frame();
    for(slong i = 0; i < factors->num; ++i){
        const Metadata* prime_node;
        if(fmpz_sizeinbase(&factors->p[i], 2) <= 64){
            uint64_t prime = 0;
            if constexpr (sizeof(ulong) >= sizeof(uint64_t)){
                prime = static_cast<uint64_t>(fmpz_get_ui(&factors->p[i]));
            }else{
                mpz_t tmp;
                mpz_init(tmp);
                fmpz_get_mpz(tmp, &factors->p[i]);
                prime = mpz_get_u64(*tmp);
                mpz_clear(tmp);
            }
            prime_node = &Integer::memoiseIntPositive(prime, pool).metadata;
        }else{
            mpz_t pz;
            mpz_init(pz);
            fmpz_get_mpz(pz, &factors->p[i]);
            prime_node = &Integer::memoiseIntWithOwnership(*pz, pool);
        }
        const Metadata& ln_p = Unary::memoiseUnary<TypeLn>(*prime_node, pool);
        const uint64_t exp = static_cast<uint64_t>(factors->exp[i]);
        if(exp == 1){
            sum_frame.push(ln_p);
        }else{
            sum_frame.push(scalarMul(Integer::memoiseIntPositive(exp, pool), ln_p, stack, pool));
        }
    }

    fmpz_factor_clear(factors);
    return scalarAdd(sum_frame, stack, pool);
}

}  // namespace

const Metadata& scalarExp(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(std::exp(FloatNode::downcast(arg).payload), pool);
    return scalarPow(E, arg, stack, pool);
}

const Metadata& scalarLn(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    switch(arg.type){
        case TypeFloat: {
            const FloatingPoint v = FloatNode::downcast(arg).payload;
            if(v <= static_cast<FloatingPoint>(0.0))
                registerNanCondition(TRUE, NanReason::NonPositiveLogarithm, stack);
            return Float::memoiseFloat(std::log(v), pool);
        }
        case TypeZero:
        case TypeIntNativeNeg:
        case TypeRatNativeNeg:
            registerNanCondition(TRUE, NanReason::NonPositiveLogarithm, stack);
            break;
        case TypeLiteralE:
            return Integer::getStaticMemoisedPositive(1);
        case TypeIntNativePos:
            return naturalLogU64(NativeIntegerNode::downcast(arg).payload, stack, pool);
        case TypeIntBig: {
            const __mpz_struct& z = BigIntegerNode::downcast(arg).payload;
            if(mpz_sgn(&z) > 0) return naturalLogMpz(&z, stack, pool);
            registerNanCondition(TRUE, NanReason::NonPositiveLogarithm, stack);
            break;
        }
        case TypeRatNativePos: {
            const NativeRational r = NativeRationalNode::downcast(arg).payload;
            if(r.num == 1) return scalarNeg(naturalLogU64(r.den, stack, pool), stack, pool);
            return scalarSub(
                naturalLogU64(r.num, stack, pool),
                naturalLogU64(r.den, stack, pool),
                stack, pool);
        }
        case TypeRatBig: {
            const __mpq_struct& q = BigRationalNode::downcast(arg).payload;
            if(mpq_sgn(&q) > 0){
                if(mpz_cmp_ui(&q._mp_num, 1) == 0)
                    return scalarNeg(naturalLogMpz(&q._mp_den, stack, pool), stack, pool);
                return scalarSub(
                    naturalLogMpz(&q._mp_num, stack, pool),
                    naturalLogMpz(&q._mp_den, stack, pool),
                    stack, pool);
            }
            registerNanCondition(TRUE, NanReason::NonPositiveLogarithm, stack);
            break;
        }
        case TypeScalarPower: {
            const BinaryNode& bp = BinaryNode::downcast(arg);
            if(bp.lhs == &E) return *bp.rhs;  // ln(e^x) = x
            return scalarMul(*bp.rhs, scalarLn(*bp.lhs, stack, pool), stack, pool);
        }
        case TypeScalarMul: {
            const NaryNode& mul = NaryNode::downcast(arg);
            const Metadata& front = mul.front();
            auto isNegNum = [](const Metadata& m) noexcept -> bool {
                switch(m.type){
                    case TypeIntNativeNeg:
                    case TypeRatNativeNeg: return true;
                    case TypeIntBig: return mpz_sgn(&BigIntegerNode::downcast(m).payload) < 0;
                    case TypeRatBig: return mpq_sgn(&BigRationalNode::downcast(m).payload) < 0;
                    case TypeFloat: return FloatNode::downcast(m).payload < 0.0;
                    default: return false;
                }
            };
            // Avoid fabricating `ln(-1)` on real inputs (e.g. `ln(-x)` or `ln(-2*x)`):
            // leave `ln(-u)` unexpanded, and for `ln(-c * u)` with `c > 1` split out `ln(c) + ln(-u)`.
            if(isNegNum(front)){
                if(&front == &Integer::getStaticMemoisedNegative(1).metadata) break;
                const Metadata& mag = scalarNeg(front, stack, pool);
                const Metadata& neg_rest = scalarDiv(arg, mag, stack, pool);
                return scalarAdd(
                    scalarLn(mag, stack, pool),
                    Unary::memoiseUnary<TypeLn>(neg_rest, pool),
                    stack, pool);
            }
            auto sum_frame = stack.frame();
            for(const Metadata* factor : mul.kids())
                sum_frame.push(scalarLn(*factor, stack, pool));
            return scalarAdd(sum_frame, stack, pool);
        }
        case TypeScalarFrac: {
            const BinaryNode& f = BinaryNode::downcast(arg);
            // If canonical fraction normalisation negated both numerator and denominator
            // (e.g. (1 + x)/(1 - x) stored as (-1 - x)/(x - 1)), flip both signs back so
            // ln((-1 - x)/(x - 1)) expands to ln(1 + x) - ln(1 - x) rather than ln(-1 - x) - ln(x - 1).
            auto hasNegConstTerm = [](const Metadata& n) noexcept -> bool {
                auto isNegNum = [](const Metadata& m) noexcept -> bool {
                    switch(m.type){
                        case TypeIntNativeNeg:
                        case TypeRatNativeNeg: return true;
                        case TypeIntBig: return mpz_sgn(&BigIntegerNode::downcast(m).payload) < 0;
                        case TypeRatBig: return mpq_sgn(&BigRationalNode::downcast(m).payload) < 0;
                        default: return false;
                    }
                };
                if(isNegNum(n)) return true;
                if(n.type == TypeScalarAdd){
                    for(const Metadata* t : NaryNode::downcast(n).kids())
                        if(isExactNumber(t->type)) return isNegNum(*t);
                }
                return false;
            };
            if(hasNegConstTerm(*f.lhs) && hasNegConstTerm(*f.rhs)){
                return scalarSub(
                    scalarLn(scalarNeg(*f.lhs, stack, pool), stack, pool),
                    scalarLn(scalarNeg(*f.rhs, stack, pool), stack, pool),
                    stack, pool);
            }
            return scalarSub(scalarLn(*f.lhs, stack, pool), scalarLn(*f.rhs, stack, pool), stack, pool);
        }
        case TypeScalarAdd: {
            // Fast path for affine (degree 1) sums over native rationals/integers:
            // every affine polynomial is irreducible, so only positive rational content can factor out.
            {
                const NaryNode& add = NaryNode::downcast(arg);
                bool is_native_affine = true;
                uint64_t g_num = 0;
                uint64_t l_den = 1;
                for(const Metadata* term : add.kids()){
                    uint64_t tn = 1, td = 1;
                    if(term->type == TypeIntNativePos || term->type == TypeIntNativeNeg){
                        tn = NativeIntegerNode::downcast(*term).payload;
                    }else if(term->type == TypeRatNativePos || term->type == TypeRatNativeNeg){
                        const NativeRational r = NativeRationalNode::downcast(*term).payload;
                        tn = r.num;
                        td = r.den;
                    }else if(term->type == TypeScalarMul){
                        const NaryNode& m = NaryNode::downcast(*term);
                        if(m.nargs != 2 || m.args[1]->type == TypeScalarPower){
                            is_native_affine = false;
                            break;
                        }
                        const Metadata& c = *m.args[0];
                        if(c.type == TypeIntNativePos || c.type == TypeIntNativeNeg){
                            tn = NativeIntegerNode::downcast(c).payload;
                        }else if(c.type == TypeRatNativePos || c.type == TypeRatNativeNeg){
                            const NativeRational r = NativeRationalNode::downcast(c).payload;
                            tn = r.num;
                            td = r.den;
                        }else{
                            is_native_affine = false;
                            break;
                        }
                    }else if(term->type == TypeScalarPower || term->type == TypeIntBig ||
                             term->type == TypeRatBig || term->type == TypeFloat){
                        is_native_affine = false;
                        break;
                    }
                    g_num = (g_num == 0) ? tn : std::gcd(g_num, tn);
                    if(td != 1){
                        const uint64_t g = std::gcd(l_den, td);
                        const uint64_t mult = td / g;
                        if(l_den > std::numeric_limits<uint64_t>::max() / mult){
                            is_native_affine = false;
                            break;
                        }
                        l_den *= mult;
                    }
                }
                if(is_native_affine){
                    if(g_num == 1 && l_den == 1) break;  // Irreducible with unit content — skip FLINT!
                    const Metadata& c_node = (l_den == 1)
                        ? Integer::memoiseIntPositive(g_num, pool).metadata
                        : Rational::memoiseRationalPositive(NativeRational(g_num, l_den), pool);
                    const Metadata& scaled = scalarDiv(arg, c_node, stack, pool);
                    return scalarAdd(
                        scalarLn(c_node, stack, pool),
                        Unary::memoiseUnary<TypeLn>(scaled, pool),
                        stack, pool);
                }
            }

            // Re-entrancy guard: factoring produces irreducible ADD factors whose scalarLn
            // should memoise directly rather than re-running FLINT.
            thread_local bool in_ln_add_factor = false;
            if(in_ln_add_factor) break;
            struct Guard {
                bool& flag;
                ~Guard() { flag = false; }
            };
            in_ln_add_factor = true;
            Guard guard{in_ln_add_factor};
            if(const Metadata* factored = attemptPolynomialFactorForLn(arg, stack, pool))
                return *factored;
            break;
        }
        default:
            break;
    }

    return Unary::memoiseUnary<TypeLn>(arg, pool);
}

const Metadata& scalarLog(const Metadata& arg, const Metadata& base, NodeStack& stack, NodePool& pool) {
    return scalarDiv(scalarLn(arg, stack, pool), scalarLn(base, stack, pool), stack, pool);
}

const Metadata& scalarCosh(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(std::cosh(FloatNode::downcast(arg).payload), pool);
    return scalarMul(
        Rational::getStaticMemoisedPositive(1, 2),
        scalarAdd(scalarExp(arg, stack, pool), scalarExp(scalarNeg(arg, stack, pool), stack, pool), stack, pool),
        stack, pool);
}

const Metadata& scalarSinh(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(std::sinh(FloatNode::downcast(arg).payload), pool);
    return scalarMul(
        Rational::getStaticMemoisedPositive(1, 2),
        scalarSub(scalarExp(arg, stack, pool), scalarExp(scalarNeg(arg, stack, pool), stack, pool), stack, pool),
        stack, pool);
}

const Metadata& scalarTanh(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(std::tanh(FloatNode::downcast(arg).payload), pool);
    return scalarDiv(scalarSinh(arg, stack, pool), scalarCosh(arg, stack, pool), stack, pool);
}

const Metadata& scalarCoth(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(1.0 / std::tanh(FloatNode::downcast(arg).payload), pool);
    return scalarDiv(scalarCosh(arg, stack, pool), scalarSinh(arg, stack, pool), stack, pool);
}

const Metadata& scalarSech(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(1.0 / std::cosh(FloatNode::downcast(arg).payload), pool);
    return scalarReciprocal(scalarCosh(arg, stack, pool), stack, pool);
}

const Metadata& scalarCsch(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(1.0 / std::sinh(FloatNode::downcast(arg).payload), pool);
    return scalarReciprocal(scalarSinh(arg, stack, pool), stack, pool);
}

const Metadata& scalarArccosh(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(std::acosh(FloatNode::downcast(arg).payload), pool);
    const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
    const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
    return scalarLn(
        scalarAdd(arg, scalarSqrt(scalarSub(scalarPow(arg, _2, stack, pool), _1, stack, pool), stack, pool), stack, pool),
        stack, pool);
}

const Metadata& scalarArcsinh(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(std::asinh(FloatNode::downcast(arg).payload), pool);
    const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
    const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
    return scalarLn(
        scalarAdd(arg, scalarSqrt(scalarAdd(scalarPow(arg, _2, stack, pool), _1, stack, pool), stack, pool), stack, pool),
        stack, pool);
}

const Metadata& scalarArctanh(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(std::atanh(FloatNode::downcast(arg).payload), pool);
    const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
    return scalarMul(
        Rational::getStaticMemoisedPositive(1, 2),
        scalarLn(scalarDiv(scalarAdd(_1, arg, stack, pool), scalarSub(_1, arg, stack, pool), stack, pool), stack, pool),
        stack, pool);
}

const Metadata& scalarArccoth(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(std::atanh(1.0 / FloatNode::downcast(arg).payload), pool);
    const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
    return scalarMul(
        Rational::getStaticMemoisedPositive(1, 2),
        scalarLn(scalarDiv(scalarAdd(arg, _1, stack, pool), scalarSub(arg, _1, stack, pool), stack, pool), stack, pool),
        stack, pool);
}

const Metadata& scalarArcsech(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(std::acosh(1.0 / FloatNode::downcast(arg).payload), pool);
    const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
    const Metadata& _2 = Integer::getStaticMemoisedPositive(2);
    return scalarLn(
        scalarDiv(
            scalarAdd(_1, scalarSqrt(scalarSub(_1, scalarPow(arg, _2, stack, pool), stack, pool), stack, pool), stack, pool),
            arg, stack, pool),
        stack, pool);
}

const Metadata& scalarArccsch(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(std::asinh(1.0 / FloatNode::downcast(arg).payload), pool);
    const Metadata& _1 = Integer::getStaticMemoisedPositive(1);
    const Metadata& _N2 = Integer::getStaticMemoisedNegative(2);
    return scalarLn(
        scalarAdd(
            scalarReciprocal(arg, stack, pool),
            scalarSqrt(scalarAdd(scalarPow(arg, _N2, stack, pool), _1, stack, pool), stack, pool),
            stack, pool),
        stack, pool);
}

}  // namespace Node

}  // namespace KiCAS2
