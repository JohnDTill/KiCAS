#include "ki_cas_trigonometry.h"

#include "ki_cas_node_binary.h"
#include "ki_cas_node_floats.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_nary.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_rationals.h"
#include "ki_cas_node_unary.h"
#include "ki_cas_scalar_algebra.h"
#include "ki_cas_static_compound_nodes.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace KiCAS2 {

namespace Node {

namespace {

bool isNegativeNumber(const Metadata& n) noexcept {
    switch(n.type){
        case TypeIntNativeNeg:
        case TypeRatNativeNeg:
            return true;
        case TypeIntBig:
            return mpz_sgn(&BigIntegerNode::downcast(n).payload) < 0;
        case TypeRatBig:
            return mpq_sgn(&BigRationalNode::downcast(n).payload) < 0;
        case TypeFloat:
            return FloatNode::downcast(n).payload < 0.0;
        default:
            return false;
    }
}

/// Return true if `term` is `PI` or `exact_num * PI`, writing the numeric phase coefficient to `out_phase`.
bool extractPiPhaseTerm(const Metadata& term, const Metadata*& out_phase) noexcept {
    if(&term == &PI){
        out_phase = &Integer::getStaticMemoisedPositive(1).metadata;
        return true;
    }
    if(term.type == TypeScalarMul){
        const NaryNode& mul = NaryNode::downcast(term);
        if(mul.nargs == 2){
            if(mul.args[1] == &PI && isExactNumber(mul.args[0]->type)){
                out_phase = mul.args[0];
                return true;
            }
            if(mul.args[0] == &PI && isExactNumber(mul.args[1]->type)){
                out_phase = mul.args[1];
                return true;
            }
        }
    }
    return false;
}

/// Return true if `term` has a negative leading numeric coefficient.
bool termHasNegativeCoeff(const Metadata& term) noexcept {
    if(isNumber(term.type)) return isNegativeNumber(term);
    if(term.type == TypeScalarMul){
        const NaryNode& mul = NaryNode::downcast(term);
        if(isNumber(mul.args[0]->type)) return isNegativeNumber(*mul.args[0]);
    }
    return false;
}

/// Compare two non-`PI` terms of a canonical `TypeScalarAdd` by their non-numeric factor sets,
/// independent of unordered `TypeScalarMul` child order. Returns true if `a` < `b`.
bool termVarLess(const Metadata& a, const Metadata& b) {
    auto singleKey = [](const Metadata& t, bool& is_multi) noexcept -> uint32_t {
        if(isNumber(t.type)){
            is_multi = false;
            return Integer::getStaticMemoisedPositive(1).metadata.index;
        }
        if(t.type == TypeScalarMul){
            const NaryNode& m = NaryNode::downcast(t);
            const size_t start = isNumber(m.args[0]->type) ? 1 : 0;
            if(m.nargs - start == 1){
                is_multi = false;
                return m.args[start]->index;
            }
            is_multi = true;
            uint32_t min_idx = std::numeric_limits<uint32_t>::max();
            for(size_t i = start; i < m.nargs; ++i)
                min_idx = std::min(min_idx, m.args[i]->index);
            return min_idx;
        }
        is_multi = false;
        return t.index;
    };

    bool a_multi = false;
    bool b_multi = false;
    const uint32_t ka = singleKey(a, a_multi);
    const uint32_t kb = singleKey(b, b_multi);
    if(ka != kb) return ka < kb;
    if(!a_multi && !b_multi) return false;

    struct SortedIdxBuf {
        std::array<uint32_t, 16> small;
        std::vector<uint32_t> big;
        uint32_t* ptr = nullptr;
        size_t len = 0;

        void fill(const Metadata& t) {
            if(t.type == TypeScalarMul){
                const NaryNode& m = NaryNode::downcast(t);
                const size_t start = isNumber(m.args[0]->type) ? 1 : 0;
                len = m.nargs - start;
                if(len > small.size()) [[unlikely]] {
                    big.resize(len);
                    ptr = big.data();
                }else{
                    ptr = small.data();
                }
                for(size_t i = 0; i < len; ++i) ptr[i] = m.args[start + i]->index;
                std::sort(ptr, ptr + len);
            }else{
                ptr = small.data();
                len = 1;
                ptr[0] = isNumber(t.type)
                    ? Integer::getStaticMemoisedPositive(1).metadata.index
                    : t.index;
            }
        }
    };

    SortedIdxBuf va, vb;
    va.fill(a);
    vb.fill(b);
    return std::lexicographical_compare(va.ptr, va.ptr + va.len, vb.ptr, vb.ptr + vb.len);
}

/// Canonical sign rule for even/odd trig arguments:
/// pick the smallest-key non-`PI` term and negate the whole expression iff its coefficient is negative.
bool shouldNegateTrigArg(const Metadata& in) {
    switch(in.type){
        case TypeIntNativeNeg:
        case TypeRatNativeNeg:
            return true;
        case TypeIntBig:
        case TypeRatBig:
        case TypeFloat:
            return isNegativeNumber(in);
        case TypeScalarMul: {
            const Metadata* unused_phase = nullptr;
            if(extractPiPhaseTerm(in, unused_phase)) return false;
            return termHasNegativeCoeff(in);
        }
        case TypeScalarFrac:
            return shouldNegateTrigArg(*BinaryNode::downcast(in).lhs);
        case TypeScalarAdd: {
            const NaryNode& add = NaryNode::downcast(in);
            const Metadata* min_term = nullptr;
            const Metadata* unused_phase = nullptr;
            for(const Metadata* term : add.kids()){
                if(extractPiPhaseTerm(*term, unused_phase)) continue;
                if(min_term == nullptr || termVarLess(*term, *min_term))
                    min_term = term;
            }
            if(min_term == nullptr) return false;
            return termHasNegativeCoeff(*min_term);
        }
        default:
            return false;
    }
}

/// Reduce a rational/integer coefficient of `PI` to `[0, 1)` (corresponding to `[0, π)`),
/// setting `shift_by_half_period` iff the reduction shifted by an odd multiple of `π`.
const Metadata& getCanonicalPhase(const Metadata& phase, bool& shift_by_half_period, NodePool& pool) {
    shift_by_half_period = false;
    const Metadata& zero = Integer::getStaticMemoisedPositive(0);

    switch(phase.type){
        case TypeZero:
            return zero;
        case TypeIntNativePos:
        case TypeIntNativeNeg:
            shift_by_half_period = (NativeIntegerNode::downcast(phase).payload & 1ULL) != 0;
            return zero;
        case TypeIntBig:
            shift_by_half_period = mpz_odd_p(&BigIntegerNode::downcast(phase).payload) != 0;
            return zero;
        case TypeRatNativePos: {
            const NativeRational r = NativeRationalNode::downcast(phase).payload;
            if(r.num < r.den) return phase;
            const uint64_t q = r.num / r.den;
            const uint64_t rem = r.num % r.den;
            ASSERT(rem != 0);
            shift_by_half_period = (q & 1ULL) != 0;
            return Rational::memoiseRationalPositiveAlreadyReduced(NativeRational(rem, r.den), pool);
        }
        case TypeRatNativeNeg: {
            const NativeRational r = NativeRationalNode::downcast(phase).payload;
            const uint64_t q = r.num / r.den;
            const uint64_t rem = r.num % r.den;
            ASSERT(rem != 0);
            // -(q + rem/den) = -(q + 1) + (den - rem)/den
            shift_by_half_period = (q & 1ULL) == 0;
            return Rational::memoiseRationalPositiveAlreadyReduced(NativeRational(r.den - rem, r.den), pool);
        }
        case TypeRatBig: {
            const __mpq_struct& bq = BigRationalNode::downcast(phase).payload;
            if(mpz_sgn(&bq._mp_num) > 0 && mpz_cmp(&bq._mp_num, &bq._mp_den) < 0)
                return phase;

            mpz_t q, r;
            mpz_init(q);
            mpz_init(r);
            mpz_fdiv_qr(q, r, &bq._mp_num, &bq._mp_den);
            shift_by_half_period = mpz_odd_p(q) != 0;
            mpz_clear(q);

            mpq_t out;
            out->_mp_num = *r;  // Transfer ownership of `r`
            mpz_init_set(mpq_denref(out), &bq._mp_den);
            return Rational::memoiseRatWithOwnership(*out, pool);
        }
        default:
            ASSERT(false);
            return zero;
    }
}

/// Evaluate `cos(canonical_phase * π)` with optional sign flip (`shift_by_half_period`),
/// where `canonical_phase` is already reduced to `[0, 1)`.
/// `arg_in` is only used if `phase_unchanged` is true and no closed form applies.
const Metadata& exactCosine(
    const Metadata& arg_in,
    const Metadata& canonical_phase,
    bool phase_unchanged,
    bool flip_sign,
    NodeStack& stack,
    NodePool& pool) {
    if(canonical_phase.type == TypeZero)
        return flip_sign ? Integer::getStaticMemoisedNegative(1) : Integer::getStaticMemoisedPositive(1);

    if(canonical_phase.type == TypeRatNativePos){
        NativeRational r = NativeRationalNode::downcast(canonical_phase).payload;

        // Reflect second quadrant (π/2, π) into [0, π/2] via cos(π - θ) = -cos(θ).
        // Avoid 2 * r.num overflow by checking r.num > r.den - r.num.
        bool reflected = false;
        if(r.num > r.den - r.num){
            flip_sign = !flip_sign;
            r.num = r.den - r.num;
            reflected = true;
        }

        // Exact unnested closed forms for rational multiples of π in [0, π/2] (all statically memoised).
        switch(r.den){
            case 2:
                ASSERT(r.num == 1);
                return Integer::getStaticMemoisedPositive(0);
            case 3:
                ASSERT(r.num == 1);
                return flip_sign
                    ? Rational::getStaticMemoisedNegative(1, 2)
                    : Rational::getStaticMemoisedPositive(1, 2);
            case 4:
                ASSERT(r.num == 1);
                return flip_sign ? NEG_SQRT_1_2.metadata : SQRT_1_2.metadata;
            case 5:
                if(r.num == 1)
                    return flip_sign ? NEG_COS_PI_OVER_5.metadata : COS_PI_OVER_5.metadata;
                ASSERT(r.num == 2);
                return flip_sign ? NEG_COS_TWO_PI_OVER_5.metadata : COS_TWO_PI_OVER_5.metadata;
            case 6:
                ASSERT(r.num == 1);
                return flip_sign ? NEG_SQRT_3_4.metadata : SQRT_3_4.metadata;
            case 12:
                if(r.num == 1)
                    return flip_sign ? NEG_COS_PI_OVER_12.metadata : COS_PI_OVER_12.metadata;
                ASSERT(r.num == 5);
                return flip_sign ? NEG_COS_FIVE_PI_OVER_12.metadata : COS_FIVE_PI_OVER_12.metadata;
            default: {
                const Metadata* arg = &arg_in;
                if(reflected){
                    const Metadata& ref_phase = Rational::memoiseRationalPositiveAlreadyReduced(r, pool);
                    const Metadata* pair[2] = {&ref_phase, &PI};
                    arg = &Nary::memoiseNaryUnordered<TypeScalarMul>(std::span<const Metadata* const>(pair, 2), pool).metadata;
                }else if(!phase_unchanged){
                    const Metadata* pair[2] = {&canonical_phase, &PI};
                    arg = &Nary::memoiseNaryUnordered<TypeScalarMul>(std::span<const Metadata* const>(pair, 2), pool).metadata;
                }
                const Metadata& ans = Unary::memoiseUnary<TypeCos>(*arg, pool);
                return flip_sign ? scalarNeg(ans, stack, pool) : ans;
            }
        }
    }

    if(canonical_phase.type == TypeRatBig){
        const __mpq_struct& bq = BigRationalNode::downcast(canonical_phase).payload;
        mpz_t diff;
        mpz_init(diff);
        mpz_sub(diff, &bq._mp_den, &bq._mp_num);

        const Metadata* arg = &arg_in;
        if(mpz_cmp(&bq._mp_num, diff) > 0){
            flip_sign = !flip_sign;
            mpq_t ref;
            ref->_mp_num = *diff;  // Transfer ownership of `diff`
            mpz_init_set(mpq_denref(ref), &bq._mp_den);
            const Metadata& ref_phase = Rational::memoiseRatWithOwnership(*ref, pool);
            const Metadata* pair[2] = {&ref_phase, &PI};
            arg = &Nary::memoiseNaryUnordered<TypeScalarMul>(std::span<const Metadata* const>(pair, 2), pool).metadata;
        }else{
            mpz_clear(diff);
            if(!phase_unchanged){
                const Metadata* pair[2] = {&canonical_phase, &PI};
                arg = &Nary::memoiseNaryUnordered<TypeScalarMul>(std::span<const Metadata* const>(pair, 2), pool).metadata;
            }
        }

        const Metadata& ans = Unary::memoiseUnary<TypeCos>(*arg, pool);
        return flip_sign ? scalarNeg(ans, stack, pool) : ans;
    }

    ASSERT(false);
    return Unary::memoiseUnary<TypeCos>(arg_in, pool);
}

/// Return true if `node` is `π/2`.
bool isPiOverTwo(const Metadata& node) noexcept {
    return &node == &PI_OVER_2.metadata;
}

/// Return true if `node` is `-π/2`.
bool isNegPiOverTwo(const Metadata& node) noexcept {
    return &node == &NEG_PI_OVER_2.metadata;
}

/// Evaluate `cos(in)` where `in` contains a `PI` term with exact numeric coefficient `phase`.
const Metadata& cosWithPhase(
    const Metadata& in_arg,
    const Metadata& phase,
    size_t phase_term_idx,
    bool phase_only,
    NodeStack& stack,
    NodePool& pool) {
    bool shift_by_half_period = false;
    const Metadata& canonical_phase = getCanonicalPhase(phase, shift_by_half_period, pool);

    if(phase_only)
        return exactCosine(in_arg, canonical_phase, &canonical_phase == &phase, shift_by_half_period, stack, pool);

    const Metadata* in = &in_arg;
    if(&canonical_phase != &phase){
        // Direct phase-term replacement in the canonical TypeScalarAdd (avoids sub + mul + add).
        const NaryNode& add = NaryNode::downcast(in_arg);
        if(canonical_phase.type == TypeZero){
            if(add.nargs == 2){
                in = add.args[1 - phase_term_idx];
            }else{
                auto frame = stack.frame();
                for(size_t i = 0; i < add.nargs; ++i)
                    if(i != phase_term_idx) frame.push(*add.args[i]);
                in = &Nary::memoiseNaryUnordered<TypeScalarAdd>(frame.span(), pool).metadata;
            }
        }else{
            const Metadata* pair[2] = {&canonical_phase, &PI};
            const Metadata& new_phase_term = Nary::memoiseNaryUnordered<TypeScalarMul>(
                std::span<const Metadata* const>(pair, 2), pool);
            auto frame = stack.frame();
            for(size_t i = 0; i < add.nargs; ++i)
                frame.push(i == phase_term_idx ? new_phase_term : *add.args[i]);
            in = &Nary::memoiseNaryUnordered<TypeScalarAdd>(frame.span(), pool).metadata;
        }
    }

    const Metadata& one = Integer::getStaticMemoisedPositive(1);
    const Metadata& two = Integer::getStaticMemoisedPositive(2);
    const Metadata* result = nullptr;

    if(in->type == TypeArccos){
        result = &UnaryNode::getChild(*in);
    }else if(in->type == TypeArctan){
        // cos(arctan(u)) = 1 / √(1 + u²)
        const Metadata& u = UnaryNode::getChild(*in);
        result = &scalarReciprocal(scalarSqrt(scalarAdd(one, scalarPow(u, two, stack, pool), stack, pool), stack, pool), stack, pool);
    }else if(in->type == TypeScalarAdd && NaryNode::downcast(*in).nargs == 2){
        const NaryNode& add = NaryNode::downcast(*in);
        const Metadata* other = isPiOverTwo(*add.args[0]) ? add.args[1]
                              : (isPiOverTwo(*add.args[1]) ? add.args[0] : nullptr);
        if(other && other->type == TypeArccos){
            // cos(arccos(u) + π/2) = -sin(arccos(u)) = -√(1 - u²)
            const Metadata& u = UnaryNode::getChild(*other);
            result = &scalarNeg(scalarSqrt(scalarSub(one, scalarPow(u, two, stack, pool), stack, pool), stack, pool), stack, pool);
        }else if(other && other->type == TypeArctan){
            // cos(arctan(u) + π/2) = -sin(arctan(u)) = -u / √(1 + u²)
            const Metadata& u = UnaryNode::getChild(*other);
            const Metadata& denom = scalarSqrt(scalarAdd(one, scalarPow(u, two, stack, pool), stack, pool), stack, pool);
            result = &scalarNeg(scalarDiv(u, denom, stack, pool), stack, pool);
        }else{
            result = &Unary::memoiseUnary<TypeCos>(*in, pool).metadata;
        }
    }else{
        result = &Unary::memoiseUnary<TypeCos>(*in, pool).metadata;
    }

    return shift_by_half_period ? scalarNeg(*result, stack, pool) : *result;
}

}  // namespace

const Metadata& scalarCos(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(std::cos(FloatNode::downcast(arg).payload), pool);

    // Single-pass handling for TypeScalarAdd (hot path for every sin(x) = -cos(x + π/2)):
    // finds both the canonical sign term and any PI phase term in one scan.
    if(arg.type == TypeScalarAdd){
        const NaryNode& add = NaryNode::downcast(arg);
        const Metadata* min_term = nullptr;
        const Metadata* phase = nullptr;
        size_t phase_idx = add.nargs;
        for(size_t i = 0; i < add.nargs; ++i){
            const Metadata* term = add.args[i];
            const Metadata* p = nullptr;
            if(extractPiPhaseTerm(*term, p)){
                if(phase == nullptr){
                    phase = p;
                    phase_idx = i;
                }
                continue;
            }
            if(min_term == nullptr || termVarLess(*term, *min_term))
                min_term = term;
        }
        if(min_term != nullptr && termHasNegativeCoeff(*min_term)){
            const Metadata& neg_arg = scalarNeg(arg, stack, pool);
            if(phase != nullptr && neg_arg.type == TypeScalarAdd){
                const NaryNode& nadd = NaryNode::downcast(neg_arg);
                const Metadata* nphase = nullptr;
                for(size_t i = 0; i < nadd.nargs; ++i){
                    if(extractPiPhaseTerm(*nadd.args[i], nphase))
                        return cosWithPhase(neg_arg, *nphase, i, /*phase_only=*/false, stack, pool);
                }
            }
            return Unary::memoiseUnary<TypeCos>(neg_arg, pool);
        }
        if(phase != nullptr)
            return cosWithPhase(arg, *phase, phase_idx, /*phase_only=*/false, stack, pool);
        return Unary::memoiseUnary<TypeCos>(arg, pool);
    }

    const Metadata* in = &arg;
    if(shouldNegateTrigArg(*in))
        in = &scalarNeg(*in, stack, pool);

    switch(in->type){
        case TypeZero:
            return Integer::getStaticMemoisedPositive(1);
        case TypeLiteralPi:
            return Integer::getStaticMemoisedNegative(1);
        case TypeArccos:
            return UnaryNode::getChild(*in);
        case TypeArctan: {
            const Metadata& u = UnaryNode::getChild(*in);
            const Metadata& one = Integer::getStaticMemoisedPositive(1);
            const Metadata& two = Integer::getStaticMemoisedPositive(2);
            return scalarReciprocal(
                scalarSqrt(scalarAdd(one, scalarPow(u, two, stack, pool), stack, pool), stack, pool),
                stack, pool);
        }
        case TypeScalarMul: {
            const Metadata* phase = nullptr;
            if(extractPiPhaseTerm(*in, phase))
                return cosWithPhase(*in, *phase, 0, /*phase_only=*/true, stack, pool);
            break;
        }
        default:
            break;
    }

    return Unary::memoiseUnary<TypeCos>(*in, pool);
}

const Metadata& scalarSin(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(std::sin(FloatNode::downcast(arg).payload), pool);
    // sin(x) = -cos(x + π/2), keeping phase in canonical [0, π) without an extra shift pass.
    return scalarNeg(scalarCos(scalarAdd(arg, PI_OVER_2, stack, pool), stack, pool), stack, pool);
}

const Metadata& scalarTan(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(std::tan(FloatNode::downcast(arg).payload), pool);
    return scalarDiv(scalarSin(arg, stack, pool), scalarCos(arg, stack, pool), stack, pool);
}

const Metadata& scalarSec(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(1.0 / std::cos(FloatNode::downcast(arg).payload), pool);
    return scalarReciprocal(scalarCos(arg, stack, pool), stack, pool);
}

const Metadata& scalarCsc(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(1.0 / std::sin(FloatNode::downcast(arg).payload), pool);
    return scalarReciprocal(scalarSin(arg, stack, pool), stack, pool);
}

const Metadata& scalarCot(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(1.0 / std::tan(FloatNode::downcast(arg).payload), pool);
    return scalarDiv(scalarCos(arg, stack, pool), scalarSin(arg, stack, pool), stack, pool);
}

const Metadata& scalarArccos(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(std::acos(FloatNode::downcast(arg).payload), pool);

    // Principal-branch symbolic inverse (analogous to sqrt(x^2) -> x).
    if(arg.type == TypeCos) return UnaryNode::getChild(arg);
    if(&arg == &Integer::getStaticMemoisedPositive(0).metadata) return PI_OVER_2;
    if(&arg == &Integer::getStaticMemoisedPositive(1).metadata) return Integer::getStaticMemoisedPositive(0);
    if(&arg == &Rational::getStaticMemoisedPositive(1, 2)) return PI_OVER_3;
    if(&arg == &SQRT_1_2.metadata) return PI_OVER_4;
    if(&arg == &SQRT_3_4.metadata) return PI_OVER_6;
    if(&arg == &COS_PI_OVER_5.metadata) return PI_OVER_5;
    if(&arg == &COS_TWO_PI_OVER_5.metadata) return TWO_PI_OVER_5;
    if(&arg == &COS_PI_OVER_12.metadata) return PI_OVER_12;
    if(&arg == &COS_FIVE_PI_OVER_12.metadata) return FIVE_PI_OVER_12;
    if(&arg == &NEG_COS_PI_OVER_5.metadata) return scalarSub(PI, PI_OVER_5, stack, pool);
    if(&arg == &NEG_COS_TWO_PI_OVER_5.metadata) return scalarSub(PI, TWO_PI_OVER_5, stack, pool);
    if(&arg == &NEG_COS_PI_OVER_12.metadata) return scalarSub(PI, PI_OVER_12, stack, pool);
    if(&arg == &NEG_COS_FIVE_PI_OVER_12.metadata) return scalarSub(PI, FIVE_PI_OVER_12, stack, pool);

    if(shouldNegateTrigArg(arg))
        return scalarSub(PI, scalarArccos(scalarNeg(arg, stack, pool), stack, pool), stack, pool);

    return Unary::memoiseUnary<TypeArccos>(arg, pool);
}

const Metadata& scalarArcsin(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(std::asin(FloatNode::downcast(arg).payload), pool);
    return scalarSub(PI_OVER_2, scalarArccos(arg, stack, pool), stack, pool);
}

const Metadata& scalarArctan(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(std::atan(FloatNode::downcast(arg).payload), pool);
    if(shouldNegateTrigArg(arg))
        return scalarNeg(scalarArctan(scalarNeg(arg, stack, pool), stack, pool), stack, pool);

    if(&arg == &Integer::getStaticMemoisedPositive(0).metadata) return Integer::getStaticMemoisedPositive(0);
    if(&arg == &Integer::getStaticMemoisedPositive(1).metadata) return PI_OVER_4;
    if(&arg == &SQRT_3.metadata) return PI_OVER_3;
    if(&arg == &SQRT_1_3.metadata) return PI_OVER_6;

    if(arg.type == TypeScalarFrac){
        const BinaryNode& f = BinaryNode::downcast(arg);
        if(f.lhs->type == TypeCos && f.rhs->type == TypeCos){
            const Metadata& a = UnaryNode::getChild(*f.lhs);
            const Metadata& b = UnaryNode::getChild(*f.rhs);
            const Metadata& diff = scalarSub(a, b, stack, pool);
            // cos(b + π/2) / cos(b) = -tan(b) ⇒ arctan(...) = -b
            if(isPiOverTwo(diff))
                return scalarNeg(b, stack, pool);
            // cos(a) / cos(a + π/2) = -cot(a) = tan(a - π/2) ⇒ arctan(...) = a - π/2
            if(isNegPiOverTwo(diff))
                return scalarSub(a, PI_OVER_2, stack, pool);
        }
    }

    return Unary::memoiseUnary<TypeArctan>(arg, pool);
}

const Metadata& scalarArccot(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat){
        constexpr double kPiOver2 = 1.57079632679489661923132169163975144;
        return Float::memoiseFloat(kPiOver2 - std::atan(FloatNode::downcast(arg).payload), pool);
    }
    return scalarSub(PI_OVER_2, scalarArctan(arg, stack, pool), stack, pool);
}

const Metadata& scalarArcsec(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(std::acos(1.0 / FloatNode::downcast(arg).payload), pool);
    return scalarArccos(scalarReciprocal(arg, stack, pool), stack, pool);
}

const Metadata& scalarArccsc(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    if(arg.type == TypeFloat)
        return Float::memoiseFloat(std::asin(1.0 / FloatNode::downcast(arg).payload), pool);
    return scalarArcsin(scalarReciprocal(arg, stack, pool), stack, pool);
}

const Metadata& scalarCosPowerReduction(
    const Metadata& cos_arg, uint64_t n, NodeStack& stack, NodePool& pool) {
    ASSERT(n >= 2);
    const Metadata& half = Rational::getStaticMemoisedPositive(1, 2);

    if(n == 2){
        // cos²(θ) = 1/2 + (1/2)*cos(2θ)
        const Metadata& two_arg = scalarMul(Integer::getStaticMemoisedPositive(2), cos_arg, stack, pool);
        return scalarAdd(half, scalarMul(half, scalarCos(two_arg, stack, pool), stack, pool), stack, pool);
    }

    // Direct O(n) cosine power-reduction formula for n <= 60 (exact in uint64_t):
    //   odd  n = 2m+1: 1/2^(n-1) * Σ_{k=0..m}   C(n,k) * cos((n-2k)θ)
    //   even n = 2m:   C(n,m)/2^n + 1/2^(n-1) * Σ_{k=0..m-1} C(n,k) * cos((n-2k)θ)
    if(n <= 60){
        const uint64_t denom_half = 1ULL << (n - 1);
        const uint64_t half_n = n / 2;
        uint64_t binom = 1;  // C(n, 0)

        auto sum_frame = stack.frame();
        for(uint64_t k = 0; k < half_n; ++k){
            const Metadata& coeff = Rational::memoiseRationalPositive(NativeRational(binom, denom_half), pool);
            const Metadata& mult = Integer::memoiseIntPositive(n - 2 * k, pool);
            const Metadata& term = scalarMul(
                coeff,
                scalarCos(scalarMul(mult, cos_arg, stack, pool), stack, pool),
                stack, pool);
            sum_frame.push(term);
            binom = (binom * (n - k)) / (k + 1);
        }

        if((n & 1ULL) == 0){
            // Constant term: C(n, n/2) / 2^n
            const Metadata& const_term = Rational::memoiseRationalPositive(
                NativeRational(binom, denom_half << 1), pool);
            sum_frame.push(const_term);
        }else{
            // k = half_n term: C(n, half_n) / 2^(n-1) * cos(θ)
            const Metadata& coeff = Rational::memoiseRationalPositive(NativeRational(binom, denom_half), pool);
            sum_frame.push(scalarMul(coeff, scalarCos(cos_arg, stack, pool), stack, pool));
        }

        return scalarAdd(sum_frame, stack, pool);
    }

    // Fallback for n > 60: binary exponentiation via scalarMul (which applies product-to-sum).
    const Metadata* acc = &Integer::getStaticMemoisedPositive(1).metadata;
    const Metadata* cur = &scalarCos(cos_arg, stack, pool);
    uint64_t e = n;
    while(e > 0){
        if(e & 1) acc = &scalarMul(*acc, *cur, stack, pool);
        e >>= 1;
        if(e > 0) cur = &scalarMul(*cur, *cur, stack, pool);
    }
    return *acc;
}

}  // namespace Node

}  // namespace KiCAS2
