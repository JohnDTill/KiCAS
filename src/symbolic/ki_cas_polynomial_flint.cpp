#include "ki_cas_polynomial_flint.h"

#include "ki_cas_big_num_wrapper.h"
#include "ki_cas_exponential.h"
#include "ki_cas_nan_conditions.h"
#include "ki_cas_node_binary.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_nary.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_rationals.h"
#include "ki_cas_scalar_algebra.h"

#if defined(_MSC_VER) && defined(_M_IX86)
// FLINT 3.6.0's longlong_msc_x86.h passes `ulong*` (`unsigned long*`) to MSVC's 32-bit
// `_addcarry_u32`/`_subborrow_u32`/`_udiv64`/`_div64` intrinsics which take `unsigned int*`
// (legal in C, hard C2664 error in C++).
#include <flint/longlong.h>
#undef _FLINT_ADC
#undef _FLINT_SBB
#undef _FLINT_DIV
#undef _FLINT_IDIV
#define _FLINT_ADC(_c, _a, _b, _out) \
    _addcarry_u32((_c), static_cast<unsigned int>(_a), static_cast<unsigned int>(_b), reinterpret_cast<unsigned int*>(_out))
#define _FLINT_SBB(_c, _a, _b, _out) \
    _subborrow_u32((_c), static_cast<unsigned int>(_a), static_cast<unsigned int>(_b), reinterpret_cast<unsigned int*>(_out))
#define _FLINT_DIV(_n1, _n0, _dx, _rp) \
    _udiv64((static_cast<unsigned __int64>(_n1) << 32) | static_cast<unsigned __int64>(_n0), static_cast<unsigned int>(_dx), reinterpret_cast<unsigned int*>(_rp))
#define _FLINT_IDIV(_n1, _n0, _dx, _rp) \
    _div64((static_cast<__int64>(_n1) << 32) | static_cast<__int64>(_n0), static_cast<int>(_dx), reinterpret_cast<int*>(_rp))
#endif

#include <flint/fmpq.h>
#include <flint/fmpq_mpoly.h>
#include <flint/fmpq_mpoly_factor.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>

#include <algorithm>
#include <array>
#include <limits>
#include <numeric>
#include <span>
#include <vector>

namespace KiCAS2 {

namespace Node {

namespace {

struct PolyVar {
    const Metadata* base;
    uint64_t lcm = 1;
    uint64_t bias = 0;  // Shift in units of `1 / lcm` to make all exponents non-negative.
};

struct FactorDecomp {
    const Metadata* base;
    uint64_t exp_num;
    uint64_t exp_den;
    bool neg = false;
};

/// Safe upper bound so `exp_num * (lcm / exp_den) + bias` never overflows or blows up dense `fmpq_poly`.
constexpr uint64_t kMaxPolyExp = 10000ULL;
constexpr uint64_t kMaxDensePolyDeg = 4096ULL;

/// Decompose a non-numeric factor into `(poly_base, ±exp_num / exp_den)` with `exp_num >= 1, exp_den >= 1`.
FactorDecomp decomposeFactor(const Metadata& factor, NodeStack& stack, NodePool& pool) {
    if(factor.type == TypeScalarPower){
        const BinaryNode& bp = BinaryNode::downcast(factor);
        if(bp.rhs->type == TypeIntNativePos || bp.rhs->type == TypeIntNativeNeg){
            const uint64_t k = NativeIntegerNode::downcast(*bp.rhs).payload;
            if(k <= kMaxPolyExp) return {bp.lhs, k, 1, bp.rhs->type == TypeIntNativeNeg};
        }else if(bp.rhs->type == TypeRatNativePos || bp.rhs->type == TypeRatNativeNeg){
            const NativeRational r = NativeRationalNode::downcast(*bp.rhs).payload;
            if(r.num <= kMaxPolyExp && r.den <= kMaxPolyExp)
                return {bp.lhs, r.num, r.den, bp.rhs->type == TypeRatNativeNeg};
        }else if(bp.rhs->type == TypeScalarMul){
            // x^(±c * rest) = (x^rest)^(±c) when c is a native int/rat.
            const NaryNode& mul = NaryNode::downcast(*bp.rhs);
            const Metadata& front = mul.front();
            if(front.type == TypeIntNativePos || front.type == TypeIntNativeNeg ||
               front.type == TypeRatNativePos || front.type == TypeRatNativeNeg){
                const bool is_neg = (front.type == TypeIntNativeNeg || front.type == TypeRatNativeNeg);
                uint64_t p = 1, q = 1;
                if(front.type == TypeIntNativePos || front.type == TypeIntNativeNeg){
                    p = NativeIntegerNode::downcast(front).payload;
                }else{
                    const NativeRational r = NativeRationalNode::downcast(front).payload;
                    p = r.num;
                    q = r.den;
                }
                if(p <= kMaxPolyExp && q <= kMaxPolyExp){
                    const Metadata& rest = (mul.nargs == 2)
                        ? mul.second()
                        : Nary::memoiseNaryUnordered<TypeScalarMul>(mul.kidsFrom2nd(), pool);
                    return {&scalarPow(*bp.lhs, rest, stack, pool), p, q, is_neg};
                }
            }
        }
    }
    return {&factor, 1, 1, false};
}

/// Small-buffer vector for polynomial variables/exponents (avoids heap allocs for <= 16 vars).
template<typename T, size_t InlineCap = 16>
struct SmallVec {
    std::array<T, InlineCap> inl{};
    std::vector<T> ext;
    size_t len = 0;

    bool empty() const noexcept { return len == 0; }
    size_t size() const noexcept { return len; }
    T* data() noexcept { return ext.empty() ? inl.data() : ext.data(); }
    const T* data() const noexcept { return ext.empty() ? inl.data() : ext.data(); }
    T& operator[](size_t i) noexcept { return data()[i]; }
    const T& operator[](size_t i) const noexcept { return data()[i]; }
    T* begin() noexcept { return data(); }
    T* end() noexcept { return data() + len; }
    const T* begin() const noexcept { return data(); }
    const T* end() const noexcept { return data() + len; }

    void push_back(const T& v) {
        if(ext.empty() && len < InlineCap){
            inl[len++] = v;
        }else{
            if(ext.empty()) ext.assign(inl.begin(), inl.begin() + static_cast<ptrdiff_t>(len));
            ext.push_back(v);
            ++len;
        }
    }

    void resize(size_t n) {
        if(n <= InlineCap && ext.empty()){
            len = n;
        }else{
            if(ext.empty()) ext.assign(inl.begin(), inl.begin() + static_cast<ptrdiff_t>(len));
            ext.resize(n);
            len = n;
        }
    }
};

struct FlintPolyState {
    SmallVec<PolyVar> vars;
    SmallVec<ulong> exp;
    bool abort = false;

    size_t findVar(const Metadata& base) const noexcept {
        for(size_t i = 0; i < vars.size(); ++i)
            if(vars[i].base == &base) return i;
        return vars.size();
    }

    size_t registerVar(const Metadata& base, uint64_t num, uint64_t den, bool neg) {
        const size_t idx = findVar(base);
        if(idx == vars.size()){
            vars.push_back(PolyVar{&base, den, neg ? num : 0});
            return idx;
        }
        PolyVar& v = vars[idx];
        const uint64_t next_lcm = std::lcm(v.lcm, den);
        if(next_lcm > kMaxPolyExp){
            abort = true;
            return 0;
        }
        if(next_lcm != v.lcm){
            v.bias *= (next_lcm / v.lcm);
            v.lcm = next_lcm;
        }
        if(neg){
            const uint64_t needed = num * (v.lcm / den);
            if(needed > v.bias) v.bias = needed;
        }
        return idx;
    }

    /// Reorder `vars` so roots-of-addition (`lcm >= 2 && base->type == TypeScalarAdd`)
    /// come last, ensuring `ORD_LEX` puts inner variables ahead of radical variables.
    void sortRootsLast() {
        std::stable_partition(vars.begin(), vars.end(), [](const PolyVar& v) {
            return !(v.lcm >= 2 && v.base->type == TypeScalarAdd);
        });
    }

    size_t lookupVar(const Metadata& base) const NOEXCEPT_IN_RELEASE {
        const size_t idx = findVar(base);
        ASSERT(idx < vars.size());
        return idx;
    }
};

void collectVarsFromExpr(const Metadata& expr, FlintPolyState& state, NodeStack& stack, NodePool& pool) {
    auto visitFactor = [&](const Metadata& f) {
        if(state.abort || isExactNumber(f.type)) return;
        if(f.type == TypeFloat){ state.abort = true; return; }
        const FactorDecomp d = decomposeFactor(f, stack, pool);
        state.registerVar(*d.base, d.exp_num, d.exp_den, d.neg);
    };
    auto visitTerm = [&](const Metadata& term) {
        if(state.abort || isExactNumber(term.type)) return;
        if(term.type == TypeFloat){ state.abort = true; return; }
        if(term.type == TypeScalarMul){
            for(const Metadata* f : NaryNode::downcast(term).kids()) visitFactor(*f);
        }else{
            visitFactor(term);
        }
    };

    if(expr.type == TypeScalarAdd){
        for(const Metadata* term : NaryNode::downcast(expr).kids()) visitTerm(*term);
    }else{
        visitTerm(expr);
    }
}

void setFmpzFromU64(fmpz_t out, uint64_t val, bool neg) {
    if(val <= static_cast<uint64_t>(std::numeric_limits<ulong>::max())){
        fmpz_set_ui(out, static_cast<ulong>(val));
        if(neg) fmpz_neg(out, out);
    }else{
        mpz_t z;
        mpz_init_set_u64(z, val);
        if(neg) mpz_neg_inplace(z);
        fmpz_set_mpz(out, z);
        mpz_clear(z);
    }
}

void setFmpqFromNode(fmpq_t out, const Metadata& node) {
    switch(node.type){
        case TypeZero:
            fmpq_zero(out);
            break;
        case TypeIntNativePos:
            setFmpzFromU64(fmpq_numref(out), NativeIntegerNode::downcast(node).payload, false);
            fmpz_one(fmpq_denref(out));
            break;
        case TypeIntNativeNeg:
            setFmpzFromU64(fmpq_numref(out), NativeIntegerNode::downcast(node).payload, true);
            fmpz_one(fmpq_denref(out));
            break;
        case TypeIntBig:
            fmpz_set_mpz(fmpq_numref(out), &BigIntegerNode::downcast(node).payload);
            fmpz_one(fmpq_denref(out));
            break;
        case TypeRatNativePos: {
            const NativeRational r = NativeRationalNode::downcast(node).payload;
            setFmpzFromU64(fmpq_numref(out), r.num, false);
            setFmpzFromU64(fmpq_denref(out), r.den, false);
            break;
        }
        case TypeRatNativeNeg: {
            const NativeRational r = NativeRationalNode::downcast(node).payload;
            setFmpzFromU64(fmpq_numref(out), r.num, true);
            setFmpzFromU64(fmpq_denref(out), r.den, false);
            break;
        }
        case TypeRatBig: {
            const __mpq_struct& q = BigRationalNode::downcast(node).payload;
            fmpz_set_mpz(fmpq_numref(out), &q._mp_num);
            fmpz_set_mpz(fmpq_denref(out), &q._mp_den);
            break;
        }
        default:
            fmpq_one(out);
            break;
    }
}

void populateFlintPoly(
    fmpq_mpoly_t poly, fmpq_mpoly_ctx_t ctx, const Metadata& expr,
    FlintPolyState& state, NodeStack& stack, NodePool& pool) {
    fmpq_t coeff;
    fmpq_init(coeff);

    auto pushTerm = [&](const Metadata& term) {
        for(size_t i = 0; i < state.vars.size(); ++i)
            state.exp[i] = static_cast<ulong>(state.vars[i].bias);
        if(isExactNumber(term.type)){
            setFmpqFromNode(coeff, term);
        }else if(term.type == TypeScalarMul){
            fmpq_one(coeff);
            for(const Metadata* f : NaryNode::downcast(term).kids()){
                if(isExactNumber(f->type)){
                    setFmpqFromNode(coeff, *f);
                }else{
                    const FactorDecomp d = decomposeFactor(*f, stack, pool);
                    const size_t var_id = state.lookupVar(*d.base);
                    const ulong step = static_cast<ulong>(d.exp_num * (state.vars[var_id].lcm / d.exp_den));
                    if(d.neg){
                        ASSERT(state.exp[var_id] >= step);
                        state.exp[var_id] -= step;
                    }else{
                        state.exp[var_id] += step;
                    }
                }
            }
        }else{
            fmpq_one(coeff);
            const FactorDecomp d = decomposeFactor(term, stack, pool);
            const size_t var_id = state.lookupVar(*d.base);
            const ulong step = static_cast<ulong>(d.exp_num * (state.vars[var_id].lcm / d.exp_den));
            if(d.neg){
                ASSERT(state.exp[var_id] >= step);
                state.exp[var_id] -= step;
            }else{
                state.exp[var_id] += step;
            }
        }
        fmpq_mpoly_push_term_fmpq_ui(poly, coeff, state.exp.data(), ctx);
    };

    if(expr.type == TypeScalarAdd){
        for(const Metadata* term : NaryNode::downcast(expr).kids()) pushTerm(*term);
    }else{
        pushTerm(expr);
    }

    fmpq_clear(coeff);
    fmpq_mpoly_sort_terms(poly, ctx);
    fmpq_mpoly_combine_like_terms(poly, ctx);
}

const Metadata& nodeFromFmpz(const fmpz_t z, NodePool& pool) {
    if(!COEFF_IS_MPZ(*z)){
        const slong v = *z;
        return (v >= 0)
            ? Integer::memoiseIntPositive(static_cast<uint64_t>(v), pool).metadata
            : Integer::memoiseIntNegative(static_cast<uint64_t>(-v), pool).metadata;
    }
    mpz_t mz;
    mpz_init(mz);
    fmpz_get_mpz(mz, z);
    return Integer::memoiseIntWithOwnership(*mz, pool);
}

const Metadata& nodeFromFmpq(const fmpq_t q, NodePool& pool) {
    if(!COEFF_IS_MPZ(*fmpq_numref(q)) && !COEFF_IS_MPZ(*fmpq_denref(q))){
        const slong num = *fmpq_numref(q);
        const slong den = *fmpq_denref(q);
        if(den == 1){
            return (num >= 0)
                ? Integer::memoiseIntPositive(static_cast<uint64_t>(num), pool).metadata
                : Integer::memoiseIntNegative(static_cast<uint64_t>(-num), pool).metadata;
        }
        return (num >= 0)
            ? Rational::memoiseRationalPositiveAlreadyReduced(
                  NativeRational(static_cast<uint64_t>(num), static_cast<uint64_t>(den)), pool)
            : Rational::memoiseRationalNegativeAlreadyReduced(
                  NativeRational(static_cast<uint64_t>(-num), static_cast<uint64_t>(den)), pool);
    }
    mpq_t mq;
    mpq_init(mq);
    fmpq_get_mpq(mq, q);
    // Transfer ownership of mq's limbs directly to Rational::memoiseRatWithOwnership.
    return Rational::memoiseRatWithOwnership(*mq, pool);
}

const Metadata& buildSingleVarNode(const PolyVar& v, NodeStack& stack, NodePool& pool) {
    if(v.lcm == 1) return *v.base;
    return scalarPow(
        *v.base,
        Rational::memoiseRationalPositiveAlreadyReduced(NativeRational(1, v.lcm), pool),
        stack, pool);
}

bool populateFmpqPoly(
    fmpq_poly_t poly, const Metadata& expr, const PolyVar& var,
    NodeStack& stack, NodePool& pool) {
    fmpq_t coeff, existing;
    fmpq_init(coeff);
    fmpq_init(existing);

    bool ok = true;
    auto pushTerm = [&](const Metadata& term) {
        if(!ok) return;
        int64_t deg = static_cast<int64_t>(var.bias);
        if(isExactNumber(term.type)){
            setFmpqFromNode(coeff, term);
        }else if(term.type == TypeScalarMul){
            fmpq_one(coeff);
            for(const Metadata* f : NaryNode::downcast(term).kids()){
                if(isExactNumber(f->type)){
                    setFmpqFromNode(coeff, *f);
                }else{
                    const FactorDecomp d = decomposeFactor(*f, stack, pool);
                    const uint64_t step = d.exp_num * (var.lcm / d.exp_den);
                    if(step > kMaxDensePolyDeg){ ok = false; return; }
                    deg = d.neg ? (deg - static_cast<int64_t>(step)) : (deg + static_cast<int64_t>(step));
                }
            }
        }else{
            fmpq_one(coeff);
            const FactorDecomp d = decomposeFactor(term, stack, pool);
            const uint64_t step = d.exp_num * (var.lcm / d.exp_den);
            if(step > kMaxDensePolyDeg){ ok = false; return; }
            deg = d.neg ? (deg - static_cast<int64_t>(step)) : (deg + static_cast<int64_t>(step));
        }
        if(deg < 0 || static_cast<uint64_t>(deg) > kMaxDensePolyDeg){ ok = false; return; }
        const slong sdeg = static_cast<slong>(deg);
        fmpq_poly_get_coeff_fmpq(existing, poly, sdeg);
        if(!fmpq_is_zero(existing)) fmpq_add(coeff, coeff, existing);
        fmpq_poly_set_coeff_fmpq(poly, sdeg, coeff);
    };

    if(expr.type == TypeScalarAdd){
        for(const Metadata* term : NaryNode::downcast(expr).kids()) pushTerm(*term);
    }else{
        pushTerm(expr);
    }

    fmpq_clear(coeff);
    fmpq_clear(existing);
    return ok;
}

const Metadata& nodeFromFmpqPoly(
    const fmpq_poly_t poly, const Metadata& var_node, NodeStack& stack, NodePool& pool) {
    const slong len = fmpq_poly_length(poly);
    if(len == 0) return Integer::getStaticMemoisedPositive(0);

    fmpq_t coeff;
    fmpq_init(coeff);

    auto sum_frame = stack.frame();
    for(slong d = 0; d < len; ++d){
        fmpq_poly_get_coeff_fmpq(coeff, poly, d);
        if(fmpq_is_zero(coeff)) continue;
        if(d == 0){
            sum_frame.push(nodeFromFmpq(coeff, pool));
        }else{
            const Metadata& vpow = (d == 1)
                ? var_node
                : scalarPow(var_node, Integer::memoiseIntPositive(static_cast<uint64_t>(d), pool), stack, pool);
            sum_frame.push(fmpq_is_one(coeff) ? vpow : scalarMul(nodeFromFmpq(coeff, pool), vpow, stack, pool));
        }
    }

    fmpq_clear(coeff);
    return scalarAdd(sum_frame, stack, pool);
}

const Metadata& nodeFromFmpzPoly(
    const fmpz_poly_t poly, const Metadata& var_node, NodeStack& stack, NodePool& pool) {
    const slong len = fmpz_poly_length(poly);
    if(len == 0) return Integer::getStaticMemoisedPositive(0);

    auto sum_frame = stack.frame();
    for(slong d = 0; d < len; ++d){
        const fmpz* c = fmpz_poly_get_coeff_ptr(poly, d);
        if(!c || fmpz_is_zero(c)) continue;
        if(d == 0){
            sum_frame.push(nodeFromFmpz(c, pool));
        }else{
            const Metadata& vpow = (d == 1)
                ? var_node
                : scalarPow(var_node, Integer::memoiseIntPositive(static_cast<uint64_t>(d), pool), stack, pool);
            sum_frame.push(fmpz_is_one(c) ? vpow : scalarMul(nodeFromFmpz(c, pool), vpow, stack, pool));
        }
    }

    return scalarAdd(sum_frame, stack, pool);
}

const Metadata& nodeFromFlintPoly(
    const fmpq_mpoly_t poly, fmpq_mpoly_ctx_t ctx,
    std::span<const Metadata* const> var_nodes, SmallVec<ulong>& exp_buf,
    NodeStack& stack, NodePool& pool) {
    const slong len = fmpq_mpoly_length(poly, ctx);
    if(len == 0) return Integer::getStaticMemoisedPositive(0);

    fmpq_t coeff;
    fmpq_init(coeff);

    auto sum_frame = stack.frame();
    for(slong i = 0; i < len; ++i){
        fmpq_mpoly_get_term_coeff_fmpq(coeff, poly, i, ctx);
        fmpq_mpoly_get_term_exp_ui(exp_buf.data(), poly, i, ctx);

        const Metadata* term;
        {
            auto mul_frame = stack.frame();
            if(!fmpq_is_one(coeff))
                mul_frame.push(nodeFromFmpq(coeff, pool));
            for(size_t v = 0; v < var_nodes.size(); ++v){
                if(exp_buf[v] == 0) continue;
                if(exp_buf[v] == 1){
                    mul_frame.push(*var_nodes[v]);
                }else{
                    mul_frame.push(scalarPow(
                        *var_nodes[v],
                        Integer::memoiseIntPositive(static_cast<uint64_t>(exp_buf[v]), pool),
                        stack, pool));
                }
            }
            term = &scalarMul(mul_frame, stack, pool);
        }
        sum_frame.push(*term);
    }

    fmpq_clear(coeff);
    return scalarAdd(sum_frame, stack, pool);
}

SmallVec<const Metadata*> buildVarNodes(
    const FlintPolyState& state, NodeStack& stack, NodePool& pool) {
    SmallVec<const Metadata*> var_nodes;
    for(const PolyVar& v : state.vars){
        if(v.lcm == 1){
            var_nodes.push_back(v.base);
        }else{
            var_nodes.push_back(&scalarPow(
                *v.base,
                Rational::memoiseRationalPositiveAlreadyReduced(NativeRational(1, v.lcm), pool),
                stack, pool));
        }
    }
    return var_nodes;
}

/// Try to build the polynomial relation `u.base - u^(u.lcm) = 0` inside `ctx` for a radical
/// variable `u = (u.base)^(1 / u.lcm)`. Returns true iff every variable in `u.base` exists in
/// `state.vars` with `lcm == 1` and `bias == 0`.
bool buildRootRelationPoly(
    fmpq_mpoly_t rel, fmpq_mpoly_ctx_t ctx, size_t u_idx,
    FlintPolyState& state, NodeStack& stack, NodePool& pool) {
    const PolyVar& u = state.vars[u_idx];
    if(u.lcm < 2 || u.bias != 0 || u.base->type != TypeScalarAdd) return false;

    const NaryNode& add = NaryNode::downcast(*u.base);

    // Verify all inner factors are already registered in `state.vars` before `u_idx`.
    auto checkFactor = [&](const Metadata& f) -> bool {
        if(isExactNumber(f.type)) return true;
        const FactorDecomp d = decomposeFactor(f, stack, pool);
        if(d.neg || d.exp_den != 1) return false;
        const size_t vid = state.findVar(*d.base);
        return vid < u_idx && state.vars[vid].lcm == 1 && state.vars[vid].bias == 0;
    };

    for(const Metadata* term : add.kids()){
        if(isExactNumber(term->type)) continue;
        if(term->type == TypeScalarMul){
            for(const Metadata* f : NaryNode::downcast(*term).kids())
                if(!checkFactor(*f)) return false;
        }else{
            if(!checkFactor(*term)) return false;
        }
    }

    // Build `u.base` without bias shifts (checked above: all used vars have bias == 0).
    fmpq_mpoly_zero(rel, ctx);
    fmpq_t coeff;
    fmpq_init(coeff);
    for(const Metadata* term : add.kids()){
        std::fill(state.exp.begin(), state.exp.end(), ulong{0});
        if(isExactNumber(term->type)){
            setFmpqFromNode(coeff, *term);
        }else if(term->type == TypeScalarMul){
            fmpq_one(coeff);
            for(const Metadata* f : NaryNode::downcast(*term).kids()){
                if(isExactNumber(f->type)){
                    setFmpqFromNode(coeff, *f);
                }else{
                    const FactorDecomp d = decomposeFactor(*f, stack, pool);
                    state.exp[state.lookupVar(*d.base)] += static_cast<ulong>(d.exp_num);
                }
            }
        }else{
            fmpq_one(coeff);
            const FactorDecomp d = decomposeFactor(*term, stack, pool);
            state.exp[state.lookupVar(*d.base)] += static_cast<ulong>(d.exp_num);
        }
        fmpq_mpoly_push_term_fmpq_ui(rel, coeff, state.exp.data(), ctx);
    }
    fmpq_clear(coeff);
    fmpq_mpoly_sort_terms(rel, ctx);
    fmpq_mpoly_combine_like_terms(rel, ctx);

    // Subtract u^(u.lcm).
    fmpq_mpoly_t u_pow;
    fmpq_mpoly_init(u_pow, ctx);
    fmpq_mpoly_gen(u_pow, static_cast<slong>(u_idx), ctx);
    fmpq_mpoly_pow_ui(u_pow, u_pow, static_cast<ulong>(u.lcm), ctx);
    fmpq_mpoly_sub(rel, rel, u_pow, ctx);
    fmpq_mpoly_clear(u_pow, ctx);
    return !fmpq_mpoly_is_zero(rel, ctx);
}

/// Reduce `poly` modulo all representable radical relations `u.base - u^(u.lcm) = 0`.
/// Returns true iff `poly` changed.
bool reducePolyModRoots(
    fmpq_mpoly_t poly, fmpq_mpoly_ctx_t ctx,
    FlintPolyState& state, NodeStack& stack, NodePool& pool) {
    bool changed = false;
    fmpq_mpoly_t rel, q, r;
    fmpq_mpoly_init(rel, ctx);
    fmpq_mpoly_init(q, ctx);
    fmpq_mpoly_init(r, ctx);
    for(size_t u_idx = 0; u_idx < state.vars.size(); ++u_idx){
        if(!buildRootRelationPoly(rel, ctx, u_idx, state, stack, pool)) continue;
        fmpq_mpoly_divrem(q, r, poly, rel, ctx);
        if(!fmpq_mpoly_is_zero(q, ctx)){
            fmpq_mpoly_swap(poly, r, ctx);
            changed = true;
        }
    }
    fmpq_mpoly_clear(rel, ctx);
    fmpq_mpoly_clear(q, ctx);
    fmpq_mpoly_clear(r, ctx);
    return changed;
}

}  // namespace

std::pair<const Metadata*, const Metadata*> attemptPolynomialFractionReduction(
    const Metadata& num, const Metadata& den, NodeStack& stack, NodePool& pool) {
    FlintPolyState state;
    collectVarsFromExpr(num, state, stack, pool);
    collectVarsFromExpr(den, state, stack, pool);

    if(state.abort || state.vars.empty()) return {nullptr, nullptr};

    // Fast univariate path via FLINT `fmpq_poly` (avoids multivariate context & monomial packing).
    if(state.vars.size() == 1){
        fmpq_poly_t num_poly, den_poly, gcd;
        fmpq_poly_init(num_poly);
        fmpq_poly_init(den_poly);
        fmpq_poly_init(gcd);

        std::pair<const Metadata*, const Metadata*> result{nullptr, nullptr};
        if(populateFmpqPoly(num_poly, num, state.vars[0], stack, pool) &&
           populateFmpqPoly(den_poly, den, state.vars[0], stack, pool)){
            fmpq_poly_gcd(gcd, num_poly, den_poly);
            if(fmpq_poly_degree(gcd) >= 1){
                fmpq_poly_t red_num, red_den;
                fmpq_poly_init(red_num);
                fmpq_poly_init(red_den);
                fmpq_poly_div(red_num, num_poly, gcd);
                fmpq_poly_div(red_den, den_poly, gcd);
                const Metadata& var_node = buildSingleVarNode(state.vars[0], stack, pool);
                const Metadata& gcd_node = nodeFromFmpqPoly(gcd, var_node, stack, pool);
                registerNanCondition(predIsZero(gcd_node, stack, pool), NanReason::DivisionByZero, stack);
                result = {
                    &nodeFromFmpqPoly(red_num, var_node, stack, pool),
                    &nodeFromFmpqPoly(red_den, var_node, stack, pool)
                };
                fmpq_poly_clear(red_num);
                fmpq_poly_clear(red_den);
            }
        }

        fmpq_poly_clear(num_poly);
        fmpq_poly_clear(den_poly);
        fmpq_poly_clear(gcd);
        return result;
    }

    state.sortRootsLast();

    state.exp.resize(state.vars.size());
    fmpq_mpoly_ctx_t ctx;
    fmpq_mpoly_ctx_init(ctx, static_cast<slong>(state.vars.size()), ORD_LEX);

    fmpq_mpoly_t num_poly, den_poly, gcd, reduced_num, reduced_den;
    fmpq_mpoly_init(num_poly, ctx);
    fmpq_mpoly_init(den_poly, ctx);
    fmpq_mpoly_init(gcd, ctx);
    fmpq_mpoly_init(reduced_num, ctx);
    fmpq_mpoly_init(reduced_den, ctx);

    populateFlintPoly(num_poly, ctx, num, state, stack, pool);
    populateFlintPoly(den_poly, ctx, den, state, stack, pool);

    bool ok = fmpq_mpoly_gcd_cofactors(gcd, reduced_num, reduced_den, num_poly, den_poly, ctx) != 0;

    // If direct GCD is trivial, try reducing modulo radical relations (e.g. u^2 = x^2 + 1).
    if(!ok || fmpq_mpoly_is_one(gcd, ctx)){
        const bool c1 = reducePolyModRoots(num_poly, ctx, state, stack, pool);
        const bool c2 = reducePolyModRoots(den_poly, ctx, state, stack, pool);
        if(c1 || c2)
            ok = fmpq_mpoly_gcd_cofactors(gcd, reduced_num, reduced_den, num_poly, den_poly, ctx) != 0;
    }

    std::pair<const Metadata*, const Metadata*> result{nullptr, nullptr};
    if(ok && !fmpq_mpoly_is_one(gcd, ctx)){
        const auto var_nodes = buildVarNodes(state, stack, pool);
        const std::span<const Metadata* const> var_span(var_nodes.data(), var_nodes.size());
        const Metadata& gcd_node = nodeFromFlintPoly(gcd, ctx, var_span, state.exp, stack, pool);
        registerNanCondition(predIsZero(gcd_node, stack, pool), NanReason::DivisionByZero, stack);
        const Metadata& new_num = nodeFromFlintPoly(reduced_num, ctx, var_span, state.exp, stack, pool);
        const Metadata& new_den = nodeFromFlintPoly(reduced_den, ctx, var_span, state.exp, stack, pool);
        result = {&new_num, &new_den};
    }

    fmpq_mpoly_clear(num_poly, ctx);
    fmpq_mpoly_clear(den_poly, ctx);
    fmpq_mpoly_clear(gcd, ctx);
    fmpq_mpoly_clear(reduced_num, ctx);
    fmpq_mpoly_clear(reduced_den, ctx);
    fmpq_mpoly_ctx_clear(ctx);

    return result;
}

static const Metadata* tryExtractRootFromFlintPoly(
    const fmpq_mpoly_t poly, fmpq_mpoly_ctx_t ctx, uint64_t n,
    const FlintPolyState& state, SmallVec<ulong>& exp_buf,
    NodeStack& stack, NodePool& pool) {
    // Fast path for square root via `fmpq_mpoly_sqrt`.
    if(n == 2){
        fmpq_mpoly_t root;
        fmpq_mpoly_init(root, ctx);
        const Metadata* ans = nullptr;
        if(fmpq_mpoly_sqrt(root, poly, ctx)){
            const auto var_nodes = buildVarNodes(state, stack, pool);
            ans = &nodeFromFlintPoly(root, ctx, std::span<const Metadata* const>(var_nodes.data(), var_nodes.size()), exp_buf, stack, pool);
        }
        fmpq_mpoly_clear(root, ctx);
        if(ans) return ans;
    }

    // General n-th root via `fmpq_mpoly_factor`.
    fmpq_mpoly_factor_t factored;
    fmpq_mpoly_factor_init(factored, ctx);
    const Metadata* ans = nullptr;
    if(fmpq_mpoly_factor(factored, poly, ctx)){
        const slong num_factors = fmpq_mpoly_factor_length(factored, ctx);
        bool all_divisible = (num_factors > 0);
        for(slong i = 0; i < num_factors; ++i){
            if(fmpq_mpoly_factor_get_exp_si(factored, i, ctx) % static_cast<slong>(n) != 0){
                all_divisible = false;
                break;
            }
        }
        if(all_divisible){
            fmpq_t constant;
            fmpq_init(constant);
            fmpq_mpoly_factor_get_constant_fmpq(constant, factored, ctx);

            // Even root of a negative-semidefinite polynomial has no real root; do not emit (-1)^(1/n).
            if((n & 1ULL) == 0 && fmpq_sgn(constant) < 0){
                fmpq_clear(constant);
                fmpq_mpoly_factor_clear(factored, ctx);
                return nullptr;
            }

            const auto var_nodes = buildVarNodes(state, stack, pool);
            auto mul_frame = stack.frame();

            if(!fmpq_is_one(constant)){
                const Metadata& c_node = nodeFromFmpq(constant, pool);
                mul_frame.push(scalarPow(
                    c_node,
                    Rational::memoiseRationalPositiveAlreadyReduced(NativeRational(1, n), pool),
                    stack, pool));
            }
            fmpq_clear(constant);

            fmpq_mpoly_t factor_base;
            fmpq_mpoly_init(factor_base, ctx);
            for(slong i = 0; i < num_factors; ++i){
                const slong exp = fmpq_mpoly_factor_get_exp_si(factored, i, ctx) / static_cast<slong>(n);
                fmpq_mpoly_factor_get_base(factor_base, factored, i, ctx);
                const Metadata& f_node = nodeFromFlintPoly(
                    factor_base, ctx, std::span<const Metadata* const>(var_nodes.data(), var_nodes.size()), exp_buf, stack, pool);
                if(exp == 1){
                    mul_frame.push(f_node);
                }else{
                    mul_frame.push(scalarPow(
                        f_node,
                        Integer::memoiseIntPositive(static_cast<uint64_t>(exp), pool),
                        stack, pool));
                }
            }
            fmpq_mpoly_clear(factor_base, ctx);

            ans = &scalarMul(mul_frame, stack, pool);
        }
    }
    fmpq_mpoly_factor_clear(factored, ctx);
    return ans;
}

// NOTE (soundness / principal-branch caveat):
// For even `n`, `attemptPolynomialRoot` currently uses branch-free algebraic simplification
// (`sqrt(P^2) -> P` rather than `|P|`, matching `(x^2)^(1/2) -> x` in `scalarPow`):
// 1. Principal sign: `sqrt((x - 1)^2)` returns `x - 1`, which has the wrong sign for `x < 1`.
//    Similarly, FLINT chooses the sign of `sqrt((x - y)^2)` based on `ORD_LEX` leading term
//    order (which depends on `Metadata::index` / variable creation order).
// 2. Negative-exponent bias shift (`v.bias`): for even `n`, shifting e.g. `sqrt(x^-2 + 2x^-1 + 1)`
//    returns `1 + x^-1`, which has the wrong sign for `x in (-1, 0)`.
// 3. Multiplied symbolic exponents: `decomposeFactor` treats `x^(2a)` as `(x^a)^2`, assuming
//    real/positive-base power laws.
// EVENTUALLY: once `abs` / `sgn` (or positivity assumptions) are wired in, wrap odd-multiplicity
// factors of even roots in `|f|` (and restrict `(x^a)^b -> x^(ab)` accordingly).
const Metadata* attemptPolynomialRoot(
    const Metadata& node, uint64_t n, NodeStack& stack, NodePool& pool) {
    ASSERT(node.type == TypeScalarAdd);
    if(n < 2 || n > static_cast<uint64_t>(std::numeric_limits<slong>::max())) return nullptr;

    FlintPolyState state;
    collectVarsFromExpr(node, state, stack, pool);
    if(state.abort || state.vars.empty()) return nullptr;

    // Fast univariate path via FLINT `fmpq_poly` / `fmpz_poly`.
    if(state.vars.size() == 1){
        fmpq_poly_t poly;
        fmpq_poly_init(poly);
        if(!populateFmpqPoly(poly, node, state.vars[0], stack, pool)){
            fmpq_poly_clear(poly);
            return nullptr;
        }

        fmpz_poly_t zpoly;
        fmpz_poly_init(zpoly);
        fmpz_t zden;
        fmpz_init(zden);
        fmpq_poly_get_numerator(zpoly, poly);
        fmpq_poly_get_denominator(zden, poly);
        fmpq_poly_clear(poly);

        const Metadata* result = nullptr;
        const Metadata& var_node = buildSingleVarNode(state.vars[0], stack, pool);

        if(n == 2 && fmpz_is_square(zden)){
            fmpz_poly_t zroot;
            fmpz_poly_init(zroot);
            if(fmpz_poly_sqrt(zroot, zpoly)){
                const Metadata& num_node = nodeFromFmpzPoly(zroot, var_node, stack, pool);
                if(fmpz_is_one(zden)){
                    result = &num_node;
                }else{
                    fmpz_t zden_root;
                    fmpz_init(zden_root);
                    fmpz_sqrt(zden_root, zden);
                    result = &scalarDiv(num_node, nodeFromFmpz(zden_root, pool), stack, pool);
                    fmpz_clear(zden_root);
                }
            }
            fmpz_poly_clear(zroot);
        }

        if(!result){
            fmpz_poly_factor_t fac;
            fmpz_poly_factor_init(fac);
            fmpz_poly_factor(fac, zpoly);

            bool all_divisible = (fac->num > 0);
            for(slong i = 0; i < fac->num; ++i){
                if(fac->exp[i] % static_cast<slong>(n) != 0){
                    all_divisible = false;
                    break;
                }
            }
            if(all_divisible && !((n & 1ULL) == 0 && fmpz_sgn(&fac->c) < 0)){
                auto mul_frame = stack.frame();

                fmpq_t constant;
                fmpq_init(constant);
                fmpq_set_fmpz_frac(constant, &fac->c, zden);
                if(!fmpq_is_one(constant)){
                    mul_frame.push(scalarPow(
                        nodeFromFmpq(constant, pool),
                        Rational::memoiseRationalPositiveAlreadyReduced(NativeRational(1, n), pool),
                        stack, pool));
                }
                fmpq_clear(constant);

                for(slong i = 0; i < fac->num; ++i){
                    const slong exp = fac->exp[i] / static_cast<slong>(n);
                    const Metadata& f_node = nodeFromFmpzPoly(&fac->p[i], var_node, stack, pool);
                    if(exp == 1){
                        mul_frame.push(f_node);
                    }else{
                        mul_frame.push(scalarPow(
                            f_node,
                            Integer::memoiseIntPositive(static_cast<uint64_t>(exp), pool),
                            stack, pool));
                    }
                }
                result = &scalarMul(mul_frame, stack, pool);
            }
            fmpz_poly_factor_clear(fac);
        }

        fmpz_poly_clear(zpoly);
        fmpz_clear(zden);

        if(result && state.vars[0].bias != 0){
            const PolyVar& v = state.vars[0];
            const Metadata& exp_node = Rational::memoiseRationalNegative(NativeRational(v.bias, v.lcm * n), pool);
            result = &scalarMul(*result, scalarPow(*v.base, exp_node, stack, pool), stack, pool);
        }
        return result;
    }

    state.sortRootsLast();

    state.exp.resize(state.vars.size());
    fmpq_mpoly_ctx_t ctx;
    fmpq_mpoly_ctx_init(ctx, static_cast<slong>(state.vars.size()), ORD_LEX);

    fmpq_mpoly_t poly;
    fmpq_mpoly_init(poly, ctx);
    populateFlintPoly(poly, ctx, node, state, stack, pool);

    const Metadata* result = tryExtractRootFromFlintPoly(poly, ctx, n, state, state.exp, stack, pool);

    // If direct root failed, try reducing modulo radical relations (e.g. u^2 = x + 1).
    if(!result && reducePolyModRoots(poly, ctx, state, stack, pool))
        result = tryExtractRootFromFlintPoly(poly, ctx, n, state, state.exp, stack, pool);

    // Undo negative-exponent bias shift: node^(1/n) = root_shifted * ∏ base_i^(-bias_i / (lcm_i * n)).
    if(result){
        bool has_bias = false;
        for(const PolyVar& v : state.vars)
            if(v.bias != 0){ has_bias = true; break; }

        if(has_bias){
            auto mul_frame = stack.frame();
            mul_frame.push(*result);
            for(const PolyVar& v : state.vars){
                if(v.bias == 0) continue;
                const uint64_t den = v.lcm * n;
                const Metadata& exp_node = Rational::memoiseRationalNegative(NativeRational(v.bias, den), pool);
                mul_frame.push(scalarPow(*v.base, exp_node, stack, pool));
            }
            result = &scalarMul(mul_frame, stack, pool);
        }
    }

    fmpq_mpoly_clear(poly, ctx);
    fmpq_mpoly_ctx_clear(ctx);
    return result;
}

const Metadata* attemptPolynomialFactorForLn(
    const Metadata& node, NodeStack& stack, NodePool& pool) {
    ASSERT(node.type == TypeScalarAdd);

    FlintPolyState state;
    collectVarsFromExpr(node, state, stack, pool);
    if(state.abort || state.vars.empty()) return nullptr;

    // Fast univariate path via FLINT `fmpq_poly` / `fmpz_poly_factor`.
    if(state.vars.size() == 1){
        fmpq_poly_t poly;
        fmpq_poly_init(poly);
        if(!populateFmpqPoly(poly, node, state.vars[0], stack, pool)){
            fmpq_poly_clear(poly);
            return nullptr;
        }

        fmpz_poly_t zpoly;
        fmpz_poly_init(zpoly);
        fmpz_t zden;
        fmpz_init(zden);
        fmpq_poly_get_numerator(zpoly, poly);
        fmpq_poly_get_denominator(zden, poly);
        fmpq_poly_clear(poly);

        fmpz_poly_factor_t fac;
        fmpz_poly_factor_init(fac);
        fmpz_poly_factor(fac, zpoly);

        fmpq_t constant, abs_const;
        fmpq_init(constant);
        fmpq_init(abs_const);
        fmpq_set_fmpz_frac(constant, &fac->c, zden);
        fmpq_abs(abs_const, constant);

        const bool neg_const = (fmpq_sgn(constant) < 0);
        slong negate_idx = -1;
        if(neg_const){
            for(slong i = 0; i < fac->num; ++i){
                if((fac->exp[i] & 1) == 0) continue;
                if(negate_idx < 0) negate_idx = i;
                const fmpz* c0 = fmpz_poly_get_coeff_ptr(&fac->p[i], 0);
                if(c0 && fmpz_sgn(c0) < 0){
                    negate_idx = i;
                    break;
                }
            }
        }

        const bool can_factor_real = (!neg_const || negate_idx >= 0);
        const bool nontrivial = can_factor_real && (
            !fmpq_is_one(abs_const) ||
            fac->num > 1 ||
            (fac->num == 1 && fac->exp[0] > 1));

        const Metadata* result = nullptr;
        if(nontrivial){
            if(fac->num == 1 && fac->exp[0] == 1 && !fmpq_is_one(abs_const)){
                const Metadata& c_node = nodeFromFmpq(abs_const, pool);
                const Metadata& scaled = scalarDiv(node, c_node, stack, pool);
                result = &scalarAdd(scalarLn(c_node, stack, pool), scalarLn(scaled, stack, pool), stack, pool);
            }else{
                const Metadata& var_node = buildSingleVarNode(state.vars[0], stack, pool);
                auto sum_frame = stack.frame();

                if(!fmpq_is_one(abs_const))
                    sum_frame.push(scalarLn(nodeFromFmpq(abs_const, pool), stack, pool));

                for(slong i = 0; i < fac->num; ++i){
                    if(i == negate_idx)
                        fmpz_poly_neg(&fac->p[i], &fac->p[i]);
                    const Metadata& f_node = nodeFromFmpzPoly(&fac->p[i], var_node, stack, pool);
                    const Metadata& ln_f = scalarLn(f_node, stack, pool);
                    if(fac->exp[i] == 1){
                        sum_frame.push(ln_f);
                    }else{
                        sum_frame.push(scalarMul(
                            Integer::memoiseIntPositive(static_cast<uint64_t>(fac->exp[i]), pool),
                            ln_f, stack, pool));
                    }
                }

                const PolyVar& v = state.vars[0];
                if(v.bias != 0){
                    const Metadata& coeff = Rational::memoiseRationalNegative(NativeRational(v.bias, v.lcm), pool);
                    sum_frame.push(scalarMul(coeff, scalarLn(*v.base, stack, pool), stack, pool));
                }

                result = &scalarAdd(sum_frame, stack, pool);
            }
        }

        fmpq_clear(constant);
        fmpq_clear(abs_const);
        fmpz_poly_factor_clear(fac);
        fmpz_poly_clear(zpoly);
        fmpz_clear(zden);
        return result;
    }

    state.sortRootsLast();

    state.exp.resize(state.vars.size());
    fmpq_mpoly_ctx_t ctx;
    fmpq_mpoly_ctx_init(ctx, static_cast<slong>(state.vars.size()), ORD_LEX);

    fmpq_mpoly_t poly;
    fmpq_mpoly_init(poly, ctx);
    populateFlintPoly(poly, ctx, node, state, stack, pool);

    auto tryFactor = [&](const fmpq_mpoly_t p) -> const Metadata* {
        fmpq_mpoly_factor_t factored;
        fmpq_mpoly_factor_init(factored, ctx);
        const Metadata* ans = nullptr;
        if(fmpq_mpoly_factor(factored, p, ctx)){
            const slong num_factors = fmpq_mpoly_factor_length(factored, ctx);
            fmpq_t constant, abs_const;
            fmpq_init(constant);
            fmpq_init(abs_const);
            fmpq_mpoly_factor_get_constant_fmpq(constant, factored, ctx);
            fmpq_abs(abs_const, constant);

            // FLINT pulls out a negative leading coefficient to make factors monic.
            // Absorb -1 into an odd-exponent factor (preferring one with a negative constant term,
            // e.g. turning (x - 1) into (1 - x)) so we never fabricate ln(-1) on real inputs.
            const bool neg_const = (fmpq_sgn(constant) < 0);
            slong negate_idx = -1;
            if(neg_const){
                fmpq_mpoly_t tmp_base;
                fmpq_mpoly_init(tmp_base, ctx);
                fmpq_t c0;
                fmpq_init(c0);
                std::fill(state.exp.begin(), state.exp.end(), ulong{0});
                for(slong i = 0; i < num_factors; ++i){
                    if((fmpq_mpoly_factor_get_exp_si(factored, i, ctx) & 1) == 0) continue;
                    if(negate_idx < 0) negate_idx = i;
                    fmpq_mpoly_factor_get_base(tmp_base, factored, i, ctx);
                    fmpq_mpoly_get_coeff_fmpq_ui(c0, tmp_base, state.exp.data(), ctx);
                    if(fmpq_sgn(c0) < 0){
                        negate_idx = i;
                        break;
                    }
                }
                fmpq_clear(c0);
                fmpq_mpoly_clear(tmp_base, ctx);
            }

            const bool can_factor_real = (!neg_const || negate_idx >= 0);
            const bool nontrivial = can_factor_real && (
                !fmpq_is_one(abs_const) ||
                num_factors > 1 ||
                (num_factors == 1 && fmpq_mpoly_factor_get_exp_si(factored, 0, ctx) > 1));

            if(nontrivial){
                // If the only non-trivial factor is a positive rational constant, divide it out directly
                // without applying any negative-exponent bias shift (preserves symmetry e.g. e^x + e^-x).
                if(num_factors == 1 && fmpq_mpoly_factor_get_exp_si(factored, 0, ctx) == 1 && !fmpq_is_one(abs_const)){
                    const Metadata& c_node = nodeFromFmpq(abs_const, pool);
                    const Metadata& scaled = scalarDiv(node, c_node, stack, pool);
                    ans = &scalarAdd(scalarLn(c_node, stack, pool), scalarLn(scaled, stack, pool), stack, pool);
                }else{
                    const auto var_nodes = buildVarNodes(state, stack, pool);
                    auto sum_frame = stack.frame();

                    if(!fmpq_is_one(abs_const))
                        sum_frame.push(scalarLn(nodeFromFmpq(abs_const, pool), stack, pool));

                    fmpq_mpoly_t factor_base;
                    fmpq_mpoly_init(factor_base, ctx);
                    for(slong i = 0; i < num_factors; ++i){
                        const slong exp = fmpq_mpoly_factor_get_exp_si(factored, i, ctx);
                        fmpq_mpoly_factor_get_base(factor_base, factored, i, ctx);
                        if(i == negate_idx)
                            fmpq_mpoly_neg(factor_base, factor_base, ctx);
                        const Metadata& f_node = nodeFromFlintPoly(
                            factor_base, ctx, std::span<const Metadata* const>(var_nodes.data(), var_nodes.size()),
                            state.exp, stack, pool);
                        const Metadata& ln_f = scalarLn(f_node, stack, pool);
                        if(exp == 1){
                            sum_frame.push(ln_f);
                        }else{
                            sum_frame.push(scalarMul(
                                Integer::memoiseIntPositive(static_cast<uint64_t>(exp), pool),
                                ln_f, stack, pool));
                        }
                    }
                    fmpq_mpoly_clear(factor_base, ctx);

                    for(const PolyVar& v : state.vars){
                        if(v.bias == 0) continue;
                        const Metadata& coeff = Rational::memoiseRationalNegative(NativeRational(v.bias, v.lcm), pool);
                        sum_frame.push(scalarMul(coeff, scalarLn(*v.base, stack, pool), stack, pool));
                    }

                    ans = &scalarAdd(sum_frame, stack, pool);
                }
            }
            fmpq_clear(constant);
            fmpq_clear(abs_const);
        }
        fmpq_mpoly_factor_clear(factored, ctx);
        return ans;
    };

    const Metadata* result = tryFactor(poly);
    if(!result && reducePolyModRoots(poly, ctx, state, stack, pool))
        result = tryFactor(poly);

    fmpq_mpoly_clear(poly, ctx);
    fmpq_mpoly_ctx_clear(ctx);
    return result;
}

}  // namespace Node

}  // namespace KiCAS2
