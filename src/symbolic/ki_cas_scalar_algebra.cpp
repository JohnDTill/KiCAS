#include "ki_cas_scalar_algebra.h"

#include "ki_cas_big_num_wrapper.h"
#include "ki_cas_boolean_algebra.h"
#include "ki_cas_nan_conditions.h"
#include "ki_cas_real_value.h"
#include "ki_cas_integer_factor.h"
#include "ki_cas_native_integer.h"
#include "ki_cas_node_binary.h"
#include "ki_cas_node_floats.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_nary.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_rationals.h"
#include "ki_cas_node_unary.h"
#include "ki_cas_polynomial_flint.h"
#include "ki_cas_trigonometry.h"

#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

namespace KiCAS2 {

namespace Node {

namespace {

constexpr size_t kSmallLinkCap = 64;

inline const Metadata& getBase(const Metadata& n) noexcept {
    return (n.type == TypeScalarPower) ? *BinaryNode::downcast(n).lhs : n;
}

inline const Metadata& getExponent(const Metadata& n) noexcept {
    return (n.type == TypeScalarPower) ? *BinaryNode::downcast(n).rhs
                                       : Integer::getStaticMemoisedPositive(1).metadata;
}

inline const Metadata& getCoeff(const Metadata& n) noexcept {
    if(n.type == TypeScalarMul){
        const NaryNode& mul = NaryNode::downcast(n);
        if(isNumber(mul.front().type)) return mul.front();
    }
    return Integer::getStaticMemoisedPositive(1).metadata;
}

inline const Metadata& getFactorVariable(const Metadata& n, NodePool& pool) {
    if(n.type != TypeScalarMul) return n;
    const NaryNode& mul = NaryNode::downcast(n);
    if(!isNumber(mul.front().type)) return n;
    if(mul.nargs == 2) return mul.second();
    return Nary::memoiseNaryUnordered<TypeScalarMul>(mul.kidsFrom2nd(), pool);
}

inline bool isNumericRoot(const Metadata& n) noexcept {
    if(n.type != TypeScalarPower) return false;
    const BinaryNode& bp = BinaryNode::downcast(n);
    if(!isExactNumber(bp.lhs->type)) return false;
    if(bp.rhs->type != TypeRatNativePos) return false;
    const NativeRational exp = NativeRationalNode::downcast(*bp.rhs).payload;
    return exp.num == 1 && exp.den >= 2;
}

inline bool isNegativeExactNumber(const Metadata& n) noexcept {
    switch(n.type){
        case TypeIntNativeNeg:
        case TypeRatNativeNeg:
            return true;
        case TypeIntBig:
            return mpz_sgn(&BigIntegerNode::downcast(n).payload) < 0;
        case TypeRatBig:
            return mpq_sgn(&BigRationalNode::downcast(n).payload) < 0;
        default:
            return false;
    }
}

/// Compare two non-numeric terms by their variable factor indices without allocating in NodePool.
/// Deterministic regardless of unordered `TypeScalarMul` child order.
uint32_t termMinVarIndex(const Metadata& term) noexcept {
    if(term.type != TypeScalarMul) return term.index;
    const NaryNode& m = NaryNode::downcast(term);
    const size_t start = isNumber(m.args[0]->type) ? 1 : 0;
    if(m.nargs - start == 1) return m.args[start]->index;
    uint32_t min_idx = std::numeric_limits<uint32_t>::max();
    for(size_t i = start; i < m.nargs; ++i)
        min_idx = std::min(min_idx, m.args[i]->index);
    return min_idx;
}

/// Canonical leading numeric scale of a denominator expression (zero NodePool allocations).
const Metadata& canonicalScaling(const Metadata& den) noexcept {
    if(den.type == TypeScalarMul) return getCoeff(den);
    if(den.type == TypeScalarAdd){
        const NaryNode& add = NaryNode::downcast(den);
        uint32_t min_idx = std::numeric_limits<uint32_t>::max();
        const Metadata* chosen = nullptr;
        for(const Metadata* term : add.kids()){
            if(isNumber(term->type)) continue;
            const uint32_t idx = termMinVarIndex(*term);
            if(idx < min_idx || (idx == min_idx && chosen && term->index < chosen->index)){
                min_idx = idx;
                chosen = term;
            }
        }
        if(chosen) return getCoeff(*chosen);
    }
    return Integer::getStaticMemoisedPositive(1);
}

/// Exact integer power of an RealValue via binary exponentiation.
RealValue realValuePowU64(RealValue base, uint64_t exp) {
    RealValue acc(1);
    while(exp > 0){
        if(exp & 1) acc *= base;
        exp >>= 1;
        if(exp > 0) base *= base;
    }
    return acc;
}

/// Try to take an exact `k`-th root of a positive uint64_t. Returns true on success.
bool tryExactRootU64(uint64_t val, uint64_t k, uint64_t& out) noexcept {
    if(val <= 1){ out = val; return true; }
    if(k == 2) return !ckd_sqrt(&out, val);
    if(k == 3) return !ckd_cbrt(&out, val);
    return !ckd_nrt(&out, val, k);
}

/// Canonicalise a positive exact numeric base raised to a reduced rational `p / q` (q >= 2).
const Metadata& exactNumericPowRat(
    const Metadata& base, uint64_t exp_num, uint64_t exp_den, bool exp_neg, NodePool& pool) {
    ASSERT(isExactNumber(base.type));
    ASSERT(!isNegativeExactNumber(base));
    ASSERT(exp_den >= 2);

    // Native integer / rational fast path (both numerator and denominator fit in uint64_t).
    if(base.type == TypeIntNativePos || base.type == TypeRatNativePos){
        uint64_t b_num = (base.type == TypeIntNativePos)
            ? NativeIntegerNode::downcast(base).payload
            : NativeRationalNode::downcast(base).payload.num;
        uint64_t b_den = (base.type == TypeIntNativePos)
            ? 1ULL
            : NativeRationalNode::downcast(base).payload.den;

        if(exp_neg) std::swap(b_num, b_den);

        // Reduce root degree `exp_den` by testing each prime factor of `exp_den`.
        if(exp_den == 2){
            // Fast path for square roots.
            uint64_t rn = 0, rd = 0;
            if(tryExactRootU64(b_num, 2, rn) && tryExactRootU64(b_den, 2, rd)){
                b_num = rn;
                b_den = rd;
                exp_den = 1;
            }
        }else if(exp_den < kSmallestPrimeFactor.size()){
            // Zero-allocation SPF loop for root degrees < 256.
            uint32_t d = static_cast<uint32_t>(exp_den);
            while(d > 1){
                const uint8_t prime = kSmallestPrimeFactor[d];
                uint32_t count = 0;
                do { d /= prime; ++count; } while(d > 1 && kSmallestPrimeFactor[d] == prime);
                for(uint32_t c = 0; c < count; ++c){
                    uint64_t rn = 0, rd = 0;
                    if(tryExactRootU64(b_num, prime, rn) && tryExactRootU64(b_den, prime, rd)){
                        b_num = rn;
                        b_den = rd;
                        exp_den /= prime;
                    }else{
                        break;
                    }
                }
            }
        }else{
            PrimePower factors[kMaxU64PrimeFactors];
            const size_t nfac = factorU64(exp_den, factors);
            for(size_t fi = 0; fi < nfac; ++fi){
                const auto [prime, count] = factors[fi];
                for(uint32_t c = 0; c < count; ++c){
                    uint64_t rn = 0, rd = 0;
                    if(tryExactRootU64(b_num, prime, rn) && tryExactRootU64(b_den, prime, rd)){
                        b_num = rn;
                        b_den = rd;
                        exp_den /= prime;
                    }else{
                        break;  // Higher powers of `prime` cannot be exact roots either.
                    }
                }
            }
        }

        // Raise the reduced base to `exp_num`.
        if(b_num > static_cast<uint64_t>(INT64_MAX)){
            mpq_t q;
            mpz_init_set_u64(mpq_numref(q), b_num);
            mpz_init_set_u64(mpq_denref(q), b_den);
            mpz_pow_ui(mpq_numref(q), mpq_numref(q), static_cast<unsigned long>(exp_num));
            mpz_pow_ui(mpq_denref(q), mpq_denref(q), static_cast<unsigned long>(exp_num));
            const Metadata& base_node = Rational::memoiseRatWithOwnership(*q, pool);
            if(exp_den == 1) return base_node;
            return Binary::memoiseBinary<TypeScalarPower>(
                base_node,
                Rational::memoiseRationalPositiveAlreadyReduced(NativeRational(1, exp_den), pool),
                pool);
        }

        RealValue powered = realValuePowU64(
            RealValue::fromRational(static_cast<int64_t>(b_num), b_den), exp_num);
        const Metadata& base_node = powered.memoise(pool);
        if(exp_den == 1) return base_node;
        return Binary::memoiseBinary<TypeScalarPower>(
            base_node,
            Rational::memoiseRationalPositiveAlreadyReduced(NativeRational(1, exp_den), pool),
            pool);
    }

    // Big integer / big rational path via GMP `mpz_root`.
    mpq_t q;
    if(base.type == TypeIntBig){
        mpz_init_set(mpq_numref(q), &BigIntegerNode::downcast(base).payload);
        mpz_init_set_ui(mpq_denref(q), 1);
    }else{
        const __mpq_struct& bq = BigRationalNode::downcast(base).payload;
        mpz_init_set(mpq_numref(q), &bq._mp_num);
        mpz_init_set(mpq_denref(q), &bq._mp_den);
    }
    if(exp_neg) mpq_inv(q, q);

    PrimePower factors[kMaxU64PrimeFactors];
    const size_t nfac = factorU64(exp_den, factors);
    mpz_t rn, rd;
    mpz_init(rn);
    mpz_init(rd);
    for(size_t fi = 0; fi < nfac; ++fi){
        const auto [prime, count] = factors[fi];
        if(prime > std::numeric_limits<unsigned long>::max()) break;
        const unsigned long p = static_cast<unsigned long>(prime);
        for(uint32_t c = 0; c < count; ++c){
            if(mpz_root(rn, mpq_numref(q), p) && mpz_root(rd, mpq_denref(q), p)){
                mpz_swap(mpq_numref(q), rn);
                mpz_swap(mpq_denref(q), rd);
                exp_den /= prime;
            }else{
                break;
            }
        }
    }
    mpz_clear(rn);
    mpz_clear(rd);

    if(exp_num != 1){
        mpz_pow_ui(mpq_numref(q), mpq_numref(q), static_cast<unsigned long>(exp_num));
        mpz_pow_ui(mpq_denref(q), mpq_denref(q), static_cast<unsigned long>(exp_num));
    }
    const Metadata& base_node = Rational::memoiseRatWithOwnership(*q, pool);
    if(exp_den == 1) return base_node;
    return Binary::memoiseBinary<TypeScalarPower>(
        base_node,
        Rational::memoiseRationalPositiveAlreadyReduced(NativeRational(1, exp_den), pool),
        pool);
}

/// Forward declaration for mutually recursive fraction canonicalisation.
const Metadata& makeFraction(
    const Metadata& num, const Metadata& den, NodeStack& stack, NodePool& pool,
    bool allow_poly_reduce = true);

/// Flatten all direct children of type `Op` into `frame` (commutative: order does not matter).
/// Pre-reserves `stack` so `args` may safely alias an earlier frame on the same `NodeStack`.
template<Type Op>
void flattenCommutativeInto(
    std::span<const Metadata* const> args, NodeStack& stack, NodeStack::Frame& frame) {
    size_t total = 0;
    for(const Metadata* arg : args)
        total += (arg->type == Op) ? NaryNode::downcast(*arg).nargs : 1;

    const Metadata* const* base = stack.data();
    const bool aliases_stack = !args.empty() && args.data() >= base && args.data() < base + stack.size();
    const size_t alias_offset = aliases_stack ? static_cast<size_t>(args.data() - base) : 0;

    stack.reserve(stack.size() + total);
    if(aliases_stack)
        args = std::span<const Metadata* const>(stack.data() + alias_offset, args.size());

    for(const Metadata* arg : args){
        if(arg->type == Op){
            const NaryNode& n = NaryNode::downcast(*arg);
            frame.push(n.kids());
        }else{
            frame.push(*arg);
        }
    }
}

struct MulFoldInfo {
    RealValue coeff{1};
    bool has_numeric_root = false;
    bool has_sgn_sq = false;
    bool has_frac = false;
    bool has_add = false;
    bool has_cos = false;
};

/// Fold all numeric nodes (exact and float) out of `frame` using `RealValue::mulNode`
/// while recording which compound factor types are present in a single pass.
MulFoldInfo foldMulNumbers(NodeStack::Frame& frame, RationalPolicy policy) {
    MulFoldInfo info;
    auto s = frame.span();
    size_t write = 0;
    for(size_t i = 0; i < s.size(); ++i){
        const Metadata* node = s[i];
        const Type t = node->type;
        if(isNumber(t)){
            info.coeff.mulNode(*node, policy);
        }else{
            if(t == TypeScalarPower){
                if(isNumericRoot(*node)) info.has_numeric_root = true;
                else if(BinaryNode::downcast(*node).lhs->type == TypeSgn) info.has_sgn_sq = true;
            }else if(t == TypeScalarFrac){
                info.has_frac = true;
            }else if(t == TypeScalarAdd){
                info.has_add = true;
            }else if(t == TypeCos){
                info.has_cos = true;
            }
            s[write++] = node;
        }
    }
    frame.shrinkTo(write);
    return info;
}

struct AddFoldInfo {
    RealValue term{0};
    bool has_frac = false;
};

/// Fold all numeric nodes (exact and float) out of `frame` using `RealValue::addNode`
/// while recording whether any fraction terms are present.
AddFoldInfo foldAddNumbers(NodeStack::Frame& frame, RationalPolicy policy) {
    AddFoldInfo info;
    auto s = frame.span();
    size_t write = 0;
    for(size_t i = 0; i < s.size(); ++i){
        const Metadata* node = s[i];
        if(isNumber(node->type)){
            info.term.addNode(*node, policy);
        }else{
            if(node->type == TypeScalarFrac) info.has_frac = true;
            s[write++] = node;
        }
    }
    frame.shrinkTo(write);
    return info;
}

/// Fold numeric roots and positive numeric coefficients together under a single canonical root:
///   2^(1/2) * 3^(1/3) ⇒ 72^(1/6)
///   2 * 2^(1/2)       ⇒ 8^(1/2)
///   (-2) * 2^(1/2)    ⇒ -1 * 8^(1/2)
void foldIrrationalFactors(NodeStack::Frame& frame, RealValue& literal_coeff, NodePool& pool) {
    if(literal_coeff.isFloat()) return;
    auto s = frame.span();
    size_t root_count = 0;
    uint64_t common_deg = 1;
    for(const Metadata* node : s){
        if(isNumericRoot(*node)){
            const BinaryNode& bp = BinaryNode::downcast(*node);
            if(isNegativeExactNumber(*bp.lhs)) continue;
            ++root_count;
            common_deg = std::lcm(common_deg, NativeRationalNode::downcast(*bp.rhs).payload.den);
        }
    }

    const bool has_nonunit_coeff = !literal_coeff.isOne() && !literal_coeff.isNegOne();
    if(root_count == 0 || (root_count == 1 && !has_nonunit_coeff)) return;

    // Extract all positive numeric roots and combine under `common_deg`.
    const bool neg_sign = literal_coeff.isNegative();
    RealValue combined_base(1);
    if(has_nonunit_coeff){
        RealValue mag = std::move(literal_coeff);
        if(neg_sign) mag.negate();
        combined_base = realValuePowU64(std::move(mag), common_deg);
        literal_coeff = RealValue(neg_sign ? -1 : 1);
    }

    size_t write = 0;
    for(size_t i = 0; i < s.size(); ++i){
        const Metadata* node = s[i];
        if(isNumericRoot(*node) && !isNegativeExactNumber(*BinaryNode::downcast(*node).lhs)){
            const BinaryNode& bp = BinaryNode::downcast(*node);
            const uint64_t q = NativeRationalNode::downcast(*bp.rhs).payload.den;
            RealValue term = realValuePowU64(RealValue::fromNode(*bp.lhs), common_deg / q);
            combined_base *= term;
        }else{
            s[write++] = node;
        }
    }
    frame.shrinkTo(write);

    const Metadata& base_node = combined_base.memoise(pool);
    const Metadata& root = exactNumericPowRat(base_node, 1, common_deg, false, pool);
    if(isExactNumber(root.type)){
        literal_coeff.mulNode(root);
    }else{
        frame.push(root);
    }
}

/// Collect factors sharing a common base in O(n) without sorting.
/// Returns true iff at least one base appeared multiple times and was combined.
bool collectLikeBases(
    NodeStack::Frame& frame, RealValue& literal_coeff, NodeStack& stack, NodePool& pool) {
    auto s = frame.span();
    const size_t n = s.size();
    if(n < 2) return false;

    std::array<uint32_t, kSmallLinkCap> small_links;
    std::vector<uint32_t> big_links;
    uint32_t* links = small_links.data();
    if(n > kSmallLinkCap) [[unlikely]] {
        big_links.resize(n);
        links = big_links.data();
    }

    // Pass 1: build per-base linked lists in O(n).
    // Skip TypeScalarAdd and TypeScalarFrac factors (handled by fraction hoisting / distribution).
    auto& scratch = pool.scratchSpace();
    for(size_t i = 0; i < n; ++i)
        scratch[getBase(*s[i]).index].link = 0;

    bool has_dup = false;
    for(size_t i = 0; i < n; ++i){
        if(s[i]->type == TypeScalarAdd || s[i]->type == TypeScalarFrac){
            links[i] = 0;
            continue;
        }
        const uint32_t idx = getBase(*s[i]).index;
        const uint32_t prev = scratch[idx].link;
        links[i] = prev;
        scratch[idx].link = static_cast<uint32_t>(i + 1);
        if(prev != 0) has_dup = true;
    }
    if(!has_dup) return false;

    // Pass 2: combine exponents for each duplicated base.
    for(size_t i = n; i-- > 0;){
        if(frame[i] == nullptr || links[i] == 0) continue;
        const Metadata& base = getBase(*frame[i]);

        // Record NaN condition if any combined exponent can be <= 0 when base == 0 (e.g. x⁻¹ * x² ⇒ x).
        const Metadata& base_zero = predIsZero(base, stack, pool);
        if(&base_zero != &FALSE){
            auto neg_frame = stack.frame();
            for(uint32_t cur = static_cast<uint32_t>(i + 1); cur != 0; cur = links[cur - 1]){
                const Metadata& exp_le = predIsNonPositive(getExponent(*frame[cur - 1]), stack, pool);
                if(&exp_le == &TRUE){
                    neg_frame.shrinkTo(0);
                    neg_frame.push(TRUE);
                    break;
                }
                if(&exp_le != &FALSE) neg_frame.push(exp_le);
            }
            if(!neg_frame.empty()){
                const Metadata& any_neg = logicalOr(neg_frame, pool);
                registerNanCondition(logicalAnd(base_zero, any_neg, pool), NanReason::DivisionByZero, stack);
            }
        }

        const Metadata* combined_exp;
        {
            auto exp_frame = stack.frame();
            for(uint32_t cur = static_cast<uint32_t>(i + 1); cur != 0; cur = links[cur - 1]){
                const size_t idx = cur - 1;
                const Metadata& exp = getExponent(*frame[idx]);
                frame[idx] = nullptr;
                exp_frame.push(exp);
            }
            combined_exp = &scalarAdd(exp_frame, stack, pool);
        }

        const Metadata& powered = scalarPow(base, *combined_exp, stack, pool);
        if(isNumber(powered.type)){
            literal_coeff.mulNode(powered);
            frame[i] = nullptr;
            if(literal_coeff.isZero() && !literal_coeff.isFloat()){
                frame.shrinkTo(0);
                return true;
            }
        }else{
            frame[i] = &powered;
        }
    }

    size_t write = 0;
    for(size_t i = 0; i < n; ++i){
        if(frame[i] != nullptr) frame[write++] = frame[i];
    }
    frame.shrinkTo(write);
    return true;
}

/// Collect terms sharing a common variable factor in O(n) without sorting.
/// Returns true if a numeric root was newly produced (requiring a re-pass for cases like √2 + √2 + √8).
bool collectLikeTerms(NodeStack::Frame& frame, RealValue& literal_term, NodeStack& stack, NodePool& pool) {
    const RationalPolicy policy = stack.rationalPolicy();
    auto s = frame.span();
    const size_t n = s.size();
    if(n < 2) return false;

    std::array<uint32_t, kSmallLinkCap> small_links;
    std::vector<uint32_t> big_links;
    uint32_t* links = small_links.data();
    if(n > kSmallLinkCap) [[unlikely]] {
        big_links.resize(n);
        links = big_links.data();
    }

    std::array<const Metadata*, kSmallLinkCap> small_fvars;
    std::vector<const Metadata*> big_fvars;
    const Metadata** fvars = small_fvars.data();
    if(n > kSmallLinkCap) [[unlikely]] {
        big_fvars.resize(n);
        fvars = big_fvars.data();
    }

    for(size_t i = 0; i < n; ++i)
        fvars[i] = &getFactorVariable(*s[i], pool);

    auto& scratch = pool.scratchSpace();
    for(size_t i = 0; i < n; ++i)
        scratch[fvars[i]->index].link = 0;

    bool has_dup = false;
    for(size_t i = 0; i < n; ++i){
        const uint32_t idx = fvars[i]->index;
        const uint32_t prev = scratch[idx].link;
        links[i] = prev;
        scratch[idx].link = static_cast<uint32_t>(i + 1);
        if(prev != 0) has_dup = true;
    }
    if(!has_dup) return false;

    bool produced_root = false;
    for(size_t i = n; i-- > 0;){
        if(frame[i] == nullptr || links[i] == 0) continue;
        const Metadata& factor_var = *fvars[i];

        RealValue coeff(0);
        for(uint32_t cur = static_cast<uint32_t>(i + 1); cur != 0; cur = links[cur - 1]){
            const size_t idx = cur - 1;
            coeff.addNode(getCoeff(*frame[idx]), policy);
            frame[idx] = nullptr;
        }

        if(coeff.isZero()){
            if(coeff.isFloat()) literal_term.add(coeff, policy);
            frame[i] = nullptr;
        }else if(!coeff.isFloat() && coeff.isOne()){
            frame[i] = &factor_var;
        }else if(!coeff.isFloat() && isNumericRoot(factor_var)){
            // Bring positive coefficient under the root: √2 + √2 ⇒ 2√2 ⇒ √8.
            frame[i] = &scalarMul(coeff.memoise(pool, policy), factor_var, stack, pool);
            produced_root = true;
        }else{
            const Metadata& coeff_node = coeff.memoise(pool, policy);
            auto term_frame = stack.frame();
            term_frame.push(coeff_node);
            if(factor_var.type == TypeScalarMul){
                term_frame.push(NaryNode::downcast(factor_var).kids());
            }else{
                term_frame.push(factor_var);
            }
            const Metadata& merged = Nary::memoiseNaryUnordered<TypeScalarMul>(term_frame.span(), pool);
            frame[i] = &merged;
        }
    }

    size_t write = 0;
    for(size_t i = 0; i < n; ++i){
        if(frame[i] != nullptr) frame[write++] = frame[i];
    }
    frame.shrinkTo(write);
    return produced_root;
}

/// If `frame` contains any TypeScalarFrac factors, hoist them into a single canonical fraction.
const Metadata* simplifyMultipliedFractions(
    NodeStack::Frame& frame, RealValue& literal_coeff, NodeStack& stack, NodePool& pool) {
    const RationalPolicy policy = stack.rationalPolicy();
    const size_t n = frame.size();
    bool has_frac = false;
    for(size_t i = 0; i < n; ++i){
        if(frame[i]->type == TypeScalarFrac){
            has_frac = true;
            break;
        }
    }
    if(!has_frac) return nullptr;

    const Metadata* den;
    {
        auto den_frame = stack.frame();
        for(size_t i = 0; i < n; ++i){
            if(frame[i]->type == TypeScalarFrac)
                den_frame.push(*BinaryNode::downcast(*frame[i]).rhs);
        }
        den = &scalarMul(den_frame, stack, pool);
    }

    const Metadata* num;
    {
        auto num_frame = stack.frame();
        if(literal_coeff.isFloat() || !literal_coeff.isOne()) num_frame.push(literal_coeff.memoise(pool, policy));
        for(size_t i = 0; i < n; ++i){
            if(frame[i]->type == TypeScalarFrac)
                num_frame.push(*BinaryNode::downcast(*frame[i]).lhs);
            else
                num_frame.push(*frame[i]);
        }
        num = &scalarMul(num_frame, stack, pool);
    }

    return &makeFraction(*num, *den, stack, pool);
}

/// If `frame` contains any TypeScalarFrac terms, cross-multiply into a single canonical fraction.
const Metadata* crossMultiplyAddedFractions(
    NodeStack::Frame& frame, NodeStack& stack, NodePool& pool) {
    const size_t n = frame.size();
    size_t frac_count = 0;
    for(size_t i = 0; i < n; ++i){
        if(frame[i]->type == TypeScalarFrac) ++frac_count;
    }
    if(frac_count == 0) return nullptr;

    // Collect unique denominators in O(n) via scratchSpace::link (stack-buffered for <= 16 fracs).
    std::array<const Metadata*, 16> small_dens;
    std::vector<const Metadata*> big_dens;
    const Metadata** unique_ptr = small_dens.data();
    if(frac_count > small_dens.size()) [[unlikely]] {
        big_dens.resize(frac_count);
        unique_ptr = big_dens.data();
    }
    size_t num_unique = 0;

    auto& scratch = pool.scratchSpace();
    for(size_t i = 0; i < n; ++i){
        if(frame[i]->type == TypeScalarFrac)
            scratch[BinaryNode::downcast(*frame[i]).rhs->index].link = 0;
    }
    for(size_t i = 0; i < n; ++i){
        if(frame[i]->type == TypeScalarFrac){
            const Metadata* d = BinaryNode::downcast(*frame[i]).rhs;
            if(scratch[d->index].link == 0){
                scratch[d->index].link = 1;
                unique_ptr[num_unique++] = d;
            }
        }
    }
    const std::span<const Metadata* const> unique_dens(unique_ptr, num_unique);

    const Metadata& common_den = (num_unique == 1) ? *unique_dens[0] : scalarMul(unique_dens, stack, pool);

    const Metadata* common_num;
    {
        auto num_frame = stack.frame();
        for(size_t i = 0; i < n; ++i){
            const Metadata* term = frame[i];
            if(term->type != TypeScalarFrac){
                num_frame.push(scalarMul(*term, common_den, stack, pool));
            }else{
                const BinaryNode& f = BinaryNode::downcast(*term);
                if(unique_dens.size() == 1){
                    num_frame.push(*f.lhs);
                }else{
                    const Metadata* mult;
                    {
                        auto m_frame = stack.frame();
                        for(const Metadata* ud : unique_dens){
                            if(ud != f.rhs) m_frame.push(*ud);
                        }
                        mult = &scalarMul(m_frame, stack, pool);
                    }
                    num_frame.push(scalarMul(*f.lhs, *mult, stack, pool));
                }
            }
        }
        common_num = &scalarAdd(num_frame, stack, pool);
    }

    return &makeFraction(*common_num, common_den, stack, pool);
}

/// Fast O(n) check: can a monomial `mono` share a common factor with an ADD `sum`?
/// A monomial factor `b` divides `sum` only if `b` appears in *every* term of `sum`.
bool monomialMayDivideSum(const Metadata& mono, const Metadata& sum) NOEXCEPT_IN_RELEASE {
    ASSERT(sum.type == TypeScalarAdd);
    const NaryNode& add = NaryNode::downcast(sum);

    auto termHasBase = [](const Metadata& term, const Metadata& base) noexcept -> bool {
        if(isNumber(term.type)) return false;
        if(term.type == TypeScalarMul){
            for(const Metadata* f : NaryNode::downcast(term).kids()){
                if(!isNumber(f->type) && &getBase(*f) == &base) return true;
            }
            return false;
        }
        return &getBase(term) == &base;
    };

    auto baseDividesAllTerms = [&](const Metadata& base) noexcept -> bool {
        for(const Metadata* term : add.kids()){
            if(!termHasBase(*term, base)) return false;
        }
        return true;
    };

    if(isNumber(mono.type)) return false;
    if(mono.type == TypeScalarMul){
        for(const Metadata* f : NaryNode::downcast(mono).kids()){
            if(!isNumber(f->type) && baseDividesAllTerms(getBase(*f))) return true;
        }
        return false;
    }
    return baseDividesAllTerms(getBase(mono));
}

/// Return true if `sum` is an affine (total degree 1) polynomial in its leaf variables
/// (every term is either a number, a single non-power variable, or `num * var`).
bool isAffineSum(const Metadata& sum) NOEXCEPT_IN_RELEASE {
    ASSERT(sum.type == TypeScalarAdd);
    for(const Metadata* term : NaryNode::downcast(sum).kids()){
        if(isNumber(term->type)) continue;
        if(term->type == TypeScalarPower) return false;
        if(term->type == TypeScalarMul){
            const NaryNode& m = NaryNode::downcast(*term);
            if(m.nargs != 2 || !isNumber(m.args[0]->type) || m.args[1]->type == TypeScalarPower)
                return false;
        }
    }
    return true;
}

/// Fast O(n) check: do two ADD nodes share at least one base variable?
bool sumsShareAnyBase(const Metadata& a, const Metadata& b, NodePool& pool) {
    auto& scratch = pool.scratchSpace();

    auto markTerm = [&](const Metadata& term, bool val) {
        if(isNumber(term.type)) return;
        if(term.type == TypeScalarMul){
            for(const Metadata* f : NaryNode::downcast(term).kids())
                if(!isNumber(f->type)) scratch[getBase(*f).index].is_visited = val;
        }else{
            scratch[getBase(term).index].is_visited = val;
        }
    };
    auto checkTerm = [&](const Metadata& term) -> bool {
        if(isNumber(term.type)) return false;
        if(term.type == TypeScalarMul){
            for(const Metadata* f : NaryNode::downcast(term).kids())
                if(!isNumber(f->type) && scratch[getBase(*f).index].is_visited) return true;
            return false;
        }
        return scratch[getBase(term).index].is_visited;
    };

    for(const Metadata* t : NaryNode::downcast(b).kids()) markTerm(*t, false);
    for(const Metadata* t : NaryNode::downcast(a).kids()) markTerm(*t, true);
    for(const Metadata* t : NaryNode::downcast(b).kids())
        if(checkTerm(*t)) return true;
    return false;
}

/// Canonicalise `num / den` into a hoisted `TypeScalarFrac` (or simpler expression).
const Metadata& makeFraction(
    const Metadata& num_in, const Metadata& den_in, NodeStack& stack, NodePool& pool,
    bool allow_poly_reduce) {
    const Metadata& zero = Integer::getStaticMemoisedPositive(0);
    const Metadata& one = Integer::getStaticMemoisedPositive(1);

    if(&num_in == &zero && den_in.type != TypeFloat){
        registerNanCondition(predIsZero(den_in, stack, pool), NanReason::DivisionByZero, stack);
        return zero;
    }
    if(&num_in == &den_in && den_in.type != TypeFloat){
        registerNanCondition(predIsZero(den_in, stack, pool), NanReason::DivisionByZero, stack);
        return one;
    }

    if(isNumber(den_in.type)){
        RealValue inv = RealValue::fromNode(den_in);
        inv.invert();
        return scalarMul(num_in, inv.memoise(pool), stack, pool);
    }

    if(num_in.type == TypeScalarFrac){
        const BinaryNode& nf = BinaryNode::downcast(num_in);
        return makeFraction(*nf.lhs, scalarMul(*nf.rhs, den_in, stack, pool), stack, pool);
    }

    if(den_in.type == TypeScalarFrac){
        const BinaryNode& df = BinaryNode::downcast(den_in);
        return makeFraction(scalarMul(num_in, *df.rhs, stack, pool), *df.lhs, stack, pool);
    }

    const Metadata* num = &num_in;
    const Metadata* den = &den_in;

    // Normalize denominator's leading numeric coefficient to +1.
    const Metadata& scale = canonicalScaling(*den);
    if(&scale != &one){
        RealValue inv = RealValue::fromNode(scale);
        inv.invert();
        const Metadata& inv_node = inv.memoise(pool);
        num = &scalarMul(*num, inv_node, stack, pool);
        den = &scalarMul(*den, inv_node, stack, pool);
        if(num == den){
            registerNanCondition(predIsZero(*den, stack, pool), NanReason::DivisionByZero, stack);
            return one;
        }
        if(isExactNumber(den->type)){
            RealValue d_inv = RealValue::fromNode(*den);
            d_inv.invert();
            return scalarMul(*num, d_inv.memoise(pool), stack, pool);
        }
    }

    // Cancel common monomial base factors when neither side is an ADD.
    if(num->type != TypeScalarAdd && den->type != TypeScalarAdd){
        if(num->type != TypeScalarMul && den->type != TypeScalarMul && &getBase(*num) != &getBase(*den))
            return Binary::memoiseBinary<TypeScalarFrac>(*num, *den, pool);

        constexpr size_t kInlineCap = 16;
        std::array<const Metadata*, kInlineCap> small_num, small_den;
        std::vector<const Metadata*> big_num, big_den;
        const Metadata** num_ptr = small_num.data();
        const Metadata** den_ptr = small_den.data();
        size_t num_len = 1;
        size_t den_len = 1;

        if(num->type == TypeScalarMul){
            const auto kids = NaryNode::downcast(*num).kids();
            num_len = kids.size();
            if(num_len > kInlineCap) [[unlikely]] {
                big_num.assign(kids.begin(), kids.end());
                num_ptr = big_num.data();
            }else{
                std::copy(kids.begin(), kids.end(), num_ptr);
            }
        }else{
            num_ptr[0] = num;
        }

        if(den->type == TypeScalarMul){
            const auto kids = NaryNode::downcast(*den).kids();
            den_len = kids.size();
            if(den_len > kInlineCap) [[unlikely]] {
                big_den.assign(kids.begin(), kids.end());
                den_ptr = big_den.data();
            }else{
                std::copy(kids.begin(), kids.end(), den_ptr);
            }
        }else{
            den_ptr[0] = den;
        }

        bool cancelled = false;
        for(size_t di = 0; di < den_len; ++di){
            if(den_ptr[di] == nullptr) continue;
            const Metadata& d_base = getBase(*den_ptr[di]);
            for(size_t ni = 0; ni < num_len; ++ni){
                if(num_ptr[ni] == nullptr) continue;
                if(&getBase(*num_ptr[ni]) != &d_base) continue;

                const Metadata& diff = scalarSub(
                    getExponent(*num_ptr[ni]), getExponent(*den_ptr[di]), stack, pool);
                cancelled = true;
                if(&diff == &zero){
                    registerNanCondition(predIsZero(d_base, stack, pool), NanReason::DivisionByZero, stack);
                    num_ptr[ni] = nullptr;
                    den_ptr[di] = nullptr;
                }else if(isNegativeExactNumber(diff)){
                    num_ptr[ni] = nullptr;
                    den_ptr[di] = &scalarPow(d_base, scalarNeg(diff, stack, pool), stack, pool);
                }else{
                    registerNanCondition(predIsZero(d_base, stack, pool), NanReason::DivisionByZero, stack);
                    den_ptr[di] = nullptr;
                    num_ptr[ni] = &scalarPow(d_base, diff, stack, pool);
                }
                break;
            }
        }

        if(cancelled){
            const Metadata* new_num;
            {
                auto nf = stack.frame();
                for(size_t i = 0; i < num_len; ++i) if(num_ptr[i]) nf.push(*num_ptr[i]);
                new_num = &scalarMul(nf, stack, pool);
            }
            const Metadata* new_den;
            {
                auto df = stack.frame();
                for(size_t i = 0; i < den_len; ++i) if(den_ptr[i]) df.push(*den_ptr[i]);
                new_den = &scalarMul(df, stack, pool);
            }
            return makeFraction(*new_num, *new_den, stack, pool, allow_poly_reduce);
        }
    }else if(allow_poly_reduce && (num->type == TypeScalarAdd || den->type == TypeScalarAdd)){
        // Two affine (degree 1) polynomials over Q are irreducible, so they share a non-constant
        // GCD iff num = c * den. Since den is already leading-coeff normalised, check in O(n)
        // without invoking FLINT.
        if(num->type == TypeScalarAdd && den->type == TypeScalarAdd &&
           isAffineSum(*num) && isAffineSum(*den)){
            if(NaryNode::downcast(*num).nargs == NaryNode::downcast(*den).nargs){
                const Metadata& num_scale = canonicalScaling(*num);
                if(&num_scale != &one){
                    RealValue inv = RealValue::fromNode(num_scale);
                    inv.invert();
                    if(&scalarMul(*num, inv.memoise(pool), stack, pool) == den){
                        registerNanCondition(predIsZero(*den, stack, pool), NanReason::DivisionByZero, stack);
                        return num_scale;
                    }
                }
            }
            return Binary::memoiseBinary<TypeScalarFrac>(*num, *den, pool);
        }

        // Fast O(n) pre-checks avoid invoking FLINT on disjoint or indivisible fractions (e.g. (ad+bc)/(cd)).
        const bool worth_flint =
            (num->type == TypeScalarAdd && den->type == TypeScalarAdd)
                ? sumsShareAnyBase(*num, *den, pool)
                : (num->type == TypeScalarAdd ? monomialMayDivideSum(*den, *num)
                                              : monomialMayDivideSum(*num, *den));
        if(worth_flint){
            const auto [red_num, red_den] = attemptPolynomialFractionReduction(*num, *den, stack, pool);
            if(red_num != nullptr)
                return makeFraction(*red_num, *red_den, stack, pool, /*allow_poly_reduce=*/false);
        }
    }

    return Binary::memoiseBinary<TypeScalarFrac>(*num, *den, pool);
}

void recordZeroAnnihilatedSingularity(const Metadata& f, NodeStack& stack, NodePool& pool) {
    if(f.type == TypeScalarFrac){
        registerNanCondition(predIsZero(*BinaryNode::downcast(f).rhs, stack, pool), NanReason::DivisionByZero, stack);
    }else if(f.type == TypeScalarPower){
        const BinaryNode& p = BinaryNode::downcast(f);
        const Metadata& base_zero = predIsZero(*p.lhs, stack, pool);
        if(&base_zero != &FALSE){
            const Metadata& exp_le = predIsNonPositive(*p.rhs, stack, pool);
            if(&exp_le != &FALSE)
                registerNanCondition(logicalAnd(base_zero, exp_le, pool), NanReason::DivisionByZero, stack);
        }
    }else if(f.type == TypeScalarMul){
        for(const Metadata* kid : NaryNode::downcast(f).kids())
            recordZeroAnnihilatedSingularity(*kid, stack, pool);
    }
}

/// Core canonicalisation of an already-flattened MUL frame.
const Metadata& canonicaliseMulFrame(NodeStack::Frame& frame, NodeStack& stack, NodePool& pool) {
    const RationalPolicy policy = stack.rationalPolicy();
    MulFoldInfo fold = foldMulNumbers(frame, policy);
    RealValue& literal_coeff = fold.coeff;
    if(literal_coeff.isZero()){
        if(!literal_coeff.isFloat()){
            for(const Metadata* f : frame.span())
                recordZeroAnnihilatedSingularity(*f, stack, pool);
        }
        return literal_coeff.memoise(pool, policy);
    }

    if(fold.has_numeric_root){
        foldIrrationalFactors(frame, literal_coeff, pool);
        if(literal_coeff.isZero()) return literal_coeff.memoise(pool, policy);
    }

    const bool collected_bases = collectLikeBases(frame, literal_coeff, stack, pool);
    if(literal_coeff.isZero()) return literal_coeff.memoise(pool, policy);

    // Re-fold numeric roots only if collectLikeBases modified the frame (e.g. created a new root).
    if(collected_bases){
        foldIrrationalFactors(frame, literal_coeff, pool);
    }

    // Absorb redundant sgn(u)^2 when u (or u^k) is also a factor: u * sgn(u)^2 = u.
    if(fold.has_sgn_sq || collected_bases){
        const size_t n_cur = frame.size();
        bool removed_any = false;
        for(size_t i = 0; i < n_cur; ++i){
            const Metadata* f = frame[i];
            if(!f || f->type != TypeScalarPower) continue;
            const BinaryNode& bp = BinaryNode::downcast(*f);
            if(bp.lhs->type != TypeSgn || bp.rhs != &Integer::getStaticMemoisedPositive(2).metadata) continue;
            const Metadata& sgn_base = getBase(UnaryNode::getChild(*bp.lhs));
            for(size_t j = 0; j < n_cur; ++j){
                if(j != i && frame[j] && &getBase(*frame[j]) == &sgn_base){
                    frame[i] = nullptr;
                    removed_any = true;
                    break;
                }
            }
        }
        if(removed_any){
            size_t write = 0;
            for(size_t i = 0; i < n_cur; ++i)
                if(frame[i] != nullptr) frame[write++] = frame[i];
            frame.shrinkTo(write);
        }
    }

    // Hoist multiplied fractions before distributing over ADD (also check if collectLikeBases created one).
    if(fold.has_frac || collected_bases){
        if(const Metadata* frac = simplifyMultipliedFractions(frame, literal_coeff, stack, pool))
            return *frac;
    }

    // Product-to-sum: cos(A) * cos(B) ⇒ (1/2) * (cos(A - B) + cos(A + B))
    if(fold.has_cos || collected_bases){
        const size_t n_cur = frame.size();
        size_t first_cos = n_cur;
        size_t second_cos = n_cur;
        for(size_t i = 0; i < n_cur; ++i){
            if(frame[i]->type == TypeCos){
                if(first_cos == n_cur){
                    first_cos = i;
                }else{
                    second_cos = i;
                    break;
                }
            }
        }
        if(second_cos < n_cur){
            const Metadata& a = UnaryNode::getChild(*frame[first_cos]);
            const Metadata& b = UnaryNode::getChild(*frame[second_cos]);
            const Metadata& sum = scalarAdd(
                scalarCos(scalarSub(a, b, stack, pool), stack, pool),
                scalarCos(scalarAdd(a, b, stack, pool), stack, pool),
                stack, pool);
            if(sum.type == TypeZero) return Integer::getStaticMemoisedPositive(0);
            literal_coeff.mulNode(Rational::getStaticMemoisedPositive(1, 2), policy);
            auto next_frame = stack.frame();
            if(literal_coeff.isFloat() || !literal_coeff.isOne()) next_frame.push(literal_coeff.memoise(pool, policy));
            for(size_t i = 0; i < n_cur; ++i){
                if(i == first_cos) next_frame.push(sum);
                else if(i != second_cos) next_frame.push(*frame[i]);
            }
            return scalarMul(next_frame, stack, pool);
        }
    }

    // Distribute over ADD factors directly into a single sum frame (avoids intermediate ADD nodes).
    if(fold.has_add || collected_bases){
        constexpr size_t kMaxDirectAdds = 16;
        constexpr size_t kMaxDirectTerms = 4096;
        std::array<const NaryNode*, kMaxDirectAdds> adds;
        size_t num_adds = 0;
        size_t first_add_idx = frame.size();
        size_t total_terms = 1;
        bool can_direct_expand = true;

        const size_t n_cur = frame.size();
        for(size_t i = 0; i < n_cur; ++i){
            if(frame[i]->type == TypeScalarAdd){
                if(first_add_idx == n_cur) first_add_idx = i;
                const NaryNode& add_node = NaryNode::downcast(*frame[i]);
                if(num_adds < kMaxDirectAdds && total_terms <= kMaxDirectTerms / add_node.nargs){
                    adds[num_adds++] = &add_node;
                    total_terms *= add_node.nargs;
                }else{
                    can_direct_expand = false;
                }
            }
        }

        if(first_add_idx < n_cur){
            const Metadata* coeff_node = (!literal_coeff.isFloat() && literal_coeff.isOne()) ? nullptr : &literal_coeff.memoise(pool, policy);

            if(can_direct_expand && num_adds >= 2){
                // Copy non-ADD factors into a small stack buffer before opening sum_frame.
                std::array<const Metadata*, 16> small_others;
                std::vector<const Metadata*> big_others;
                const Metadata** others_ptr = small_others.data();
                const size_t num_others = n_cur - num_adds;
                if(num_others > small_others.size()) [[unlikely]] {
                    big_others.resize(num_others);
                    others_ptr = big_others.data();
                }
                size_t oi = 0;
                for(size_t i = 0; i < n_cur; ++i){
                    if(frame[i]->type != TypeScalarAdd) others_ptr[oi++] = frame[i];
                }

                std::array<size_t, kMaxDirectAdds> idx{};
                auto sum_frame = stack.frame();
                for(;;){
                    const Metadata* prod;
                    {
                        auto child_frame = stack.frame();
                        if(coeff_node) child_frame.push(*coeff_node);
                        for(size_t j = 0; j < num_others; ++j) child_frame.push(*others_ptr[j]);
                        for(size_t a = 0; a < num_adds; ++a) child_frame.push(*adds[a]->args[idx[a]]);
                        prod = &scalarMul(child_frame, stack, pool);
                    }
                    sum_frame.push(*prod);

                    size_t pos = num_adds;
                    while(pos-- > 0){
                        if(++idx[pos] < adds[pos]->nargs) break;
                        idx[pos] = 0;
                        if(pos == 0) goto done_direct_expand;
                    }
                }
            done_direct_expand:
                return scalarAdd(sum_frame, stack, pool);
            }

            // Single ADD factor (or fallback when product exceeds kMaxDirectAdds / kMaxDirectTerms).
            const NaryNode& add_node = NaryNode::downcast(*frame[first_add_idx]);
            auto sum_frame = stack.frame();
            for(const Metadata* term : add_node.kids()){
                const Metadata* prod;
                {
                    auto child_frame = stack.frame();
                    if(coeff_node) child_frame.push(*coeff_node);
                    for(size_t j = 0; j < n_cur; ++j){
                        if(j != first_add_idx) child_frame.push(*frame[j]);
                    }
                    child_frame.push(*term);
                    prod = &scalarMul(child_frame, stack, pool);
                }
                sum_frame.push(*prod);
            }
            return scalarAdd(sum_frame, stack, pool);
        }
    }

    const size_t remaining = frame.size();
    const bool unit_exact = !literal_coeff.isFloat() && literal_coeff.isOne();
    if(remaining == 0) return literal_coeff.memoise(pool, policy);
    if(remaining == 1 && unit_exact) return *frame[0];

    if(!unit_exact){
        // Canonical invariant: numeric coefficient is always at index 0 of TypeScalarMul.
        const Metadata& coeff_node = literal_coeff.memoise(pool, policy);
        auto out_frame = stack.frame();
        out_frame.push(coeff_node);
        for(size_t j = 0; j < remaining; ++j)
            out_frame.push(*frame[j]);
        return Nary::memoiseNaryUnordered<TypeScalarMul>(out_frame.span(), pool);
    }

    return Nary::memoiseNaryUnordered<TypeScalarMul>(frame.span(), pool);
}

/// Core canonicalisation of an already-flattened ADD frame.
const Metadata& canonicaliseAddFrame(NodeStack::Frame& frame, NodeStack& stack, NodePool& pool) {
    const RationalPolicy policy = stack.rationalPolicy();
    AddFoldInfo fold = foldAddNumbers(frame, policy);
    RealValue& literal_term = fold.term;

    while(collectLikeTerms(frame, literal_term, stack, pool)) {}

    if(!literal_term.isZero() || (literal_term.isFloat() && frame.size() == 0))
        frame.push(literal_term.memoise(pool, policy));

    const size_t remaining = frame.size();
    if(remaining == 0) return Integer::getStaticMemoisedPositive(0);
    if(remaining == 1) return *frame[0];

    if(fold.has_frac){
        if(const Metadata* frac = crossMultiplyAddedFractions(frame, stack, pool))
            return *frac;
    }

    return Nary::memoiseNaryUnordered<TypeScalarAdd>(frame.span(), pool);
}

}  // namespace

const Metadata& scalarNeg(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    switch(arg.type){
        case TypeZero:
            return arg;
        case TypeIntNativePos:
            return Integer::memoiseIntNegative(NativeIntegerNode::downcast(arg).payload, pool);
        case TypeIntNativeNeg:
            return Integer::memoiseIntPositive(NativeIntegerNode::downcast(arg).payload, pool);
        case TypeRatNativePos:
            return Rational::memoiseRationalNegativeAlreadyReduced(NativeRationalNode::downcast(arg).payload, pool);
        case TypeRatNativeNeg:
            return Rational::memoiseRationalPositiveAlreadyReduced(NativeRationalNode::downcast(arg).payload, pool);
        case TypeFloat:
            return Float::memoiseFloat(-FloatNode::downcast(arg).payload, pool);
        case TypeScalarMul: {
            const NaryNode& m = NaryNode::downcast(arg);
            if(m.nargs == 2 && m.args[0] == &Integer::getStaticMemoisedNegative(1).metadata)
                return *m.args[1];
            return scalarMul(Integer::getStaticMemoisedNegative(1), arg, stack, pool);
        }
        case TypeScalarAdd:
        case TypeScalarFrac:
        case TypeIntBig:
        case TypeRatBig:
            return scalarMul(Integer::getStaticMemoisedNegative(1), arg, stack, pool);
        default: {
            // Non-compound node (symbol, PI, E, Cos, Arccos, Arctan, Power): -arg = (-1) * arg.
            const Metadata* pair[2] = {&Integer::getStaticMemoisedNegative(1).metadata, &arg};
            return Nary::memoiseNaryUnordered<TypeScalarMul>(std::span<const Metadata* const>(pair, 2), pool);
        }
    }
}

const Metadata& scalarSub(const Metadata& lhs, const Metadata& rhs, NodeStack& stack, NodePool& pool) {
    return scalarAdd(lhs, scalarNeg(rhs, stack, pool), stack, pool);
}

const Metadata& scalarReciprocal(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    const RationalPolicy policy = stack.rationalPolicy();
    if(policy != RationalPolicy::ArbitraryPrecision && isNumber(arg.type) && arg.type != TypeZero){
        RealValue v = RealValue::fromNode(arg, policy);
        v.invert(policy);
        return v.memoise(pool, policy);
    }
    return scalarPow(arg, Integer::getStaticMemoisedNegative(1), stack, pool);
}

const Metadata& scalarDiv(const Metadata& num, const Metadata& den, NodeStack& stack, NodePool& pool) {
    return scalarMul(num, scalarReciprocal(den, stack, pool), stack, pool);
}

const Metadata& scalarSqrt(const Metadata& arg, NodeStack& stack, NodePool& pool) {
    return scalarPow(arg, Rational::getStaticMemoisedPositive(1, 2), stack, pool);
}

const Metadata& scalarAdd(const Metadata& lhs, const Metadata& rhs, NodeStack& stack, NodePool& pool) {
    const RationalPolicy policy = stack.rationalPolicy();
    if(policy == RationalPolicy::ArbitraryPrecision){
        if(lhs.type == TypeZero) return rhs;
        if(rhs.type == TypeZero) return lhs;
    }

    const bool l_num = isNumber(lhs.type);
    const bool r_num = isNumber(rhs.type);
    if(l_num && r_num){
        RealValue sum = RealValue::fromNode(lhs, policy);
        sum.addNode(rhs, policy);
        return sum.memoise(pool, policy);
    }

    if(lhs.type == TypeZero) return rhs;
    if(rhs.type == TypeZero) return lhs;

    auto isSimpleAddAtom = [](Type t) noexcept {
        return t != TypeScalarAdd && t != TypeScalarMul && t != TypeScalarFrac;
    };
    if(&lhs != &rhs && isSimpleAddAtom(lhs.type) && isSimpleAddAtom(rhs.type) &&
       (policy == RationalPolicy::ArbitraryPrecision || (!l_num && !r_num))){
        const Metadata* pair[2] = {&lhs, &rhs};
        return Nary::memoiseNaryUnordered<TypeScalarAdd>(std::span<const Metadata* const>(pair, 2), pool);
    }

    const Metadata* args[2] = {&lhs, &rhs};
    return scalarAdd(std::span<const Metadata* const>(args, 2), stack, pool);
}

const Metadata& scalarMul(const Metadata& lhs, const Metadata& rhs, NodeStack& stack, NodePool& pool) {
    const RationalPolicy policy = stack.rationalPolicy();
    const bool l_num = isNumber(lhs.type);
    const bool r_num = isNumber(rhs.type);
    if(l_num && r_num){
        RealValue prod = RealValue::fromNode(lhs, policy);
        prod.mulNode(rhs, policy);
        return prod.memoise(pool, policy);
    }

    if(lhs.type == TypeZero){
        recordZeroAnnihilatedSingularity(rhs, stack, pool);
        return Integer::getStaticMemoisedPositive(0);
    }
    if(rhs.type == TypeZero){
        recordZeroAnnihilatedSingularity(lhs, stack, pool);
        return Integer::getStaticMemoisedPositive(0);
    }
    if(lhs.type == TypeFloat && FloatNode::downcast(lhs).payload == static_cast<FloatingPoint>(0.0))
        return lhs;
    if(rhs.type == TypeFloat && FloatNode::downcast(rhs).payload == static_cast<FloatingPoint>(0.0))
        return rhs;
    const Metadata& one = Integer::getStaticMemoisedPositive(1);
    if(&lhs == &one) return rhs;
    if(&rhs == &one) return lhs;

    auto isSimpleMulAtom = [](Type t) noexcept {
        return t != TypeScalarAdd && t != TypeScalarMul && t != TypeScalarFrac && t != TypeScalarPower;
    };
    if(l_num && isSimpleMulAtom(rhs.type) && policy == RationalPolicy::ArbitraryPrecision){
        // Canonical invariant: numeric coefficient at index 0.
        const Metadata* pair[2] = {&lhs, &rhs};
        return Nary::memoiseNaryUnordered<TypeScalarMul>(std::span<const Metadata* const>(pair, 2), pool);
    }
    if(r_num && isSimpleMulAtom(lhs.type) && policy == RationalPolicy::ArbitraryPrecision){
        const Metadata* pair[2] = {&rhs, &lhs};
        return Nary::memoiseNaryUnordered<TypeScalarMul>(std::span<const Metadata* const>(pair, 2), pool);
    }
    if(!l_num && !r_num && &lhs != &rhs &&
       isSimpleMulAtom(lhs.type) && isSimpleMulAtom(rhs.type) &&
       !(lhs.type == TypeCos && rhs.type == TypeCos)){
        const Metadata* pair[2] = {&lhs, &rhs};
        return Nary::memoiseNaryUnordered<TypeScalarMul>(std::span<const Metadata* const>(pair, 2), pool);
    }

    const Metadata* args[2] = {&lhs, &rhs};
    return scalarMul(std::span<const Metadata* const>(args, 2), stack, pool);
}

const Metadata& scalarAdd(std::span<const Metadata* const> args, NodeStack& stack, NodePool& pool) {
    if(args.empty()) [[unlikely]] return Integer::getStaticMemoisedPositive(0);
    if(args.size() == 1) [[unlikely]] {
        const RationalPolicy policy = stack.rationalPolicy();
        if(policy != RationalPolicy::ArbitraryPrecision && isNumber(args[0]->type)){
            RealValue v = RealValue::fromNode(*args[0], policy);
            return v.memoise(pool, policy);
        }
        return *args[0];
    }

    auto work = stack.frame();
    flattenCommutativeInto<TypeScalarAdd>(args, stack, work);
    return canonicaliseAddFrame(work, stack, pool);
}

const Metadata& scalarMul(std::span<const Metadata* const> args, NodeStack& stack, NodePool& pool) {
    if(args.empty()) [[unlikely]] return Integer::getStaticMemoisedPositive(1);
    if(args.size() == 1) [[unlikely]] {
        const RationalPolicy policy = stack.rationalPolicy();
        if(policy != RationalPolicy::ArbitraryPrecision && isNumber(args[0]->type)){
            RealValue v = RealValue::fromNode(*args[0], policy);
            return v.memoise(pool, policy);
        }
        return *args[0];
    }

    auto work = stack.frame();
    flattenCommutativeInto<TypeScalarMul>(args, stack, work);
    return canonicaliseMulFrame(work, stack, pool);
}

const Metadata& scalarPow(const Metadata& base, const Metadata& exp, NodeStack& stack, NodePool& pool) {
    constexpr const Metadata& zero = Integer::getStaticMemoisedPositive(0);
    constexpr const Metadata& one = Integer::getStaticMemoisedPositive(1);

    if(&exp == &zero){
        registerNanCondition(predIsZero(base, stack, pool), NanReason::ZeroToNonPositivePower, stack);
        return (base.type == TypeFloat) ? Float::memoiseFloat(static_cast<FloatingPoint>(1.0), pool) : one;
    }
    if(&exp == &one) return base;
    if(&base == &one) return (exp.type == TypeFloat) ? Float::memoiseFloat(static_cast<FloatingPoint>(1.0), pool) : one;
    if(&base == &zero){
        if(exp.type == TypeFloat){
            const FloatingPoint e = FloatNode::downcast(exp).payload;
            if(e <= static_cast<FloatingPoint>(0.0))
                registerNanCondition(TRUE, NanReason::ZeroToNonPositivePower, stack);
            return Float::memoiseFloat(std::pow(static_cast<FloatingPoint>(0.0), e), pool);
        }
        if(isNegativeExactNumber(exp)){
            registerNanCondition(TRUE, NanReason::ZeroToNonPositivePower, stack);
            return Binary::memoiseBinary<TypeScalarPower>(base, exp, pool);
        }
        registerNanCondition(predIsNonPositive(exp, stack, pool), NanReason::ZeroToNonPositivePower, stack);
        return zero;
    }

    // Floating-point numeric power: absorbs exact numeric counterpart via std::pow.
    if(isNumber(base.type) && isNumber(exp.type) && (base.type == TypeFloat || exp.type == TypeFloat)){
        const FloatingPoint b = RealValue::fromNode(base).toFloat();
        const FloatingPoint e = RealValue::fromNode(exp).toFloat();
        return Float::memoiseFloat(std::pow(b, e), pool);
    }

    // Exponential/logarithm cancellations when base is Euler's number `e`:
    //   e^(float) = exp(float),  e^(ln(u)) = u,  e^(y * ln(u)) = u^y,  e^(a + b) splits out simplifying terms.
    if(&base == &E){
        if(exp.type == TypeFloat)
            return Float::memoiseFloat(std::exp(FloatNode::downcast(exp).payload), pool);
        if(exp.type == TypeLn)
            return UnaryNode::getChild(exp);

        if(exp.type == TypeScalarMul){
            // Pick the TypeLn factor with smallest Metadata::index for deterministic canonicalisation
            // (e.g. e^(ln(x)*ln(y)) is invariant to unordered TypeScalarMul child order).
            const NaryNode& mul = NaryNode::downcast(exp);
            size_t best_ln = mul.nargs;
            for(size_t i = 0; i < mul.nargs; ++i){
                if(mul.args[i]->type == TypeLn){
                    if(best_ln == mul.nargs || mul.args[i]->index < mul.args[best_ln]->index)
                        best_ln = i;
                }
            }
            if(best_ln < mul.nargs){
                const Metadata& u = UnaryNode::getChild(*mul.args[best_ln]);
                const Metadata* rest;
                if(mul.nargs == 2){
                    rest = mul.args[1 - best_ln];
                }else{
                    auto rest_frame = stack.frame();
                    for(size_t j = 0; j < mul.nargs; ++j)
                        if(j != best_ln) rest_frame.push(*mul.args[j]);
                    rest = &scalarMul(rest_frame, stack, pool);
                }
                return scalarPow(u, *rest, stack, pool);
            }
        }

        if(exp.type == TypeScalarAdd){
            const NaryNode& add = NaryNode::downcast(exp);
            auto trySimplifyTerm = [&](const Metadata& term) -> const Metadata* {
                if(term.type == TypeLn) return &UnaryNode::getChild(term);
                if(term.type == TypeScalarMul){
                    const NaryNode& m = NaryNode::downcast(term);
                    for(size_t i = 0; i < m.nargs; ++i){
                        if(m.args[i]->type == TypeLn)
                            return &scalarPow(E, term, stack, pool);
                    }
                }
                return nullptr;
            };

            bool any_simplified = false;
            for(const Metadata* term : add.kids()){
                if(term->type == TypeLn){ any_simplified = true; break; }
                if(term->type == TypeScalarMul){
                    for(const Metadata* f : NaryNode::downcast(*term).kids()){
                        if(f->type == TypeLn){ any_simplified = true; break; }
                    }
                    if(any_simplified) break;
                }
            }
            if(any_simplified){
                constexpr size_t kInlineCap = 16;
                std::array<const Metadata*, kInlineCap> small_simp;
                std::vector<const Metadata*> big_simp;
                const Metadata** simp_ptr = small_simp.data();
                if(add.nargs > kInlineCap) [[unlikely]] {
                    big_simp.resize(add.nargs);
                    simp_ptr = big_simp.data();
                }
                size_t num_simp = 0;
                const Metadata* rem_sum;
                {
                    auto rem_frame = stack.frame();
                    for(const Metadata* term : add.kids()){
                        if(const Metadata* simp = trySimplifyTerm(*term))
                            simp_ptr[num_simp++] = simp;
                        else
                            rem_frame.push(*term);
                    }
                    rem_sum = (rem_frame.size() == 0) ? &zero : &scalarAdd(rem_frame, stack, pool);
                }
                auto prod_frame = stack.frame();
                for(size_t i = 0; i < num_simp; ++i) prod_frame.push(*simp_ptr[i]);
                if(rem_sum != &zero)
                    prod_frame.push(scalarPow(E, *rem_sum, stack, pool));
                return scalarMul(prod_frame, stack, pool);
            }
        }
    }

    // Power of a power: (x^a)^b ⇒ x^(a*b)
    // NOTE (soundness): branch-free algebraic rule (e.g. (x^2)^(1/2) -> x rather than |x|);
    // EVENTUALLY tighten for even roots / negative bases once `abs`/`sgn` assumptions are wired in.
    if(base.type == TypeScalarPower){
        const BinaryNode& bp = BinaryNode::downcast(base);
        const Metadata& base_zero = predIsZero(*bp.lhs, stack, pool);
        if(&base_zero != &FALSE){
            const Metadata& a_le = predIsNonPositive(*bp.rhs, stack, pool);
            const Metadata& b_le = predIsNonPositive(exp, stack, pool);
            const Metadata& any_le = logicalOr(a_le, b_le, pool);
            if(&any_le != &FALSE)
                registerNanCondition(logicalAnd(base_zero, any_le, pool), NanReason::ZeroToNonPositivePower, stack);
        }
        return scalarPow(*bp.lhs, scalarMul(*bp.rhs, exp, stack, pool), stack, pool);
    }

    // Power of a fraction: (a / b)^e
    if(base.type == TypeScalarFrac){
        const BinaryNode& f = BinaryNode::downcast(base);
        if(exp.type == TypeIntNativePos || exp.type == TypeRatNativePos){
            return makeFraction(
                scalarPow(*f.lhs, exp, stack, pool),
                scalarPow(*f.rhs, exp, stack, pool),
                stack, pool);
        }
        if(exp.type == TypeIntNativeNeg){
            const Metadata& pos_exp = Integer::memoiseIntPositive(NativeIntegerNode::downcast(exp).payload, pool);
            return scalarPow(makeFraction(*f.rhs, *f.lhs, stack, pool), pos_exp, stack, pool);
        }
        if(exp.type == TypeRatNativeNeg){
            const NativeRational r = NativeRationalNode::downcast(exp).payload;
            const Metadata& pos_exp = Rational::memoiseRationalPositiveAlreadyReduced(r, pool);
            return scalarPow(makeFraction(*f.rhs, *f.lhs, stack, pool), pos_exp, stack, pool);
        }
    }

    // Exact numeric base rules
    if(isExactNumber(base.type)){
        // Integer exponent
        if(exp.type == TypeIntNativePos || exp.type == TypeIntNativeNeg){
            const uint64_t mag = NativeIntegerNode::downcast(exp).payload;
            if(mag <= 10000ULL){
                RealValue b = RealValue::fromNode(base);
                if(exp.type == TypeIntNativeNeg) b.invert();
                return realValuePowU64(std::move(b), mag).memoise(pool);
            }
        }
        // Rational exponent on exact numeric base: b^(p/q)
        if(exp.type == TypeRatNativePos || exp.type == TypeRatNativeNeg){
            const NativeRational r = NativeRationalNode::downcast(exp).payload;
            if(r.num <= 10000ULL){
                const bool exp_neg = (exp.type == TypeRatNativeNeg);
                if(!isNegativeExactNumber(base)){
                    return exactNumericPowRat(base, r.num, r.den, exp_neg, pool);
                }else if(r.den % 2 == 1){
                    // Odd root of a negative real number: (-b)^(p/q) = (-1)^p * b^(p/q).
                    RealValue pos_base = RealValue::fromNode(base);
                    pos_base.negate();
                    const Metadata& mag_res = exactNumericPowRat(pos_base.memoise(pool), r.num, r.den, exp_neg, pool);
                    return (r.num % 2 == 1) ? scalarNeg(mag_res, stack, pool) : mag_res;
                }
            }
        }
        // Product law for added exponent: a^(c + rest) ⇒ a^c * a^rest
        if(exp.type == TypeScalarAdd){
            const NaryNode& add = NaryNode::downcast(exp);
            const Metadata* num_term = nullptr;
            for(const Metadata* term : add.kids()){
                if(isExactNumber(term->type)){
                    num_term = term;
                    break;
                }
            }
            if(num_term){
                const Metadata* rest;
                {
                    auto rest_frame = stack.frame();
                    for(const Metadata* term : add.kids()){
                        if(term != num_term) rest_frame.push(*term);
                    }
                    rest = &scalarAdd(rest_frame, stack, pool);
                }
                return scalarMul(
                    scalarPow(base, *num_term, stack, pool),
                    scalarPow(base, *rest, stack, pool),
                    stack, pool);
            }
        }
    }

    // Powers of sgn(u): odd integer powers ⇒ sgn(u), even integer powers ⇒ sgn(u)^2.
    if(base.type == TypeSgn){
        if(exp.type == TypeIntNativePos || exp.type == TypeIntNativeNeg){
            const uint64_t mag = NativeIntegerNode::downcast(exp).payload;
            if((mag & 1ULL) != 0) return base;
            return Binary::memoiseBinary<TypeScalarPower>(base, Integer::getStaticMemoisedPositive(2), pool);
        }
        if(exp.type == TypeIntBig){
            const __mpz_struct& z = BigIntegerNode::downcast(exp).payload;
            if(mpz_odd_p(&z)) return base;
            return Binary::memoiseBinary<TypeScalarPower>(base, Integer::getStaticMemoisedPositive(2), pool);
        }
    }

    // Negative exact exponent on non-numeric base: x^(-e) ⇒ 1 / x^e
    if(exp.type == TypeIntNativeNeg){
        const Metadata& pos_exp = Integer::memoiseIntPositive(NativeIntegerNode::downcast(exp).payload, pool);
        return makeFraction(one, scalarPow(base, pos_exp, stack, pool), stack, pool);
    }
    if(exp.type == TypeRatNativeNeg){
        const NativeRational r = NativeRationalNode::downcast(exp).payload;
        const Metadata& pos_exp = Rational::memoiseRationalPositiveAlreadyReduced(r, pool);
        return makeFraction(one, scalarPow(base, pos_exp, stack, pool), stack, pool);
    }
    if(exp.type == TypeIntBig && mpz_sgn(&BigIntegerNode::downcast(exp).payload) < 0){
        mpz_t pos_z;
        mpz_init_set(pos_z, &BigIntegerNode::downcast(exp).payload);
        mpz_neg_inplace(pos_z);
        const Metadata& pos_exp = Integer::memoiseIntWithOwnership(*pos_z, pool);
        return makeFraction(one, scalarPow(base, pos_exp, stack, pool), stack, pool);
    }
    if(exp.type == TypeRatBig && mpq_sgn(&BigRationalNode::downcast(exp).payload) < 0){
        mpq_t pos_q;
        mpq_init(pos_q);
        mpq_neg(pos_q, &BigRationalNode::downcast(exp).payload);
        const Metadata& pos_exp = Rational::memoiseRatWithOwnership(*pos_q, pool);
        return makeFraction(one, scalarPow(base, pos_exp, stack, pool), stack, pool);
    }

    // Distribute integer or rational exponent over MUL: (x*y)^e ⇒ x^e * y^e
    if(base.type == TypeScalarMul &&
       (exp.type == TypeIntNativePos || exp.type == TypeRatNativePos || exp.type == TypeRatNativeNeg)){
        const NaryNode& mul = NaryNode::downcast(base);
        auto prod_frame = stack.frame();
        for(const Metadata* factor : mul.kids())
            prod_frame.push(scalarPow(*factor, exp, stack, pool));
        return scalarMul(prod_frame, stack, pool);
    }

    // Rational power of ADD: try exact polynomial root via FLINT
    if(base.type == TypeScalarAdd && (exp.type == TypeRatNativePos || exp.type == TypeRatNativeNeg)){
        const NativeRational r = NativeRationalNode::downcast(exp).payload;
        if(const Metadata* root = attemptPolynomialRoot(base, r.den, stack, pool)){
            const Metadata& int_exp = (exp.type == TypeRatNativePos)
                ? Integer::memoiseIntPositive(r.num, pool).metadata
                : Integer::memoiseIntNegative(r.num, pool).metadata;
            return scalarPow(*root, int_exp, stack, pool);
        }
    }

    // Cosine power reduction: cos(θ)^n ⇒ Fourier sum for positive integer 2 <= n <= 60
    if(base.type == TypeCos && exp.type == TypeIntNativePos){
        const uint64_t n = NativeIntegerNode::downcast(exp).payload;
        if(n <= 60ULL)
            return scalarCosPowerReduction(UnaryNode::getChild(base), n, stack, pool);
    }

    // Expand positive integer power of ADD: (t_1 + ... + t_k)^n
    if(base.type == TypeScalarAdd && exp.type == TypeIntNativePos){
        const uint64_t n = NativeIntegerNode::downcast(exp).payload;
        const NaryNode& add = NaryNode::downcast(base);
        const size_t k = add.nargs;

        // Direct multinomial expansion when n <= 20 (n! fits in uint64_t) and
        // term count C(n + k - 1, k - 1) <= 4096: generates each unique composition once
        // without intermediate ADD nodes or duplicate products.
        constexpr uint64_t kMaxMultinomialN = 20;
        constexpr size_t kMaxMultinomialK = 16;
        constexpr uint64_t kMaxMultinomialTerms = 4096;
        if(n >= 2 && n <= kMaxMultinomialN && k <= kMaxMultinomialK){
            uint64_t num_terms = 1;
            bool fits = true;
            for(uint64_t i = 1; i <= n; ++i){
                num_terms = (num_terms * (k - 1 + i)) / i;
                if(num_terms > kMaxMultinomialTerms){ fits = false; break; }
            }
            if(fits){
                static constexpr std::array<uint64_t, 21> kFact = {
                    1ULL, 1ULL, 2ULL, 6ULL, 24ULL, 120ULL, 720ULL, 5040ULL, 40320ULL,
                    362880ULL, 3628800ULL, 39916800ULL, 479001600ULL, 6227020800ULL,
                    87178291200ULL, 1307674368000ULL, 20922789888000ULL,
                    355687428096000ULL, 6402373705728000ULL, 121645100408832000ULL,
                    2432902008176640000ULL
                };

                // Precompute powers t_i^e for e = 1..n (only k * (n - 1) scalarPow calls).
                std::array<const Metadata*, kMaxMultinomialK * (kMaxMultinomialN + 1)> pows{};
                const size_t stride = static_cast<size_t>(n + 1);
                for(size_t i = 0; i < k; ++i){
                    pows[i * stride + 1] = add.args[i];
                    for(uint64_t e = 2; e <= n; ++e)
                        pows[i * stride + e] = &scalarPow(*add.args[i], Integer::memoiseIntPositive(e, pool), stack, pool);
                }

                std::array<uint64_t, kMaxMultinomialK> exps{};
                auto sum_frame = stack.frame();

                auto emit = [&](auto&& self, size_t idx, uint64_t rem, uint64_t denom_fact) -> void {
                    if(idx + 1 == k){
                        exps[idx] = rem;
                        const uint64_t coeff = kFact[n] / (denom_fact * kFact[rem]);
                        const Metadata* term;
                        {
                            auto prod_frame = stack.frame();
                            if(coeff != 1) prod_frame.push(Integer::memoiseIntPositive(coeff, pool));
                            for(size_t j = 0; j < k; ++j){
                                if(exps[j] > 0) prod_frame.push(*pows[j * stride + exps[j]]);
                            }
                            term = &scalarMul(prod_frame, stack, pool);
                        }
                        sum_frame.push(*term);
                        return;
                    }
                    for(uint64_t e = 0; e <= rem; ++e){
                        exps[idx] = e;
                        self(self, idx + 1, rem - e, denom_fact * kFact[e]);
                    }
                };
                emit(emit, 0, n, 1ULL);
                return scalarAdd(sum_frame, stack, pool);
            }
        }

        // Fallback: repeated squaring for large n or k.
        const Metadata* acc = &one;
        const Metadata* cur = &base;
        uint64_t e = n;
        while(e > 0){
            if(e & 1) acc = &scalarMul(*acc, *cur, stack, pool);
            e >>= 1;
            if(e > 0) cur = &scalarMul(*cur, *cur, stack, pool);
        }
        return *acc;
    }

    return Binary::memoiseBinary<TypeScalarPower>(base, exp, pool);
}

}  // namespace Node

}  // namespace KiCAS2
