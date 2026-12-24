#include "ki_cas_matrix_algebra.h"

#include "ki_cas_boolean_algebra.h"
#include "ki_cas_nan_conditions.h"
#include "ki_cas_node_binary.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_matrix.h"
#include "ki_cas_node_nary.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_rationals.h"
#include "ki_cas_node_unary.h"
#include "ki_cas_scalar_algebra.h"

#include <algorithm>
#include <array>
#include <vector>

namespace KiCAS2 {

namespace Node {

namespace {

inline const Metadata& getMatBase(const Metadata& n) noexcept {
    return (n.type == TypeMatrixPower) ? *BinaryNode::downcast(n).lhs : n;
}

inline const Metadata& getMatExp(const Metadata& n) noexcept {
    return (n.type == TypeMatrixPower) ? *BinaryNode::downcast(n).rhs : Integer::getStaticMemoisedPositive(1).metadata;
}

inline const Metadata& getMatTermFactor(const Metadata& n) noexcept {
    return (n.type == TypeMatrixScalarMul) ? *BinaryNode::downcast(n).rhs : n;
}

inline const Metadata& getMatTermCoeff(const Metadata& n) noexcept {
    return (n.type == TypeMatrixScalarMul) ? *BinaryNode::downcast(n).lhs : Integer::getStaticMemoisedPositive(1).metadata;
}

/// Flatten nested `Op` nodes into `frame` (preserving order; safe when `args` aliases `stack`).
template<Type Op>
void flattenInto(std::span<const Metadata* const> args, NodeStack& stack, NodeStack::Frame& frame) {
    size_t total = 0;
    for(const Metadata* arg : args)
        total += (arg->type == Op) ? NaryNode::downcast(*arg).nargs : 1;

    const Metadata* const* base = stack.data();
    const bool aliases = !args.empty() && args.data() >= base && args.data() < base + stack.size();
    const size_t offset = aliases ? static_cast<size_t>(args.data() - base) : 0;

    stack.reserve(stack.size() + total);
    if(aliases)
        args = std::span<const Metadata* const>(stack.data() + offset, args.size());

    for(const Metadata* arg : args){
        if(arg->type == Op) frame.push(NaryNode::downcast(*arg).kids());
        else frame.push(*arg);
    }
}

/// Elementwise sum of 2+ `MatrixNode` literals.
const Metadata& foldAddedMatrixLiterals(
    std::span<const MatrixNode* const> mats, NodeStack& stack, NodePool& pool) {
    ASSERT(mats.size() >= 2);
    const uint32_t rows = mats[0]->rows;
    const uint32_t cols = mats[0]->cols;
    const size_t total = mats[0]->size();

    auto out_frame = stack.frame();
    for(size_t i = 0; i < total; ++i){
        const Metadata* entry;
        {
            auto ef = stack.frame();
            for(const MatrixNode* m : mats){
                ASSERT(m->rows == rows && m->cols == cols);
                ef.push(*m->data[i]);
            }
            entry = &scalarAdd(ef, stack, pool);
        }
        out_frame.push(*entry);
    }
    return createMatrix(rows, cols, out_frame.span(), pool);
}

/// Multiply two dense `MatrixNode` literals (`m×k` * `k×n`).
const Metadata& mulMatrixLiterals(
    const MatrixNode& a, const MatrixNode& b, NodeStack& stack, NodePool& pool) {
    ASSERT(a.cols == b.rows);
    const uint32_t rows = a.rows;
    const uint32_t cols = b.cols;
    const uint32_t inner = a.cols;
    const Metadata& zero = Integer::getStaticMemoisedPositive(0);

    auto out_frame = stack.frame();
    for(uint32_t r = 0; r < rows; ++r){
        for(uint32_t c = 0; c < cols; ++c){
            const Metadata* entry;
            {
                auto sum_frame = stack.frame();
                for(uint32_t k = 0; k < inner; ++k){
                    const Metadata& lhs = a.at(r, k);
                    const Metadata& rhs = b.at(k, c);
                    if(&lhs == &zero || &rhs == &zero) continue;
                    sum_frame.push(scalarMul(lhs, rhs, stack, pool));
                }
                entry = (sum_frame.size() == 0) ? &zero : &scalarAdd(sum_frame, stack, pool);
            }
            out_frame.push(*entry);
        }
    }
    return createMatrix(rows, cols, out_frame.span(), pool);
}

/// Exact symbolic determinant of an `n×n` matrix represented as a flat row-major span.
const Metadata& symbolicDet(
    uint32_t n, std::span<const Metadata* const> m, NodeStack& stack, NodePool& pool) {
    const Metadata& zero = Integer::getStaticMemoisedPositive(0);
    if(n == 1) return *m[0];
    if(n == 2){
        return scalarSub(
            scalarMul(*m[0], *m[3], stack, pool),
            scalarMul(*m[1], *m[2], stack, pool),
            stack, pool);
    }
    if(n == 3){
        auto pos = stack.frame();
        pos.push(scalarMul(*m[0], scalarMul(*m[4], *m[8], stack, pool), stack, pool));
        pos.push(scalarMul(*m[1], scalarMul(*m[5], *m[6], stack, pool), stack, pool));
        pos.push(scalarMul(*m[2], scalarMul(*m[3], *m[7], stack, pool), stack, pool));
        const Metadata& p = scalarAdd(pos, stack, pool);

        auto neg = stack.frame();
        neg.push(scalarMul(*m[0], scalarMul(*m[5], *m[7], stack, pool), stack, pool));
        neg.push(scalarMul(*m[1], scalarMul(*m[3], *m[8], stack, pool), stack, pool));
        neg.push(scalarMul(*m[2], scalarMul(*m[4], *m[6], stack, pool), stack, pool));
        const Metadata& q = scalarAdd(neg, stack, pool);
        return scalarSub(p, q, stack, pool);
    }

    // Cofactor expansion along row 0 (skipping zero entries; stack-buffered for n <= 8).
    const size_t minor_size = static_cast<size_t>(n - 1) * (n - 1);
    std::array<const Metadata*, 64> small_minor;
    std::vector<const Metadata*> big_minor;
    const Metadata** minor_ptr = small_minor.data();
    if(minor_size > small_minor.size()) [[unlikely]] {
        big_minor.resize(minor_size);
        minor_ptr = big_minor.data();
    }
    const std::span<const Metadata* const> minor_span(minor_ptr, minor_size);
    auto sum_frame = stack.frame();
    for(uint32_t c = 0; c < n; ++c){
        if(m[c] == &zero) continue;
        size_t dst = 0;
        for(uint32_t r = 1; r < n; ++r){
            for(uint32_t j = 0; j < n; ++j){
                if(j != c) minor_ptr[dst++] = m[static_cast<size_t>(r) * n + j];
            }
        }
        const Metadata& sub_det = symbolicDet(n - 1, minor_span, stack, pool);
        const Metadata& term = scalarMul(*m[c], sub_det, stack, pool);
        sum_frame.push((c & 1U) ? scalarNeg(term, stack, pool) : term);
    }
    return (sum_frame.size() == 0) ? zero : scalarAdd(sum_frame, stack, pool);
}

/// Find the starting index of the lexicographically minimal cyclic rotation of `seq`
/// ordered by `(getMatBase(factor).index, factor.index)`.
size_t minimalCyclicRotation(std::span<const Metadata* const> seq) noexcept {
    const size_t n = seq.size();
    if(n <= 1) return 0;

    auto keyOf = [](const Metadata* f) noexcept -> uint64_t {
        return (static_cast<uint64_t>(getMatBase(*f).index) << 32) | static_cast<uint64_t>(f->index);
    };

    // Duval / Booth O(n) minimal rotation.
    size_t i = 0;
    size_t j = 1;
    size_t k = 0;
    while(i < n && j < n && k < n){
        const uint64_t ai = keyOf(seq[(i + k) % n]);
        const uint64_t aj = keyOf(seq[(j + k) % n]);
        if(ai == aj){
            ++k;
        }else{
            if(ai > aj) i += k + 1;
            else j += k + 1;
            if(i == j) ++j;
            k = 0;
        }
    }
    return std::min(i, j);
}

}  // namespace

const Metadata& createMatrix(
    uint32_t rows, uint32_t cols, std::span<const Metadata* const> entries, NodePool& pool) {
    ASSERT(rows > 0 && cols > 0);
    ASSERT(entries.size() == static_cast<size_t>(rows) * cols);

    const Metadata& zero = Integer::getStaticMemoisedPositive(0);
    const Metadata& one = Integer::getStaticMemoisedPositive(1);

    bool all_zero = true;
    bool is_identity = (rows == cols);
    for(uint32_t r = 0; r < rows; ++r){
        for(uint32_t c = 0; c < cols; ++c){
            const Metadata* e = entries[static_cast<size_t>(r) * cols + c];
            if(e != &zero) all_zero = false;
            if(is_identity && e != (r == c ? &one : &zero)) is_identity = false;
        }
    }
    if(all_zero) return MATRIXZERO;
    if(is_identity) return MATRIXIDENTITY;

    return pool.matrix_manager.memoised.getOrCreate(
        MatrixNodeKey{rows, cols, entries},
        [&]() -> const MatrixNode& {
            const size_t bytes = sizeof(MatrixNode) + entries.size() * sizeof(const Metadata*);
            void* ptr = pool.mem.allocate(bytes, alignof(MatrixNode));
            const MatrixNode& node = *new (ptr) MatrixNode(pool.claimNodeIndex(), rows, cols, entries);
            REGISTER_NODE(pool, node);
            return node;
        });
}

const Metadata& matrixScalarMul(const Metadata& scalar, const Metadata& mat, NodeStack& stack, NodePool& pool) {
    const Metadata& zero = Integer::getStaticMemoisedPositive(0);
    const Metadata& one = Integer::getStaticMemoisedPositive(1);

    if(&scalar == &zero || &mat == &MATRIXZERO) return MATRIXZERO;
    if(&scalar == &one) return mat;

    switch(mat.type){
        case TypeMatrix: {
            const MatrixNode& m = MatrixNode::downcast(mat);
            auto ef = stack.frame();
            for(const Metadata* e : m.entries())
                ef.push(scalarMul(scalar, *e, stack, pool));
            return createMatrix(m.rows, m.cols, ef.span(), pool);
        }
        case TypeMatrixAdd: {
            const NaryNode& add = NaryNode::downcast(mat);
            auto sf = stack.frame();
            for(const Metadata* term : add.kids())
                sf.push(matrixScalarMul(scalar, *term, stack, pool));
            return matrixAdd(sf, stack, pool);
        }
        case TypeMatrixScalarMul: {
            const BinaryNode& sm = BinaryNode::downcast(mat);
            return matrixScalarMul(scalarMul(scalar, *sm.lhs, stack, pool), *sm.rhs, stack, pool);
        }
        default:
            return Binary::memoiseBinary<TypeMatrixScalarMul>(scalar, mat, pool);
    }
}

const Metadata& matrixNeg(const Metadata& mat, NodeStack& stack, NodePool& pool) {
    return matrixScalarMul(Integer::getStaticMemoisedNegative(1), mat, stack, pool);
}

const Metadata& matrixSub(const Metadata& lhs, const Metadata& rhs, NodeStack& stack, NodePool& pool) {
    return matrixAdd(lhs, matrixNeg(rhs, stack, pool), stack, pool);
}

const Metadata& matrixAdd(const Metadata& lhs, const Metadata& rhs, NodeStack& stack, NodePool& pool) {
    const Metadata* args[2] = {&lhs, &rhs};
    return matrixAdd(std::span<const Metadata* const>(args, 2), stack, pool);
}

const Metadata& matrixAdd(std::span<const Metadata* const> args, NodeStack& stack, NodePool& pool) {
    if(args.empty()) [[unlikely]] return MATRIXZERO;
    if(args.size() == 1) [[unlikely]] return *args[0];

    auto work = stack.frame();
    flattenInto<TypeMatrixAdd>(args, stack, work);

    // Strip MATRIXZERO and pull out dense MatrixNode literals for elementwise folding (stack-buffered).
    std::array<const MatrixNode*, 16> small_lits;
    std::vector<const MatrixNode*> big_lits;
    const MatrixNode** lits_ptr = small_lits.data();
    size_t num_lits = 0;

    size_t write = 0;
    const size_t n_in = work.size();
    if(n_in > small_lits.size()) [[unlikely]] {
        big_lits.resize(n_in);
        lits_ptr = big_lits.data();
    }
    for(size_t i = 0; i < n_in; ++i){
        const Metadata* item = work[i];
        if(item == &MATRIXZERO) continue;
        if(item->type == TypeMatrix){
            lits_ptr[num_lits++] = &MatrixNode::downcast(*item);
            continue;
        }
        work[write++] = item;
    }
    work.shrinkTo(write);

    const Metadata* folded_lit = nullptr;
    if(num_lits == 1){
        folded_lit = &lits_ptr[0]->metadata;
    }else if(num_lits >= 2){
        const Metadata& lit = foldAddedMatrixLiterals(
            std::span<const MatrixNode* const>(lits_ptr, num_lits), stack, pool);
        if(&lit != &MATRIXZERO) folded_lit = &lit;
    }

    // Collect like matrix terms in O(n) via scratchSpace::link (stack-buffered local chain).
    const size_t n = work.size();
    if(n >= 2){
        std::array<uint32_t, 32> small_prev;
        std::vector<uint32_t> big_prev;
        uint32_t* prev_link = small_prev.data();
        if(n > small_prev.size()) [[unlikely]] {
            big_prev.resize(n);
            prev_link = big_prev.data();
        }
        auto& scratch = pool.scratchSpace();
        for(size_t i = 0; i < n; ++i)
            scratch[getMatTermFactor(*work[i]).index].link = 0;
        bool has_dup = false;
        for(size_t i = 0; i < n; ++i){
            const uint32_t idx = getMatTermFactor(*work[i]).index;
            prev_link[i] = scratch[idx].link;
            scratch[idx].link = static_cast<uint32_t>(i + 1);
            if(prev_link[i] != 0) has_dup = true;
        }

        if(has_dup){
            const Metadata& zero = Integer::getStaticMemoisedPositive(0);
            const Metadata& one = Integer::getStaticMemoisedPositive(1);
            for(size_t i = n; i-- > 0;){
                if(work[i] == nullptr || prev_link[i] == 0) continue;
                const Metadata& factor = getMatTermFactor(*work[i]);
                const Metadata* coeff;
                {
                    auto cf = stack.frame();
                    for(uint32_t pos = static_cast<uint32_t>(i + 1); pos != 0; pos = prev_link[pos - 1]){
                        cf.push(getMatTermCoeff(*work[pos - 1]));
                        work[pos - 1] = nullptr;
                    }
                    coeff = &scalarAdd(cf, stack, pool);
                }
                if(coeff == &zero){
                    work[i] = nullptr;
                }else if(coeff == &one){
                    work[i] = &factor;
                }else{
                    work[i] = &matrixScalarMul(*coeff, factor, stack, pool);
                }
            }

            size_t w = 0;
            for(size_t i = 0; i < n; ++i)
                if(work[i] != nullptr) work[w++] = work[i];
            work.shrinkTo(w);
        }
    }

    if(folded_lit) work.push(*folded_lit);

    if(work.size() == 0) return MATRIXZERO;
    if(work.size() == 1) return *work[0];
    return Nary::memoiseNaryUnordered<TypeMatrixAdd>(work.span(), pool);
}

const Metadata& matrixMul(const Metadata& lhs, const Metadata& rhs, NodeStack& stack, NodePool& pool) {
    const Metadata* args[2] = {&lhs, &rhs};
    return matrixMul(std::span<const Metadata* const>(args, 2), stack, pool);
}

const Metadata& matrixMul(std::span<const Metadata* const> args, NodeStack& stack, NodePool& pool) {
    if(args.empty()) [[unlikely]] return MATRIXIDENTITY;
    if(args.size() == 1) [[unlikely]] return *args[0];

    auto work = stack.frame();
    flattenInto<TypeMatrixMul>(args, stack, work);

    // Strip MATRIXIDENTITY, short-circuit on MATRIXZERO, and pull out scalar multipliers (stack-buffered).
    std::array<const Metadata*, 16> small_scalars;
    std::vector<const Metadata*> big_scalars;
    const Metadata** sc_ptr = small_scalars.data();
    size_t num_sc = 0;
    size_t write = 0;
    const size_t n_in = work.size();
    if(n_in > small_scalars.size()) [[unlikely]] {
        big_scalars.resize(n_in);
        sc_ptr = big_scalars.data();
    }
    for(size_t i = 0; i < n_in; ++i){
        const Metadata* item = work[i];
        if(item == &MATRIXZERO) return MATRIXZERO;
        if(item == &MATRIXIDENTITY) continue;
        if(item->type == TypeMatrixScalarMul){
            const BinaryNode& sm = BinaryNode::downcast(*item);
            sc_ptr[num_sc++] = sm.lhs;
            item = sm.rhs;
            if(item == &MATRIXZERO) return MATRIXZERO;
            if(item == &MATRIXIDENTITY) continue;
        }
        work[write++] = item;
    }
    work.shrinkTo(write);

    const Metadata& total_scalar = (num_sc == 0)
        ? Integer::getStaticMemoisedPositive(1).metadata
        : scalarMul(std::span<const Metadata* const>(sc_ptr, num_sc), stack, pool);
    if(&total_scalar == &Integer::getStaticMemoisedPositive(0).metadata)
        return MATRIXZERO;

    // Distribute over the first TypeMatrixAdd factor (preserving anticommutative order).
    const size_t n_cur = work.size();
    for(size_t i = 0; i < n_cur; ++i){
        if(work[i]->type == TypeMatrixAdd){
            const NaryNode& add = NaryNode::downcast(*work[i]);
            auto sum_frame = stack.frame();
            for(const Metadata* term : add.kids()){
                const Metadata* prod;
                {
                    auto pf = stack.frame();
                    for(size_t j = 0; j < n_cur; ++j)
                        pf.push(j == i ? *term : *work[j]);
                    prod = &matrixMul(pf, stack, pool);
                }
                sum_frame.push(*prod);
            }
            return matrixScalarMul(total_scalar, matrixAdd(sum_frame, stack, pool), stack, pool);
        }
    }

    // Iteratively multiply adjacent MatrixNode literals and collect adjacent equal bases
    // (looping handles cascades like A * B * B^-1 * A^-1 ⇒ I).
    bool changed = true;
    while(changed && work.size() >= 2){
        changed = false;

        // 1. Multiply adjacent dense matrix literals
        size_t len = work.size();
        for(size_t i = 0; i + 1 < len; ++i){
            if(work[i]->type == TypeMatrix && work[i + 1]->type == TypeMatrix){
                const Metadata& prod = mulMatrixLiterals(
                    MatrixNode::downcast(*work[i]), MatrixNode::downcast(*work[i + 1]), stack, pool);
                if(&prod == &MATRIXZERO) return MATRIXZERO;
                work[i] = (&prod == &MATRIXIDENTITY) ? nullptr : &prod;
                work[i + 1] = nullptr;
                changed = true;
                ++i;
            }
        }
        if(changed){
            size_t w = 0;
            for(size_t i = 0; i < len; ++i)
                if(work[i] != nullptr) work[w++] = work[i];
            work.shrinkTo(w);
            continue;
        }

        // 2. Collect runs of adjacent equal bases: A^m * A^n ⇒ A^(m + n)
        len = work.size();
        size_t i = 0;
        while(i < len){
            const Metadata& base = getMatBase(*work[i]);
            size_t j = i + 1;
            while(j < len && &getMatBase(*work[j]) == &base) ++j;
            if(j - i >= 2){
                const Metadata& sing = predMatrixSingular(base, stack, pool);
                if(&sing != &FALSE){
                    auto neg_frame = stack.frame();
                    for(size_t k = i; k < j; ++k){
                        const Metadata& exp_le = predIsNonPositive(getMatExp(*work[k]), stack, pool);
                        if(&exp_le == &TRUE){
                            neg_frame.shrinkTo(0);
                            neg_frame.push(TRUE);
                            break;
                        }
                        if(&exp_le != &FALSE) neg_frame.push(exp_le);
                    }
                    if(!neg_frame.empty()){
                        const Metadata& any_neg = logicalOr(neg_frame, pool);
                        registerNanCondition(logicalAnd(sing, any_neg, pool), NanReason::SingularMatrix, stack);
                    }
                }
                const Metadata* exp_sum;
                {
                    auto ef = stack.frame();
                    for(size_t k = i; k < j; ++k) ef.push(getMatExp(*work[k]));
                    exp_sum = &scalarAdd(ef, stack, pool);
                }
                const Metadata& powered = matrixPow(base, *exp_sum, stack, pool);
                if(&powered == &MATRIXZERO) return MATRIXZERO;
                work[i] = (&powered == &MATRIXIDENTITY) ? nullptr : &powered;
                for(size_t k = i + 1; k < j; ++k) work[k] = nullptr;
                changed = true;
            }
            i = j;
        }
        if(changed){
            size_t w = 0;
            for(size_t k = 0; k < len; ++k)
                if(work[k] != nullptr) work[w++] = work[k];
            work.shrinkTo(w);
        }
    }

    const Metadata* core;
    if(work.size() == 0) core = &MATRIXIDENTITY;
    else if(work.size() == 1) core = work[0];
    else core = &Nary::memoiseNaryOrdered<TypeMatrixMul>(work.span(), pool).metadata;

    return matrixScalarMul(total_scalar, *core, stack, pool);
}

const Metadata& matrixPow(const Metadata& base, const Metadata& exp, NodeStack& stack, NodePool& pool) {
    const Metadata& zero = Integer::getStaticMemoisedPositive(0);
    const Metadata& one = Integer::getStaticMemoisedPositive(1);

    if(&exp == &zero){
        registerNanCondition(predMatrixSingular(base, stack, pool), NanReason::SingularMatrix, stack);
        return MATRIXIDENTITY;
    }
    if(&exp == &one) return base;
    if(&base == &MATRIXIDENTITY) return MATRIXIDENTITY;
    if(&base == &MATRIXZERO){
        if(exp.type == TypeIntNativeNeg || exp.type == TypeRatNativeNeg ||
           (exp.type == TypeIntBig && mpz_sgn(&BigIntegerNode::downcast(exp).payload) < 0) ||
           (exp.type == TypeRatBig && mpq_sgn(&BigRationalNode::downcast(exp).payload) < 0)){
            registerNanCondition(TRUE, NanReason::SingularMatrix, stack);
            return Binary::memoiseBinary<TypeMatrixPower>(base, exp, pool);
        }
        registerNanCondition(predIsNonPositive(exp, stack, pool), NanReason::ZeroToNonPositivePower, stack);
        return MATRIXZERO;
    }

    if(base.type == TypeMatrixPower){
        const BinaryNode& bp = BinaryNode::downcast(base);
        const Metadata& sing = predMatrixSingular(*bp.lhs, stack, pool);
        if(&sing != &FALSE){
            const Metadata& a_le = predIsNonPositive(*bp.rhs, stack, pool);
            const Metadata& b_le = predIsNonPositive(exp, stack, pool);
            const Metadata& any_le = logicalOr(a_le, b_le, pool);
            if(&any_le != &FALSE)
                registerNanCondition(logicalAnd(sing, any_le, pool), NanReason::SingularMatrix, stack);
        }
        return matrixPow(*bp.lhs, scalarMul(*bp.rhs, exp, stack, pool), stack, pool);
    }
    if(base.type == TypeMatrixScalarMul){
        const BinaryNode& sm = BinaryNode::downcast(base);
        return matrixScalarMul(
            scalarPow(*sm.lhs, exp, stack, pool),
            matrixPow(*sm.rhs, exp, stack, pool),
            stack, pool);
    }

    // Positive integer power of dense MatrixNode via binary exponentiation.
    if(base.type == TypeMatrix && exp.type == TypeIntNativePos){
        uint64_t n = NativeIntegerNode::downcast(exp).payload;
        if(n <= 500ULL){
            const Metadata* acc = &MATRIXIDENTITY;
            const Metadata* cur = &base;
            while(n > 0){
                if(n & 1ULL) acc = &matrixMul(*acc, *cur, stack, pool);
                n >>= 1ULL;
                if(n > 0) cur = &matrixMul(*cur, *cur, stack, pool);
            }
            return *acc;
        }
    }

    // (A * B * C)^(-1) = C^(-1) * B^(-1) * A^(-1), and (AB)^±n for small integer n >= 2.
    if(base.type == TypeMatrixMul){
        const NaryNode& mul = NaryNode::downcast(base);
        if(exp.type == TypeIntNativeNeg){
            const uint64_t n = NativeIntegerNode::downcast(exp).payload;
            if(n == 1){
                auto pf = stack.frame();
                for(size_t i = mul.nargs; i-- > 0;)
                    pf.push(matrixInv(*mul.args[i], stack, pool));
                return matrixMul(pf, stack, pool);
            }
            if(n >= 2 && n <= 1000ULL){
                const Metadata& inv_once = matrixInv(base, stack, pool);
                auto ef = stack.frame();
                for(uint64_t r = 0; r < n; ++r) ef.push(inv_once);
                return matrixMul(ef, stack, pool);
            }
        }else if(exp.type == TypeIntNativePos){
            const uint64_t n = NativeIntegerNode::downcast(exp).payload;
            if(n >= 2 && n <= 1000ULL){
                auto ef = stack.frame();
                for(uint64_t r = 0; r < n; ++r) ef.push(mul.kids());
                return matrixMul(ef, stack, pool);
            }
        }
    }

    return Binary::memoiseBinary<TypeMatrixPower>(base, exp, pool);
}

const Metadata& matrixInv(const Metadata& mat, NodeStack& stack, NodePool& pool) {
    return matrixPow(mat, Integer::getStaticMemoisedNegative(1), stack, pool);
}

const Metadata& matrixTranspose(const Metadata& mat, NodeStack& stack, NodePool& pool) {
    switch(mat.type){
        case TypeLiteralMatrixZero:
        case TypeLiteralMatrixIdentity:
            return mat;
        case TypeMatrixTranspose:
            return UnaryNode::getChild(mat);
        case TypeMatrix: {
            const MatrixNode& m = MatrixNode::downcast(mat);
            auto ef = stack.frame();
            for(uint32_t c = 0; c < m.cols; ++c)
                for(uint32_t r = 0; r < m.rows; ++r)
                    ef.push(m.at(r, c));
            return createMatrix(m.cols, m.rows, ef.span(), pool);
        }
        case TypeMatrixAdd: {
            const NaryNode& add = NaryNode::downcast(mat);
            auto sf = stack.frame();
            for(const Metadata* term : add.kids())
                sf.push(matrixTranspose(*term, stack, pool));
            return matrixAdd(sf, stack, pool);
        }
        case TypeMatrixMul: {
            // (A * B * C)^T = C^T * B^T * A^T
            const NaryNode& mul = NaryNode::downcast(mat);
            auto pf = stack.frame();
            for(size_t i = mul.nargs; i-- > 0;)
                pf.push(matrixTranspose(*mul.args[i], stack, pool));
            return matrixMul(pf, stack, pool);
        }
        case TypeMatrixScalarMul: {
            const BinaryNode& sm = BinaryNode::downcast(mat);
            return matrixScalarMul(*sm.lhs, matrixTranspose(*sm.rhs, stack, pool), stack, pool);
        }
        case TypeMatrixPower: {
            // Canonical order: (A^e)^T ⇒ (A^T)^e so A^T * (A^T)^(-1) and (A^2)^T * (A^3)^T simplify in matrixMul/matrixTrace.
            const BinaryNode& bp = BinaryNode::downcast(mat);
            return matrixPow(matrixTranspose(*bp.lhs, stack, pool), *bp.rhs, stack, pool);
        }
        default:
            return Unary::memoiseUnary<TypeMatrixTranspose>(mat, pool);
    }
}

const Metadata& matrixDet(const Metadata& mat, NodeStack& stack, NodePool& pool) {
    switch(mat.type){
        case TypeLiteralMatrixIdentity:
            return Integer::getStaticMemoisedPositive(1);
        case TypeLiteralMatrixZero:
            return Integer::getStaticMemoisedPositive(0);
        case TypeMatrixTranspose:
            return matrixDet(UnaryNode::getChild(mat), stack, pool);
        case TypeMatrixMul: {
            const NaryNode& mul = NaryNode::downcast(mat);
            auto pf = stack.frame();
            for(const Metadata* f : mul.kids())
                pf.push(matrixDet(*f, stack, pool));
            return scalarMul(pf, stack, pool);
        }
        case TypeMatrixPower: {
            const BinaryNode& bp = BinaryNode::downcast(mat);
            if(bp.rhs->type == TypeIntNativeNeg){
                const uint64_t n = NativeIntegerNode::downcast(*bp.rhs).payload;
                const Metadata& d = matrixDet(*bp.lhs, stack, pool);
                return (n == 1)
                    ? scalarReciprocal(d, stack, pool)
                    : scalarReciprocal(scalarPow(d, Integer::memoiseIntPositive(n, pool), stack, pool), stack, pool);
            }
            if(bp.rhs->type == TypeIntNativePos)
                return scalarPow(matrixDet(*bp.lhs, stack, pool), *bp.rhs, stack, pool);
            break;
        }
        case TypeMatrix: {
            const MatrixNode& m = MatrixNode::downcast(mat);
            ASSERT(m.isSquare());
            return symbolicDet(m.rows, m.entries(), stack, pool);
        }
        default:
            break;
    }

    return Unary::memoiseUnary<TypeMatrixDet>(mat, pool);
}

const Metadata& matrixTrace(const Metadata& mat, NodeStack& stack, NodePool& pool) {
    switch(mat.type){
        case TypeLiteralMatrixZero:
            return Integer::getStaticMemoisedPositive(0);
        case TypeMatrixTranspose:
            return matrixTrace(UnaryNode::getChild(mat), stack, pool);
        case TypeMatrixAdd: {
            const NaryNode& add = NaryNode::downcast(mat);
            auto sf = stack.frame();
            for(const Metadata* term : add.kids())
                sf.push(matrixTrace(*term, stack, pool));
            return scalarAdd(sf, stack, pool);
        }
        case TypeMatrixScalarMul: {
            const BinaryNode& sm = BinaryNode::downcast(mat);
            return scalarMul(*sm.lhs, matrixTrace(*sm.rhs, stack, pool), stack, pool);
        }
        case TypeMatrix: {
            const MatrixNode& m = MatrixNode::downcast(mat);
            ASSERT(m.isSquare());
            auto sf = stack.frame();
            for(uint32_t i = 0; i < m.rows; ++i) sf.push(m.at(i, i));
            return scalarAdd(sf, stack, pool);
        }
        case TypeMatrixMul: {
            // Cyclic invariance: tr(A*B*C) == tr(B*C*A) == tr(C*A*B), and tr(A*B*C) != tr(A*C*B).
            // Step 1: merge/cancel factors split across the cyclic boundary (handles arbitrary
            // exponents without any expansion cutoff: e.g. tr(A^100*B*A^100) == tr(B*A^200),
            // tr(A^n*B*A^m) == tr(B*A^(n+m)), tr(P*B*P⁻¹) == tr(B)).
            const Metadata* cur = &mat;
            while(cur->type == TypeMatrixMul){
                const auto kids = NaryNode::downcast(*cur).kids();
                if(kids.size() < 2 || &getMatBase(*kids.front()) != &getMatBase(*kids.back()))
                    break;
                const Metadata* next;
                {
                    auto wf = stack.frame();
                    wf.push(*kids.back());
                    for(size_t i = 0; i + 1 < kids.size(); ++i) wf.push(*kids[i]);
                    next = &matrixMul(wf, stack, pool);
                }
                if(next == cur) break;
                cur = next;
            }
            if(cur->type != TypeMatrixMul)
                return matrixTrace(*cur, stack, pool);

            // Step 2: every maximal base run is now a single element; pick the lexicographically
            // minimal cyclic rotation ordered by (base.index, factor.index).
            const auto kids = NaryNode::downcast(*cur).kids();
            const size_t rot = minimalCyclicRotation(kids);
            if(rot == 0)
                return Unary::memoiseUnary<TypeMatrixTrace>(*cur, pool);
            auto rot_frame = stack.frame();
            for(size_t i = 0; i < kids.size(); ++i)
                rot_frame.push(*kids[(rot + i) % kids.size()]);
            const Metadata& canonical_prod = Nary::memoiseNaryOrdered<TypeMatrixMul>(rot_frame.span(), pool);
            return Unary::memoiseUnary<TypeMatrixTrace>(canonical_prod, pool);
        }
        default:
            return Unary::memoiseUnary<TypeMatrixTrace>(mat, pool);
    }
}

const Metadata& matrixPseudoInverse(const Metadata& mat, NodeStack& stack, NodePool& pool) {
    switch(mat.type){
        case TypeLiteralMatrixIdentity:
        case TypeLiteralMatrixZero:
            return mat;
        case TypeMatrixPsuedoInverse:
            return UnaryNode::getChild(mat);
        case TypeMatrixTranspose:
            return matrixTranspose(matrixPseudoInverse(UnaryNode::getChild(mat), stack, pool), stack, pool);
        case TypeMatrixScalarMul: {
            const BinaryNode& sm = BinaryNode::downcast(mat);
            return matrixScalarMul(
                scalarReciprocal(*sm.lhs, stack, pool),
                matrixPseudoInverse(*sm.rhs, stack, pool),
                stack, pool);
        }
        default:
            return Unary::memoiseUnary<TypeMatrixPsuedoInverse>(mat, pool);
    }
}

}  // namespace Node

}  // namespace KiCAS2
