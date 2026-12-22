#include "ki_cas_boolean_algebra.h"

#include "ki_cas_node_binary_decision_diagram.h"
#include "ki_cas_node_pool.h"

#include <utility>

namespace KiCAS2 {

namespace Node {

namespace {

inline bool isTerminal(const Metadata& n) noexcept {
    return n.type == TypeLiteralFalse || n.type == TypeLiteralTrue;
}

/// Create or retrieve the canonical ROBDD node for `ITE(var, hi, lo)`.
const Metadata& memoiseBinaryDecisionDiagram(
    const Metadata& var, const Metadata& hi, const Metadata& lo, NodePool& pool) {
    if(&hi == &lo) return hi;                        // Reduced: redundant branch
    if(&hi == &TRUE && &lo == &FALSE) return var;    // Positive atom stays bare

    return pool.binary_decision_diagram_manager.memoised.getOrCreate(
        BinaryDecisionDiagramNodeKey{&var, &hi, &lo},
        [&]() -> const BinaryDecisionDiagramNode& {
            void* ptr = pool.mem.allocate(sizeof(BinaryDecisionDiagramNode), alignof(BinaryDecisionDiagramNode));
            const BinaryDecisionDiagramNode& node = *new (ptr) BinaryDecisionDiagramNode(pool.claimNodeIndex(), var, hi, lo);
            REGISTER_NODE(pool, node);
            return node;
        });
}

/// Direct non-recursive specialisation when the winning top variable is a bare atom
/// (`atom` represents ITE(atom, TRUE, FALSE) and topVar(other)->index >= atom.index).
template<BinaryDecisionDiagramCacheOp Op>
inline const Metadata& applyAtomTop(
    const Metadata& atom, const Metadata& other, NodePool& pool) {
    const Metadata* hi_rhs = &other;
    const Metadata* lo_rhs = &other;
    if(other.type == TypeBinaryDecisionDiagram){
        const BinaryDecisionDiagramNode& ob = BinaryDecisionDiagramNode::downcast(other);
        if(ob.var == &atom){
            hi_rhs = ob.hi;
            lo_rhs = ob.lo;
        }
    }

    if constexpr (Op == BinaryDecisionDiagramCacheOp::And){
        return memoiseBinaryDecisionDiagram(atom, *hi_rhs, FALSE, pool);
    }else if constexpr (Op == BinaryDecisionDiagramCacheOp::Or){
        return memoiseBinaryDecisionDiagram(atom, TRUE, *lo_rhs, pool);
    }else{  // BinaryDecisionDiagramCacheOp::Xor
        return memoiseBinaryDecisionDiagram(atom, logicalNot(*hi_rhs, pool), *lo_rhs, pool);
    }
}

template<BinaryDecisionDiagramCacheOp Op>
const Metadata& applyBinary(const Metadata& lhs, const Metadata& rhs, NodePool& pool) {
    ASSERT(pool.containsNode(lhs));
    ASSERT(pool.containsNode(rhs));

    if constexpr (Op == BinaryDecisionDiagramCacheOp::And){
        if(&lhs == &FALSE || &rhs == &FALSE) return FALSE;
        if(&lhs == &TRUE) return rhs;
        if(&rhs == &TRUE) return lhs;
        if(&lhs == &rhs) return lhs;
    }else if constexpr (Op == BinaryDecisionDiagramCacheOp::Or){
        if(&lhs == &TRUE || &rhs == &TRUE) return TRUE;
        if(&lhs == &FALSE) return rhs;
        if(&rhs == &FALSE) return lhs;
        if(&lhs == &rhs) return lhs;
    }else if constexpr (Op == BinaryDecisionDiagramCacheOp::Xor){
        if(&lhs == &FALSE) return rhs;
        if(&rhs == &FALSE) return lhs;
        if(&lhs == &TRUE) return logicalNot(rhs, pool);
        if(&rhs == &TRUE) return logicalNot(lhs, pool);
        if(&lhs == &rhs) return FALSE;
    }

    // Specialise bare-atom cases directly: zero recursion and zero op_cache traffic.
    const bool lhs_bdd = (lhs.type == TypeBinaryDecisionDiagram);
    const bool rhs_bdd = (rhs.type == TypeBinaryDecisionDiagram);
    if(!lhs_bdd && !rhs_bdd){
        const Metadata& first = (lhs.index < rhs.index) ? lhs : rhs;
        const Metadata& second = (lhs.index < rhs.index) ? rhs : lhs;
        if constexpr (Op == BinaryDecisionDiagramCacheOp::And){
            return memoiseBinaryDecisionDiagram(first, second, FALSE, pool);
        }else if constexpr (Op == BinaryDecisionDiagramCacheOp::Or){
            return memoiseBinaryDecisionDiagram(first, TRUE, second, pool);
        }else{
            return memoiseBinaryDecisionDiagram(
                first, memoiseBinaryDecisionDiagram(second, FALSE, TRUE, pool), second, pool);
        }
    }
    if(!lhs_bdd && lhs.index <= BinaryDecisionDiagramNode::downcast(rhs).var->index)
        return applyAtomTop<Op>(lhs, rhs, pool);
    if(!rhs_bdd && rhs.index <= BinaryDecisionDiagramNode::downcast(lhs).var->index)
        return applyAtomTop<Op>(rhs, lhs, pool);

    // At least one operand is a BinaryDecisionDiagramNode with the strictly smallest top variable.
    // All three ops are commutative: canonicalise argument order for the computed table.
    const Metadata* a = &lhs;
    const Metadata* b = &rhs;
    if(a->index > b->index) std::swap(a, b);

    if(const Metadata* cached = pool.binary_decision_diagram_manager.op_cache.lookup(Op, a, b))
        return *cached;

    const Metadata* top_var;
    const Metadata* a_hi;
    const Metadata* a_lo;
    const Metadata* b_hi;
    const Metadata* b_lo;

    if(a->type != TypeBinaryDecisionDiagram){
        // b is a BinaryDecisionDiagramNode with b.var->index < a->index
        const BinaryDecisionDiagramNode& bb = BinaryDecisionDiagramNode::downcast(*b);
        top_var = bb.var;
        a_hi = a;      a_lo = a;
        b_hi = bb.hi;  b_lo = bb.lo;
    }else if(b->type != TypeBinaryDecisionDiagram){
        // a is a BinaryDecisionDiagramNode with a.var->index < b->index
        const BinaryDecisionDiagramNode& ab = BinaryDecisionDiagramNode::downcast(*a);
        top_var = ab.var;
        a_hi = ab.hi;  a_lo = ab.lo;
        b_hi = b;      b_lo = b;
    }else{
        const BinaryDecisionDiagramNode& ab = BinaryDecisionDiagramNode::downcast(*a);
        const BinaryDecisionDiagramNode& bb = BinaryDecisionDiagramNode::downcast(*b);
        if(ab.var->index == bb.var->index){
            top_var = ab.var;
            a_hi = ab.hi;  a_lo = ab.lo;
            b_hi = bb.hi;  b_lo = bb.lo;
        }else if(ab.var->index < bb.var->index){
            top_var = ab.var;
            a_hi = ab.hi;  a_lo = ab.lo;
            b_hi = b;      b_lo = b;
        }else{
            top_var = bb.var;
            a_hi = a;      a_lo = a;
            b_hi = bb.hi;  b_lo = bb.lo;
        }
    }

    const Metadata& hi = applyBinary<Op>(*a_hi, *b_hi, pool);
    const Metadata& lo = applyBinary<Op>(*a_lo, *b_lo, pool);
    const Metadata& res = memoiseBinaryDecisionDiagram(*top_var, hi, lo, pool);

    pool.binary_decision_diagram_manager.op_cache.store(Op, a, b, &res);
    return res;
}

}  // namespace

const Metadata& logicalNot(const Metadata& arg, NodePool& pool) {
    ASSERT(pool.containsNode(arg));

    if(&arg == &FALSE) return TRUE;
    if(&arg == &TRUE) return FALSE;
    if(arg.type != TypeBinaryDecisionDiagram) return memoiseBinaryDecisionDiagram(arg, FALSE, TRUE, pool);

    const BinaryDecisionDiagramNode& b = BinaryDecisionDiagramNode::downcast(arg);
    if(b.hi == &FALSE && b.lo == &TRUE) return *b.var;  // ¬(¬A) ⇒ A fast path

    if(const Metadata* cached = pool.binary_decision_diagram_manager.op_cache.lookup(BinaryDecisionDiagramCacheOp::Not, &arg, &arg))
        return *cached;

    const Metadata& hi = logicalNot(*b.hi, pool);
    const Metadata& lo = logicalNot(*b.lo, pool);
    const Metadata& res = memoiseBinaryDecisionDiagram(*b.var, hi, lo, pool);

    pool.binary_decision_diagram_manager.op_cache.store(BinaryDecisionDiagramCacheOp::Not, &arg, &arg, &res);
    return res;
}

const Metadata& logicalAnd(const Metadata& lhs, const Metadata& rhs, NodePool& pool) {
    return applyBinary<BinaryDecisionDiagramCacheOp::And>(lhs, rhs, pool);
}

const Metadata& logicalOr(const Metadata& lhs, const Metadata& rhs, NodePool& pool) {
    return applyBinary<BinaryDecisionDiagramCacheOp::Or>(lhs, rhs, pool);
}

const Metadata& logicalXor(const Metadata& lhs, const Metadata& rhs, NodePool& pool) {
    return applyBinary<BinaryDecisionDiagramCacheOp::Xor>(lhs, rhs, pool);
}

const Metadata& logicalImplies(const Metadata& lhs, const Metadata& rhs, NodePool& pool) {
    ASSERT(pool.containsNode(lhs));
    ASSERT(pool.containsNode(rhs));
    if(&lhs == &FALSE || &rhs == &TRUE || &lhs == &rhs) return TRUE;
    if(&lhs == &TRUE) return rhs;
    if(&rhs == &FALSE) return logicalNot(lhs, pool);
    return logicalOr(logicalNot(lhs, pool), rhs, pool);
}

const Metadata& logicalAnd(std::span<const Metadata* const> args, NodePool& pool) {
    if(args.size() <= 1) [[unlikely]] return args.empty() ? TRUE : *args[0];
    const Metadata* acc = &logicalAnd(*args[0], *args[1], pool);
    for(size_t i = 2; (acc != &FALSE) && (i < args.size()); i++)
        acc = &logicalAnd(*acc, *args[i], pool);
    return *acc;
}

const Metadata& logicalOr(std::span<const Metadata* const> args, NodePool& pool) {
    if(args.size() <= 1) [[unlikely]] return args.empty() ? FALSE : *args[0];
    const Metadata* acc = &logicalOr(*args[0], *args[1], pool);
    for(size_t i = 2; (acc != &TRUE) && (i < args.size()); i++)
        acc = &logicalOr(*acc, *args[i], pool);
    return *acc;
}

const Metadata& logicalRestrict(const Metadata& expr, const Metadata& var, bool value, NodePool& pool) {
    ASSERT(pool.containsNode(expr));
    ASSERT(pool.containsNode(var));
    ASSERT(var.type != TypeBinaryDecisionDiagram && !isTerminal(var));

    if(isTerminal(expr)) return expr;
    if(expr.type != TypeBinaryDecisionDiagram) return (&expr == &var) ? (value ? TRUE : FALSE) : expr;

    const BinaryDecisionDiagramNode& b = BinaryDecisionDiagramNode::downcast(expr);
    if(b.var->index > var.index) return expr;  // Ordered invariant: var cannot appear below b
    if(b.var == &var) return value ? *b.hi : *b.lo;

    const BinaryDecisionDiagramCacheOp cache_op =
        value ? BinaryDecisionDiagramCacheOp::RestrictTrue : BinaryDecisionDiagramCacheOp::RestrictFalse;
    if(const Metadata* cached = pool.binary_decision_diagram_manager.op_cache.lookup(cache_op, &expr, &var))
        return *cached;

    const Metadata& hi = logicalRestrict(*b.hi, var, value, pool);
    const Metadata& lo = logicalRestrict(*b.lo, var, value, pool);
    const Metadata& res = memoiseBinaryDecisionDiagram(*b.var, hi, lo, pool);

    pool.binary_decision_diagram_manager.op_cache.store(cache_op, &expr, &var, &res);
    return res;
}

}  // namespace Node

}  // namespace KiCAS2
