#include "ki_cas_calculus.h"

#include "ki_cas_boolean_algebra.h"
#include "ki_cas_exponential.h"
#include "ki_cas_integer_functions.h"
#include "ki_cas_matrix_algebra.h"
#include "ki_cas_nan_conditions.h"
#include "ki_cas_node_binary.h"
#include "ki_cas_node_binary_decision_diagram.h"
#include "ki_cas_node_floats.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_matrix.h"
#include "ki_cas_node_nary.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_rationals.h"
#include "ki_cas_node_symbol.h"
#include "ki_cas_node_unary.h"
#include "ki_cas_scalar_algebra.h"
#include "ki_cas_sign.h"
#include "ki_cas_trigonometry.h"

#include <algorithm>
#include <array>
#include <memory>
#include <unordered_map>
#include <unordered_set>

namespace KiCAS2 {

namespace Node {

namespace {

inline bool isLeafNode(Type type) noexcept {
    switch(type){
        case TypeZero:
        case TypeIntNativePos:
        case TypeIntNativeNeg:
        case TypeIntBig:
        case TypeRatNativePos:
        case TypeRatNativeNeg:
        case TypeRatBig:
        case TypeFloat:
        case TypeLiteralFalse:
        case TypeLiteralTrue:
        case TypeLiteralPi:
        case TypeLiteralE:
        case TypeLiteralMatrixZero:
        case TypeLiteralMatrixIdentity:
        case TypeSymbol:
            return true;
        default:
            return false;
    }
}

inline bool isNegOne(const Metadata& n) noexcept {
    if(&n == &Integer::getStaticMemoisedNegative(1).metadata) return true;
    return n.type == TypeFloat && FloatNode::downcast(n).payload == -1.0;
}

struct SmallPtrSet {
    std::array<const Metadata*, 24> inline_buf;
    size_t count = 0;
    std::unique_ptr<std::unordered_set<const Metadata*>> overflow;

    /// Return true iff `p` was newly inserted.
    bool insert(const Metadata* p) {
        for(size_t i = 0; i < count; ++i)
            if(inline_buf[i] == p) return false;
        if(count < inline_buf.size()){
            inline_buf[count++] = p;
            return true;
        }
        if(!overflow) overflow = std::make_unique<std::unordered_set<const Metadata*>>();
        return overflow->insert(p).second;
    }
};

struct SmallPtrMap {
    std::array<std::pair<const Metadata*, const Metadata*>, 24> inline_buf;
    size_t count = 0;
    std::unique_ptr<std::unordered_map<const Metadata*, const Metadata*>> overflow;

    const Metadata* find(const Metadata* k) const {
        for(size_t i = 0; i < count; ++i)
            if(inline_buf[i].first == k) return inline_buf[i].second;
        if(overflow){
            const auto it = overflow->find(k);
            if(it != overflow->end()) return it->second;
        }
        return nullptr;
    }

    void insert(const Metadata* k, const Metadata* v) {
        if(count < inline_buf.size()){
            inline_buf[count++] = {k, v};
        }else{
            if(!overflow) overflow = std::make_unique<std::unordered_map<const Metadata*, const Metadata*>>();
            overflow->emplace(k, v);
        }
    }
};

bool dependsOnImpl(
    const Metadata& expr, const Metadata& var, SmallPtrSet& visited) {
    if(&expr == &var) return true;
    if(isLeafNode(expr.type)) return false;
    if(!visited.insert(&expr)) return false;

    switch(expr.type){
        case TypeCos:
        case TypeArccos:
        case TypeArctan:
        case TypeLn:
        case TypeSgn:
        case TypeFactorial:
        case TypeCeil:
        case TypeFloor:
        case TypePredEqZero:
        case TypePredLeZero:
        case TypeMatrixTranspose:
        case TypeMatrixPsuedoInverse:
        case TypeMatrixDet:
        case TypeMatrixTrace:
            return dependsOnImpl(UnaryNode::getChild(expr), var, visited);
        case TypeScalarPower:
        case TypeScalarFrac:
        case TypeDeriv:
        case TypeIntegral:
        case TypeBinomial:
        case TypeMod:
        case TypeMatrixPower:
        case TypeMatrixScalarMul: {
            const BinaryNode& b = BinaryNode::downcast(expr);
            return dependsOnImpl(*b.lhs, var, visited) || dependsOnImpl(*b.rhs, var, visited);
        }
        case TypeScalarAdd:
        case TypeScalarMul:
        case TypeDerivWrt:
        case TypeMatrixAdd:
        case TypeMatrixMul:
            for(const Metadata* kid : NaryNode::downcast(expr).kids())
                if(dependsOnImpl(*kid, var, visited)) return true;
            return false;
        case TypeMatrix:
            for(const Metadata* e : MatrixNode::downcast(expr).entries())
                if(dependsOnImpl(*e, var, visited)) return true;
            return false;
        case TypeScalarFunc:
            // First child is function name symbol; check arguments only.
            for(const Metadata* arg : NaryNode::downcast(expr).kidsFrom2nd())
                if(dependsOnImpl(*arg, var, visited)) return true;
            return false;
        case TypeBinaryDecisionDiagram: {
            const BinaryDecisionDiagramNode& b = BinaryDecisionDiagramNode::downcast(expr);
            return dependsOnImpl(*b.var, var, visited) ||
                   dependsOnImpl(*b.hi, var, visited) ||
                   dependsOnImpl(*b.lo, var, visited);
        }
        default:
            return false;
    }
}

const Metadata& replaceImpl(
    const Metadata& expr,
    const Metadata& target,
    const Metadata& replacement,
    SmallPtrMap& memo,
    NodeStack& stack,
    NodePool& pool) {
    if(&expr == &target) return replacement;
    if(isLeafNode(expr.type)) return expr;
    if(const Metadata* hit = memo.find(&expr)) return *hit;

    const Metadata* res = &expr;
    switch(expr.type){
        case TypeCos: {
            const Metadata& c = UnaryNode::getChild(expr);
            const Metadata& nc = replaceImpl(c, target, replacement, memo, stack, pool);
            if(&nc != &c) res = &scalarCos(nc, stack, pool);
            break;
        }
        case TypeArccos: {
            const Metadata& c = UnaryNode::getChild(expr);
            const Metadata& nc = replaceImpl(c, target, replacement, memo, stack, pool);
            if(&nc != &c) res = &scalarArccos(nc, stack, pool);
            break;
        }
        case TypeArctan: {
            const Metadata& c = UnaryNode::getChild(expr);
            const Metadata& nc = replaceImpl(c, target, replacement, memo, stack, pool);
            if(&nc != &c) res = &scalarArctan(nc, stack, pool);
            break;
        }
        case TypeLn: {
            const Metadata& c = UnaryNode::getChild(expr);
            const Metadata& nc = replaceImpl(c, target, replacement, memo, stack, pool);
            if(&nc != &c) res = &scalarLn(nc, stack, pool);
            break;
        }
        case TypeSgn: {
            const Metadata& c = UnaryNode::getChild(expr);
            const Metadata& nc = replaceImpl(c, target, replacement, memo, stack, pool);
            if(&nc != &c) res = &scalarSgn(nc, stack, pool);
            break;
        }
        case TypeFactorial: {
            const Metadata& c = UnaryNode::getChild(expr);
            const Metadata& nc = replaceImpl(c, target, replacement, memo, stack, pool);
            if(&nc != &c) res = &scalarFactorial(nc, pool);
            break;
        }
        case TypeCeil: {
            const Metadata& c = UnaryNode::getChild(expr);
            const Metadata& nc = replaceImpl(c, target, replacement, memo, stack, pool);
            if(&nc != &c) res = &scalarCeil(nc, pool);
            break;
        }
        case TypeFloor: {
            const Metadata& c = UnaryNode::getChild(expr);
            const Metadata& nc = replaceImpl(c, target, replacement, memo, stack, pool);
            if(&nc != &c) res = &scalarFloor(nc, pool);
            break;
        }
        case TypePredEqZero: {
            const Metadata& c = UnaryNode::getChild(expr);
            const Metadata& nc = replaceImpl(c, target, replacement, memo, stack, pool);
            if(&nc != &c) res = &predIsZero(nc, stack, pool);
            break;
        }
        case TypePredLeZero: {
            const Metadata& c = UnaryNode::getChild(expr);
            const Metadata& nc = replaceImpl(c, target, replacement, memo, stack, pool);
            if(&nc != &c) res = &predIsNonPositive(nc, stack, pool);
            break;
        }
        case TypeBinaryDecisionDiagram: {
            const BinaryDecisionDiagramNode& b = BinaryDecisionDiagramNode::downcast(expr);
            const Metadata& nv = replaceImpl(*b.var, target, replacement, memo, stack, pool);
            const Metadata& nhi = replaceImpl(*b.hi, target, replacement, memo, stack, pool);
            const Metadata& nlo = replaceImpl(*b.lo, target, replacement, memo, stack, pool);
            if(&nv != b.var || &nhi != b.hi || &nlo != b.lo){
                // ite(nv, nhi, nlo) = (nv ∧ nhi) ∨ (¬nv ∧ nlo)
                res = &logicalOr(
                    logicalAnd(nv, nhi, pool),
                    logicalAnd(logicalNot(nv, pool), nlo, pool),
                    pool);
            }
            break;
        }
        case TypeBinomial: {
            const BinaryNode& b = BinaryNode::downcast(expr);
            const Metadata& nl = replaceImpl(*b.lhs, target, replacement, memo, stack, pool);
            const Metadata& nr = replaceImpl(*b.rhs, target, replacement, memo, stack, pool);
            if(&nl != b.lhs || &nr != b.rhs) res = &scalarBinomial(nl, nr, pool);
            break;
        }
        case TypeMod: {
            const BinaryNode& b = BinaryNode::downcast(expr);
            const Metadata& nl = replaceImpl(*b.lhs, target, replacement, memo, stack, pool);
            const Metadata& nr = replaceImpl(*b.rhs, target, replacement, memo, stack, pool);
            if(&nl != b.lhs || &nr != b.rhs) res = &scalarMod(nl, nr, stack, pool);
            break;
        }
        case TypeScalarPower: {
            const BinaryNode& b = BinaryNode::downcast(expr);
            const Metadata& nl = replaceImpl(*b.lhs, target, replacement, memo, stack, pool);
            const Metadata& nr = replaceImpl(*b.rhs, target, replacement, memo, stack, pool);
            if(&nl != b.lhs || &nr != b.rhs) res = &scalarPow(nl, nr, stack, pool);
            break;
        }
        case TypeScalarFrac: {
            const BinaryNode& b = BinaryNode::downcast(expr);
            const Metadata& nl = replaceImpl(*b.lhs, target, replacement, memo, stack, pool);
            const Metadata& nr = replaceImpl(*b.rhs, target, replacement, memo, stack, pool);
            if(&nl != b.lhs || &nr != b.rhs) res = &scalarDiv(nl, nr, stack, pool);
            break;
        }
        case TypeScalarAdd:
        case TypeScalarMul: {
            const NaryNode& n = NaryNode::downcast(expr);
            bool changed = false;
            auto frame = stack.frame();
            for(const Metadata* kid : n.kids()){
                const Metadata& nk = replaceImpl(*kid, target, replacement, memo, stack, pool);
                if(&nk != kid) changed = true;
                frame.push(nk);
            }
            if(changed){
                res = (expr.type == TypeScalarAdd)
                    ? &scalarAdd(frame, stack, pool)
                    : &scalarMul(frame, stack, pool);
            }
            break;
        }
        case TypeScalarFunc: {
            const NaryNode& n = NaryNode::downcast(expr);
            bool changed = false;
            auto frame = stack.frame();
            frame.push(n.front());  // Function name symbol
            for(const Metadata* arg : n.kidsFrom2nd()){
                const Metadata& na = replaceImpl(*arg, target, replacement, memo, stack, pool);
                if(&na != arg) changed = true;
                frame.push(na);
            }
            if(changed)
                res = &Nary::memoiseNaryOrdered<TypeScalarFunc>(frame.span(), pool).metadata;
            break;
        }
        case TypeDeriv: {
            const BinaryNode& b = BinaryNode::downcast(expr);
            const Metadata& nl = replaceImpl(*b.lhs, target, replacement, memo, stack, pool);
            if(b.rhs->type == TypeDerivWrt){
                const NaryNode& w = NaryNode::downcast(*b.rhs);
                bool wrt_changed = false;
                auto wf = stack.frame();
                for(const Metadata* v : w.kids()){
                    const Metadata& nv = replaceImpl(*v, target, replacement, memo, stack, pool);
                    if(&nv != v) wrt_changed = true;
                    wf.push(nv);
                }
                if(&nl != b.lhs || wrt_changed){
                    const Metadata* cur = &nl;
                    for(const Metadata* v : wf.span())
                        cur = &scalarDerive(*cur, *v, stack, pool);
                    res = cur;
                }
            }else{
                const Metadata& nr = replaceImpl(*b.rhs, target, replacement, memo, stack, pool);
                if(&nl != b.lhs || &nr != b.rhs) res = &scalarDerive(nl, nr, stack, pool);
            }
            break;
        }
        case TypeIntegral: {
            const BinaryNode& b = BinaryNode::downcast(expr);
            if(b.rhs == &target) break;  // Do not substitute into a bound integration variable.
            const Metadata& nl = replaceImpl(*b.lhs, target, replacement, memo, stack, pool);
            if(&nl != b.lhs) res = &scalarIntegrate(nl, *b.rhs, stack, pool);
            break;
        }
        case TypeMatrix: {
            const MatrixNode& m = MatrixNode::downcast(expr);
            bool changed = false;
            auto ef = stack.frame();
            for(const Metadata* e : m.entries()){
                const Metadata& ne = replaceImpl(*e, target, replacement, memo, stack, pool);
                if(&ne != e) changed = true;
                ef.push(ne);
            }
            if(changed) res = &createMatrix(m.rows, m.cols, ef.span(), pool);
            break;
        }
        case TypeMatrixAdd:
        case TypeMatrixMul: {
            const NaryNode& n = NaryNode::downcast(expr);
            bool changed = false;
            auto frame = stack.frame();
            for(const Metadata* kid : n.kids()){
                const Metadata& nk = replaceImpl(*kid, target, replacement, memo, stack, pool);
                if(&nk != kid) changed = true;
                frame.push(nk);
            }
            if(changed){
                res = (expr.type == TypeMatrixAdd)
                    ? &matrixAdd(frame, stack, pool)
                    : &matrixMul(frame, stack, pool);
            }
            break;
        }
        case TypeMatrixPower: {
            const BinaryNode& b = BinaryNode::downcast(expr);
            const Metadata& nl = replaceImpl(*b.lhs, target, replacement, memo, stack, pool);
            const Metadata& nr = replaceImpl(*b.rhs, target, replacement, memo, stack, pool);
            if(&nl != b.lhs || &nr != b.rhs) res = &matrixPow(nl, nr, stack, pool);
            break;
        }
        case TypeMatrixScalarMul: {
            const BinaryNode& b = BinaryNode::downcast(expr);
            const Metadata& nl = replaceImpl(*b.lhs, target, replacement, memo, stack, pool);
            const Metadata& nr = replaceImpl(*b.rhs, target, replacement, memo, stack, pool);
            if(&nl != b.lhs || &nr != b.rhs) res = &matrixScalarMul(nl, nr, stack, pool);
            break;
        }
        case TypeMatrixTranspose: {
            const Metadata& c = UnaryNode::getChild(expr);
            const Metadata& nc = replaceImpl(c, target, replacement, memo, stack, pool);
            if(&nc != &c) res = &matrixTranspose(nc, stack, pool);
            break;
        }
        case TypeMatrixPsuedoInverse: {
            const Metadata& c = UnaryNode::getChild(expr);
            const Metadata& nc = replaceImpl(c, target, replacement, memo, stack, pool);
            if(&nc != &c) res = &matrixPseudoInverse(nc, stack, pool);
            break;
        }
        case TypeMatrixDet: {
            const Metadata& c = UnaryNode::getChild(expr);
            const Metadata& nc = replaceImpl(c, target, replacement, memo, stack, pool);
            if(&nc != &c) res = &matrixDet(nc, stack, pool);
            break;
        }
        case TypeMatrixTrace: {
            const Metadata& c = UnaryNode::getChild(expr);
            const Metadata& nc = replaceImpl(c, target, replacement, memo, stack, pool);
            if(&nc != &c) res = &matrixTrace(nc, stack, pool);
            break;
        }
        default:
            break;
    }

    memo.insert(&expr, res);
    return *res;
}

/// Check whether two `TypeScalarFunc` nodes share at least one argument (including transitive args).
bool funcDependsOn(const Metadata& func_node, const Metadata& wrt) {
    ASSERT(func_node.type == TypeScalarFunc);
    if(&func_node == &wrt) return true;
    for(const Metadata* arg : NaryNode::downcast(func_node).kidsFrom2nd()){
        if(scalarDependsOn(*arg, wrt)) return true;
    }
    if(wrt.type == TypeScalarFunc){
        // If `wrt` is a function g(t) and `func_node` is f(t), they share a common argument `t`.
        for(const Metadata* a : NaryNode::downcast(func_node).kidsFrom2nd()){
            for(const Metadata* b : NaryNode::downcast(wrt).kidsFrom2nd()){
                if(scalarDependsOn(*a, *b) || scalarDependsOn(*b, *a)) return true;
            }
        }
    }
    return false;
}

/// Match `expr = a * wrt + b` where `a != 0` and neither `a` nor `b` depends on `wrt`.
bool matchLinearIn(
    const Metadata& expr, const Metadata& wrt,
    const Metadata*& out_a, const Metadata*& out_b,
    NodeStack& stack, NodePool& pool) {
    const Metadata& zero = Integer::getStaticMemoisedPositive(0);
    const Metadata& one = Integer::getStaticMemoisedPositive(1);

    if(&expr == &wrt){
        out_a = &one;
        out_b = &zero;
        return true;
    }
    if(!scalarDependsOn(expr, wrt)) return false;

    auto extractLinearTerm = [&](const Metadata& term, const Metadata*& coeff) -> bool {
        if(&term == &wrt){
            coeff = &one;
            return true;
        }
        if(term.type == TypeScalarMul){
            const NaryNode& m = NaryNode::downcast(term);
            size_t wrt_idx = m.nargs;
            for(size_t i = 0; i < m.nargs; ++i){
                if(m.args[i] == &wrt){
                    wrt_idx = i;
                }else if(scalarDependsOn(*m.args[i], wrt)){
                    return false;
                }
            }
            if(wrt_idx == m.nargs) return false;
            if(m.nargs == 2){
                coeff = m.args[1 - wrt_idx];
            }else{
                auto cf = stack.frame();
                for(size_t i = 0; i < m.nargs; ++i)
                    if(i != wrt_idx) cf.push(*m.args[i]);
                coeff = &scalarMul(cf, stack, pool);
            }
            return true;
        }
        if(term.type == TypeScalarFrac){
            const BinaryNode& f = BinaryNode::downcast(term);
            if(scalarDependsOn(*f.rhs, wrt)) return false;
            const Metadata* num_coeff = nullptr;
            if(f.lhs == &wrt){
                coeff = &scalarReciprocal(*f.rhs, stack, pool);
                return true;
            }
            if(f.lhs->type == TypeScalarMul){
                const NaryNode& m = NaryNode::downcast(*f.lhs);
                size_t wrt_idx = m.nargs;
                for(size_t i = 0; i < m.nargs; ++i){
                    if(m.args[i] == &wrt) wrt_idx = i;
                    else if(scalarDependsOn(*m.args[i], wrt)) return false;
                }
                if(wrt_idx == m.nargs) return false;
                auto cf = stack.frame();
                for(size_t i = 0; i < m.nargs; ++i)
                    if(i != wrt_idx) cf.push(*m.args[i]);
                num_coeff = &scalarMul(cf, stack, pool);
                coeff = &scalarDiv(*num_coeff, *f.rhs, stack, pool);
                return true;
            }
        }
        return false;
    };

    if(expr.type == TypeScalarMul || expr.type == TypeScalarFrac){
        if(extractLinearTerm(expr, out_a)){
            out_b = &zero;
            return true;
        }
        return false;
    }

    if(expr.type == TypeScalarAdd){
        const NaryNode& add = NaryNode::downcast(expr);
        const Metadata* a = nullptr;
        auto b_frame = stack.frame();
        for(const Metadata* term : add.kids()){
            if(!scalarDependsOn(*term, wrt)){
                b_frame.push(*term);
            }else{
                const Metadata* tc = nullptr;
                if(!extractLinearTerm(*term, tc)) return false;
                a = a ? &scalarAdd(*a, *tc, stack, pool) : tc;
            }
        }
        if(!a || a == &zero) return false;
        out_a = a;
        out_b = (b_frame.size() == 0) ? &zero : &scalarAdd(b_frame, stack, pool);
        return true;
    }

    return false;
}

/// Return true if `expr` contains any unevaluated `TypeIntegral` node with integration variable `wrt`.
bool containsUnevaluatedIntegralImpl(const Metadata& expr, const Metadata& wrt, SmallPtrSet& visited) {
    if(isLeafNode(expr.type)) return false;
    if(expr.type == TypeIntegral && BinaryNode::downcast(expr).rhs == &wrt) return true;
    if(!visited.insert(&expr)) return false;
    switch(expr.type){
        case TypeCos:
        case TypeArccos:
        case TypeArctan:
        case TypeLn:
        case TypeSgn:
        case TypeFactorial:
        case TypeCeil:
        case TypeFloor:
        case TypePredEqZero:
        case TypePredLeZero:
        case TypeMatrixTranspose:
        case TypeMatrixPsuedoInverse:
        case TypeMatrixDet:
        case TypeMatrixTrace:
            return containsUnevaluatedIntegralImpl(UnaryNode::getChild(expr), wrt, visited);
        case TypeScalarPower:
        case TypeScalarFrac:
        case TypeDeriv:
        case TypeIntegral:
        case TypeBinomial:
        case TypeMod:
        case TypeMatrixPower:
        case TypeMatrixScalarMul: {
            const BinaryNode& b = BinaryNode::downcast(expr);
            return containsUnevaluatedIntegralImpl(*b.lhs, wrt, visited) ||
                   containsUnevaluatedIntegralImpl(*b.rhs, wrt, visited);
        }
        case TypeScalarAdd:
        case TypeScalarMul:
        case TypeScalarFunc:
        case TypeMatrixAdd:
        case TypeMatrixMul:
            for(const Metadata* kid : NaryNode::downcast(expr).kids())
                if(containsUnevaluatedIntegralImpl(*kid, wrt, visited)) return true;
            return false;
        case TypeMatrix:
            for(const Metadata* e : MatrixNode::downcast(expr).entries())
                if(containsUnevaluatedIntegralImpl(*e, wrt, visited)) return true;
            return false;
        default:
            return false;
    }
}

bool containsUnevaluatedIntegral(const Metadata& expr, const Metadata& wrt) {
    if(isLeafNode(expr.type)) return false;
    SmallPtrSet visited;
    return containsUnevaluatedIntegralImpl(expr, wrt, visited);
}

const Metadata& deriveImpl(
    const Metadata& expr, const Metadata& wrt, SmallPtrMap& memo, NodeStack& stack, NodePool& pool);

const Metadata& deriveCompute(
    const Metadata& expr, const Metadata& wrt, SmallPtrMap& memo, NodeStack& stack, NodePool& pool) {
    const Metadata& zero = Integer::getStaticMemoisedPositive(0);
    const Metadata& one = Integer::getStaticMemoisedPositive(1);
    const Metadata& two = Integer::getStaticMemoisedPositive(2);

    switch(expr.type){
        case TypeScalarFunc:
            return funcDependsOn(expr, wrt)
                ? Binary::memoiseBinary<TypeDeriv>(expr, wrt, pool).metadata
                : zero;

        case TypeDeriv: {
            const BinaryNode& d = BinaryNode::downcast(expr);
            if(d.lhs->type == TypeScalarFunc ? !funcDependsOn(*d.lhs, wrt) : !scalarDependsOn(*d.lhs, wrt))
                return zero;
            // Combine differentiation variables into a canonical sorted multiset `TypeDerivWrt`
            // (Schwarz's theorem for mixed partial derivatives: ∂²f/∂x∂y == ∂²f/∂y∂x, and supports ∂²f/∂x²).
            auto wrt_frame = stack.frame();
            if(d.rhs->type == TypeDerivWrt){
                wrt_frame.push(NaryNode::downcast(*d.rhs).kids());
            }else{
                wrt_frame.push(*d.rhs);
            }
            wrt_frame.push(wrt);
            auto s = wrt_frame.span();
            std::sort(s.begin(), s.end(), [](const Metadata* a, const Metadata* b) noexcept {
                return a->index < b->index;
            });
            const Metadata& new_wrt = Nary::memoiseNaryOrdered<TypeDerivWrt>(s, pool);
            return Binary::memoiseBinary<TypeDeriv>(*d.lhs, new_wrt, pool);
        }

        case TypeIntegral: {
            // Fundamental Theorem of Calculus: d/dx (∫ f dx) = f; Leibniz rule for other variables.
            const BinaryNode& integ = BinaryNode::downcast(expr);
            if(integ.rhs == &wrt) return *integ.lhs;
            if(!scalarDependsOn(*integ.lhs, wrt)) return zero;
            return scalarIntegrate(deriveImpl(*integ.lhs, wrt, memo, stack, pool), *integ.rhs, stack, pool);
        }

        case TypeScalarAdd: {
            const NaryNode& add = NaryNode::downcast(expr);
            auto sum_frame = stack.frame();
            for(const Metadata* term : add.kids()){
                const Metadata& dt = deriveImpl(*term, wrt, memo, stack, pool);
                if(&dt != &zero) sum_frame.push(dt);
            }
            if(sum_frame.size() == 0) return zero;
            return scalarAdd(sum_frame, stack, pool);
        }

        case TypeScalarMul: {
            // Product rule: d/dx (∏ f_i) = ∑ f_i' * ∏_{j != i} f_j
            const NaryNode& mul = NaryNode::downcast(expr);
            auto sum_frame = stack.frame();
            for(size_t i = 0; i < mul.nargs; ++i){
                const Metadata& df = deriveImpl(*mul.args[i], wrt, memo, stack, pool);
                if(&df == &zero) continue;
                const Metadata* prod;
                if(mul.nargs == 2){
                    prod = &scalarMul(df, *mul.args[1 - i], stack, pool);
                }else{
                    auto prod_frame = stack.frame();
                    prod_frame.push(df);
                    for(size_t j = 0; j < mul.nargs; ++j)
                        if(j != i) prod_frame.push(*mul.args[j]);
                    prod = &scalarMul(prod_frame, stack, pool);
                }
                sum_frame.push(*prod);
            }
            if(sum_frame.size() == 0) return zero;
            return scalarAdd(sum_frame, stack, pool);
        }

        case TypeScalarFrac: {
            // Quotient rule: (u / v)' = (u'v - uv') / v²
            const BinaryNode& f = BinaryNode::downcast(expr);
            const Metadata& du = deriveImpl(*f.lhs, wrt, memo, stack, pool);
            const Metadata& dv = deriveImpl(*f.rhs, wrt, memo, stack, pool);
            if(&du == &zero && &dv == &zero) return zero;
            if(&dv == &zero) return scalarDiv(du, *f.rhs, stack, pool);
            const Metadata& num = scalarSub(
                scalarMul(du, *f.rhs, stack, pool),
                scalarMul(*f.lhs, dv, stack, pool),
                stack, pool);
            return scalarDiv(num, scalarPow(*f.rhs, two, stack, pool), stack, pool);
        }

        case TypeScalarPower: {
            const BinaryNode& p = BinaryNode::downcast(expr);
            const Metadata& base = *p.lhs;
            const Metadata& exp = *p.rhs;

            if(&base == &E){
                const Metadata& de = deriveImpl(exp, wrt, memo, stack, pool);
                if(&de == &zero) return zero;
                return (&de == &one) ? expr : scalarMul(de, expr, stack, pool);
            }

            const Metadata& db = deriveImpl(base, wrt, memo, stack, pool);
            const Metadata& de = deriveImpl(exp, wrt, memo, stack, pool);
            if(&db == &zero && &de == &zero) return zero;

            if(&de == &zero){
                // Power rule: (f^c)' = c * f^(c - 1) * f'
                const Metadata& f_pow = scalarPow(base, scalarSub(exp, one, stack, pool), stack, pool);
                if(&db == &one) return scalarMul(exp, f_pow, stack, pool);
                auto prod = stack.frame();
                prod.push(exp);
                prod.push(f_pow);
                prod.push(db);
                return scalarMul(prod, stack, pool);
            }

            if(&db == &zero){
                // Exponential rule: (c^g)' = c^g * g' * ln(c)
                const Metadata& ln_b = scalarLn(base, stack, pool);
                if(&de == &one) return scalarMul(expr, ln_b, stack, pool);
                auto prod = stack.frame();
                prod.push(expr);
                prod.push(de);
                prod.push(ln_b);
                return scalarMul(prod, stack, pool);
            }

            // General functional power rule: (f^g)' = f^(g-1)*g*f' + f^g*g'*ln(f)
            const Metadata* base_term;
            {
                const Metadata& f_pow = scalarPow(base, scalarSub(exp, one, stack, pool), stack, pool);
                if(&db == &one){
                    base_term = &scalarMul(exp, f_pow, stack, pool);
                }else{
                    auto pf = stack.frame();
                    pf.push(exp);
                    pf.push(f_pow);
                    pf.push(db);
                    base_term = &scalarMul(pf, stack, pool);
                }
            }
            const Metadata* exp_term;
            {
                const Metadata& ln_b = scalarLn(base, stack, pool);
                if(&de == &one){
                    exp_term = &scalarMul(expr, ln_b, stack, pool);
                }else{
                    auto pf = stack.frame();
                    pf.push(expr);
                    pf.push(de);
                    pf.push(ln_b);
                    exp_term = &scalarMul(pf, stack, pool);
                }
            }
            return scalarAdd(*base_term, *exp_term, stack, pool);
        }

        case TypeCos: {
            const Metadata& u = UnaryNode::getChild(expr);
            const Metadata& du = deriveImpl(u, wrt, memo, stack, pool);
            if(&du == &zero) return zero;
            return scalarMul(du, scalarNeg(scalarSin(u, stack, pool), stack, pool), stack, pool);
        }

        case TypeArccos: {
            // d/dx arccos(u) = -u' / √(1 - u²)
            const Metadata& u = UnaryNode::getChild(expr);
            const Metadata& du = deriveImpl(u, wrt, memo, stack, pool);
            if(&du == &zero) return zero;
            const Metadata& denom = scalarSqrt(scalarSub(one, scalarPow(u, two, stack, pool), stack, pool), stack, pool);
            return scalarDiv(scalarNeg(du, stack, pool), denom, stack, pool);
        }

        case TypeArctan: {
            // d/dx arctan(u) = u' / (1 + u²)
            const Metadata& u = UnaryNode::getChild(expr);
            const Metadata& du = deriveImpl(u, wrt, memo, stack, pool);
            if(&du == &zero) return zero;
            const Metadata& denom = scalarAdd(one, scalarPow(u, two, stack, pool), stack, pool);
            return scalarDiv(du, denom, stack, pool);
        }

        case TypeLn: {
            // d/dx ln(u) = u' / u
            const Metadata& u = UnaryNode::getChild(expr);
            const Metadata& du = deriveImpl(u, wrt, memo, stack, pool);
            if(&du == &zero) return zero;
            return scalarDiv(du, u, stack, pool);
        }

        case TypeSgn:
            registerNanCondition(predIsZero(UnaryNode::getChild(expr), stack, pool), NanReason::DerivativeAtDiscontinuity, stack);
            return zero;  // Piecewise constant (except at u = 0)

        case TypeMatrix: {
            // Elementwise matrix differentiation: d/dx [M_ij] = [dM_ij / dx]
            const MatrixNode& m = MatrixNode::downcast(expr);
            auto ef = stack.frame();
            for(const Metadata* e : m.entries())
                ef.push(deriveImpl(*e, wrt, memo, stack, pool));
            return createMatrix(m.rows, m.cols, ef.span(), pool);
        }

        case TypeMatrixAdd: {
            const NaryNode& add = NaryNode::downcast(expr);
            auto sf = stack.frame();
            for(const Metadata* term : add.kids()){
                const Metadata& dt = deriveImpl(*term, wrt, memo, stack, pool);
                if(&dt != &zero && &dt != &MATRIXZERO) sf.push(dt);
            }
            return (sf.size() == 0) ? MATRIXZERO : matrixAdd(sf, stack, pool);
        }

        case TypeMatrixMul: {
            // Non-commutative product rule: d/dx (∏ A_i) = ∑ A_0 ... A_{i-1} * A_i' * A_{i+1} ... A_{k-1}
            const NaryNode& mul = NaryNode::downcast(expr);
            auto sf = stack.frame();
            for(size_t i = 0; i < mul.nargs; ++i){
                const Metadata& df = deriveImpl(*mul.args[i], wrt, memo, stack, pool);
                if(&df == &zero || &df == &MATRIXZERO) continue;
                const Metadata* prod;
                {
                    auto pf = stack.frame();
                    for(size_t j = 0; j < mul.nargs; ++j)
                        pf.push(j == i ? df : *mul.args[j]);
                    prod = &matrixMul(pf, stack, pool);
                }
                sf.push(*prod);
            }
            return (sf.size() == 0) ? MATRIXZERO : matrixAdd(sf, stack, pool);
        }

        case TypeMatrixScalarMul: {
            const BinaryNode& sm = BinaryNode::downcast(expr);
            const Metadata& dc = deriveImpl(*sm.lhs, wrt, memo, stack, pool);
            const Metadata& dm = deriveImpl(*sm.rhs, wrt, memo, stack, pool);
            const Metadata& t1 = (&dc == &zero) ? MATRIXZERO : matrixScalarMul(dc, *sm.rhs, stack, pool);
            const Metadata& t2 = (&dm == &zero || &dm == &MATRIXZERO) ? MATRIXZERO : matrixScalarMul(*sm.lhs, dm, stack, pool);
            return matrixAdd(t1, t2, stack, pool);
        }

        case TypeMatrixTranspose: {
            const Metadata& dm = deriveImpl(UnaryNode::getChild(expr), wrt, memo, stack, pool);
            return (&dm == &zero || &dm == &MATRIXZERO) ? MATRIXZERO : matrixTranspose(dm, stack, pool);
        }

        case TypeMatrixTrace: {
            const Metadata& dm = deriveImpl(UnaryNode::getChild(expr), wrt, memo, stack, pool);
            return (&dm == &zero || &dm == &MATRIXZERO) ? zero : matrixTrace(dm, stack, pool);
        }

        case TypeMatrixPower: {
            const BinaryNode& mp = BinaryNode::downcast(expr);
            if(!scalarDependsOn(expr, wrt)) return MATRIXZERO;
            // d/dx (A(x)⁻¹) = -A⁻¹ * A' * A⁻¹
            if(mp.rhs == &Integer::getStaticMemoisedNegative(1).metadata){
                const Metadata& da = deriveImpl(*mp.lhs, wrt, memo, stack, pool);
                if(&da == &zero || &da == &MATRIXZERO) return MATRIXZERO;
                const Metadata* factors[3] = {&expr, &da, &expr};
                return matrixNeg(matrixMul(std::span<const Metadata* const>(factors, 3), stack, pool), stack, pool);
            }
            // d/dx (A(x)^n) = ∑_{k=0..n-1} A^k * A' * A^(n-1-k) for small positive integer n
            if(mp.rhs->type == TypeIntNativePos && !scalarDependsOn(*mp.rhs, wrt)){
                const uint64_t n = NativeIntegerNode::downcast(*mp.rhs).payload;
                if(n <= 16ULL){
                    const Metadata& da = deriveImpl(*mp.lhs, wrt, memo, stack, pool);
                    if(&da == &zero || &da == &MATRIXZERO) return MATRIXZERO;
                    auto sf = stack.frame();
                    for(uint64_t k = 0; k < n; ++k){
                        const Metadata* term;
                        {
                            auto pf = stack.frame();
                            if(k > 0) pf.push(matrixPow(*mp.lhs, Integer::memoiseIntPositive(k, pool), stack, pool));
                            pf.push(da);
                            if(n - 1 - k > 0) pf.push(matrixPow(*mp.lhs, Integer::memoiseIntPositive(n - 1 - k, pool), stack, pool));
                            term = &matrixMul(pf, stack, pool);
                        }
                        sf.push(*term);
                    }
                    return matrixAdd(sf, stack, pool);
                }
            }
            break;
        }

        case TypeMatrixPsuedoInverse:
            if(!scalarDependsOn(expr, wrt)) return MATRIXZERO;
            break;

        default:
            break;
    }

    if(!scalarDependsOn(expr, wrt)) return zero;
    return Binary::memoiseBinary<TypeDeriv>(expr, wrt, pool);
}

const Metadata& deriveImpl(
    const Metadata& expr, const Metadata& wrt, SmallPtrMap& memo, NodeStack& stack, NodePool& pool) {
    if(&expr == &wrt) return Integer::getStaticMemoisedPositive(1);
    if(isLeafNode(expr.type)){
        if(expr.type == TypeLiteralMatrixZero || expr.type == TypeLiteralMatrixIdentity)
            return MATRIXZERO;
        return Integer::getStaticMemoisedPositive(0);
    }
    if(const Metadata* hit = memo.find(&expr)) return *hit;
    const Metadata& res = deriveCompute(expr, wrt, memo, stack, pool);
    memo.insert(&expr, &res);
    return res;
}

}  // namespace

const Metadata& createFunction(
    std::string_view name, std::span<const Metadata* const> args, NodeStack& stack, NodePool& pool) {
    const Metadata& name_sym = Symbol::createSymbol(name, pool);
    auto frame = stack.frame();
    frame.push(name_sym);
    for(const Metadata* a : args) frame.push(*a);
    return Nary::memoiseNaryOrdered<TypeScalarFunc>(frame.span(), pool);
}

bool scalarDependsOn(const Metadata& expr, const Metadata& var) {
    if(&expr == &var) return true;
    if(isLeafNode(expr.type)) return false;
    SmallPtrSet visited;
    return dependsOnImpl(expr, var, visited);
}

const Metadata& scalarReplace(
    const Metadata& expr, const Metadata& target, const Metadata& replacement,
    NodeStack& stack, NodePool& pool) {
    if(&target == &replacement) return expr;
    SmallPtrMap memo;
    return replaceImpl(expr, target, replacement, memo, stack, pool);
}

const Metadata& scalarDerive(const Metadata& expr, const Metadata& wrt, NodeStack& stack, NodePool& pool) {
    if(&expr == &wrt) return Integer::getStaticMemoisedPositive(1);
    if(isLeafNode(expr.type)){
        if(expr.type == TypeLiteralMatrixZero || expr.type == TypeLiteralMatrixIdentity)
            return MATRIXZERO;
        return Integer::getStaticMemoisedPositive(0);
    }
    SmallPtrMap memo;
    return deriveImpl(expr, wrt, memo, stack, pool);
}

const Metadata& scalarIntegrate(const Metadata& expr, const Metadata& wrt, NodeStack& stack, NodePool& pool) {
    const Metadata& zero = Integer::getStaticMemoisedPositive(0);
    const Metadata& one = Integer::getStaticMemoisedPositive(1);
    const Metadata& two = Integer::getStaticMemoisedPositive(2);
    const Metadata& half = Rational::getStaticMemoisedPositive(1, 2);

    if(!scalarDependsOn(expr, wrt))
        return scalarMul(expr, wrt, stack, pool);

    switch(expr.type){
        case TypeSymbol:
            ASSERT(&expr == &wrt);
            return scalarMul(half, scalarPow(wrt, two, stack, pool), stack, pool);

        case TypeDeriv: {
            // Fundamental Theorem of Calculus: ∫ (df/dx) dx = f; ∫ (∂^k f / ∂x ∂...) dx = ∂^(k-1) f / ∂...
            const BinaryNode& d = BinaryNode::downcast(expr);
            if(d.rhs == &wrt) return *d.lhs;
            if(d.rhs->type == TypeDerivWrt){
                const NaryNode& w = NaryNode::downcast(*d.rhs);
                size_t match_idx = w.nargs;
                for(size_t i = 0; i < w.nargs; ++i){
                    if(w.args[i] == &wrt){
                        match_idx = i;
                        break;
                    }
                }
                if(match_idx < w.nargs){
                    if(w.nargs == 2)
                        return Binary::memoiseBinary<TypeDeriv>(*d.lhs, *w.args[1 - match_idx], pool);
                    auto wf = stack.frame();
                    for(size_t i = 0; i < w.nargs; ++i)
                        if(i != match_idx) wf.push(*w.args[i]);
                    const Metadata& new_wrt = Nary::memoiseNaryOrdered<TypeDerivWrt>(wf.span(), pool);
                    return Binary::memoiseBinary<TypeDeriv>(*d.lhs, new_wrt, pool);
                }
            }
            break;
        }

        case TypeScalarAdd: {
            const NaryNode& add = NaryNode::downcast(expr);
            auto sum_frame = stack.frame();
            for(const Metadata* term : add.kids())
                sum_frame.push(scalarIntegrate(*term, wrt, stack, pool));
            return scalarAdd(sum_frame, stack, pool);
        }

        case TypeScalarMul: {
            // Pull constant factors outside the integral: ∫ (c * f(x)) dx = c * ∫ f(x) dx
            const NaryNode& mul = NaryNode::downcast(expr);
            constexpr size_t kInlineCap = 16;
            std::array<const Metadata*, kInlineCap> small_c, small_v;
            std::vector<const Metadata*> big_c, big_v;
            const Metadata** c_ptr = small_c.data();
            const Metadata** v_ptr = small_v.data();
            if(mul.nargs > kInlineCap) [[unlikely]] {
                big_c.resize(mul.nargs);
                big_v.resize(mul.nargs);
                c_ptr = big_c.data();
                v_ptr = big_v.data();
            }
            size_t nc = 0, nv = 0;
            for(const Metadata* f : mul.kids()){
                if(scalarDependsOn(*f, wrt)) v_ptr[nv++] = f;
                else c_ptr[nc++] = f;
            }
            if(nc > 0){
                const Metadata& c = scalarMul(std::span<const Metadata* const>(c_ptr, nc), stack, pool);
                const Metadata& f = scalarMul(std::span<const Metadata* const>(v_ptr, nv), stack, pool);
                return scalarMul(c, scalarIntegrate(f, wrt, stack, pool), stack, pool);
            }
            break;
        }

        case TypeScalarFrac: {
            const BinaryNode& f = BinaryNode::downcast(expr);
            const bool num_dep = scalarDependsOn(*f.lhs, wrt);
            const bool den_dep = scalarDependsOn(*f.rhs, wrt);

            // Constant denominator: ∫ (u(x) / c) dx = (∫ u(x) dx) / c
            if(!den_dep)
                return scalarDiv(scalarIntegrate(*f.lhs, wrt, stack, pool), *f.rhs, stack, pool);

            // Constant numerator:
            if(!num_dep){
                const Metadata* a = nullptr;
                const Metadata* b = nullptr;
                // ∫ c / (a*x + b) dx = (c / a) * ln(a*x + b)
                if(matchLinearIn(*f.rhs, wrt, a, b, stack, pool)){
                    return scalarMul(
                        scalarDiv(*f.lhs, *a, stack, pool),
                        scalarLn(*f.rhs, stack, pool),
                        stack, pool);
                }
                // ∫ c / (a*x + b)^n dx = c * (a*x + b)^(1 - n) / (a * (1 - n))  (or (c / a) * ln(a*x + b) for n == 1)
                if(f.rhs->type == TypeScalarPower){
                    const BinaryNode& bp = BinaryNode::downcast(*f.rhs);
                    if(!scalarDependsOn(*bp.rhs, wrt) && matchLinearIn(*bp.lhs, wrt, a, b, stack, pool)){
                        const Metadata& neg_exp = scalarNeg(*bp.rhs, stack, pool);
                        if(isNegOne(neg_exp)){
                            return scalarMul(
                                scalarDiv(*f.lhs, *a, stack, pool),
                                scalarLn(*bp.lhs, stack, pool),
                                stack, pool);
                        }
                        const Metadata& new_exp = scalarAdd(neg_exp, one, stack, pool);
                        return scalarDiv(
                            scalarMul(*f.lhs, scalarPow(*bp.lhs, new_exp, stack, pool), stack, pool),
                            scalarMul(*a, new_exp, stack, pool),
                            stack, pool);
                    }
                }
                // ∫ c / (1 + x²) dx = c * arctan(x)
                if(f.rhs->type == TypeScalarAdd &&
                   NaryNode::downcast(*f.rhs).nargs == 2 &&
                   f.rhs == &scalarAdd(one, scalarPow(wrt, two, stack, pool), stack, pool))
                    return scalarMul(*f.lhs, scalarArctan(wrt, stack, pool), stack, pool);
                // ∫ c / √(1 - x²) dx = c * arcsin(x)
                if(f.rhs->type == TypeScalarPower &&
                   BinaryNode::downcast(*f.rhs).rhs == &half &&
                   f.rhs == &scalarSqrt(scalarSub(one, scalarPow(wrt, two, stack, pool), stack, pool), stack, pool))
                    return scalarMul(*f.lhs, scalarArcsin(wrt, stack, pool), stack, pool);
            }

            // Logarithmic derivative u-substitution: if num / d(den)/dx is constant k, ∫ num/den dx = k * ln(den).
            // Automatically handles ∫ tan(x) dx, ∫ cot(x) dx, ∫ tanh(x) dx, ∫ 2x/(x²+1) dx, etc.
            auto probe_nan = stack.nanScope();
            const Metadata& d_den = scalarDerive(*f.rhs, wrt, stack, pool);
            if(&d_den != &zero){
                const Metadata& ratio = scalarDiv(*f.lhs, d_den, stack, pool);
                if(!scalarDependsOn(ratio, wrt)){
                    probe_nan.commit();
                    return scalarMul(ratio, scalarLn(*f.rhs, stack, pool), stack, pool);
                }
            }
            break;
        }

        case TypeScalarPower: {
            const BinaryNode& p = BinaryNode::downcast(expr);
            const Metadata& base = *p.lhs;
            const Metadata& exp = *p.rhs;
            const bool base_dep = scalarDependsOn(base, wrt);
            const bool exp_dep = scalarDependsOn(exp, wrt);

            const Metadata* a = nullptr;
            const Metadata* b = nullptr;

            // Exponential: ∫ c^(a*x + b) dx = c^(a*x + b) / (a * ln(c))
            if(!base_dep && exp_dep && matchLinearIn(exp, wrt, a, b, stack, pool)){
                const Metadata& denom = (&base == &E)
                    ? *a
                    : scalarMul(*a, scalarLn(base, stack, pool), stack, pool);
                return scalarDiv(expr, denom, stack, pool);
            }

            // Power of linear: ∫ (a*x + b)^n dx = (a*x + b)^(n+1) / (a * (n + 1))
            if(base_dep && !exp_dep && matchLinearIn(base, wrt, a, b, stack, pool)){
                if(isNegOne(exp))
                    return scalarDiv(scalarLn(base, stack, pool), *a, stack, pool);
                const Metadata& new_exp = scalarAdd(exp, one, stack, pool);
                return scalarDiv(
                    scalarPow(base, new_exp, stack, pool),
                    scalarMul(*a, new_exp, stack, pool),
                    stack, pool);
            }
            break;
        }

        case TypeCos: {
            // ∫ cos(a*x + b) dx = sin(a*x + b) / a
            const Metadata& arg = UnaryNode::getChild(expr);
            const Metadata* a = nullptr;
            const Metadata* b = nullptr;
            if(matchLinearIn(arg, wrt, a, b, stack, pool))
                return scalarDiv(scalarSin(arg, stack, pool), *a, stack, pool);
            break;
        }

        case TypeLn: {
            // ∫ ln(a*x + b) dx = ((a*x + b) * ln(a*x + b) - (a*x + b)) / a
            const Metadata& arg = UnaryNode::getChild(expr);
            const Metadata* a = nullptr;
            const Metadata* b = nullptr;
            if(matchLinearIn(arg, wrt, a, b, stack, pool)){
                const Metadata& antideriv = scalarSub(scalarMul(arg, expr, stack, pool), arg, stack, pool);
                return (&*a == &one) ? antideriv : scalarDiv(antideriv, *a, stack, pool);
            }
            break;
        }

        case TypeArccos: {
            // ∫ arccos(a*x + b) dx = ((a*x + b)*arccos(a*x + b) - √(1 - (a*x + b)²)) / a
            const Metadata& arg = UnaryNode::getChild(expr);
            const Metadata* a = nullptr;
            const Metadata* b = nullptr;
            if(matchLinearIn(arg, wrt, a, b, stack, pool)){
                const Metadata& antideriv = scalarSub(
                    scalarMul(arg, expr, stack, pool),
                    scalarSqrt(scalarSub(one, scalarPow(arg, two, stack, pool), stack, pool), stack, pool),
                    stack, pool);
                return (&*a == &one) ? antideriv : scalarDiv(antideriv, *a, stack, pool);
            }
            break;
        }

        case TypeArctan: {
            // ∫ arctan(a*x + b) dx = ((a*x + b)*arctan(a*x + b) - (1/2)*ln(1 + (a*x + b)²)) / a
            const Metadata& arg = UnaryNode::getChild(expr);
            const Metadata* a = nullptr;
            const Metadata* b = nullptr;
            if(matchLinearIn(arg, wrt, a, b, stack, pool)){
                const Metadata& antideriv = scalarSub(
                    scalarMul(arg, expr, stack, pool),
                    scalarMul(half, scalarLn(scalarAdd(one, scalarPow(arg, two, stack, pool), stack, pool), stack, pool), stack, pool),
                    stack, pool);
                return (&*a == &one) ? antideriv : scalarDiv(antideriv, *a, stack, pool);
            }
            break;
        }

        default:
            break;
    }

    return Binary::memoiseBinary<TypeIntegral>(expr, wrt, pool);
}

const Metadata& scalarDefiniteIntegral(
    const Metadata& expr, const Metadata& wrt, const Metadata& lower, const Metadata& upper,
    NodeStack& stack, NodePool& pool) {
    if(&lower == &upper) return Integer::getStaticMemoisedPositive(0);

    const Metadata& antideriv = scalarIntegrate(expr, wrt, stack, pool);
    if(containsUnevaluatedIntegral(antideriv, wrt))
        return antideriv;

    return scalarSub(
        scalarReplace(antideriv, wrt, upper, stack, pool),
        scalarReplace(antideriv, wrt, lower, stack, pool),
        stack, pool);
}

}  // namespace Node

}  // namespace KiCAS2
