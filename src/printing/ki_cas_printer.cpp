#include "ki_cas_printer.h"

#include "ki_cas_big_num_wrapper.h"
#include "ki_cas_native_float.h"
#include "ki_cas_native_integer.h"
#include "ki_cas_native_rational.h"
#include "ki_cas_node_binary_decision_diagram.h"
#include "ki_cas_node_binary.h"
#include "ki_cas_node_floats.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_matrix.h"
#include "ki_cas_node_nary.h"
#include "ki_cas_node_rationals.h"
#include "ki_cas_node_symbol.h"
#include "ki_cas_node_unary.h"

#include <algorithm>
#include <array>
#include <vector>

// EVENTUALLY: this implementation is messy; clean it up

namespace KiCAS2 {

using namespace Node;

enum Precedence {
    PrecNone,

    PrecAdd=PrecNone,
    PrecMul=PrecAdd+1,
    PrecPow=PrecMul+1,

    PrecOr=PrecNone,
    PrecAnd=PrecOr+1,
    PrecNot=PrecAnd+1,
};

struct TypesetContext {
    bool use_frac = true;
    Precedence prec = PrecNone;
};

template<bool is_term=false>
static void appendTypeset(std::string& out, const Metadata& node, TypesetContext ctx);
static void appendPostfixBase(std::string& out, const Metadata& base, TypesetContext ctx);

template<bool is_term>
static void bigIntAppend(std::string& out, const Metadata& node) {
    const BigIntegerNode& n = BigIntegerNode::downcast(node);
    if constexpr (is_term) write_big_int_term(out, &n.payload);
    else write_big_int(out, &n.payload);
}

template<bool is_term>
static void negIntAppend(std::string& out, const Metadata& node) {
    if constexpr (is_term){
        ASSERT(out[out.size()-2] == '+');
        ASSERT(out[out.size()-1] == ' ');

        out[out.size() - 2] = '-';
    }else{
        out += '-';
    }

    const auto payload = NativeIntegerNode::downcast(node).payload;
    ASSERT(payload != 0);
    write_native_int(out, payload);
}

template<bool is_term>
static void floatAppend(std::string& out, const Metadata& node) {
    const FloatNode& n = FloatNode::downcast(node);
    if constexpr (is_term) write_float_term(out, n.payload);
    else write_float(out, n.payload);
}

template<bool is_term>
static void bigratAppendTypeset(std::string& out, const Metadata& node) {
    const BigRationalNode& n = BigRationalNode::downcast(node);
    if constexpr (is_term) write_big_rational_term<true>(out, &n.payload);
    else write_big_rational<true>(out, &n.payload);
}

template<bool is_term, bool is_negative>
static void natratAppendTypeset(std::string& out, const Metadata& node) {
    const NativeRationalNode& n = NativeRationalNode::downcast(node);
    if constexpr (is_negative){
        if constexpr (is_term){
            ASSERT(out[out.size()-2] == '+');
            ASSERT(out[out.size()-1] == ' ');
            out[out.size()-2] = '-';
        }else out += '-';
    }
    write_native_rational<true>(out, n.payload);
}

template<bool is_term>
static void multiplicationAppendTypeset(std::string& out, const Metadata& node, TypesetContext ctx) {
    ASSERT(!is_term || out[out.size()-2] == '+');
    ASSERT(!is_term || out[out.size()-1] == ' ');

    const bool wrap = ctx.prec > PrecMul;
    ctx.prec = PrecMul;
    if(wrap) out += '(';

    const NaryNode& n = NaryNode::downcast(node);
    const Metadata& front = n.front();

    // Do not handle 1 coefficient because it should not be constructed
    ASSERT(front != Integer::getStaticMemoisedPositive(1));

    if(front == Integer::getStaticMemoisedNegative(1)){
        if constexpr (is_term) out[out.size()-2] = '-';
        else out += '-';

        for(const auto kid : n.kidsFrom2nd())
            appendTypeset(out, *kid, ctx);
    }else{
        appendTypeset<is_term>(out, n.front(), ctx);
        for(const auto kid : n.kidsFrom2nd()){
            // out += "*";  // EVENTUALLY: how to specify mul format?
            appendTypeset(out, *kid, ctx);
        }
    }

    if(wrap) out += ')';
}

template<bool exp_is_positive>
static void powerAppendTypesetRational(std::string& out, const BinaryNode& n, TypesetContext ctx){
    ASSERT(ctx.prec <= PrecPow);  // No need to wrap since top precedence

    const NativeRational exp = NativeRationalNode::downcast(*n.rhs).payload;

    if(exp.num == 1){
        ctx.prec = PrecNone;
        if constexpr (exp_is_positive){
            if(exp.den == 2){
                out += "⁜sqrt⏴";
                appendTypeset(out, *n.lhs, ctx);
                out += "⏵";
            }else{
                out += "⁜nrt⏴";
                write_native_int(out, exp.den);
                out += "⏵⏴";
                appendTypeset(out, *n.lhs, ctx);
                out += "⏵";
            }
        }else{
            if(exp.den == 2){
                out += "⁜frac⏴1⏵⏴⁜sqrt⏴";
                appendTypeset(out, *n.lhs, ctx);
                out += "⏵⏵";
            }else{
                out += "⁜frac⏴1⏵⏴⁜nrt⏴";
                write_native_int(out, exp.den);
                out += "⏵⏴";
                appendTypeset(out, *n.lhs, ctx);
                out += "⏵⏵";
            }
        }
    }else{
        appendPostfixBase(out, *n.lhs, ctx);
        if constexpr (exp_is_positive) out += "⁜^⏴";
        else out += "⁜^⏴-";
        ctx.prec = PrecNone;
        write_native_rational<true>(out, exp);
        out += "⏵";
    }
}

static void fracAppendTypeset(std::string& out, const Metadata& node, TypesetContext ctx) {
    const BinaryNode& n = BinaryNode::downcast(node);
    out += "⁜frac⏴";
    ctx.prec = PrecNone;
    appendTypeset(out, *n.lhs, ctx);
    out += "⏵⏴";
    appendTypeset(out, *n.rhs, ctx);
    out += "⏵";
}

static bool needsPostfixBaseParens(const Metadata& base) noexcept {
    switch(base.type){
        case TypeScalarAdd:
        case TypeScalarMul:
        case TypeMatrixAdd:
        case TypeMatrixMul:
        case TypeMatrixScalarMul:
        case TypeScalarPower:
        case TypeMatrixPower:
        case TypeScalarFrac:
        case TypeRatNativePos:
        case TypeRatNativeNeg:
        case TypeRatBig:
        case TypeIntNativeNeg:
        case TypeFactorial:
        case TypeMod:
        case TypeDeriv:
        case TypeIntegral:
        case TypeMatrixTranspose:
        case TypeMatrixPsuedoInverse:
        case TypeBinaryDecisionDiagram:
        case TypePredEqZero:
        case TypePredLeZero:
            return true;
        case TypeIntBig:
            return mpz_sgn(&BigIntegerNode::downcast(base).payload) < 0;
        case TypeFloat:
            return FloatNode::downcast(base).payload < 0.0;
        default:
            return false;
    }
}

static void appendPostfixBase(std::string& out, const Metadata& base, TypesetContext ctx) {
    if(needsPostfixBaseParens(base)){
        out += '(';
        ctx.prec = PrecNone;
        appendTypeset(out, base, ctx);
        out += ')';
    }else{
        ctx.prec = PrecPow;
        appendTypeset(out, base, ctx);
    }
}

static void funcAppendTypeset(std::string& out, std::string_view name, const Metadata& node, TypesetContext ctx) {
    out += name;
    out += '(';
    ctx.prec = PrecNone;
    appendTypeset(out, UnaryNode::getChild(node), ctx);
    out += ')';
}

static void scalarFuncAppendTypeset(std::string& out, const Metadata& node, TypesetContext ctx) {
    const NaryNode& n = NaryNode::downcast(node);
    ctx.prec = PrecNone;
    appendTypeset(out, n.front(), ctx);
    out += '(';
    bool first = true;
    for(const Metadata* arg : n.kidsFrom2nd()){
        if(!first) out += ", ";
        first = false;
        appendTypeset(out, *arg, ctx);
    }
    out += ')';
}

static void derivAppendTypeset(std::string& out, const Metadata& node, TypesetContext ctx) {
    const BinaryNode& n = BinaryNode::downcast(node);
    const bool wrap = ctx.prec > PrecMul;
    if(wrap) out += '(';
    ctx.prec = PrecNone;
    out += "∂(";
    appendTypeset(out, *n.lhs, ctx);
    out += ")/∂";
    if(n.rhs->type == TypeDerivWrt){
        out += '(';
        const NaryNode& w = NaryNode::downcast(*n.rhs);
        bool first = true;
        for(const Metadata* v : w.kids()){
            if(!first) out += ", ";
            first = false;
            appendTypeset(out, *v, ctx);
        }
        out += ')';
    }else{
        appendTypeset(out, *n.rhs, ctx);
    }
    if(wrap) out += ')';
}

static void integralAppendTypeset(std::string& out, const Metadata& node, TypesetContext ctx) {
    const BinaryNode& n = BinaryNode::downcast(node);
    const bool wrap = ctx.prec > PrecAdd;
    if(wrap) out += '(';
    ctx.prec = PrecNone;
    out += "∫(";
    appendTypeset(out, *n.lhs, ctx);
    out += ")ⅆ";
    appendTypeset(out, *n.rhs, ctx);
    if(wrap) out += ')';
}

static void factorialAppendTypeset(std::string& out, const Metadata& node, TypesetContext ctx) {
    appendPostfixBase(out, UnaryNode::getChild(node), ctx);
    out += '!';
}

static void binomialAppendTypeset(std::string& out, const Metadata& node, TypesetContext ctx) {
    const BinaryNode& n = BinaryNode::downcast(node);
    ctx.prec = PrecNone;
    out += '(';
    appendTypeset(out, *n.lhs, ctx);
    out += '|';
    appendTypeset(out, *n.rhs, ctx);
    out += ')';
}

static void bracketAppendTypeset(
    std::string& out, std::string_view open, std::string_view close, const Metadata& node, TypesetContext ctx) {
    out += open;
    ctx.prec = PrecNone;
    appendTypeset(out, UnaryNode::getChild(node), ctx);
    out += close;
}

static void predAppendTypeset(
    std::string& out, std::string_view op, const Metadata& node, TypesetContext ctx) {
    const bool wrap = ctx.prec > PrecNone;
    if(wrap) out += '(';
    ctx.prec = PrecNone;
    appendTypeset(out, UnaryNode::getChild(node), ctx);
    out += op;
    if(wrap) out += ')';
}

static void modAppendTypeset(std::string& out, const Metadata& node, TypesetContext ctx) {
    const BinaryNode& n = BinaryNode::downcast(node);
    const bool wrap = ctx.prec > PrecAdd;
    if(wrap) out += '(';
    ctx.prec = PrecMul;
    appendTypeset(out, *n.lhs, ctx);
    out += '%';
    ctx.prec = PrecPow;
    appendTypeset(out, *n.rhs, ctx);
    if(wrap) out += ')';
}

static void matrixAppendTypeset(std::string& out, const Metadata& node, TypesetContext ctx) {
    const MatrixNode& m = MatrixNode::downcast(node);
    ctx.prec = PrecNone;
    out += '[';
    for(uint32_t r = 0; r < m.rows; ++r){
        if(r > 0) out += "; ";
        for(uint32_t c = 0; c < m.cols; ++c){
            if(c > 0) out += ", ";
            appendTypeset(out, m.at(r, c), ctx);
        }
    }
    out += ']';
}

template<bool is_term>
static void matrixScalarMulAppendTypeset(std::string& out, const Metadata& node, TypesetContext ctx) {
    ASSERT(!is_term || out[out.size()-2] == '+');
    ASSERT(!is_term || out[out.size()-1] == ' ');

    const BinaryNode& n = BinaryNode::downcast(node);
    const bool wrap = ctx.prec > PrecMul;
    ASSERT(!is_term || !wrap);
    ctx.prec = PrecMul;
    if(wrap) out += '(';

    if(*n.lhs == Integer::getStaticMemoisedNegative(1)){
        if constexpr (is_term) out[out.size()-2] = '-';
        else out += '-';
        appendTypeset(out, *n.rhs, ctx);
    }else{
        appendTypeset<is_term>(out, *n.lhs, ctx);
        out += '*';
        appendTypeset(out, *n.rhs, ctx);
    }

    if(wrap) out += ')';
}

static void matrixTransposeAppendTypeset(std::string& out, const Metadata& node, TypesetContext ctx) {
    const Metadata& child = UnaryNode::getChild(node);
    if(child.type == TypeMatrixPower){
        out += '(';
        ctx.prec = PrecNone;
        appendTypeset(out, child, ctx);
        out += ')';
    }else{
        ctx.prec = PrecPow;
        appendTypeset(out, child, ctx);
    }
    out += "ᵀ";
}

static void matrixPseudoInvAppendTypeset(std::string& out, const Metadata& node, TypesetContext ctx) {
    const Metadata& child = UnaryNode::getChild(node);
    if(child.type == TypeMatrixPower){
        out += '(';
        ctx.prec = PrecNone;
        appendTypeset(out, child, ctx);
        out += ')';
    }else{
        ctx.prec = PrecPow;
        appendTypeset(out, child, ctx);
    }
    out += "⁺";
}

static void powerAppendTypeset(std::string& out, const Metadata& node, TypesetContext ctx) {
    ASSERT(ctx.prec <= PrecPow);  // No need to wrap since top precedence

    const BinaryNode& n = BinaryNode::downcast(node);

    if(n.rhs->type == TypeRatNativePos){
        powerAppendTypesetRational<true>(out, n, ctx);
    }else if(n.rhs->type == TypeRatNativeNeg){
        powerAppendTypesetRational<false>(out, n, ctx);
    }else{
        appendPostfixBase(out, *n.lhs, ctx);
        out += "⁜^⏴";
        ctx.prec = PrecNone;
        appendTypeset(out, *n.rhs, ctx);
        out += "⏵";
    }
}

template<std::size_t num_chars>
struct FixedString {
    char str[num_chars];
    constexpr FixedString(const char (&in)[num_chars]){
        std::copy_n(in, num_chars, str);
    }

    constexpr operator std::string_view() const noexcept {
        return std::string_view(str, num_chars-1);
    }
};

template<Precedence prec, FixedString separator, bool is_term>
static void naryAppendTypeset(std::string& out, const Metadata& node, TypesetContext ctx) {
    const bool wrap = ctx.prec > prec;
    ctx.prec = prec;
    if(wrap) out += '(';

    const NaryNode& n = NaryNode::downcast(node);
    appendTypeset(out, n.front(), ctx);
    for(const auto kid : n.kidsFrom2nd()){
        out += separator;
        appendTypeset<is_term>(out, *kid, ctx);
    }

    if(wrap) out += ')';
}

static void notAppendTypeset(std::string& out, const Metadata& node, TypesetContext ctx) {
    ASSERT(ctx.prec <= PrecNot);  // No need to wrap since top precedence
    out += "¬";
    ctx.prec = PrecNot;
    appendTypeset(out, UnaryNode::getChild(node), ctx);
}

struct BddLiteral {
    const Metadata* var;
    bool positive;

    bool operator==(const BddLiteral& o) const noexcept = default;
};

struct BddCube {
    static constexpr size_t kInline = 6;
    std::array<BddLiteral, kInline> inl;
    std::vector<BddLiteral> ext;
    size_t len = 0;

    BddCube() = default;
    BddCube(const BddCube& o) : ext(o.ext), len(o.len) {
        if(o.ext.empty()){
            for(size_t i = 0; i < o.len; ++i) inl[i] = o.inl[i];
        }
    }
    BddCube& operator=(const BddCube& o) {
        if(this != &o){
            ext = o.ext;
            len = o.len;
            if(o.ext.empty()){
                for(size_t i = 0; i < o.len; ++i) inl[i] = o.inl[i];
            }
        }
        return *this;
    }
    BddCube(BddCube&&) noexcept = default;
    BddCube& operator=(BddCube&&) noexcept = default;

    size_t size() const noexcept { return len; }
    BddLiteral* data() noexcept { return ext.empty() ? inl.data() : ext.data(); }
    const BddLiteral* data() const noexcept { return ext.empty() ? inl.data() : ext.data(); }
    BddLiteral* begin() noexcept { return data(); }
    BddLiteral* end() noexcept { return data() + len; }
    const BddLiteral* begin() const noexcept { return data(); }
    const BddLiteral* end() const noexcept { return data() + len; }
    const BddLiteral& operator[](size_t i) const noexcept { return data()[i]; }

    void push_back(BddLiteral lit) {
        if(ext.empty() && len < kInline){
            inl[len++] = lit;
        }else{
            if(ext.empty()){
                ext.reserve(kInline * 2);
                ext.assign(inl.data(), inl.data() + len);
            }
            ext.push_back(lit);
            ++len;
        }
    }

    void pop_back() noexcept {
        --len;
        if(!ext.empty()) ext.pop_back();
    }

    void eraseAt(size_t idx) noexcept {
        BddLiteral* p = data();
        for(size_t k = idx + 1; k < len; ++k) p[k - 1] = p[k];
        pop_back();
    }
};

struct BddCubeList {
    static constexpr size_t kInlineCubes = 8;
    std::array<BddCube, kInlineCubes> inl;
    std::vector<BddCube> ext;
    size_t len = 0;

    size_t size() const noexcept { return len; }
    BddCube* data() noexcept { return ext.empty() ? inl.data() : ext.data(); }
    const BddCube* data() const noexcept { return ext.empty() ? inl.data() : ext.data(); }
    BddCube& operator[](size_t i) noexcept { return data()[i]; }
    const BddCube& operator[](size_t i) const noexcept { return data()[i]; }

    void push_back(const BddCube& c) {
        if(ext.empty() && len < kInlineCubes){
            inl[len++] = c;
        }else{
            if(ext.empty()){
                ext.reserve(kInlineCubes * 2);
                ext.assign(inl.data(), inl.data() + len);
            }
            ext.push_back(c);
            ++len;
        }
    }

    void eraseAt(size_t idx) {
        BddCube* p = data();
        for(size_t k = idx + 1; k < len; ++k) p[k - 1] = std::move(p[k]);
        --len;
        if(!ext.empty()) ext.pop_back();
    }
};

static void collectBddCubes(const Metadata& n, BddCube& cur, BddCubeList& cubes) {
    if(&n == &TRUE){
        cubes.push_back(cur);
        return;
    }
    if(&n == &FALSE) return;
    if(n.type != TypeBinaryDecisionDiagram){
        cur.push_back({&n, true});
        cubes.push_back(cur);
        cur.pop_back();
        return;
    }

    const BinaryDecisionDiagramNode& b = BinaryDecisionDiagramNode::downcast(n);
    if(b.hi == &TRUE){
        // v ∨ (¬v ∧ lo) ⇒ v ∨ lo
        cur.push_back({b.var, true});
        cubes.push_back(cur);
        cur.pop_back();
        collectBddCubes(*b.lo, cur, cubes);
    }else if(b.lo == &TRUE){
        // ¬v ∨ (v ∧ hi) ⇒ ¬v ∨ hi
        cur.push_back({b.var, false});
        cubes.push_back(cur);
        cur.pop_back();
        collectBddCubes(*b.hi, cur, cubes);
    }else{
        if(b.hi != &FALSE){
            cur.push_back({b.var, true});
            collectBddCubes(*b.hi, cur, cubes);
            cur.pop_back();
        }
        if(b.lo != &FALSE){
            cur.push_back({b.var, false});
            collectBddCubes(*b.lo, cur, cubes);
            cur.pop_back();
        }
    }
}

static bool cubeSubsumes(const BddCube& small, const BddCube& large) noexcept {
    if(small.size() > large.size()) return false;
    for(const BddLiteral& lit : small){
        if(std::find(large.begin(), large.end(), lit) == large.end()) return false;
    }
    return true;
}

static void simplifyBddCubes(BddCubeList& cubes) {
    bool changed = true;
    while(changed){
        changed = false;

        // One-literal complement absorption: (A ∧ B) ∨ (¬A ∧ B ∧ C) ⇒ (A ∧ B) ∨ (B ∧ C)
        for(size_t i = 0; i < cubes.size(); ++i){
            for(size_t j = 0; j < cubes.size(); ++j){
                if(i == j || cubes[i].size() > cubes[j].size()) continue;
                size_t comp_idx = cubes[j].size();
                bool ok = true;
                for(const BddLiteral& lit : cubes[i]){
                    if(std::find(cubes[j].begin(), cubes[j].end(), lit) != cubes[j].end()) continue;
                    const BddLiteral neg{lit.var, !lit.positive};
                    const auto it = std::find(cubes[j].begin(), cubes[j].end(), neg);
                    if(it != cubes[j].end() && comp_idx == cubes[j].size()){
                        comp_idx = static_cast<size_t>(it - cubes[j].begin());
                    }else{
                        ok = false;
                        break;
                    }
                }
                if(ok && comp_idx < cubes[j].size()){
                    cubes[j].eraseAt(comp_idx);
                    changed = true;
                }
            }
        }

        // Subsumption: A ∨ (A ∧ B) ⇒ A
        for(size_t i = 0; i < cubes.size(); ++i){
            for(size_t j = cubes.size(); j-- > 0;){
                if(i != j && cubeSubsumes(cubes[i], cubes[j])){
                    cubes.eraseAt(j);
                    if(j < i) --i;
                    changed = true;
                }
            }
        }
    }
}

static void bddAppendTypeset(std::string& out, const Metadata& node, TypesetContext ctx) {
    const BinaryDecisionDiagramNode& b = BinaryDecisionDiagramNode::downcast(node);
    if(b.hi == &FALSE && b.lo == &TRUE){
        out += "¬";
        ctx.prec = PrecNot;
        appendTypeset(out, *b.var, ctx);
        return;
    }

    BddCube cur;
    BddCubeList cubes;
    collectBddCubes(node, cur, cubes);
    simplifyBddCubes(cubes);

    const bool is_or = cubes.size() > 1;
    const bool wrap_or = is_or && ctx.prec > PrecOr;
    if(wrap_or) out += '(';

    const Precedence cube_parent_prec = is_or ? PrecOr : ctx.prec;
    for(size_t c = 0; c < cubes.size(); ++c){
        if(c > 0) out += " ∨ ";
        const BddCube& cube = cubes[c];
        const bool is_and = cube.size() > 1;
        const bool wrap_and = is_and && cube_parent_prec > PrecAnd;
        if(wrap_and) out += '(';
        for(size_t k = 0; k < cube.size(); ++k){
            if(k > 0) out += "∧";
            TypesetContext lit_ctx = ctx;
            if(!cube[k].positive){
                out += "¬";
                lit_ctx.prec = PrecNot;
            }else{
                lit_ctx.prec = is_and ? PrecAnd : cube_parent_prec;
            }
            appendTypeset(out, *cube[k].var, lit_ctx);
        }
        if(wrap_and) out += ')';
    }

    if(wrap_or) out += ')';
}

template<bool is_term>
static void appendTypeset(std::string& out, const Metadata& node, TypesetContext ctx) {
    switch(node.type){
        case TypeFloat: floatAppend<is_term>(out, node); break;
        case TypeBinaryDecisionDiagram: bddAppendTypeset(out, node, ctx); break;
        case TypeZero: out += '0'; break;
        case TypeIntNativePos: write_native_int(out, NativeIntegerNode::downcast(node).payload); break;
        case TypeIntNativeNeg: negIntAppend<is_term>(out, node); break;
        case TypeIntBig: bigIntAppend<is_term>(out, node); break;
        case TypeLiteralE: out += "e"; break;
        case TypeLiteralFalse: out += "False"; break;
        case TypeLiteralTrue: out += "True"; break;
        case TypeLiteralPi: out += "π"; break;
        case TypeLiteralMatrixZero: out += "𝟘"; break;
        case TypeLiteralMatrixIdentity: out += "𝕀"; break;
        case TypeMatrix: matrixAppendTypeset(out, node, ctx); break;
        case TypeMatrixAdd: naryAppendTypeset<PrecAdd, " + ", true>(out, node, ctx); break;
        case TypeMatrixMul: naryAppendTypeset<PrecMul, "*", false>(out, node, ctx); break;
        case TypeMatrixPower: powerAppendTypeset(out, node, ctx); break;
        case TypeMatrixScalarMul: matrixScalarMulAppendTypeset<is_term>(out, node, ctx); break;
        case TypeMatrixTranspose: matrixTransposeAppendTypeset(out, node, ctx); break;
        case TypeMatrixPsuedoInverse: matrixPseudoInvAppendTypeset(out, node, ctx); break;
        case TypeMatrixDet: bracketAppendTypeset(out, "|", "|", node, ctx); break;
        case TypeMatrixTrace: funcAppendTypeset(out, "tr", node, ctx); break;
        case TypeRatBig: bigratAppendTypeset<is_term>(out, node); break;
        case TypeScalarAdd: naryAppendTypeset<PrecAdd, " + ", true>(out, node, ctx); break;
        case TypeScalarMul: multiplicationAppendTypeset<is_term>(out, node, ctx); break;
        case TypeScalarPower: powerAppendTypeset(out, node, ctx); break;
        case TypeScalarFrac: fracAppendTypeset(out, node, ctx); break;
        case TypeCos: funcAppendTypeset(out, "cos", node, ctx); break;
        case TypeArccos: funcAppendTypeset(out, "arccos", node, ctx); break;
        case TypeArctan: funcAppendTypeset(out, "arctan", node, ctx); break;
        case TypeLn: funcAppendTypeset(out, "ln", node, ctx); break;
        case TypeSgn: funcAppendTypeset(out, "sgn", node, ctx); break;
        case TypeFactorial: factorialAppendTypeset(out, node, ctx); break;
        case TypeCeil: bracketAppendTypeset(out, "⌈", "⌉", node, ctx); break;
        case TypeFloor: bracketAppendTypeset(out, "⌊", "⌋", node, ctx); break;
        case TypePredEqZero: predAppendTypeset(out, " = 0", node, ctx); break;
        case TypePredLeZero: predAppendTypeset(out, " ≤ 0", node, ctx); break;
        case TypeBinomial: binomialAppendTypeset(out, node, ctx); break;
        case TypeMod: modAppendTypeset(out, node, ctx); break;
        case TypeScalarFunc: scalarFuncAppendTypeset(out, node, ctx); break;
        case TypeDeriv: derivAppendTypeset(out, node, ctx); break;
        case TypeIntegral: integralAppendTypeset(out, node, ctx); break;
        case TypeSymbol: out += SymbolNode::downcast(node).str; break;
        case TypeRatNativeNeg: natratAppendTypeset<is_term, true>(out, node); break;
        case TypeRatNativePos: natratAppendTypeset<false, false>(out, node); break;

        DEBUG_ONLY( default: out += "Unsupported type " + std::to_string(node.type); )
    }
}

void appendStringTypeset(std::string& out, const Metadata& node) {
    return appendTypeset<false>(out, node, TypesetContext());
}

// namespace Node

}  // namespace KiCAS2
