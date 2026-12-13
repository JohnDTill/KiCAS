#include "ki_cas_printer.h"

#include "ki_cas_big_num_wrapper.h"
#include "ki_cas_native_float.h"
#include "ki_cas_native_integer.h"
#include "ki_cas_native_rational.h"
#include "ki_cas_node_binary.h"
#include "ki_cas_node_floats.h"
#include "ki_cas_node_integers.h"
#include "ki_cas_node_nary.h"
#include "ki_cas_node_rationals.h"
#include "ki_cas_node_symbol.h"
#include "ki_cas_node_unary.h"

#include <algorithm>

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
        ctx.prec = PrecPow;
        appendTypeset(out, *n.lhs, ctx);
        if constexpr (exp_is_positive) out += "⁜^⏴";
        else out += "⁜^⏴-";
        ctx.prec = PrecNone;
        write_native_rational<true>(out, exp);
        out += "⏵";
    }
}

static void powerAppendTypeset(std::string& out, const Metadata& node, TypesetContext ctx) {
    ASSERT(ctx.prec <= PrecPow);  // No need to wrap since top precedence

    const BinaryNode& n = BinaryNode::downcast(node);

    if(n.rhs->type == TypeRatNativePos){
        powerAppendTypesetRational<true>(out, n, ctx);
    }else if(n.rhs->type == TypeRatNativeNeg){
        powerAppendTypesetRational<false>(out, n, ctx);
    }else{
        ctx.prec = PrecPow;
        appendTypeset(out, *n.lhs, ctx);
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

template<bool is_term>
static void appendTypeset(std::string& out, const Metadata& node, TypesetContext ctx) {
    switch(node.type){
        case TypeFloat: floatAppend<is_term>(out, node); break;
        case TypeZero: out += '0'; break;
        case TypeIntNativePos: write_native_int(out, NativeIntegerNode::downcast(node).payload); break;
        case TypeIntNativeNeg: negIntAppend<is_term>(out, node); break;
        case TypeIntBig: bigIntAppend<is_term>(out, node); break;
        case TypeLiteralE: out += "e"; break;
        case TypeLiteralFalse: out += "False"; break;
        case TypeLiteralTrue: out += "True"; break;
        case TypeLiteralPi: out += "π"; break;
        case TypeLogicalAnd: naryAppendTypeset<PrecAnd, "∧", false>(out, node, ctx); break;
        case TypeLogicalNot: notAppendTypeset(out, node, ctx); break;
        case TypeLogicalOr: naryAppendTypeset<PrecOr, " ∨ ", false>(out, node, ctx); break;
        case TypeRatBig: bigratAppendTypeset<is_term>(out, node); break;
        case TypeScalarAdd: naryAppendTypeset<PrecAdd, " + ", true>(out, node, ctx); break;
        case TypeScalarMul: multiplicationAppendTypeset<is_term>(out, node, ctx); break;
        case TypeScalarPower: powerAppendTypeset(out, node, ctx); break;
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
