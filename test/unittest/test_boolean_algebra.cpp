#include <catch2/catch_test_macros.hpp>

#include "ki_cas_boolean_algebra.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_symbol.h"
#include "ki_cas_printer.h"

#include <initializer_list>
#include <string>
#include <vector>

using namespace KiCAS2;
using namespace KiCAS2::Node;

namespace {

const Metadata& andAll(NodeStack& stack, NodePool& pool, std::initializer_list<const Metadata*> args) {
    stack.createFrame();
    for(const Metadata* a : args) stack.data.push_back(a);
    return logicalAnd(stack, pool);
}

const Metadata& orAll(NodeStack& stack, NodePool& pool, std::initializer_list<const Metadata*> args) {
    stack.createFrame();
    for(const Metadata* a : args) stack.data.push_back(a);
    return logicalOr(stack, pool);
}

std::string toString(const Metadata& node) {
    std::string out;
    appendStringTypeset(out, node);
    return out;
}

}  // namespace

TEST_CASE( "Boolean Algebra - NOT" ) {
    NodePool pool;

    SECTION("Invariants") {
        REQUIRE(logicalNot(TRUE, pool) == FALSE);
        REQUIRE(logicalNot(FALSE, pool) == TRUE);
    }

    SECTION("Double negation") {
        const Metadata& A = Symbol::createSymbol("A", pool);
        const Metadata& once = logicalNot(A, pool);
        const Metadata& twice = logicalNot(once, pool);
        const Metadata& thrice = logicalNot(twice, pool);

        REQUIRE(twice == A);
        REQUIRE(thrice == once);
        REQUIRE(toString(A) == "A");
        REQUIRE(toString(once) == "¬A");
        REQUIRE(toString(twice) == "A");
    }

    SECTION("De Morgan") {
        const Metadata& A = Symbol::createSymbol("A", pool);
        const Metadata& B = Symbol::createSymbol("B", pool);

        REQUIRE(logicalOr(logicalNot(A, pool), logicalNot(B, pool), pool) ==
                logicalNot(logicalAnd(A, B, pool), pool));
        REQUIRE(logicalAnd(logicalNot(A, pool), logicalNot(B, pool), pool) ==
                logicalNot(logicalOr(A, B, pool), pool));
    }
}

TEST_CASE( "Boolean Algebra - AND" ) {
    NodePool pool;
    NodeStack stack;

    const Metadata& A = Symbol::createSymbol("A", pool);
    const Metadata& B = Symbol::createSymbol("B", pool);
    const Metadata& C = Symbol::createSymbol("C", pool);
    const Metadata& D = Symbol::createSymbol("D", pool);
    const Metadata& E = Symbol::createSymbol("E", pool);

    REQUIRE(logicalAnd(A, FALSE, pool) == FALSE);
    REQUIRE(logicalAnd(A, TRUE, pool) == A);
    REQUIRE(logicalAnd(TRUE, TRUE, pool) == TRUE);
    REQUIRE(andAll(stack, pool, {}) == TRUE);
    REQUIRE(andAll(stack, pool, {&A}) == A);
    REQUIRE(andAll(stack, pool, {&A, &B, &C}) == logicalAnd(A, logicalAnd(B, C, pool), pool));
    REQUIRE(logicalAnd(A, logicalNot(A, pool), pool) == FALSE);
    REQUIRE(logicalAnd(A, A, pool) == A);
    REQUIRE(andAll(stack, pool, {&A, &B, &A}) == logicalAnd(A, B, pool));
    REQUIRE(logicalAnd(A, logicalOr(A, B, pool), pool) == A);

    // Commutativity: A ∧ B == B ∧ A
    REQUIRE(logicalAnd(A, B, pool) == logicalAnd(B, A, pool));

    // Distributivity: A ∧ (B ∨ C) == (A ∧ B) ∨ (A ∧ C)
    REQUIRE(logicalOr(logicalAnd(A, B, pool), logicalAnd(A, C, pool), pool) ==
            logicalAnd(A, logicalOr(B, C, pool), pool));

    // FOIL: A ∧ (B ∨ C) ∧ (D ∨ E)
    REQUIRE(orAll(stack, pool, {
                &andAll(stack, pool, {&A, &B, &D}),
                &andAll(stack, pool, {&A, &B, &E}),
                &andAll(stack, pool, {&A, &C, &D}),
                &andAll(stack, pool, {&A, &C, &E}),
            }) ==
            andAll(stack, pool, {
                &A,
                &logicalOr(B, C, pool),
                &logicalOr(D, E, pool),
            }));
}

TEST_CASE( "Boolean Algebra - OR" ) {
    NodePool pool;
    NodeStack stack;

    const Metadata& A = Symbol::createSymbol("A", pool);
    const Metadata& B = Symbol::createSymbol("B", pool);
    const Metadata& C = Symbol::createSymbol("C", pool);

    REQUIRE(logicalOr(A, TRUE, pool) == TRUE);
    REQUIRE(logicalOr(A, FALSE, pool) == A);
    REQUIRE(logicalOr(FALSE, FALSE, pool) == FALSE);
    REQUIRE(orAll(stack, pool, {}) == FALSE);
    REQUIRE(orAll(stack, pool, {&A}) == A);
    REQUIRE(orAll(stack, pool, {&A, &B, &C}) == logicalOr(A, logicalOr(B, C, pool), pool));
    REQUIRE(logicalOr(A, logicalNot(A, pool), pool) == TRUE);
    REQUIRE(logicalOr(A, A, pool) == A);
    REQUIRE(orAll(stack, pool, {&A, &B, &A}) == logicalOr(A, B, pool));
    REQUIRE(logicalOr(A, logicalAnd(A, B, pool), pool) == A);

    // Absorb subset: (A ∧ B) ∨ (A ∧ B ∧ C) == A ∧ B
    REQUIRE(logicalAnd(A, B, pool) ==
            logicalOr(logicalAnd(A, B, pool), andAll(stack, pool, {&A, &B, &C}), pool));

    // OR(AND) complement: A ∨ (B ∧ ¬A) == A ∨ B
    REQUIRE(logicalOr(A, B, pool) ==
            logicalOr(A, logicalAnd(B, logicalNot(A, pool), pool), pool));

    // A ∨ (¬A ∧ B ∧ C) == A ∨ (B ∧ C)
    REQUIRE(logicalOr(A, logicalAnd(B, C, pool), pool) ==
            logicalOr(A, andAll(stack, pool, {&logicalNot(A, pool), &B, &C}), pool));

    // OR(AND, AND) complement: (A ∧ B) ∨ (A ∧ ¬B) == A
    REQUIRE(A == logicalOr(logicalAnd(A, B, pool), logicalAnd(A, logicalNot(B, pool), pool), pool));

    // (A ∧ B ∧ C) ∨ (A ∧ ¬B ∧ C) == A ∧ C
    REQUIRE(logicalAnd(A, C, pool) ==
            logicalOr(andAll(stack, pool, {&A, &B, &C}),
                      andAll(stack, pool, {&A, &logicalNot(B, pool), &C}), pool));
}

TEST_CASE( "Boolean Algebra - Quadrants, Truth Tables, and Consensus" ) {
    NodePool pool;
    NodeStack stack;

    const Metadata& A = Symbol::createSymbol("A", pool);
    const Metadata& B = Symbol::createSymbol("B", pool);
    const Metadata& C = Symbol::createSymbol("C", pool);
    const Metadata& nA = logicalNot(A, pool);
    const Metadata& nB = logicalNot(B, pool);
    const Metadata& nC = logicalNot(C, pool);

    SECTION("Complementary quadrants") {
        REQUIRE(TRUE == orAll(stack, pool, {
            &logicalAnd(A, B, pool),
            &logicalAnd(A, nB, pool),
            &logicalAnd(nA, B, pool),
            &logicalAnd(nA, nB, pool),
        }));

        REQUIRE(logicalNot(logicalAnd(A, B, pool), pool) == orAll(stack, pool, {
            &logicalAnd(nA, B, pool),
            &logicalAnd(nA, nB, pool),
            &logicalAnd(A, nB, pool),
        }));

        REQUIRE(logicalNot(logicalAnd(nA, B, pool), pool) == orAll(stack, pool, {
            &logicalAnd(A, B, pool),
            &logicalAnd(nA, nB, pool),
            &logicalAnd(A, nB, pool),
        }));

        REQUIRE(logicalNot(logicalAnd(nA, nB, pool), pool) == orAll(stack, pool, {
            &logicalAnd(A, B, pool),
            &logicalAnd(nA, B, pool),
            &logicalAnd(A, nB, pool),
        }));

        REQUIRE(logicalOr(nA, B, pool) == orAll(stack, pool, {
            &logicalAnd(A, B, pool),
            &logicalAnd(nA, B, pool),
            &logicalAnd(nA, nB, pool),
        }));
    }

    SECTION("Complements to symbol and 3-variable truth table") {
        REQUIRE(C == orAll(stack, pool, {
            &andAll(stack, pool, {&A, &B, &C}),
            &andAll(stack, pool, {&A, &nB, &C}),
            &andAll(stack, pool, {&nA, &B, &C}),
            &andAll(stack, pool, {&nA, &nB, &C}),
        }));

        REQUIRE(TRUE == orAll(stack, pool, {
            &andAll(stack, pool, {&A, &B, &C}),
            &andAll(stack, pool, {&nA, &B, &C}),
            &andAll(stack, pool, {&A, &nB, &C}),
            &andAll(stack, pool, {&A, &B, &nC}),
            &andAll(stack, pool, {&nA, &nB, &C}),
            &andAll(stack, pool, {&nA, &B, &nC}),
            &andAll(stack, pool, {&A, &nB, &nC}),
            &andAll(stack, pool, {&nA, &nB, &nC}),
        }));
    }

    SECTION("Consensus theorem (strict ROBDD canonicity)") {
        // (A ∧ B) ∨ (¬A ∧ C) ∨ (B ∧ C) == (A ∧ B) ∨ (¬A ∧ C)
        const Metadata& ab = logicalAnd(A, B, pool);
        const Metadata& n_ac = logicalAnd(nA, C, pool);
        const Metadata& bc = logicalAnd(B, C, pool);
        REQUIRE(orAll(stack, pool, {&ab, &n_ac, &bc}) == logicalOr(ab, n_ac, pool));
    }

    SECTION("XOR, Implication, and Restrict") {
        const Metadata& x = logicalXor(A, B, pool);
        REQUIRE(x == logicalOr(logicalAnd(A, nB, pool), logicalAnd(nA, B, pool), pool));
        REQUIRE(logicalXor(A, A, pool) == FALSE);
        REQUIRE(logicalXor(x, B, pool) == A);
        REQUIRE(logicalImplies(A, B, pool) == logicalOr(nA, B, pool));

        const Metadata& expr = logicalOr(logicalAnd(A, B, pool), C, pool);
        REQUIRE(logicalRestrict(expr, A, true, pool) == logicalOr(B, C, pool));
        REQUIRE(logicalRestrict(expr, A, false, pool) == C);
        REQUIRE(logicalRestrict(expr, C, true, pool) == TRUE);
    }

    SECTION("No exponential blowup on AND of OR clauses") {
        std::vector<const Metadata*> clauses;
        for(int i = 0; i < 10; ++i){
            const Metadata& p = Symbol::createSymbol("p" + std::to_string(i), pool);
            const Metadata& q = Symbol::createSymbol("q" + std::to_string(i), pool);
            clauses.push_back(&logicalOr(p, q, pool));
        }

        const Metadata* fwd = &TRUE;
        for(const Metadata* cl : clauses) fwd = &logicalAnd(*fwd, *cl, pool);

        const Metadata* rev = &TRUE;
        for(size_t i = clauses.size(); i-- > 0;) rev = &logicalAnd(*rev, *clauses[i], pool);

        // 2^10 = 1024 DNF clauses, yet canonical ROBDD matches in microseconds
        REQUIRE(*fwd == *rev);
        REQUIRE(logicalAnd(*fwd, logicalNot(*rev, pool), pool) == FALSE);
    }
}

TEST_CASE( "Boolean Algebra - Printing" ) {
    NodePool pool;
    const Metadata& A = Symbol::createSymbol("A", pool);
    const Metadata& B = Symbol::createSymbol("B", pool);
    const Metadata& C = Symbol::createSymbol("C", pool);

    REQUIRE(toString(logicalNot(A, pool)) == "¬A");
    REQUIRE(toString(logicalAnd(A, B, pool)) == "A∧B");
    REQUIRE(toString(logicalOr(A, B, pool)) == "A ∨ B");
    REQUIRE(toString(logicalOr(logicalNot(A, pool), B, pool)) == "¬A ∨ B");
    REQUIRE(toString(logicalNot(logicalAnd(A, B, pool), pool)) == "¬A ∨ ¬B");
    REQUIRE(toString(logicalAnd(A, logicalOr(B, C, pool), pool)) == "A∧B ∨ A∧C");
}
