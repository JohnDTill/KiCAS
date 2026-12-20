#include <catch2/catch_test_macros.hpp>
#include <catch2/benchmark/catch_benchmark.hpp>

#include "ki_cas_boolean_algebra.h"
#include "ki_cas_node_pool.h"
#include "ki_cas_node_symbol.h"
#include "ki_cas_printer.h"

#include <string>
#include <vector>

using namespace KiCAS2;
using namespace KiCAS2::Node;

TEST_CASE("Boolean Algebra") {
    SECTION("(x ∨ ¬x) ∧ y ⇒ y") {
        BENCHMARK_ADVANCED("(x ∨ ¬x) ∧ y (binary, warm)")(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            const Metadata& x = Symbol::createSymbol("x", pool);
            const Metadata& y = Symbol::createSymbol("y", pool);

            meter.measure([&]() {
                const Metadata& res = logicalAnd(logicalOr(x, logicalNot(x, pool), pool), y, pool);
                return &res;
            });
        };

        BENCHMARK_ADVANCED("(x ∨ ¬x) ∧ y (NodeStack::Frame, warm)")(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            NodeStack stack;
            const Metadata& x = Symbol::createSymbol("x", pool);
            const Metadata& y = Symbol::createSymbol("y", pool);

            meter.measure([&]() {
                const Metadata* x_or_not_x;
                {
                    auto f = stack.frame();
                    f.push(x);
                    f.push(logicalNot(x, pool));
                    x_or_not_x = &logicalOr(f, pool);
                }
                auto f = stack.frame();
                f.push(*x_or_not_x);
                f.push(y);
                return &logicalAnd(f, pool);
            });
        };
    }

    SECTION("4 quadrants ⇒ TRUE") {
        BENCHMARK_ADVANCED("4 quadrants (warm)")(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            NodeStack stack;
            const Metadata& x = Symbol::createSymbol("x", pool);
            const Metadata& y = Symbol::createSymbol("y", pool);

            meter.measure([&]() {
                auto f = stack.frame();
                f.push(logicalAnd(x, y, pool));
                f.push(logicalAnd(logicalNot(x, pool), y, pool));
                f.push(logicalAnd(x, logicalNot(y, pool), pool));
                f.push(logicalAnd(logicalNot(x, pool), logicalNot(y, pool), pool));
                return &logicalOr(f, pool);
            });
        };

        BENCHMARK_ADVANCED("4 quadrants (cold cache)")(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            NodeStack stack;
            const Metadata& x = Symbol::createSymbol("x", pool);
            const Metadata& y = Symbol::createSymbol("y", pool);

            meter.measure([&]() {
                pool.binary_decision_diagram_manager.op_cache.clear();
                auto f = stack.frame();
                f.push(logicalAnd(x, y, pool));
                f.push(logicalAnd(logicalNot(x, pool), y, pool));
                f.push(logicalAnd(x, logicalNot(y, pool), pool));
                f.push(logicalAnd(logicalNot(x, pool), logicalNot(y, pool), pool));
                return &logicalOr(f, pool);
            });
        };
    }

    SECTION("3-variable truth table (8 minterms) ⇒ TRUE") {
        BENCHMARK_ADVANCED("3-var truth table (cold cache)")(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            NodeStack stack;
            const Metadata& a = Symbol::createSymbol("A", pool);
            const Metadata& b = Symbol::createSymbol("B", pool);
            const Metadata& c = Symbol::createSymbol("C", pool);

            meter.measure([&]() {
                pool.binary_decision_diagram_manager.op_cache.clear();
                const Metadata& na = logicalNot(a, pool);
                const Metadata& nb = logicalNot(b, pool);
                const Metadata& nc = logicalNot(c, pool);
                auto f = stack.frame();
                const Metadata* lits[3][2] = {{&a, &na}, {&b, &nb}, {&c, &nc}};
                for(int mask = 0; mask < 8; ++mask){
                    auto term = stack.frame();
                    term.push(*lits[0][(mask >> 0) & 1]);
                    term.push(*lits[1][(mask >> 1) & 1]);
                    term.push(*lits[2][(mask >> 2) & 1]);
                    f.push(logicalAnd(term, pool));
                }
                return &logicalOr(f, pool);
            });
        };
    }

    SECTION("10-clause CNF: (p0∨q0) ∧ ... ∧ (p9∨q9)") {
        BENCHMARK_ADVANCED("10-clause CNF build (cold cache)")(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            std::vector<const Metadata*> clauses;
            for(int i = 0; i < 10; ++i){
                const Metadata& p = Symbol::createSymbol("p" + std::to_string(i), pool);
                const Metadata& q = Symbol::createSymbol("q" + std::to_string(i), pool);
                clauses.push_back(&logicalOr(p, q, pool));
            }

            meter.measure([&]() {
                pool.binary_decision_diagram_manager.op_cache.clear();
                return &logicalAnd(clauses, pool);
            });
        };

        BENCHMARK_ADVANCED("10-clause CNF restrict")(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            std::vector<const Metadata*> vars;
            std::vector<const Metadata*> clauses;
            for(int i = 0; i < 10; ++i){
                const Metadata& p = Symbol::createSymbol("p" + std::to_string(i), pool);
                const Metadata& q = Symbol::createSymbol("q" + std::to_string(i), pool);
                vars.push_back(&p);
                clauses.push_back(&logicalOr(p, q, pool));
            }
            const Metadata& cnf = logicalAnd(clauses, pool);

            meter.measure([&]() {
                return &logicalRestrict(cnf, *vars[5], false, pool);
            });
        };
    }

    SECTION("Print ROBDD") {
        BENCHMARK_ADVANCED("Print A∧B ∨ A∧C")(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            const Metadata& a = Symbol::createSymbol("A", pool);
            const Metadata& b = Symbol::createSymbol("B", pool);
            const Metadata& c = Symbol::createSymbol("C", pool);
            const Metadata& expr = logicalAnd(a, logicalOr(b, c, pool), pool);
            std::string out;
            out.reserve(32);

            meter.measure([&]() {
                out.clear();
                appendStringTypeset(out, expr);
                return out.size();
            });
        };
    }
}
