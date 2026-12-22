#include <catch2/catch_test_macros.hpp>
#include <catch2/benchmark/catch_benchmark.hpp>

#include "ki_cas_node_unary.h"
#include "ki_cas_node_pool.h"

#include "ki_cas_node_integers.h"

#include <optional>

using namespace KiCAS2::Node;
static constexpr auto TEST_OP = TypeMatrixTranspose;
static constexpr uint32_t kResetNodeThreshold = 2'000'000;

TEST_CASE("Unary") {
    BENCHMARK_ADVANCED( "Unary - Create" )(Catch::Benchmark::Chronometer meter) {
        std::optional<NodePool> pool;
        pool.emplace();
        meter.measure([&](){
            if(pool->num_nodes > kResetNodeThreshold) [[unlikely]] pool.emplace();
            for(size_t i = 0; i <= 100; i++)
                Unary::createUnary<TEST_OP>(FALSE, *pool);
        });
    };

    BENCHMARK_ADVANCED( "Unary - Memoise - new" )(Catch::Benchmark::Chronometer meter) {
        std::optional<NodePool> pool;
        pool.emplace();
        meter.measure([&](){
            if(pool->num_nodes > kResetNodeThreshold) [[unlikely]] pool.emplace();
            for(size_t i = 0; i <= 100; i++)
                Unary::memoiseUnary<TEST_OP>(Integer::getStaticMemoisedPositive(i), *pool);
            pool->unary_manager.memoised.clear();
        });
    };

    BENCHMARK_ADVANCED( "Unary - Memoise - existing" )(Catch::Benchmark::Chronometer meter) {
        NodePool pool;
        for(size_t i = 0; i <= 100; i++)
            Unary::memoiseUnary<TEST_OP>(Integer::getStaticMemoisedPositive(i), pool);

        meter.measure([&](){
            for(size_t i = 0; i <= 100; i++)
                Unary::memoiseUnary<TEST_OP>(Integer::getStaticMemoisedPositive(i), pool);
        });
    };
}
