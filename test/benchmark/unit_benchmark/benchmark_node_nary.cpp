#include <catch2/catch_test_macros.hpp>
#include <catch2/benchmark/catch_benchmark.hpp>

#include "ki_cas_node_nary.h"
#include "ki_cas_node_pool.h"

#include "ki_cas_node_integers.h"

#include <optional>

using namespace KiCAS2::Node;

static constexpr uint32_t kResetNodeThreshold = 2'000'000;

std::vector<const Metadata*> makeVec() {
    std::vector<const Metadata*> vec;
    static_assert(IntegerTestAccessor::staticMemoisedMin >= 75);
    for(size_t i = 75; i --> 1;)
        vec.push_back(&Integer::getStaticMemoisedNegative(i).metadata);
    static_assert(IntegerTestAccessor::staticMemoisedMax >= 75);
    for(size_t i = 0; i <= 75; i++)
        vec.push_back(&Integer::getStaticMemoisedPositive(i).metadata);
    return vec;
}
const std::vector<const Metadata*> vec = makeVec();
const Metadata* const * data = vec.data();

TEST_CASE("N-ary") {
    SECTION("Create"){
        BENCHMARK_ADVANCED( "binary" )(Catch::Benchmark::Chronometer meter) {
            std::optional<NodePool> pool;
            pool.emplace();
            meter.measure([&](){
                if(pool->num_nodes > kResetNodeThreshold) [[unlikely]] pool.emplace();
                for(size_t i = 0; i <= 100; i++)
                    Nary::createNary<TypeScalarMul>(std::span(&data[i], 2), *pool);
            });
        };

        BENCHMARK_ADVANCED( "5 children" )(Catch::Benchmark::Chronometer meter) {
            std::optional<NodePool> pool;
            pool.emplace();
            meter.measure([&](){
                if(pool->num_nodes > kResetNodeThreshold) [[unlikely]] pool.emplace();
                for(size_t i = 0; i <= 100; i++)
                    Nary::createNary<TypeScalarMul>(std::span(&data[i], 5), *pool);
            });
        };

        BENCHMARK_ADVANCED( "25 children" )(Catch::Benchmark::Chronometer meter) {
            std::optional<NodePool> pool;
            pool.emplace();
            meter.measure([&](){
                if(pool->num_nodes > kResetNodeThreshold) [[unlikely]] pool.emplace();
                for(size_t i = 0; i <= 100; i++)
                    Nary::createNary<TypeScalarMul>(std::span(&data[i], 25), *pool);
            });
        };
    }

    SECTION("Memoise - ordered - new"){
        BENCHMARK_ADVANCED( "binary" )(Catch::Benchmark::Chronometer meter) {
            std::optional<NodePool> pool;
            pool.emplace();
            meter.measure([&](){
                if(pool->num_nodes > kResetNodeThreshold) [[unlikely]] pool.emplace();
                for(size_t i = 0; i <= 100; i++)
                    Nary::memoiseNaryOrdered<TypeMatrixMul>(std::span(&data[i], 2), *pool);
                pool->nary_manager.memoised_ordered.clear();
            });
        };

        BENCHMARK_ADVANCED( "5 children" )(Catch::Benchmark::Chronometer meter) {
            std::optional<NodePool> pool;
            pool.emplace();
            meter.measure([&](){
                if(pool->num_nodes > kResetNodeThreshold) [[unlikely]] pool.emplace();
                for(size_t i = 0; i <= 100; i++)
                    Nary::memoiseNaryOrdered<TypeMatrixMul>(std::span(&data[i], 5), *pool);
                pool->nary_manager.memoised_ordered.clear();
            });
        };

        BENCHMARK_ADVANCED( "25 children" )(Catch::Benchmark::Chronometer meter) {
            std::optional<NodePool> pool;
            pool.emplace();
            meter.measure([&](){
                if(pool->num_nodes > kResetNodeThreshold) [[unlikely]] pool.emplace();
                for(size_t i = 0; i <= 100; i++)
                    Nary::memoiseNaryOrdered<TypeMatrixMul>(std::span(&data[i], 25), *pool);
                pool->nary_manager.memoised_ordered.clear();
            });
        };
    }

    SECTION("Memoise - unordered - new"){
        BENCHMARK_ADVANCED( "binary" )(Catch::Benchmark::Chronometer meter) {
            std::optional<NodePool> pool;
            pool.emplace();
            meter.measure([&](){
                if(pool->num_nodes > kResetNodeThreshold) [[unlikely]] pool.emplace();
                for(size_t i = 0; i <= 100; i++)
                    Nary::memoiseNaryUnordered<TypeScalarMul>(std::span(&data[i], 2), *pool);
                pool->nary_manager.memoised_unordered.clear();
            });
        };

        BENCHMARK_ADVANCED( "5 children" )(Catch::Benchmark::Chronometer meter) {
            std::optional<NodePool> pool;
            pool.emplace();
            meter.measure([&](){
                if(pool->num_nodes > kResetNodeThreshold) [[unlikely]] pool.emplace();
                for(size_t i = 0; i <= 100; i++)
                    Nary::memoiseNaryUnordered<TypeScalarMul>(std::span(&data[i], 5), *pool);
                pool->nary_manager.memoised_unordered.clear();
            });
        };

        BENCHMARK_ADVANCED( "25 children" )(Catch::Benchmark::Chronometer meter) {
            std::optional<NodePool> pool;
            pool.emplace();
            meter.measure([&](){
                if(pool->num_nodes > kResetNodeThreshold) [[unlikely]] pool.emplace();
                for(size_t i = 0; i <= 100; i++)
                    Nary::memoiseNaryUnordered<TypeScalarMul>(std::span(&data[i], 25), *pool);
                pool->nary_manager.memoised_unordered.clear();
            });
        };
    }

    #ifdef SUPPORT_NONUNIQUE_UNSORTED
    SECTION("Memoise - unordered, non-unique - new"){
        BENCHMARK_ADVANCED( "binary" )(Catch::Benchmark::Chronometer meter) {
            std::optional<NodePool> pool;
            pool.emplace();
            meter.measure([&](){
                if(pool->num_nodes > kResetNodeThreshold) [[unlikely]] pool.emplace();
                for(size_t i = 0; i <= 100; i++)
                    Nary::memoiseNaryUnorderedNonunique<TypeScalarMul>(std::span(&data[i], 2), *pool);
                pool->nary_manager.memoised_unordered_nonunique.clear();
            });
        };

        BENCHMARK_ADVANCED( "5 children" )(Catch::Benchmark::Chronometer meter) {
            std::optional<NodePool> pool;
            pool.emplace();
            meter.measure([&](){
                if(pool->num_nodes > kResetNodeThreshold) [[unlikely]] pool.emplace();
                for(size_t i = 0; i <= 100; i++)
                    Nary::memoiseNaryUnorderedNonunique<TypeScalarMul>(std::span(&data[i], 5), *pool);
                pool->nary_manager.memoised_unordered_nonunique.clear();
            });
        };

        BENCHMARK_ADVANCED( "25 children" )(Catch::Benchmark::Chronometer meter) {
            std::optional<NodePool> pool;
            pool.emplace();
            meter.measure([&](){
                if(pool->num_nodes > kResetNodeThreshold) [[unlikely]] pool.emplace();
                for(size_t i = 0; i <= 100; i++)
                    Nary::memoiseNaryUnorderedNonunique<TypeScalarMul>(std::span(&data[i], 25), *pool);
                pool->nary_manager.memoised_unordered_nonunique.clear();
            });
        };
    }
    #endif

    SECTION("Memoise - ordered - existing"){
        BENCHMARK_ADVANCED( "binary" )(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            for(size_t i = 0; i <= 100; i++)
                Nary::memoiseNaryOrdered<TypeMatrixMul>(std::span(&data[i], 2), pool);
            meter.measure([&](){
                for(size_t i = 0; i <= 100; i++)
                    Nary::memoiseNaryOrdered<TypeMatrixMul>(std::span(&data[i], 2), pool);
            });
        };

        BENCHMARK_ADVANCED( "5 children" )(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            for(size_t i = 0; i <= 100; i++)
                Nary::memoiseNaryOrdered<TypeMatrixMul>(std::span(&data[i], 5), pool);
            meter.measure([&](){
                for(size_t i = 0; i <= 100; i++)
                    Nary::memoiseNaryOrdered<TypeMatrixMul>(std::span(&data[i], 5), pool);
            });
        };

        BENCHMARK_ADVANCED( "25 children" )(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            for(size_t i = 0; i <= 100; i++)
                Nary::memoiseNaryOrdered<TypeMatrixMul>(std::span(&data[i], 25), pool);
            meter.measure([&](){
                for(size_t i = 0; i <= 100; i++)
                    Nary::memoiseNaryOrdered<TypeMatrixMul>(std::span(&data[i], 25), pool);
            });
        };
    }

    SECTION("Memoise - unordered - existing"){
        BENCHMARK_ADVANCED( "binary" )(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            for(size_t i = 0; i <= 100; i++)
                Nary::memoiseNaryUnordered<TypeScalarMul>(std::span(&data[i], 2), pool);
            meter.measure([&](){
                for(size_t i = 0; i <= 100; i++)
                    Nary::memoiseNaryUnordered<TypeScalarMul>(std::span(&data[i], 2), pool);
            });
        };

        BENCHMARK_ADVANCED( "5 children" )(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            for(size_t i = 0; i <= 100; i++)
                Nary::memoiseNaryUnordered<TypeScalarMul>(std::span(&data[i], 5), pool);
            meter.measure([&](){
                for(size_t i = 0; i <= 100; i++)
                    Nary::memoiseNaryUnordered<TypeScalarMul>(std::span(&data[i], 5), pool);
            });
        };

        BENCHMARK_ADVANCED( "25 children" )(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            for(size_t i = 0; i <= 100; i++)
                Nary::memoiseNaryUnordered<TypeScalarMul>(std::span(&data[i], 25), pool);
            meter.measure([&](){
                for(size_t i = 0; i <= 100; i++)
                    Nary::memoiseNaryUnordered<TypeScalarMul>(std::span(&data[i], 25), pool);
            });
        };
    }

    #ifdef SUPPORT_NONUNIQUE_UNSORTED
    SECTION("Memoise - unordered, non-unique - existing"){
        BENCHMARK_ADVANCED( "binary" )(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            for(size_t i = 0; i <= 100; i++)
                Nary::memoiseNaryUnorderedNonunique<TypeScalarMul>(std::span(&data[i], 2), pool);
            meter.measure([&](){
                for(size_t i = 0; i <= 100; i++)
                    Nary::memoiseNaryUnorderedNonunique<TypeScalarMul>(std::span(&data[i], 2), pool);
            });
        };

        BENCHMARK_ADVANCED( "5 children" )(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            for(size_t i = 0; i <= 100; i++)
                Nary::memoiseNaryUnorderedNonunique<TypeScalarMul>(std::span(&data[i], 5), pool);
            meter.measure([&](){
                for(size_t i = 0; i <= 100; i++)
                    Nary::memoiseNaryUnorderedNonunique<TypeScalarMul>(std::span(&data[i], 5), pool);
            });
        };

        BENCHMARK_ADVANCED( "25 children" )(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            for(size_t i = 0; i <= 100; i++)
                Nary::memoiseNaryUnorderedNonunique<TypeScalarMul>(std::span(&data[i], 25), pool);
            meter.measure([&](){
                for(size_t i = 0; i <= 100; i++)
                    Nary::memoiseNaryUnorderedNonunique<TypeScalarMul>(std::span(&data[i], 25), pool);
            });
        };
    }
    #endif
}
