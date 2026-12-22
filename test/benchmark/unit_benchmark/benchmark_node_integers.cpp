#include <catch2/catch_test_macros.hpp>
#include <catch2/benchmark/catch_benchmark.hpp>

#include "ki_cas_node_integers.h"
#include "ki_cas_node_pool.h"

#include <optional>

using namespace KiCAS2::Node;

static constexpr uint32_t kResetNodeThreshold = 2'000'000;

TEST_CASE("Create int") {
    SECTION("Pre-memoised"){
        BENCHMARK_ADVANCED( "Pre-memoised" )(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            meter.measure([&](){
                uintptr_t sink = 0;
                for(uint64_t i = 100; i-->1;) sink ^= reinterpret_cast<uintptr_t>(&Integer::createIntNegative(i, pool));
                for(uint64_t i = 0; i <= 100; i++) sink ^= reinterpret_cast<uintptr_t>(&Integer::createIntPositive(i, pool));
                return sink;
            });
        };
    }

    SECTION("Allocated"){
        BENCHMARK_ADVANCED( "Allocated" )(Catch::Benchmark::Chronometer meter) {
            std::optional<NodePool> pool;
            pool.emplace();
            meter.measure([&](){
                if(pool->num_nodes > kResetNodeThreshold) [[unlikely]] pool.emplace();
                for(uint64_t i = IntegerTestAccessor::staticMemoisedMax + 1; i <= IntegerTestAccessor::staticMemoisedMax + 200; i++)
                    Integer::createIntPositive(i, *pool);
            });
        };
    }
}

TEST_CASE("Memoise int") {
    SECTION("Pre-memoised"){
        BENCHMARK_ADVANCED( "Pre-memoised" )(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            meter.measure([&](){
                uintptr_t sink = 0;
                for(uint64_t i = 100; i-->1;) sink ^= reinterpret_cast<uintptr_t>(&Integer::memoiseIntNegative(i, pool));
                for(uint64_t i = 0; i <= 100; i++) sink ^= reinterpret_cast<uintptr_t>(&Integer::memoiseIntPositive(i, pool));
                return sink;
            });
        };
    }

    SECTION("Word new"){
        BENCHMARK_ADVANCED( "Word new" )(Catch::Benchmark::Chronometer meter) {
            std::optional<NodePool> pool;
            pool.emplace();
            meter.measure([&](){
                if(pool->num_nodes > kResetNodeThreshold) [[unlikely]] pool.emplace();
                for(uint64_t i = IntegerTestAccessor::staticMemoisedMax + 1; i <= IntegerTestAccessor::staticMemoisedMax + 200; i++)
                    Integer::memoiseIntPositive(i, *pool);
                pool->int_manager.memoised_native.clear();
            });
        };
    }

    SECTION("Big int new"){
        BENCHMARK_ADVANCED( "Big int new" )(Catch::Benchmark::Chronometer meter) {
            constexpr int num_limbs = static_cast<int>(sizeof(uint64_t) / sizeof(mp_limb_t)) + 1;
            mp_limb_t payload[num_limbs] = {};
            payload[num_limbs - 1] = 1;
            __mpz_struct val;
            val._mp_alloc = num_limbs;
            val._mp_size = num_limbs;
            val._mp_d = payload;

            meter.measure([&](){
                NodePool pool;
                for(size_t i = 0; i <= 200; i++){
                    payload[0] = i;
                    Integer::memoiseIntWithCopy(val, pool);
                }
            });
        };
    }

    SECTION("Word existing"){
        BENCHMARK_ADVANCED( "Word existing" )(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            for(uint64_t i = IntegerTestAccessor::staticMemoisedMax + 1; i <= IntegerTestAccessor::staticMemoisedMax + 200; i++)
                Integer::memoiseIntPositive(i, pool);

            meter.measure([&](){
                for(uint64_t i = IntegerTestAccessor::staticMemoisedMax + 1; i <= IntegerTestAccessor::staticMemoisedMax + 200; i++)
                    Integer::memoiseIntPositive(i, pool);
            });
        };
    }

    SECTION("Big int existing"){
        BENCHMARK_ADVANCED( "Big int existing" )(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            constexpr int num_limbs = static_cast<int>(sizeof(uint64_t) / sizeof(mp_limb_t)) + 1;
            mp_limb_t payload[num_limbs] = {};
            payload[num_limbs - 1] = 1;
            __mpz_struct val;
            val._mp_alloc = num_limbs;
            val._mp_size = num_limbs;
            val._mp_d = payload;

            for(size_t i = 0; i <= 200; i++){
                payload[0] = i;
                Integer::memoiseIntWithCopy(val, pool);
            }

            meter.measure([&](){
                for(size_t i = 0; i <= 200; i++){
                    payload[0] = i;
                    Integer::memoiseIntWithCopy(val, pool);
                }
            });
        };
    }
}
