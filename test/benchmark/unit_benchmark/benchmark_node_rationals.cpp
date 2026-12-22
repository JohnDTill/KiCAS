#include <catch2/catch_test_macros.hpp>
#include <catch2/benchmark/catch_benchmark.hpp>

#include "ki_cas_big_num_wrapper.h"
#include "ki_cas_node_rationals.h"
#include "ki_cas_node_pool.h"

#include <optional>

using namespace KiCAS2;
using namespace KiCAS2::Node;

static constexpr uint32_t kResetNodeThreshold = 2'000'000;

TEST_CASE("Create rational") {
    SECTION("Pre-memoised"){
        BENCHMARK_ADVANCED( "Pre-memoised" )(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            meter.measure([&](){
                uintptr_t sink = 0;
                for(size_t i = 1; i <= 10; i++){
                    for(size_t j = 1; j <= 10; j++){
                        sink ^= reinterpret_cast<uintptr_t>(&Rational::createRationalPositive(NativeRational(i, j), pool));
                        sink ^= reinterpret_cast<uintptr_t>(&Rational::createRationalNegative(NativeRational(i, j), pool));
                    }
                }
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
                for(size_t i = RationalTestAccessor::staticMemoisedTermMax + 1; i <= RationalTestAccessor::staticMemoisedTermMax + 200; i++)
                    Rational::createRationalPositive(NativeRational(i, 3), *pool);
            });
        };
    }
}

TEST_CASE("Memoise rational") {
    SECTION("Pre-memoised"){
        BENCHMARK_ADVANCED( "Pre-memoised" )(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            meter.measure([&](){
                uintptr_t sink = 0;
                for(size_t i = 1; i <= 10; i++){
                    for(size_t j = 1; j <= 10; j++){
                        sink ^= reinterpret_cast<uintptr_t>(&Rational::memoiseRationalPositive(NativeRational(i, j), pool));
                        sink ^= reinterpret_cast<uintptr_t>(&Rational::memoiseRationalNegative(NativeRational(i, j), pool));
                    }
                }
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
                for(size_t i = RationalTestAccessor::staticMemoisedTermMax + 1; i <= RationalTestAccessor::staticMemoisedTermMax + 200; i++)
                    Rational::memoiseRationalPositive(NativeRational(i, 3), *pool);
                pool->rational_manager.memoised_native.clear();
            });
        };
    }

    SECTION("Big num new"){
        BENCHMARK_ADVANCED( "Big num new" )(Catch::Benchmark::Chronometer meter) {
            std::optional<NodePool> pool;
            pool.emplace();
            constexpr int num_limbs = static_cast<int>(sizeof(uint64_t) / sizeof(mp_limb_t)) + 1;
            mp_limb_t payload[num_limbs] = {};
            payload[num_limbs - 1] = 1;
            __mpq_struct val;
            val._mp_num._mp_alloc = num_limbs;
            val._mp_num._mp_size = num_limbs;
            val._mp_num._mp_d = payload;
            mpz_init_set_u64(&val._mp_den, 3);

            meter.measure([&](){
                if(pool->num_nodes > kResetNodeThreshold) [[unlikely]] pool.emplace();
                for(size_t i = 0; i <= 200; i++){
                    payload[0] = i;
                    Rational::memoiseRatWithCopy(val, *pool);
                }
                pool->rational_manager.memoised_big.clear();
            });
            mpz_clear(&val._mp_den);
        };
    }

    SECTION("Word existing"){
        BENCHMARK_ADVANCED( "Word existing" )(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            for(size_t i = RationalTestAccessor::staticMemoisedTermMax + 1; i <= RationalTestAccessor::staticMemoisedTermMax + 200; i++)
                Rational::memoiseRationalPositive(NativeRational(i, 3), pool);

            meter.measure([&](){
                for(size_t i = RationalTestAccessor::staticMemoisedTermMax + 1; i <= RationalTestAccessor::staticMemoisedTermMax + 200; i++)
                    Rational::memoiseRationalPositive(NativeRational(i, 3), pool);
            });
        };
    }

    SECTION("Big num existing"){
        BENCHMARK_ADVANCED( "Big num existing" )(Catch::Benchmark::Chronometer meter) {
            NodePool pool;
            constexpr int num_limbs = static_cast<int>(sizeof(uint64_t) / sizeof(mp_limb_t)) + 1;
            mp_limb_t payload[num_limbs] = {};
            payload[num_limbs - 1] = 1;
            __mpq_struct val;
            val._mp_num._mp_alloc = num_limbs;
            val._mp_num._mp_size = num_limbs;
            val._mp_num._mp_d = payload;
            mpz_init_set_u64(&val._mp_den, 3);

            for(size_t i = 0; i <= 200; i++){
                payload[0] = i;
                Rational::memoiseRatWithCopy(val, pool);
            }

            meter.measure([&](){
                for(size_t i = 0; i <= 200; i++){
                    payload[0] = i;
                    Rational::memoiseRatWithCopy(val, pool);
                }
            });
            mpz_clear(&val._mp_den);
        };
    }
}
