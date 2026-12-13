cmake_minimum_required(VERSION 3.21)

project(ki_cas_numeric VERSION 0.0.1 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(PkgConfig REQUIRED)
pkg_check_modules(gmp REQUIRED IMPORTED_TARGET gmp mpfr)
find_package(Threads REQUIRED)
find_package(Python3 REQUIRED COMPONENTS Interpreter)

set(INC ${CMAKE_CURRENT_SOURCE_DIR}/include)
set(META ${CMAKE_CURRENT_SOURCE_DIR}/meta)
set(SRC ${CMAKE_CURRENT_SOURCE_DIR}/src)

set(SRC_FILES
    ${SRC}/arch_macros.h
    ${SRC}/node/ki_cas_node_binary.cpp
    ${INC}/node/ki_cas_node_binary.h
    ${SRC}/node/ki_cas_node_binary_pool.h
    ${SRC}/node/ki_cas_node_floats.cpp
    ${INC}/node/ki_cas_node_floats.h
    ${SRC}/node/ki_cas_node_integers.cpp
    ${INC}/node/ki_cas_node_integers.h
    ${SRC}/node/ki_cas_node_integers_pool.cpp
    ${SRC}/node/ki_cas_node_integers_pool.h
    ${SRC}/node/ki_cas_node_nary.cpp
    ${INC}/node/ki_cas_node_nary.h
    ${SRC}/node/ki_cas_node_nary_pool.cpp
    ${SRC}/node/ki_cas_node_nary_pool.h
    ${SRC}/node/ki_cas_node_pool.cpp
    ${SRC}/node/ki_cas_node_pool.h
    ${SRC}/node/ki_cas_node_set.h
    ${SRC}/node/ki_cas_node_rationals.cpp
    ${INC}/node/ki_cas_node_rationals.h
    ${SRC}/node/ki_cas_node_rationals_pool.h
    ${SRC}/node/ki_cas_node_scratch_space.h
    ${SRC}/node/ki_cas_node_stack.h
    ${SRC}/node/ki_cas_node_symbol.cpp
    ${INC}/node/ki_cas_node_symbol.h
    ${INC}/node/ki_cas_node_template.h
    ${SRC}/node/ki_cas_node_unary.cpp
    ${INC}/node/ki_cas_node_unary.h
    ${SRC}/node/ki_cas_node_unary_pool.h
    ${SRC}/numeric/ki_cas_big_num_wrapper.cpp
    ${INC}/numeric/ki_cas_big_num_wrapper.h
    ${SRC}/numeric/ki_cas_native_float.cpp
    ${INC}/numeric/ki_cas_native_float.h
    ${SRC}/numeric/ki_cas_native_integer.cpp
    ${INC}/numeric/ki_cas_native_integer.h
    ${SRC}/numeric/ki_cas_native_powers_of_ten.h
    ${SRC}/numeric/ki_cas_native_rational.cpp
    ${INC}/numeric/ki_cas_native_rational.h
    ${SRC}/printing/ki_cas_printer.cpp
    ${INC}/printing/ki_cas_printer.h
    ${SRC}/symbolic/ki_cas_boolean_algebra.cpp
    ${INC}/symbolic/ki_cas_boolean_algebra.h
    ${INC}/ki_cas_test_hooks.h
    ${INC}/ki_cas_typesetting_flags.h
)

set(CODEGEN_PREFIX "${SRC}/generated/ki_cas_constexpr_memoised_node_codegen_")
set(CODEGEN_OUTPUTS
    "${CODEGEN_PREFIX}binary_cases.inc"
    "${CODEGEN_PREFIX}binary_cases_commutative.inc"
    "${CODEGEN_PREFIX}binary_cases_noncommutative.inc"
    "${CODEGEN_PREFIX}binary_instantiations.inc"
    "${CODEGEN_PREFIX}binary_types.inc"
    "${CODEGEN_PREFIX}cnt_static_memoised.inc"
    "${CODEGEN_PREFIX}constants_decl.inc"
    "${CODEGEN_PREFIX}constants_types.inc"
    "${CODEGEN_PREFIX}int_max.inc"
    "${CODEGEN_PREFIX}int_min.inc"
    "${CODEGEN_PREFIX}integer_data.inc"
    "${CODEGEN_PREFIX}nary_cases.inc"
    "${CODEGEN_PREFIX}nary_cases_commutative.inc"
    "${CODEGEN_PREFIX}nary_cases_noncommutative.inc"
    "${CODEGEN_PREFIX}nary_instantiations.inc"
    "${CODEGEN_PREFIX}nary_types.inc"
    "${CODEGEN_PREFIX}rational_count.inc"
    "${CODEGEN_PREFIX}rational_data.inc"
    "${CODEGEN_PREFIX}rational_map.inc"
    "${CODEGEN_PREFIX}rational_max_term.inc"
    "${CODEGEN_PREFIX}static_memoised_nodes.inc"
    "${CODEGEN_PREFIX}unary_cases.inc"
    "${CODEGEN_PREFIX}unary_instantiations.inc"
    "${CODEGEN_PREFIX}unary_types.inc"
)

add_custom_command(
    OUTPUT ${CODEGEN_OUTPUTS}
    COMMAND ${Python3_EXECUTABLE} ${META}/generate_constexpr_memoised_nodes.py
    DEPENDS
        ${META}/generate_constexpr_memoised_nodes.py
        ${META}/codegen_task.py
        ${META}/gen_numbers.py
        ${META}/gen_operators.py
        ${META}/node_types.csv
    COMMENT "Performing codegen"
)
add_custom_target(ki_cas_numeric_lib_codegen DEPENDS ${CODEGEN_OUTPUTS})

add_library(ki_cas_numeric_lib STATIC ${SRC_FILES})
add_dependencies(ki_cas_numeric_lib ki_cas_numeric_lib_codegen)

set(_DYNAMIC_VERIFY_HINTS ${gmp_LIBRARY_DIRS})
if(DEFINED VCPKG_INSTALLED_DIR AND DEFINED VCPKG_TARGET_TRIPLET)
    set(FLINT_ROOT "${VCPKG_INSTALLED_DIR}/${VCPKG_TARGET_TRIPLET}")
    list(APPEND _DYNAMIC_VERIFY_HINTS "${FLINT_ROOT}/lib")
endif()
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/VerifyDynamicLinking.cmake)
verify_dynamic_libraries(
    LIBS flint gmp mpfr
    HINTS ${_DYNAMIC_VERIFY_HINTS}
    LINK_LIBRARIES ${gmp_LINK_LIBRARIES}
)

target_link_libraries(ki_cas_numeric_lib
    PUBLIC
        PkgConfig::gmp
        "${flint_DYNAMIC_LIBRARY}"
    PRIVATE
        Threads::Threads
)

add_library(KiCAS2::Numeric ALIAS ki_cas_numeric_lib)
target_include_directories(ki_cas_numeric_lib
    PUBLIC
        $<BUILD_INTERFACE:${INC}>
        $<BUILD_INTERFACE:${INC}/node>
        $<BUILD_INTERFACE:${INC}/numeric>
        $<BUILD_INTERFACE:${INC}/printing>
        $<BUILD_INTERFACE:${INC}/symbolic>
        $<BUILD_INTERFACE:${SRC}>
        $<BUILD_INTERFACE:${SRC}/generated>
        $<BUILD_INTERFACE:${SRC}/node>
        $<INSTALL_INTERFACE:include>
    PRIVATE
        ${SRC}/symbolic
)
set(_FLINT_INCLUDE_HINTS ${gmp_INCLUDE_DIRS})
if(DEFINED FLINT_ROOT)
    list(PREPEND _FLINT_INCLUDE_HINTS "${FLINT_ROOT}/include")
endif()
find_path(FLINT_INCLUDE_DIR
    NAMES flint/fmpq.h
    HINTS ${_FLINT_INCLUDE_HINTS}
    REQUIRED
)
target_include_directories(ki_cas_numeric_lib PUBLIC "${FLINT_INCLUDE_DIR}")

# Testing & benchmark setup
if(PROJECT_IS_TOP_LEVEL)
    find_package(Catch2 CONFIG REQUIRED)

    option(DO_NOT_TEST_GMP_LEAKS "Disable GMP memory leak tracking in tests" OFF)
    option(CONFIRM_32BIT "Assert 32-bit compilation in unit tests" OFF)
    option(IS_BIG_ENDIAN "Assert big-endian compilation in unit tests" OFF)

    target_compile_definitions(ki_cas_numeric_lib PUBLIC SUPPORT_NONUNIQUE_UNSORTED)
    if(NOT DO_NOT_TEST_GMP_LEAKS)
        target_compile_definitions(ki_cas_numeric_lib PUBLIC TEST_GMP_LEAKS)
    endif()

    enable_testing()
    add_executable(Tests
        test/unittest/test_big_num_wrapper.cpp
        test/unittest/test_native_float.cpp
        test/unittest/test_native_integer.cpp
        test/unittest/test_native_rational.cpp
        test/unittest/test_node_constants.cpp
        test/unittest/test_node_floats.cpp
        test/unittest/test_node_integers.cpp
        test/unittest/test_node_rationals.cpp
        test/unittest/test_node_unary.cpp
        test/unittest/test_node_binary.cpp
        test/unittest/test_node_nary.cpp
        test/unittest/test_printer.cpp
        test/unittest/test_boolean_algebra.cpp
    )
    target_compile_definitions(Tests PRIVATE TEST_BUILD)
    if(CONFIRM_32BIT)
        target_compile_definitions(Tests PRIVATE CONFIRM_32BIT_COMPILATION)
    endif()
    if(IS_BIG_ENDIAN)
        target_compile_definitions(Tests PRIVATE CONFIRM_BIG_ENDIAN_COMPILATION)
    endif()
    target_link_libraries(Tests PRIVATE ki_cas_numeric_lib Catch2::Catch2WithMain)
    add_test(NAME Tests COMMAND Tests)

    add_executable(Benchmarks
        test/benchmark/unit_benchmark/benchmark_big_num_wrapper.cpp
        test/benchmark/unit_benchmark/benchmark_native_integer.cpp
        test/benchmark/unit_benchmark/benchmark_native_rational.cpp
        test/benchmark/unit_benchmark/benchmark_node_floats.cpp
        test/benchmark/unit_benchmark/benchmark_node_integers.cpp
        test/benchmark/unit_benchmark/benchmark_node_rationals.cpp
        test/benchmark/unit_benchmark/benchmark_node_unary.cpp
        test/benchmark/unit_benchmark/benchmark_node_binary.cpp
        test/benchmark/unit_benchmark/benchmark_node_nary.cpp
        test/benchmark/unit_benchmark/benchmark_printer.cpp
    )
    target_compile_definitions(Benchmarks PRIVATE TEST_BUILD)
    set_property(TARGET Benchmarks PROPERTY INTERPROCEDURAL_OPTIMIZATION OFF)
    target_link_libraries(Benchmarks PRIVATE ki_cas_numeric_lib Catch2::Catch2WithMain)
endif()
