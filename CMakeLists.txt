cmake_minimum_required(VERSION 3.21)
project(POKE VERSION 1.0 LANGUAGES C)

set(POKE_VERSION "0")
set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON CACHE BOOL "Export compilation commands for editor indexing")

if(NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
    set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS Debug Release RelWithDebInfo MinSizeRel)
endif()

include(CTest)

option(ENABLE_STRICT "Build with strict compile options." OFF)
option(ENABLE_TESTS  "Enable compilation of tests." ON)
option(ENABLE_CT_TESTING  "Enable compilation for constant time testing." OFF)
option(ENABLE_GMP_BUILD "Download and build external version of GMP" OFF)
option(POKE_REF_PROFILE "Build the standalone Level-1 reference POKE profiler." OFF)
option(POKE_COMPONENT_PROFILE
       "Build test-only matched scalar/vector protocol component profilers."
       OFF)
option(POKE_MATCHED_BASELINE
       "Build the scalar POKE baseline with the vector-matched workload."
       OFF)
set(POKE_BENCH_ASM_BUILD_DIR "" CACHE PATH
    "Existing matched ASM protocol build whose libraries provide benchmark scalar baselines.")
if(POKE_BENCH_ASM_BUILD_DIR)
    if(NOT EXISTS "${POKE_BENCH_ASM_BUILD_DIR}/CMakeCache.txt")
        message(FATAL_ERROR "POKE_BENCH_ASM_BUILD_DIR must name an existing matched ASM build")
    endif()
    file(STRINGS "${POKE_BENCH_ASM_BUILD_DIR}/CMakeCache.txt" ASM_FAMILY REGEX "^POKE_BUILD_TYPE:STRING=asm$")
    file(STRINGS "${POKE_BENCH_ASM_BUILD_DIR}/CMakeCache.txt" ASM_MATCHED REGEX "^POKE_MATCHED_BASELINE:BOOL=ON$")
    file(STRINGS "${POKE_BENCH_ASM_BUILD_DIR}/CMakeCache.txt" ASM_PROFILE REGEX "^POKE_COMPONENT_PROFILE:BOOL=OFF$")
    if(NOT ASM_FAMILY OR NOT ASM_MATCHED OR NOT ASM_PROFILE)
        message(FATAL_ERROR "POKE_BENCH_ASM_BUILD_DIR requires asm, matched baseline ON and component profile OFF")
    endif()
endif()
# Implementation family and vector backend are separate choices. Backend directory
# names are internal; select a single security level with POKE_ACTIVE_VARIANTS.
set(POKE_BUILD_TYPE "ref" CACHE STRING "Implementation family: ref, asm, or opt.")
set_property(CACHE POKE_BUILD_TYPE PROPERTY STRINGS ref asm opt)
set(POKE_SUPPORTED_BUILD_TYPES ref asm opt)
if(NOT POKE_BUILD_TYPE IN_LIST POKE_SUPPORTED_BUILD_TYPES)
    message(FATAL_ERROR
        "Unsupported POKE_BUILD_TYPE '${POKE_BUILD_TYPE}'; use ref, asm, or opt. "
        "Select vector backends with POKE_OPT_LVL1_BACKEND and levels with POKE_ACTIVE_VARIANTS.")
endif()

set(POKE_OPT_LVL1_BACKEND "r51p431" CACHE STRING "opt lvl1 vector backend: r51p431 or r52p431.")
set_property(CACHE POKE_OPT_LVL1_BACKEND PROPERTY STRINGS r51p431 r52p431)
if(NOT POKE_OPT_LVL1_BACKEND MATCHES "^(r51p431|r52p431)$")
    message(FATAL_ERROR "POKE_OPT_LVL1_BACKEND must be r51p431 or r52p431")
endif()
# This used to be an independent cache selector, allowing conflicting states and
# GF-only experimental builds. Derive it from the implementation family instead.
if(DEFINED POKE_LVL1_GF_BACKEND)
    if(POKE_LVL1_GF_BACKEND STREQUAL "modarith52")
        message(FATAL_ERROR "POKE_LVL1_GF_BACKEND=modarith52 was an experimental GF-only configuration and is no longer supported.")
    endif()
    unset(POKE_LVL1_GF_BACKEND CACHE)
endif()
set(POKE_LVL1_GF_BACKEND fiat64)
if(POKE_BUILD_TYPE STREQUAL "opt")
    set(POKE_LVL1_GF_BACKEND ${POKE_OPT_LVL1_BACKEND})
endif()

if(NOT POKE_BUILD_TYPE STREQUAL "ref")
    if(NOT CMAKE_SYSTEM_NAME STREQUAL "Linux" OR
       NOT CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|amd64|AMD64)$")
        message(FATAL_ERROR "asm and opt require Linux x86-64 (SysV ABI); use ref on other platforms.")
    endif()
    enable_language(ASM)
endif()

set(POKE_SUPPORTED_VARIANTS poke_lvl1 poke_lvl3 poke_lvl5 inke_lvl1 inke_lvl3 inke_lvl5)
set(POKE_ACTIVE_VARIANTS "poke_lvl1;poke_lvl3;poke_lvl5" CACHE STRING
    "Semicolon-separated security levels; INKE variants are supported by ref only.")
if(NOT POKE_ACTIVE_VARIANTS)
    message(FATAL_ERROR "POKE_ACTIVE_VARIANTS must contain at least one variant")
endif()
list(REMOVE_DUPLICATES POKE_ACTIVE_VARIANTS)
foreach(SVARIANT IN LISTS POKE_ACTIVE_VARIANTS)
    if(NOT SVARIANT IN_LIST POKE_SUPPORTED_VARIANTS)
        message(FATAL_ERROR "Unsupported POKE_ACTIVE_VARIANTS entry '${SVARIANT}'. Supported: ${POKE_SUPPORTED_VARIANTS}")
    endif()
    if(NOT POKE_BUILD_TYPE STREQUAL "ref" AND NOT SVARIANT MATCHES "^poke_lvl[135]$")
        message(FATAL_ERROR "POKE_BUILD_TYPE=${POKE_BUILD_TYPE} requires POKE_ACTIVE_VARIANTS from poke_lvl1;poke_lvl3;poke_lvl5")
    endif()
endforeach()

if(POKE_BENCH_ASM_BUILD_DIR)
    if(NOT POKE_BUILD_TYPE STREQUAL "opt" OR
       ("poke_lvl1" IN_LIST POKE_ACTIVE_VARIANTS AND
        NOT POKE_OPT_LVL1_BACKEND STREQUAL "r51p431"))
        message(FATAL_ERROR "POKE_BENCH_ASM_BUILD_DIR requires opt with RADIX-51 backends")
    endif()
    message(STATUS "Benchmark scalar libraries: ${POKE_BENCH_ASM_BUILD_DIR}")
endif()

if(POKE_COMPONENT_PROFILE)
    if(NOT POKE_BUILD_TYPE STREQUAL "opt" AND NOT POKE_MATCHED_BASELINE)
        message(FATAL_ERROR "POKE_COMPONENT_PROFILE with ref/asm requires POKE_MATCHED_BASELINE=ON")
    elseif(POKE_BUILD_TYPE STREQUAL "opt" AND "poke_lvl1" IN_LIST POKE_ACTIVE_VARIANTS AND
           NOT POKE_OPT_LVL1_BACKEND STREQUAL "r51p431")
        message(FATAL_ERROR "POKE_COMPONENT_PROFILE requires POKE_OPT_LVL1_BACKEND=r51p431 for lvl1")
    endif()
endif()
if(POKE_BUILD_TYPE STREQUAL "opt" AND POKE_MATCHED_BASELINE)
    message(WARNING "POKE_MATCHED_BASELINE only changes ref/asm; it has no effect on opt.")
endif()
if(POKE_REF_PROFILE AND (NOT POKE_BUILD_TYPE STREQUAL "ref" OR
                        NOT "poke_lvl1" IN_LIST POKE_ACTIVE_VARIANTS))
    message(FATAL_ERROR "POKE_REF_PROFILE requires ref with poke_lvl1 enabled")
endif()
set(SVARIANT_S ${POKE_ACTIVE_VARIANTS})
message(STATUS "Active variants: ${SVARIANT_S}")

set(SELECT_POKE_VARIANT ${PROJECT_SOURCE_DIR}/.cmake/poke_variant.cmake)
set(SELECT_IMPL_TYPE ${PROJECT_SOURCE_DIR}/.cmake/impl_type.cmake)

set(INC_PUBLIC ${PROJECT_SOURCE_DIR}/include)

include(.cmake/flags.cmake)
include(.cmake/sanitizers.cmake)
include(.cmake/target.cmake)
include(.cmake/gmpconfig.cmake)

add_subdirectory(src)
include(.cmake/benchmark.cmake)
poke_configure_benchmarks("${PROJECT_SOURCE_DIR}")
