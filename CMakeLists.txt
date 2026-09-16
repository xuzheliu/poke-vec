cmake_minimum_required(VERSION 3.5)
project(POKE VERSION 1.0 LANGUAGES C)

set(POKE_VERSION "0")
set(CMAKE_C_STANDARD 99)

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
set(POKE_LVL1_GF_BACKEND "fiat64" CACHE STRING "POKE lvl1 scalar GF backend: fiat64, modarith52, or r51p431.")
set_property(CACHE POKE_LVL1_GF_BACKEND PROPERTY STRINGS fiat64 modarith52 r51p431)
set(POKE_OPT_LVL1_BACKEND "r52p431" CACHE STRING "POKE_BUILD_TYPE=opt lvl1 backend: r52p431 or r51p431.")
set_property(CACHE POKE_OPT_LVL1_BACKEND PROPERTY STRINGS r52p431 r51p431)
if(NOT POKE_LVL1_GF_BACKEND STREQUAL "fiat64" AND
   NOT POKE_LVL1_GF_BACKEND STREQUAL "modarith52" AND
   NOT POKE_LVL1_GF_BACKEND STREQUAL "r51p431")
    message(FATAL_ERROR "POKE_LVL1_GF_BACKEND must be fiat64, modarith52, or r51p431")
endif()
if(NOT POKE_OPT_LVL1_BACKEND STREQUAL "r52p431" AND
   NOT POKE_OPT_LVL1_BACKEND STREQUAL "r51p431")
    message(FATAL_ERROR "POKE_OPT_LVL1_BACKEND must be r52p431 or r51p431")
endif()

if (NOT DEFINED POKE_BUILD_TYPE)
    set(POKE_BUILD_TYPE "ref")
endif()
set(POKE_BUILD_TYPE "${POKE_BUILD_TYPE}" CACHE STRING "Implementation family: ref, opt, asm, r52p431, broadwell, r51p431, r51p648, or r51p863.")
set_property(CACHE POKE_BUILD_TYPE PROPERTY STRINGS ref opt asm r52p431 broadwell r51p431 r51p648 r51p863)
set(POKE_SUPPORTED_BUILD_TYPES ref opt asm r52p431 broadwell r51p431 r51p648 r51p863)
list(FIND POKE_SUPPORTED_BUILD_TYPES ${POKE_BUILD_TYPE} POKE_BUILD_TYPE_INDEX)
if(POKE_BUILD_TYPE_INDEX EQUAL -1)
    message(FATAL_ERROR "Unsupported POKE_BUILD_TYPE '${POKE_BUILD_TYPE}'. Supported types: ${POKE_SUPPORTED_BUILD_TYPES}")
endif()
if(POKE_BUILD_TYPE MATCHES "^(asm|opt|r51p431|r51p648|r51p863)$" OR
   POKE_LVL1_GF_BACKEND STREQUAL "r51p431")
    if(NOT CMAKE_SYSTEM_NAME STREQUAL "Linux" OR
       NOT CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|amd64|AMD64)$")
        message(FATAL_ERROR "The scalar assembly backend requires Linux x86-64 (SysV ABI), BMI2 and ADX")
    endif()
    if(POKE_BUILD_TYPE STREQUAL "asm" AND NOT POKE_LVL1_GF_BACKEND STREQUAL "fiat64")
        message(FATAL_ERROR "asm uses its own saturated 64-bit GF backend; set POKE_LVL1_GF_BACKEND=fiat64")
    endif()
    enable_language(ASM)
endif()
if(POKE_BUILD_TYPE STREQUAL "r51p431" AND NOT POKE_LVL1_GF_BACKEND STREQUAL "r51p431")
    message(STATUS "POKE_BUILD_TYPE=r51p431 selects POKE_LVL1_GF_BACKEND=r51p431")
    set(POKE_LVL1_GF_BACKEND "r51p431" CACHE STRING
        "POKE lvl1 scalar GF backend: fiat64, modarith52, or r51p431." FORCE)
endif()
if(POKE_BUILD_TYPE STREQUAL "opt" AND
   POKE_OPT_LVL1_BACKEND STREQUAL "r51p431" AND
   NOT POKE_LVL1_GF_BACKEND STREQUAL "r51p431")
    message(STATUS "POKE_BUILD_TYPE=opt with POKE_OPT_LVL1_BACKEND=r51p431 selects POKE_LVL1_GF_BACKEND=r51p431")
    set(POKE_LVL1_GF_BACKEND "r51p431" CACHE STRING
        "POKE lvl1 scalar GF backend: fiat64, modarith52, or r51p431." FORCE)
endif()
if(POKE_COMPONENT_PROFILE AND
   (POKE_BUILD_TYPE STREQUAL "ref" OR POKE_BUILD_TYPE STREQUAL "asm") AND
   NOT POKE_MATCHED_BASELINE)
    message(FATAL_ERROR
        "POKE_COMPONENT_PROFILE with the scalar reference build requires POKE_MATCHED_BASELINE=ON")
endif()
if(POKE_BUILD_TYPE STREQUAL "opt" AND
   POKE_OPT_LVL1_BACKEND STREQUAL "r52p431" AND
   POKE_LVL1_GF_BACKEND STREQUAL "r51p431")
    message(STATUS "POKE_BUILD_TYPE=opt with POKE_OPT_LVL1_BACKEND=r52p431 clears stale POKE_LVL1_GF_BACKEND=r51p431")
    set(POKE_LVL1_GF_BACKEND "fiat64" CACHE STRING
        "POKE lvl1 scalar GF backend: fiat64, modarith52, or r51p431." FORCE)
endif()

set(POKE_SUPPORTED_VARIANTS poke_lvl1 poke_lvl3 poke_lvl5 inke_lvl1 inke_lvl3 inke_lvl5)
if(POKE_BUILD_TYPE STREQUAL "ref" OR POKE_BUILD_TYPE STREQUAL "opt" OR POKE_BUILD_TYPE STREQUAL "asm")
    set(POKE_DEFAULT_ACTIVE_VARIANTS "poke_lvl1;poke_lvl3;poke_lvl5")
else()
    set(POKE_DEFAULT_ACTIVE_VARIANTS "poke_lvl1")
endif()
set(POKE_ACTIVE_VARIANTS "${POKE_DEFAULT_ACTIVE_VARIANTS}" CACHE STRING
    "Semicolon-separated variants to build; supported: poke_lvl1;poke_lvl3;poke_lvl5;inke_lvl1;inke_lvl3;inke_lvl5")
if(NOT POKE_ACTIVE_VARIANTS)
    message(FATAL_ERROR "POKE_ACTIVE_VARIANTS must contain at least one variant")
endif()
foreach(SVARIANT ${POKE_ACTIVE_VARIANTS})
    list(FIND POKE_SUPPORTED_VARIANTS ${SVARIANT} POKE_VARIANT_INDEX)
    if(POKE_VARIANT_INDEX EQUAL -1)
        message(FATAL_ERROR "Unsupported variant '${SVARIANT}'. Supported variants: ${POKE_SUPPORTED_VARIANTS}")
    endif()
endforeach()
if(POKE_BUILD_TYPE STREQUAL "asm")
    foreach(SVARIANT ${POKE_ACTIVE_VARIANTS})
        if(NOT SVARIANT MATCHES "^poke_lvl[135]$")
            message(FATAL_ERROR "POKE_BUILD_TYPE=asm supports poke_lvl1, poke_lvl3 and poke_lvl5")
        endif()
    endforeach()
endif()
list(FIND POKE_ACTIVE_VARIANTS poke_lvl1 POKE_LVL1_ACTIVE_INDEX)
if(POKE_COMPONENT_PROFILE AND POKE_BUILD_TYPE STREQUAL "opt" AND
   NOT POKE_OPT_LVL1_BACKEND STREQUAL "r51p431" AND
   NOT POKE_LVL1_ACTIVE_INDEX EQUAL -1)
    message(FATAL_ERROR
        "POKE_COMPONENT_PROFILE currently requires POKE_OPT_LVL1_BACKEND=r51p431 for the Level-I vector target")
endif()
if(POKE_BUILD_TYPE STREQUAL "opt")
    foreach(SVARIANT ${POKE_ACTIVE_VARIANTS})
        if(NOT SVARIANT STREQUAL "poke_lvl1" AND
           NOT SVARIANT STREQUAL "poke_lvl3" AND
           NOT SVARIANT STREQUAL "poke_lvl5")
            message(FATAL_ERROR "POKE_BUILD_TYPE=opt supports only POKE variants: poke_lvl1;poke_lvl3;poke_lvl5")
        endif()
    endforeach()
endif()
if(POKE_BUILD_TYPE STREQUAL "r52p431" AND
   POKE_LVL1_GF_BACKEND STREQUAL "r51p431")
    message(FATAL_ERROR "POKE_BUILD_TYPE=r52p431 cannot use POKE_LVL1_GF_BACKEND=r51p431")
endif()
if(POKE_BUILD_TYPE STREQUAL "r52p431" AND
   NOT POKE_ACTIVE_VARIANTS STREQUAL "poke_lvl1")
    message(FATAL_ERROR "POKE_BUILD_TYPE=r52p431 requires -DPOKE_ACTIVE_VARIANTS=poke_lvl1")
endif()
if(POKE_BUILD_TYPE STREQUAL "r51p431" AND
   NOT POKE_ACTIVE_VARIANTS STREQUAL "poke_lvl1")
    message(FATAL_ERROR "POKE_BUILD_TYPE=r51p431 requires -DPOKE_ACTIVE_VARIANTS=poke_lvl1")
endif()
if(POKE_BUILD_TYPE STREQUAL "r51p648" AND
   NOT POKE_ACTIVE_VARIANTS STREQUAL "poke_lvl3")
    message(FATAL_ERROR "POKE_BUILD_TYPE=r51p648 requires -DPOKE_ACTIVE_VARIANTS=poke_lvl3")
endif()
if(POKE_BUILD_TYPE STREQUAL "r51p863" AND
   NOT POKE_ACTIVE_VARIANTS STREQUAL "poke_lvl5")
    message(FATAL_ERROR "POKE_BUILD_TYPE=r51p863 requires -DPOKE_ACTIVE_VARIANTS=poke_lvl5")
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
