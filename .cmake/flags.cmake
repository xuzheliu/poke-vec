# SPDX-License-Identifier: Apache-2.0
include(GNUInstallDirs)
include(CheckSymbolExists)
include(CMakePushCheckState)

# CMake's configuration flags own optimization/debug settings. Do not force -O3
# over Debug, MinSizeRel, or sanitizer builds, and do not target the host CPU.
if(MSVC)
    if(ENABLE_STRICT)
        add_compile_options("$<$<COMPILE_LANGUAGE:C>:/WX>")
    endif()
else()
    add_compile_options("$<$<COMPILE_LANGUAGE:C>:-fvisibility=hidden;-funroll-loops;-Wno-error=strict-prototypes;-Wno-error=implicit-function-declaration;-Wno-error=attributes>")
    if(ENABLE_STRICT)
        add_compile_options("$<$<COMPILE_LANGUAGE:C>:-Werror;-Wextra;-Wno-unused-parameter;-fno-strict-aliasing>")
    endif()
    # Disable compiler-generated vectorization in both scalar and vector builds.
    if(CMAKE_C_COMPILER_ID MATCHES "Clang")
        add_compile_options("$<$<COMPILE_LANGUAGE:C>:-fno-vectorize;-fno-slp-vectorize>")
    elseif(CMAKE_C_COMPILER_ID STREQUAL "GNU")
        add_compile_options("$<$<COMPILE_LANGUAGE:C>:-fno-tree-vectorize;-fno-tree-slp-vectorize>")
    endif()
    if(POKE_BUILD_TYPE STREQUAL "opt")
        add_compile_options(-mbmi2 -madx -mavx512f -mavx512dq -mavx512bw -mavx512vl -mavx512ifma)
    endif()
endif()
