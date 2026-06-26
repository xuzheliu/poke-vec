add_executable(poke_test_gf_${SVARIANT_LOWER}_fp_backend test_fp_backend.c)
target_link_libraries(poke_test_gf_${SVARIANT_LOWER}_fp_backend ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_test_gf_${SVARIANT_LOWER}_fp_backend PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)
if(POKE_LVL1_GF_BACKEND STREQUAL "modarith52")
    target_compile_definitions(poke_test_gf_${SVARIANT_LOWER}_fp_backend PRIVATE
        POKE_EXPECT_GF_BACKEND_RADIX52=1
        POKE_GF_BACKEND_RADIX52=1
    )
endif()
add_test(poke_test_gf_${SVARIANT_LOWER}_fp_backend
    poke_test_gf_${SVARIANT_LOWER}_fp_backend)

add_executable(poke_bench_gf_${SVARIANT_LOWER}_fp_backend bench_fp_backend.c)
target_link_libraries(poke_bench_gf_${SVARIANT_LOWER}_fp_backend ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_bench_gf_${SVARIANT_LOWER}_fp_backend PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)
if(POKE_LVL1_GF_BACKEND STREQUAL "modarith52")
    target_compile_definitions(poke_bench_gf_${SVARIANT_LOWER}_fp_backend PRIVATE
        POKE_GF_BACKEND_RADIX52=1
    )
endif()

if(NOT POKE_LVL1_GF_BACKEND STREQUAL "modarith52")

add_executable(poke_test_gf_${SVARIANT_LOWER}_fp8_vec_scalar test_fp8_vec_scalar.c)
target_link_libraries(poke_test_gf_${SVARIANT_LOWER}_fp8_vec_scalar ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_test_gf_${SVARIANT_LOWER}_fp8_vec_scalar PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_VEC_POKE_LVL1}
    ${PROJECT_SOURCE_DIR}/src/ec/opt/include
    ${PROJECT_SOURCE_DIR}/src/ec/ref/include
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)

if(NOT MSVC)
    target_compile_options(poke_test_gf_${SVARIANT_LOWER}_fp8_vec_scalar PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke_test_gf_${SVARIANT_LOWER}_fp8_vec_scalar PRIVATE /arch:AVX512)
endif()

add_test(poke_test_gf_${SVARIANT_LOWER}_fp8_vec_scalar
    poke_test_gf_${SVARIANT_LOWER}_fp8_vec_scalar 32)

add_executable(poke_test_gf_${SVARIANT_LOWER}_fp8_vec_scalar_fips test_fp8_vec_scalar.c)
target_link_libraries(poke_test_gf_${SVARIANT_LOWER}_fp8_vec_scalar_fips ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_test_gf_${SVARIANT_LOWER}_fp8_vec_scalar_fips PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_VEC_POKE_LVL1}
    ${PROJECT_SOURCE_DIR}/src/ec/opt/include
    ${PROJECT_SOURCE_DIR}/src/ec/ref/include
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)

if(NOT MSVC)
    target_compile_options(poke_test_gf_${SVARIANT_LOWER}_fp8_vec_scalar_fips PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke_test_gf_${SVARIANT_LOWER}_fp8_vec_scalar_fips PRIVATE /arch:AVX512)
endif()

add_test(poke_test_gf_${SVARIANT_LOWER}_fp8_vec_scalar_fips
    poke_test_gf_${SVARIANT_LOWER}_fp8_vec_scalar_fips 32)

add_executable(poke_test_gf_${SVARIANT_LOWER}_fp2_2x4x1_vec_scalar test_fp2_2x4x1_vec_scalar.c)
target_link_libraries(poke_test_gf_${SVARIANT_LOWER}_fp2_2x4x1_vec_scalar ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_test_gf_${SVARIANT_LOWER}_fp2_2x4x1_vec_scalar PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_VEC_POKE_LVL1}
    ${PROJECT_SOURCE_DIR}/src/ec/opt/include
    ${PROJECT_SOURCE_DIR}/src/ec/ref/include
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)

if(NOT MSVC)
    target_compile_options(poke_test_gf_${SVARIANT_LOWER}_fp2_2x4x1_vec_scalar PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke_test_gf_${SVARIANT_LOWER}_fp2_2x4x1_vec_scalar PRIVATE /arch:AVX512)
endif()

add_test(poke_test_gf_${SVARIANT_LOWER}_fp2_2x4x1_vec_scalar
    poke_test_gf_${SVARIANT_LOWER}_fp2_2x4x1_vec_scalar 32)

add_executable(poke_test_gf_${SVARIANT_LOWER}_fp8_mont_lazy_range test_fp8_mont_lazy_range.c)
target_link_libraries(poke_test_gf_${SVARIANT_LOWER}_fp8_mont_lazy_range ${LIB_GF_${SVARIANT_UPPER}} ${GMP})
target_include_directories(poke_test_gf_${SVARIANT_LOWER}_fp8_mont_lazy_range PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_VEC_POKE_LVL1}
    ${PROJECT_SOURCE_DIR}/src/ec/opt/include
    ${PROJECT_SOURCE_DIR}/src/ec/ref/include
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)

if(NOT MSVC)
    target_compile_options(poke_test_gf_${SVARIANT_LOWER}_fp8_mont_lazy_range PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke_test_gf_${SVARIANT_LOWER}_fp8_mont_lazy_range PRIVATE /arch:AVX512)
endif()

add_test(poke_test_gf_${SVARIANT_LOWER}_fp8_mont_lazy_range
    poke_test_gf_${SVARIANT_LOWER}_fp8_mont_lazy_range)

add_executable(poke_test_gf_${SVARIANT_LOWER}_fp8_lazy_helpers test_fp8_lazy_helpers.c)
target_link_libraries(poke_test_gf_${SVARIANT_LOWER}_fp8_lazy_helpers ${LIB_GF_${SVARIANT_UPPER}} ${GMP})
target_include_directories(poke_test_gf_${SVARIANT_LOWER}_fp8_lazy_helpers PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_VEC_POKE_LVL1}
    ${PROJECT_SOURCE_DIR}/src/ec/opt/include
    ${PROJECT_SOURCE_DIR}/src/ec/ref/include
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)

if(NOT MSVC)
    target_compile_options(poke_test_gf_${SVARIANT_LOWER}_fp8_lazy_helpers PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke_test_gf_${SVARIANT_LOWER}_fp8_lazy_helpers PRIVATE /arch:AVX512)
endif()

add_test(poke_test_gf_${SVARIANT_LOWER}_fp8_lazy_helpers
    poke_test_gf_${SVARIANT_LOWER}_fp8_lazy_helpers)

add_executable(poke_test_gf_${SVARIANT_LOWER}_fp2_8x1x1w_mul_2rdc test_fp2_8x1x1w_mul_2rdc.c)
target_link_libraries(poke_test_gf_${SVARIANT_LOWER}_fp2_8x1x1w_mul_2rdc ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_test_gf_${SVARIANT_LOWER}_fp2_8x1x1w_mul_2rdc PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_VEC_POKE_LVL1}
    ${PROJECT_SOURCE_DIR}/src/ec/opt/include
    ${PROJECT_SOURCE_DIR}/src/ec/ref/include
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)

if(NOT MSVC)
    target_compile_options(poke_test_gf_${SVARIANT_LOWER}_fp2_8x1x1w_mul_2rdc PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke_test_gf_${SVARIANT_LOWER}_fp2_8x1x1w_mul_2rdc PRIVATE /arch:AVX512)
endif()

add_test(poke_test_gf_${SVARIANT_LOWER}_fp2_8x1x1w_mul_2rdc
    poke_test_gf_${SVARIANT_LOWER}_fp2_8x1x1w_mul_2rdc 32)

add_executable(poke_test_gf_${SVARIANT_LOWER}_fp2_4x2x1w_mul_1rdc test_fp2_4x2x1w_mul_1rdc.c)
target_link_libraries(poke_test_gf_${SVARIANT_LOWER}_fp2_4x2x1w_mul_1rdc ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_test_gf_${SVARIANT_LOWER}_fp2_4x2x1w_mul_1rdc PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_VEC_POKE_LVL1}
    ${PROJECT_SOURCE_DIR}/src/ec/opt/include
    ${PROJECT_SOURCE_DIR}/src/ec/ref/include
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)

if(NOT MSVC)
    target_compile_options(poke_test_gf_${SVARIANT_LOWER}_fp2_4x2x1w_mul_1rdc PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke_test_gf_${SVARIANT_LOWER}_fp2_4x2x1w_mul_1rdc PRIVATE /arch:AVX512)
endif()

add_test(poke_test_gf_${SVARIANT_LOWER}_fp2_4x2x1w_mul_1rdc
    poke_test_gf_${SVARIANT_LOWER}_fp2_4x2x1w_mul_1rdc 32)

add_executable(poke_test_gf_${SVARIANT_LOWER}_fp2_52_scalar test_fp2_52_scalar.c)
target_link_libraries(poke_test_gf_${SVARIANT_LOWER}_fp2_52_scalar ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_test_gf_${SVARIANT_LOWER}_fp2_52_scalar PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_VEC_POKE_LVL1}
    ${INC_GF_OPT}
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)
if(NOT MSVC)
    target_compile_options(poke_test_gf_${SVARIANT_LOWER}_fp2_52_scalar PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke_test_gf_${SVARIANT_LOWER}_fp2_52_scalar PRIVATE /arch:AVX512)
endif()

add_test(poke_test_gf_${SVARIANT_LOWER}_fp2_52_scalar
    poke_test_gf_${SVARIANT_LOWER}_fp2_52_scalar)

add_executable(poke_test_gf_${SVARIANT_LOWER}_fp4_vec_scalar test_fp4_vec_scalar.c)
target_link_libraries(poke_test_gf_${SVARIANT_LOWER}_fp4_vec_scalar ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_test_gf_${SVARIANT_LOWER}_fp4_vec_scalar PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_VEC_POKE_LVL1}
    ${PROJECT_SOURCE_DIR}/src/ec/opt/include
    ${PROJECT_SOURCE_DIR}/src/ec/ref/include
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)

if(NOT MSVC)
    target_compile_options(poke_test_gf_${SVARIANT_LOWER}_fp4_vec_scalar PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke_test_gf_${SVARIANT_LOWER}_fp4_vec_scalar PRIVATE /arch:AVX512)
endif()

add_test(poke_test_gf_${SVARIANT_LOWER}_fp4_vec_scalar
    poke_test_gf_${SVARIANT_LOWER}_fp4_vec_scalar 32)

add_executable(poke_test_gf_${SVARIANT_LOWER}_fp4_vec_scalar_fips test_fp4_vec_scalar.c)
target_link_libraries(poke_test_gf_${SVARIANT_LOWER}_fp4_vec_scalar_fips ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_test_gf_${SVARIANT_LOWER}_fp4_vec_scalar_fips PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_VEC_POKE_LVL1}
    ${PROJECT_SOURCE_DIR}/src/ec/opt/include
    ${PROJECT_SOURCE_DIR}/src/ec/ref/include
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)

if(NOT MSVC)
    target_compile_options(poke_test_gf_${SVARIANT_LOWER}_fp4_vec_scalar_fips PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke_test_gf_${SVARIANT_LOWER}_fp4_vec_scalar_fips PRIVATE /arch:AVX512)
endif()

add_test(poke_test_gf_${SVARIANT_LOWER}_fp4_vec_scalar_fips
    poke_test_gf_${SVARIANT_LOWER}_fp4_vec_scalar_fips 32)

add_executable(poke_bench_gf_${SVARIANT_LOWER}_fp4_mont_fips bench_fp4_mont.c)
target_link_libraries(poke_bench_gf_${SVARIANT_LOWER}_fp4_mont_fips ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_bench_gf_${SVARIANT_LOWER}_fp4_mont_fips PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_VEC_POKE_LVL1}
    ${PROJECT_SOURCE_DIR}/src/ec/opt/include
    ${PROJECT_SOURCE_DIR}/src/ec/ref/include
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)

if(NOT MSVC)
    target_compile_options(poke_bench_gf_${SVARIANT_LOWER}_fp4_mont_fips PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke_bench_gf_${SVARIANT_LOWER}_fp4_mont_fips PRIVATE /arch:AVX512)
endif()

add_executable(poke_bench_gf_${SVARIANT_LOWER}_fp8_mont_fips bench_fp8_mont.c)
target_link_libraries(poke_bench_gf_${SVARIANT_LOWER}_fp8_mont_fips ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_bench_gf_${SVARIANT_LOWER}_fp8_mont_fips PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_VEC_POKE_LVL1}
    ${PROJECT_SOURCE_DIR}/src/ec/opt/include
    ${PROJECT_SOURCE_DIR}/src/ec/ref/include
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)

if(NOT MSVC)
    target_compile_options(poke_bench_gf_${SVARIANT_LOWER}_fp8_mont_fips PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke_bench_gf_${SVARIANT_LOWER}_fp8_mont_fips PRIVATE /arch:AVX512)
endif()

add_executable(poke_bench_gf_${SVARIANT_LOWER}_fp_interfaces bench_fp_interfaces.c)
target_link_libraries(poke_bench_gf_${SVARIANT_LOWER}_fp_interfaces ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_bench_gf_${SVARIANT_LOWER}_fp_interfaces PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_VEC_POKE_LVL1}
    ${PROJECT_SOURCE_DIR}/src/ec/opt/include
    ${PROJECT_SOURCE_DIR}/src/ec/ref/include
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)

if(NOT MSVC)
    target_compile_options(poke_bench_gf_${SVARIANT_LOWER}_fp_interfaces PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke_bench_gf_${SVARIANT_LOWER}_fp_interfaces PRIVATE /arch:AVX512)
endif()

add_executable(poke_bench_gf_${SVARIANT_LOWER}_fp2_interfaces bench_fp2_interfaces.c)
target_link_libraries(poke_bench_gf_${SVARIANT_LOWER}_fp2_interfaces ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_bench_gf_${SVARIANT_LOWER}_fp2_interfaces PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_VEC_POKE_LVL1}
    ${PROJECT_SOURCE_DIR}/src/ec/opt/include
    ${PROJECT_SOURCE_DIR}/src/ec/ref/include
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)

if(NOT MSVC)
    target_compile_options(poke_bench_gf_${SVARIANT_LOWER}_fp2_interfaces PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke_bench_gf_${SVARIANT_LOWER}_fp2_interfaces PRIVATE /arch:AVX512)
endif()

add_executable(poke_bench_gf_${SVARIANT_LOWER}_fp2_vec_mul_sqr bench_fp2_vec_mul_sqr.c)
target_link_libraries(poke_bench_gf_${SVARIANT_LOWER}_fp2_vec_mul_sqr ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_bench_gf_${SVARIANT_LOWER}_fp2_vec_mul_sqr PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_VEC_POKE_LVL1}
    ${PROJECT_SOURCE_DIR}/src/ec/opt/include
    ${PROJECT_SOURCE_DIR}/src/ec/ref/include
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)

if(NOT MSVC)
    target_compile_options(poke_bench_gf_${SVARIANT_LOWER}_fp2_vec_mul_sqr PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke_bench_gf_${SVARIANT_LOWER}_fp2_vec_mul_sqr PRIVATE /arch:AVX512)
endif()

endif()
