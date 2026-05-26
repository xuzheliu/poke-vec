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
target_compile_definitions(poke_test_gf_${SVARIANT_LOWER}_fp8_vec_scalar PRIVATE
    FP8_MONTGOMERY_MUL_IMPL=CIOS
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
target_compile_definitions(poke_test_gf_${SVARIANT_LOWER}_fp8_vec_scalar_fips PRIVATE
    FP8_MONTGOMERY_MUL_IMPL=FIPS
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
target_compile_definitions(poke_test_gf_${SVARIANT_LOWER}_fp8_mont_lazy_range PRIVATE
    FP8_MONTGOMERY_MUL_IMPL=FIPS
    FP8_MONTGOMERY_MUL_LAZY_OUTPUT=1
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
target_compile_definitions(poke_test_gf_${SVARIANT_LOWER}_fp2_2x4x1_vec_scalar PRIVATE
    FP8_MONTGOMERY_MUL_IMPL=FIPS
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
target_compile_definitions(poke_test_gf_${SVARIANT_LOWER}_fp4_vec_scalar PRIVATE
    FP4_MONTGOMERY_MUL_IMPL=FP4_MONTGOMERY_MUL_IMPL_CIOS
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
target_compile_definitions(poke_test_gf_${SVARIANT_LOWER}_fp4_vec_scalar_fips PRIVATE
    FP4_MONTGOMERY_MUL_IMPL=FP4_MONTGOMERY_MUL_IMPL_FIPS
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

add_executable(poke_bench_gf_${SVARIANT_LOWER}_fp4_mont_cios bench_fp4_mont.c)
target_link_libraries(poke_bench_gf_${SVARIANT_LOWER}_fp4_mont_cios ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_bench_gf_${SVARIANT_LOWER}_fp4_mont_cios PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_VEC_POKE_LVL1}
    ${PROJECT_SOURCE_DIR}/src/ec/opt/include
    ${PROJECT_SOURCE_DIR}/src/ec/ref/include
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)
target_compile_definitions(poke_bench_gf_${SVARIANT_LOWER}_fp4_mont_cios PRIVATE
    FP4_MONTGOMERY_MUL_IMPL=FP4_MONTGOMERY_MUL_IMPL_CIOS
)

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
target_compile_definitions(poke_bench_gf_${SVARIANT_LOWER}_fp4_mont_fips PRIVATE
    FP4_MONTGOMERY_MUL_IMPL=FP4_MONTGOMERY_MUL_IMPL_FIPS
)

if(NOT MSVC)
    target_compile_options(poke_bench_gf_${SVARIANT_LOWER}_fp4_mont_cios PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
    target_compile_options(poke_bench_gf_${SVARIANT_LOWER}_fp4_mont_fips PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke_bench_gf_${SVARIANT_LOWER}_fp4_mont_cios PRIVATE /arch:AVX512)
    target_compile_options(poke_bench_gf_${SVARIANT_LOWER}_fp4_mont_fips PRIVATE /arch:AVX512)
endif()

add_executable(poke_bench_gf_${SVARIANT_LOWER}_fp8_mont_cios bench_fp8_mont.c)
target_link_libraries(poke_bench_gf_${SVARIANT_LOWER}_fp8_mont_cios ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_bench_gf_${SVARIANT_LOWER}_fp8_mont_cios PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_VEC_POKE_LVL1}
    ${PROJECT_SOURCE_DIR}/src/ec/opt/include
    ${PROJECT_SOURCE_DIR}/src/ec/ref/include
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)
target_compile_definitions(poke_bench_gf_${SVARIANT_LOWER}_fp8_mont_cios PRIVATE
    FP8_MONTGOMERY_MUL_IMPL=CIOS
)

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
target_compile_definitions(poke_bench_gf_${SVARIANT_LOWER}_fp8_mont_fips PRIVATE
    FP8_MONTGOMERY_MUL_IMPL=FIPS
)

if(NOT MSVC)
    target_compile_options(poke_bench_gf_${SVARIANT_LOWER}_fp8_mont_cios PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
    target_compile_options(poke_bench_gf_${SVARIANT_LOWER}_fp8_mont_fips PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke_bench_gf_${SVARIANT_LOWER}_fp8_mont_cios PRIVATE /arch:AVX512)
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
target_compile_definitions(poke_bench_gf_${SVARIANT_LOWER}_fp_interfaces PRIVATE
    FP8_MONTGOMERY_MUL_IMPL=FIPS
    FP4_MONTGOMERY_MUL_IMPL=FP4_MONTGOMERY_MUL_IMPL_FIPS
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
target_compile_definitions(poke_bench_gf_${SVARIANT_LOWER}_fp2_interfaces PRIVATE
    FP8_MONTGOMERY_MUL_IMPL=FIPS
    FP4_MONTGOMERY_MUL_IMPL=FP4_MONTGOMERY_MUL_IMPL_FIPS
)

if(NOT MSVC)
    target_compile_options(poke_bench_gf_${SVARIANT_LOWER}_fp2_interfaces PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke_bench_gf_${SVARIANT_LOWER}_fp2_interfaces PRIVATE /arch:AVX512)
endif()

endif()
