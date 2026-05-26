set(EC_POKE_LVL1_TEST_INCLUDE_DIRS
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_INTBIG}
    ${INC_QUATERNION}
    ${INC_EC}
    ${INC_EC_VEC}
    ${INC_PUBLIC}
    ${INC_GF_VEC_POKE_LVL1}
)

set(EC_POKE_LVL1_TEST_LIBS
    ${LIB_EC_${SVARIANT_UPPER}}
    ${LIB_GF_${SVARIANT_UPPER}}
    ${LIB_INTBIG}
    ${LIB_QUATERNION}
    ${GMP}
    poke_common_sys
)

function(ec_poke_lvl1_enable_avx512 TEST_TARGET)
    if(NOT MSVC)
        target_compile_options(${TEST_TARGET} PRIVATE
            -mavx512f -mavx512ifma -mavx512vl -mavx512dq
        )
    else()
        target_compile_options(${TEST_TARGET} PRIVATE /arch:AVX512)
    endif()
endfunction()

function(ec_poke_lvl1_add_test TEST_NAME SOURCE_FILE)
    set(TEST_TARGET ${TEST_NAME}_${SVARIANT_LOWER})

    add_executable(${TEST_TARGET} ${SOURCE_FILE})
    target_include_directories(${TEST_TARGET} PRIVATE ${EC_POKE_LVL1_TEST_INCLUDE_DIRS})
    target_link_libraries(${TEST_TARGET} ${EC_POKE_LVL1_TEST_LIBS})
    ec_poke_lvl1_enable_avx512(${TEST_TARGET})

    add_test(NAME ${TEST_TARGET} COMMAND ${TEST_TARGET} ${ARGN})
    set_tests_properties(${TEST_TARGET} PROPERTIES LABELS "ec;poke_lvl1;vector;opt")
endfunction()

ec_poke_lvl1_add_test(vec-ec.test vec-ec-test.c 10)
target_compile_definitions(vec-ec.test_${SVARIANT_LOWER} PRIVATE
    $<$<CONFIG:Debug>:VEC3_ISOG_TRACE=1>
)

ec_poke_lvl1_add_test(ladder3pt-compare.test ladder3pt-compare-test.c 200)

ec_poke_lvl1_add_test(cubical-ladder2x-weil.test cubical-ladder2x-weil-test.c)
ec_poke_lvl1_add_test(cubical-ladder8x.test cubical-ladder8x-test.c)
ec_poke_lvl1_add_test(dlog-weil-parallel.test dlog-weil-parallel-test.c)
ec_poke_lvl1_add_test(xdbmul-small.test xdbmul-small-test.c 20)
ec_poke_lvl1_add_test(xdbmul-4x.test xdbmul-4x-test.c 20)

set(DLOG_WEIL_PARALLEL_BENCH_TARGET dlog-weil-parallel-bench_${SVARIANT_LOWER})
add_executable(${DLOG_WEIL_PARALLEL_BENCH_TARGET} dlog-weil-parallel-bench.c)
target_include_directories(${DLOG_WEIL_PARALLEL_BENCH_TARGET} PRIVATE ${EC_POKE_LVL1_TEST_INCLUDE_DIRS})
target_link_libraries(${DLOG_WEIL_PARALLEL_BENCH_TARGET} ${EC_POKE_LVL1_TEST_LIBS})
ec_poke_lvl1_enable_avx512(${DLOG_WEIL_PARALLEL_BENCH_TARGET})

set(CUBICAL_LADDER2X_BENCH_TARGET cubical-ladder2x-bench_${SVARIANT_LOWER})
add_executable(${CUBICAL_LADDER2X_BENCH_TARGET} cubical-ladder2x-bench.c)
target_include_directories(${CUBICAL_LADDER2X_BENCH_TARGET} PRIVATE ${EC_POKE_LVL1_TEST_INCLUDE_DIRS})
target_link_libraries(${CUBICAL_LADDER2X_BENCH_TARGET} ${EC_POKE_LVL1_TEST_LIBS})
ec_poke_lvl1_enable_avx512(${CUBICAL_LADDER2X_BENCH_TARGET})

set(VEC3ISOG_BENCH_TARGET vec3isog-bench_${SVARIANT_LOWER})
add_executable(${VEC3ISOG_BENCH_TARGET} vec3isog-bench.c)
target_include_directories(${VEC3ISOG_BENCH_TARGET} PRIVATE ${EC_POKE_LVL1_TEST_INCLUDE_DIRS})
target_link_libraries(${VEC3ISOG_BENCH_TARGET} ${EC_POKE_LVL1_TEST_LIBS})
ec_poke_lvl1_enable_avx512(${VEC3ISOG_BENCH_TARGET})

set(XMULV3_4X_BENCH_TARGET xmulv3-4x-bench_${SVARIANT_LOWER})
add_executable(${XMULV3_4X_BENCH_TARGET} xmulv3-4x-bench.c)
target_include_directories(${XMULV3_4X_BENCH_TARGET} PRIVATE ${EC_POKE_LVL1_TEST_INCLUDE_DIRS})
target_link_libraries(${XMULV3_4X_BENCH_TARGET} ${EC_POKE_LVL1_TEST_LIBS})
ec_poke_lvl1_enable_avx512(${XMULV3_4X_BENCH_TARGET})

set(XMUL_VECTOR_BENCH_TARGET xmul-vector-bench_${SVARIANT_LOWER})
add_executable(${XMUL_VECTOR_BENCH_TARGET} xmul-vector-bench.c)
target_include_directories(${XMUL_VECTOR_BENCH_TARGET} PRIVATE ${EC_POKE_LVL1_TEST_INCLUDE_DIRS})
target_link_libraries(${XMUL_VECTOR_BENCH_TARGET} ${EC_POKE_LVL1_TEST_LIBS})
ec_poke_lvl1_enable_avx512(${XMUL_VECTOR_BENCH_TARGET})

set(XDBLMUL_VECTOR_BENCH_TARGET xdbmul-vector-bench_${SVARIANT_LOWER})
add_executable(${XDBLMUL_VECTOR_BENCH_TARGET} xdbmul-vector-bench.c)
target_include_directories(${XDBLMUL_VECTOR_BENCH_TARGET} PRIVATE ${EC_POKE_LVL1_TEST_INCLUDE_DIRS})
target_link_libraries(${XDBLMUL_VECTOR_BENCH_TARGET} ${EC_POKE_LVL1_TEST_LIBS})
ec_poke_lvl1_enable_avx512(${XDBLMUL_VECTOR_BENCH_TARGET})

set(LIFT_RECOVERY_4X_BENCH_TARGET lift-recovery-4x-bench_${SVARIANT_LOWER})
add_executable(${LIFT_RECOVERY_4X_BENCH_TARGET} lift-recovery-4x-bench.c)
target_include_directories(${LIFT_RECOVERY_4X_BENCH_TARGET} PRIVATE ${EC_POKE_LVL1_TEST_INCLUDE_DIRS})
target_link_libraries(${LIFT_RECOVERY_4X_BENCH_TARGET} ${EC_POKE_LVL1_TEST_LIBS})
ec_poke_lvl1_enable_avx512(${LIFT_RECOVERY_4X_BENCH_TARGET})

set(RADIX_SQRT_BENCH_TARGET radix-sqrt-bench_${SVARIANT_LOWER})
add_executable(${RADIX_SQRT_BENCH_TARGET} radix-sqrt-bench.c radix52-sqrt-helper.c)
target_include_directories(${RADIX_SQRT_BENCH_TARGET} PRIVATE ${EC_POKE_LVL1_TEST_INCLUDE_DIRS})
target_link_libraries(${RADIX_SQRT_BENCH_TARGET} ${EC_POKE_LVL1_TEST_LIBS})
ec_poke_lvl1_enable_avx512(${RADIX_SQRT_BENCH_TARGET})

ec_poke_lvl1_add_test(biscalar-8x.test biscalar-8x-test.c 200)
