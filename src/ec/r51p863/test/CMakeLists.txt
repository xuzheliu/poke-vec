set(EC_POKE_LVL5_TEST_INCLUDE_DIRS
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_INTBIG}
    ${INC_QUATERNION}
    ${INC_EC}
    ${INC_EC_VEC}
    ${INC_PUBLIC}
    ${INC_GF_R51_OPT}
    ${INC_GF_VEC_POKE_LVL5}
)

set(EC_POKE_LVL5_TEST_LIBS
    ${LIB_EC_${SVARIANT_UPPER}}
    ${LIB_GF_${SVARIANT_UPPER}}
    ${LIB_INTBIG}
    ${LIB_QUATERNION}
    ${GMP}
    poke_common_sys
)

function(ec_poke_lvl5_add_test TEST_NAME SOURCE_FILE)
    set(TEST_TARGET ${TEST_NAME}_${SVARIANT_LOWER})

    add_executable(${TEST_TARGET} ${SOURCE_FILE})
    target_include_directories(${TEST_TARGET} PRIVATE ${EC_POKE_LVL5_TEST_INCLUDE_DIRS})
    target_link_libraries(${TEST_TARGET} ${EC_POKE_LVL5_TEST_LIBS})

    add_test(NAME ${TEST_TARGET} COMMAND ${TEST_TARGET} ${ARGN})
    set_tests_properties(${TEST_TARGET} PROPERTIES LABELS "ec;poke_lvl5;vector;opt")
endfunction()

ec_poke_lvl5_add_test(vec-ec.test vec-ec-test.c 10)
target_compile_definitions(vec-ec.test_${SVARIANT_LOWER} PRIVATE
    $<$<CONFIG:Debug>:VEC3_ISOG_TRACE=1>
)

ec_poke_lvl5_add_test(ladder3pt-compare.test ladder3pt-compare-test.c 200)

ec_poke_lvl5_add_test(cubical-ladder2x-weil.test cubical-ladder2x-weil-test.c)
ec_poke_lvl5_add_test(cubical-ladder8x.test cubical-ladder8x-test.c)
ec_poke_lvl5_add_test(dlog-weil-parallel.test dlog-weil-parallel-test.c)
ec_poke_lvl5_add_test(xdbmul-small.test xdbmul-small-test.c 20)
ec_poke_lvl5_add_test(xdbmul-4x.test xdbmul-4x-test.c 20)

add_executable(xdbmul-path-contract.test_${SVARIANT_LOWER}
    xdbmul-path-contract-test.c
)
add_test(NAME xdbmul-path-contract.test_${SVARIANT_LOWER}
    COMMAND xdbmul-path-contract.test_${SVARIANT_LOWER}
        ${EC_VEC_ECX_DIR}/curve.c
)
set_tests_properties(xdbmul-path-contract.test_${SVARIANT_LOWER} PROPERTIES
    LABELS "ec;poke_lvl5;vector;opt;xdbmul"
)

set(DLOG_WEIL_PARALLEL_BENCH_TARGET dlog-weil-parallel-bench_${SVARIANT_LOWER})
add_executable(${DLOG_WEIL_PARALLEL_BENCH_TARGET} dlog-weil-parallel-bench.c)
target_include_directories(${DLOG_WEIL_PARALLEL_BENCH_TARGET} PRIVATE ${EC_POKE_LVL5_TEST_INCLUDE_DIRS})
target_link_libraries(${DLOG_WEIL_PARALLEL_BENCH_TARGET} ${EC_POKE_LVL5_TEST_LIBS})

set(CUBICAL_LADDER2X_BENCH_TARGET cubical-ladder2x-bench_${SVARIANT_LOWER})
add_executable(${CUBICAL_LADDER2X_BENCH_TARGET} cubical-ladder2x-bench.c)
target_include_directories(${CUBICAL_LADDER2X_BENCH_TARGET} PRIVATE ${EC_POKE_LVL5_TEST_INCLUDE_DIRS})
target_link_libraries(${CUBICAL_LADDER2X_BENCH_TARGET} ${EC_POKE_LVL5_TEST_LIBS})

set(VEC3ISOG_BENCH_TARGET vec3isog-bench_${SVARIANT_LOWER})
add_executable(${VEC3ISOG_BENCH_TARGET} vec3isog-bench.c)
target_include_directories(${VEC3ISOG_BENCH_TARGET} PRIVATE ${EC_POKE_LVL5_TEST_INCLUDE_DIRS})
target_link_libraries(${VEC3ISOG_BENCH_TARGET} ${EC_POKE_LVL5_TEST_LIBS})

set(XMULV3_4X_BENCH_TARGET xmulv3-4x-bench_${SVARIANT_LOWER})
add_executable(${XMULV3_4X_BENCH_TARGET} xmulv3-4x-bench.c)
target_include_directories(${XMULV3_4X_BENCH_TARGET} PRIVATE ${EC_POKE_LVL5_TEST_INCLUDE_DIRS})
target_link_libraries(${XMULV3_4X_BENCH_TARGET} ${EC_POKE_LVL5_TEST_LIBS})

set(XMUL_VECTOR_BENCH_TARGET xmul-vector-bench_${SVARIANT_LOWER})
add_executable(${XMUL_VECTOR_BENCH_TARGET} xmul-vector-bench.c)
target_include_directories(${XMUL_VECTOR_BENCH_TARGET} PRIVATE ${EC_POKE_LVL5_TEST_INCLUDE_DIRS})
target_link_libraries(${XMUL_VECTOR_BENCH_TARGET} ${EC_POKE_LVL5_TEST_LIBS})

set(XDBLMUL_VECTOR_BENCH_TARGET xdbmul-vector-bench_${SVARIANT_LOWER})
add_executable(${XDBLMUL_VECTOR_BENCH_TARGET}
    xdbmul-vector-bench.c
    xdbmul-legacy-bench.c
)
target_include_directories(${XDBLMUL_VECTOR_BENCH_TARGET} PRIVATE ${EC_POKE_LVL5_TEST_INCLUDE_DIRS})
target_link_libraries(${XDBLMUL_VECTOR_BENCH_TARGET} ${EC_POKE_LVL5_TEST_LIBS})

set(LADDER3PT_VECTOR_BENCH_TARGET ladder3pt-vector-bench_${SVARIANT_LOWER})
add_executable(${LADDER3PT_VECTOR_BENCH_TARGET} ladder3pt-vector-bench.c)
target_include_directories(${LADDER3PT_VECTOR_BENCH_TARGET} PRIVATE ${EC_POKE_LVL5_TEST_INCLUDE_DIRS})
target_link_libraries(${LADDER3PT_VECTOR_BENCH_TARGET} ${EC_POKE_LVL5_TEST_LIBS})

set(LIFT_RECOVERY_4X_BENCH_TARGET lift-recovery-4x-bench_${SVARIANT_LOWER})
add_executable(${LIFT_RECOVERY_4X_BENCH_TARGET} lift-recovery-4x-bench.c)
target_include_directories(${LIFT_RECOVERY_4X_BENCH_TARGET} PRIVATE ${EC_POKE_LVL5_TEST_INCLUDE_DIRS})
target_link_libraries(${LIFT_RECOVERY_4X_BENCH_TARGET} ${EC_POKE_LVL5_TEST_LIBS})

set(RADIX_SQRT_BENCH_TARGET radix-sqrt-bench_${SVARIANT_LOWER})
add_executable(${RADIX_SQRT_BENCH_TARGET} radix-sqrt-bench.c radix51-sqrt-helper.c)
target_include_directories(${RADIX_SQRT_BENCH_TARGET} PRIVATE ${EC_POKE_LVL5_TEST_INCLUDE_DIRS})
target_link_libraries(${RADIX_SQRT_BENCH_TARGET} ${EC_POKE_LVL5_TEST_LIBS})

ec_poke_lvl5_add_test(biscalar-8x.test biscalar-8x-test.c 200)
