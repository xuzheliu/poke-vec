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

function(ec_poke_lvl1_add_test TEST_NAME SOURCE_FILE)
    set(TEST_TARGET ${TEST_NAME}_${SVARIANT_LOWER})

    add_executable(${TEST_TARGET} ${SOURCE_FILE})
    target_include_directories(${TEST_TARGET} PRIVATE ${EC_POKE_LVL1_TEST_INCLUDE_DIRS})
    target_link_libraries(${TEST_TARGET} ${EC_POKE_LVL1_TEST_LIBS})

    add_test(NAME ${TEST_TARGET} COMMAND ${TEST_TARGET} ${ARGN})
    set_tests_properties(${TEST_TARGET} PROPERTIES LABELS "ec;poke_lvl1;vector;opt")
endfunction()

ec_poke_lvl1_add_test(curve-correctness.test curve-correctness-test.c)
target_include_directories(curve-correctness.test_${SVARIANT_LOWER} PRIVATE ${INC_GF_OPT})
target_compile_definitions(curve-correctness.test_${SVARIANT_LOWER} PRIVATE
    $<$<CONFIG:Debug>:VEC3_ISOG_TRACE=1>
)

set(CURVE_BENCH_TARGET curve-bench_${SVARIANT_LOWER})
add_executable(${CURVE_BENCH_TARGET} curve-bench.c)
target_include_directories(${CURVE_BENCH_TARGET} PRIVATE ${EC_POKE_LVL1_TEST_INCLUDE_DIRS} ${INC_GF_OPT})
target_link_libraries(${CURVE_BENCH_TARGET} ${EC_POKE_LVL1_TEST_LIBS})

ec_poke_lvl1_add_test(xmul4.test ${PROJECT_SOURCE_DIR}/src/ec/avx512/test/xmul4-test.c)
target_compile_definitions(xmul4.test_${SVARIANT_LOWER} PRIVATE XMUL_RADIX52)
target_link_options(xmul4.test_${SVARIANT_LOWER} PRIVATE -Wl,--wrap=fp2_batched_inv)
