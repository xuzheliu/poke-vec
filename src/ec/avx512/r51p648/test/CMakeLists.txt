add_compile_definitions(POKE_TEST_LEVEL=3)

set(EC_POKE_LVL3_TEST_INCLUDE_DIRS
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
    ${INC_GF_VEC_POKE_LVL3}
)

set(EC_POKE_LVL3_TEST_LIBS
    ${LIB_EC_${SVARIANT_UPPER}}
    ${LIB_GF_${SVARIANT_UPPER}}
    ${LIB_INTBIG}
    ${LIB_QUATERNION}
    ${GMP}
    poke_common_sys
)

function(ec_poke_lvl3_add_test TEST_NAME SOURCE_FILE)
    set(TEST_TARGET ${TEST_NAME}_${SVARIANT_LOWER})

    add_executable(${TEST_TARGET} ${SOURCE_FILE})
    target_include_directories(${TEST_TARGET} PRIVATE ${EC_POKE_LVL3_TEST_INCLUDE_DIRS})
    target_link_libraries(${TEST_TARGET} ${EC_POKE_LVL3_TEST_LIBS})

    add_test(NAME ${TEST_TARGET} COMMAND ${TEST_TARGET} ${ARGN})
    set_tests_properties(${TEST_TARGET} PROPERTIES LABELS "ec;poke_lvl3;vector;opt")
endfunction()

ec_poke_lvl3_add_test(curve-correctness.test ${PROJECT_SOURCE_DIR}/src/ec/avx512/test/curve-correctness-test.c)
target_compile_definitions(curve-correctness.test_${SVARIANT_LOWER} PRIVATE
    $<$<CONFIG:Debug>:VEC3_ISOG_TRACE=1>
)

set(CURVE_BENCH_TARGET curve-bench_${SVARIANT_LOWER})
add_executable(${CURVE_BENCH_TARGET} ${PROJECT_SOURCE_DIR}/src/ec/avx512/test/curve-bench.c)
target_include_directories(${CURVE_BENCH_TARGET} PRIVATE ${EC_POKE_LVL3_TEST_INCLUDE_DIRS} ${INC_GF_OPT})
target_link_libraries(${CURVE_BENCH_TARGET} ${EC_POKE_LVL3_TEST_LIBS})

# Projective eight-lane multiplication must not normalize through scalar inversion.
ec_poke_lvl3_add_test(xmul8.test ${PROJECT_SOURCE_DIR}/src/ec/avx512/test/xmul8-test.c)
target_link_options(xmul8.test_${SVARIANT_LOWER} PRIVATE -Wl,--wrap=fp2_batched_inv)

ec_poke_lvl3_add_test(xmul4.test ${PROJECT_SOURCE_DIR}/src/ec/avx512/test/xmul4-test.c)
target_link_options(xmul4.test_${SVARIANT_LOWER} PRIVATE -Wl,--wrap=fp2_batched_inv)

ec_poke_lvl3_add_test(xdbladd4.test ${PROJECT_SOURCE_DIR}/src/ec/avx512/test/xdbladd4-test.c)
ec_poke_lvl3_add_test(xmul4-packed.test ${PROJECT_SOURCE_DIR}/src/ec/avx512/test/xmul4-test.c)
target_compile_definitions(xmul4-packed.test_${SVARIANT_LOWER} PRIVATE XMUL_PACKED=1)
target_link_options(xmul4-packed.test_${SVARIANT_LOWER} PRIVATE -Wl,--wrap=fp2_batched_inv)
