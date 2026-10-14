add_compile_definitions(POKE_TEST_LEVEL=1)

set(POKE_VECTOR_TEST_DIR ${PROJECT_SOURCE_DIR}/src/poke/avx512/test)

set(POKE_LVL1_TEST_INCLUDE_DIRS
    ${INC_POKE}
    ${INC_POKE_${SVARIANT_UPPER}}
    ${INC_EC}
    ${INC_EC_VEC}
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_R51_OPT}
    ${INC_GF_OPT}
    ${INC_INTBIG}
    ${INC_QUATERNION}
    ${INC_ID2ISO}
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_HD}
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${POKE_VECTOR_TEST_DIR}
    ${INC_PUBLIC}
    ${PROJECT_SOURCE_DIR}/src/hd/ref/include
    ${INC_GF_VEC_POKE_LVL1}
)

set(POKE_LVL1_TEST_LIBS
    ${LIB_POKE_${SVARIANT_UPPER}}
    ${LIB_EC_${SVARIANT_UPPER}}
    ${LIB_GF_${SVARIANT_UPPER}}
    ${LIB_ID2ISO_${SVARIANT_UPPER}}
    ${LIB_HD_${SVARIANT_UPPER}}
    ${LIB_INTBIG}
    ${GMP}
    poke_common_sys
)

function(poke_lvl1_add_ref_test TEST_NAME SOURCE_FILE)
    set(TEST_TARGET ${TEST_NAME}_${SVARIANT_LOWER})

    add_executable(${TEST_TARGET} ${POKEX_REF_DIR}/test/${SOURCE_FILE})
    target_include_directories(${TEST_TARGET} PRIVATE ${POKE_LVL1_TEST_INCLUDE_DIRS})
    target_link_libraries(${TEST_TARGET} ${POKE_LVL1_TEST_LIBS})

    add_test(NAME ${TEST_TARGET} COMMAND ${TEST_TARGET} ${ARGN})
endfunction()

function(poke_lvl1_add_opt_test TEST_NAME SOURCE_FILE)
    set(TEST_TARGET ${TEST_NAME}_${SVARIANT_LOWER})

    add_executable(${TEST_TARGET} ${SOURCE_FILE})
    target_include_directories(${TEST_TARGET} PRIVATE ${POKE_LVL1_TEST_INCLUDE_DIRS})
    target_link_libraries(${TEST_TARGET} ${POKE_LVL1_TEST_LIBS})

    add_test(NAME ${TEST_TARGET} COMMAND ${TEST_TARGET} ${ARGN})
endfunction()

function(poke_lvl1_set_test_labels TEST_NAME LABELS)
    set_tests_properties(${TEST_NAME}_${SVARIANT_LOWER} PROPERTIES LABELS "${LABELS}")
endfunction()

poke_lvl1_add_ref_test(poke-test poke-test.c)
poke_lvl1_set_test_labels(poke-test "poke;poke_lvl1;smoke;opt")

poke_lvl1_add_ref_test(poke-kem-test poke-kem-test.c 100)
poke_lvl1_set_test_labels(poke-kem-test "poke;poke_lvl1;kem;opt")

if(NOT MSVC)
    poke_lvl1_add_ref_test(poke-vector-benefit-bench
        poke-vector-benefit-bench.c 1)
    target_include_directories(
        poke-vector-benefit-bench_${SVARIANT_LOWER} PRIVATE ${INC_KLPT})
    target_compile_definitions(
        poke-vector-benefit-bench_${SVARIANT_LOWER} PRIVATE
        POKE_BENCH_IMPL="vector"
        POKE_BENCH_LEVEL="${SVARIANT_LOWER}")
    target_link_options(poke-vector-benefit-bench_${SVARIANT_LOWER} PRIVATE
        -Wl,--wrap=represent_integer
        -Wl,--wrap=ec_curve_to_basis_5
        -Wl,--wrap=ec_curve_to_basis_35)
    poke_lvl1_set_test_labels(poke-vector-benefit-bench
        "poke;poke_lvl1;benchmark;vector;opt")
endif()

if(POKE_COMPONENT_PROFILE AND NOT MSVC)
    poke_lvl1_add_ref_test(poke-component-profile
        poke-component-profile.c 1)
    target_include_directories(
        poke-component-profile_${SVARIANT_LOWER} PRIVATE ${INC_KLPT} ${INC_HD_OPT})
    target_compile_definitions(
        poke-component-profile_${SVARIANT_LOWER} PRIVATE
        POKE_COMPONENT_PROFILE=1
        POKE_COMPONENT_PROFILE_VECTOR=1
        POKE_COMPONENT_PROFILE_LVL1=1
        POKE_COMPONENT_PROFILE_IMPL="vector"
        POKE_COMPONENT_PROFILE_LEVEL="${SVARIANT_LOWER}")
    target_link_options(poke-component-profile_${SVARIANT_LOWER} PRIVATE
        -Wl,--wrap=represent_integer
        -Wl,--wrap=vec_3isog_strategy
        -Wl,--wrap=theta_chain_run51
        -Wl,--wrap=ec_curve_to_basis_5
        -Wl,--wrap=ec_curve_to_basis_35
        -Wl,--wrap=ec_dlog_weil_5_pairing_parallel_51
        -Wl,--wrap=ec_dlog_weil_35_pairing_parallel_51
        -Wl,--wrap=xMUL_2x4x1x1w
        -Wl,--wrap=xMUL_4x2x1x1w
        -Wl,--wrap=xMUL_8x1x1x1w
        -Wl,--wrap=xDBLMUL_1x4x2x1w_package
        -Wl,--wrap=xDBLMUL_1x4x2x1w
        -Wl,--wrap=xDBLMUL_2x4x1x1w
        -Wl,--wrap=vec_biscalar_8x1w
        -Wl,--wrap=ladder3pt_2x4x1x1w
        -Wl,--wrap=ibz_invmod
        -Wl,--wrap=SHAKE256)
    poke_lvl1_set_test_labels(poke-component-profile
        "poke;poke_lvl1;benchmark;component-profile;vector;opt")
endif()

# Protocol-shaped vector regression tests with scalar oracles.
poke_lvl1_add_opt_test(xmul-4way-protocol.test ${POKE_VECTOR_TEST_DIR}/xmul-4way-protocol-test.c 1)
poke_lvl1_set_test_labels(xmul-4way-protocol.test "poke;poke_lvl1;vector;ec-protocol-shaped;opt")

poke_lvl1_add_opt_test(poke-vxadd-xadd.test ${POKE_VECTOR_TEST_DIR}/poke-vxadd-xadd-test.c)
poke_lvl1_set_test_labels(poke-vxadd-xadd.test "poke;poke_lvl1;vector;ec-protocol-shaped;opt")

poke_lvl1_add_opt_test(poke-encrypt-tail.test ${POKE_VECTOR_TEST_DIR}/poke-encrypt-tail-test.c 6)
target_sources(poke-encrypt-tail.test_${SVARIANT_LOWER} PRIVATE ${POKE_VECTOR_TEST_DIR}/poke-encrypt-tail-cases.c)
poke_lvl1_set_test_labels(poke-encrypt-tail.test "poke;poke_lvl1;vector;encrypt-tail;opt")

poke_lvl1_add_opt_test(xdbmul-protocol-input.test ${POKE_VECTOR_TEST_DIR}/xdbmul-protocol-input-test.c 3)
if(NOT MSVC)
    target_link_options(xdbmul-protocol-input.test_${SVARIANT_LOWER} PRIVATE
        -Wl,--wrap=xDBLMUL_1x4x2x1w_package
        -Wl,--wrap=xDBLMUL_2x4x1x1w
    )
endif()
poke_lvl1_set_test_labels(xdbmul-protocol-input.test "poke;poke_lvl1;vector;ec-protocol-shaped;opt")

poke_lvl1_add_opt_test(cubical-postmix-protocol-input.test ${POKE_VECTOR_TEST_DIR}/cubical-postmix-protocol-input-test.c 2)
if(NOT MSVC)
    target_link_options(cubical-postmix-protocol-input.test_${SVARIANT_LOWER} PRIVATE
        -Wl,--wrap=cubical_ladder2x4x1x1w
    )
endif()
poke_lvl1_set_test_labels(cubical-postmix-protocol-input.test "poke;poke_lvl1;vector;ec-protocol-shaped;opt")

if(NOT MSVC)
    set(TATE_DLOG_BENCH tate-dlog-bench_${SVARIANT_LOWER})
    set(TATE_DLOG_BENCH_LIBS ${POKE_LVL1_TEST_LIBS})
    list(REMOVE_ITEM TATE_DLOG_BENCH_LIBS poke_common_sys)
    list(APPEND TATE_DLOG_BENCH_LIBS poke_common_test)
    add_executable(${TATE_DLOG_BENCH}
        ${PROJECT_SOURCE_DIR}/src/poke/avx512/test/tate-dlog-bench.c
    )
    target_include_directories(${TATE_DLOG_BENCH} PRIVATE ${POKE_LVL1_TEST_INCLUDE_DIRS})
    target_link_libraries(${TATE_DLOG_BENCH} ${TATE_DLOG_BENCH_LIBS})
    target_link_options(${TATE_DLOG_BENCH} PRIVATE
        -Wl,--wrap=ec_dlog_weil_5_pairing_parallel_51
        -Wl,--wrap=ec_dlog_weil_35_pairing_parallel_51
    )
    add_test(NAME ${TATE_DLOG_BENCH} COMMAND ${TATE_DLOG_BENCH} 3)
    set_tests_properties(${TATE_DLOG_BENCH} PROPERTIES
        LABELS "poke;poke_lvl1;vector;pairing-dlog;benchmark;opt"
    )
endif()

poke_lvl1_add_opt_test(poke-encrypt-full-diff.test ${POKE_VECTOR_TEST_DIR}/poke-encrypt-full-diff.c 1)
poke_lvl1_set_test_labels(poke-encrypt-full-diff.test "poke;poke_lvl1;vector;full-differential;opt")

# Test helper self-check used by the protocol-shaped vector tests.
poke_lvl1_add_opt_test(poke-encrypt-comparison.test ${POKE_VECTOR_TEST_DIR}/poke-encrypt-comparison.c 1)
poke_lvl1_set_test_labels(poke-encrypt-comparison.test "poke;poke_lvl1;test-helper;opt")

set(VEC3ISOG_COMPARE_RENAMES
    "xDBL_4x1x2x1w=xDBL_4x1x2x1w_ecx_compare"
    "xADD_4x1x2x1w=xADD_4x1x2x1w_ecx_compare"
    "xADD_4x2x1x1w=xADD_4x2x1x1w_ecx_compare"
    "xDBL_4x2x1x1w=xDBL_4x2x1x1w_ecx_compare"
    "xMUL_4x1x2x1w=xMUL_4x1x2x1w_ecx_compare"
    "xMULv3_4x1x2x1w=xMULv3_4x1x2x1w_ecx_compare"
    "xDBLADD_4x1x2x1w=xDBLADD_4x1x2x1w_ecx_compare"
    "xDBLMUL_4x1x2x1w=xDBLMUL_4x1x2x1w_ecx_compare"
    "xDBLMUL_4x2x1x1w=xDBLMUL_4x2x1x1w_ecx_compare"
    "xADD_8x1x1x1w=xADD_8x1x1x1w_ecx_compare"
    "xDBL_8x1x1x1w=xDBL_8x1x1x1w_ecx_compare"
    "xDBL_E0_8x1x1x1w=xDBL_E0_8x1x1x1w_ecx_compare"
    "xDBLMUL_8x1x1x1w=xDBLMUL_8x1x1x1w_ecx_compare"
    "xMUL_8x1x1x1w=xMUL_8x1x1x1w_ecx_compare"
    "vec_biscalar_8x1w=vec_biscalar_8x1w_ecx_compare"
    "vec_biscalar_8x1w_precomputed=vec_biscalar_8x1w_precomputed_ecx_compare"
    "cubical_ladder2x4x1x1w=cubical_ladder2x4x1x1w_ecx_compare"
    "cubical_ladder2x_fused_2x4x1x1w=cubical_ladder2x_fused_2x4x1x1w_ecx_compare"
    "cubical_ladder2x_mixed_2x4x1x1w=cubical_ladder2x_mixed_2x4x1x1w_ecx_compare"
    "xDBLADD_2x4x1x1w=xDBLADD_2x4x1x1w_ecx_compare"
    "xDBLADD_2x4x1x1w_trace=xDBLADD_2x4x1x1w_trace_ecx_compare"
    "xADD_2x4x1x1w=xADD_2x4x1x1w_ecx_compare"
    "vxadd_2x4x1x1w=vxadd_2x4x1x1w_ecx_compare"
    "swap_points_2x4x1x1w=swap_points_2x4x1x1w_ecx_compare"
    "ladder3pt_2x4x1x1w=ladder3pt_2x4x1x1w_ecx_compare"
    "lift_point_from_y_and_next_4x2x1w=lift_point_from_y_and_next_4x2x1w_ecx_compare"
    "recover_y_from_p_and_pmQ_2x4x1w=recover_y_from_p_and_pmQ_2x4x1w_ecx_compare"
    "xDBLMUL_2x4x1x1w_prepare=xDBLMUL_2x4x1x1w_prepare_ecx_compare"
    "xDBLMUL_1x4x2x1w_package=xDBLMUL_1x4x2x1w_package_ecx_compare"
    "xDBLMUL_1x4x2x1w_prepare=xDBLMUL_1x4x2x1w_prepare_ecx_compare"
    "xDBLMUL_1x4x2x1w=xDBLMUL_1x4x2x1w_ecx_compare"
    "xDBLMUL_2x4x1x1w=xDBLMUL_2x4x1x1w_ecx_compare"
    "xMUL_2x4x1x1w=xMUL_2x4x1x1w_ecx_compare"
    "get_3_isog_1x2x2x2w=get_3_isog_1x2x2x2w_ecx_compare"
    "get3isog_trace_prefix=get3isog_trace_prefix_ecx_compare"
    "get3isog_trace_tail=get3isog_trace_tail_ecx_compare"
    "xTPL_1x2x2x2w=xTPL_1x2x2x2w_ecx_compare"
    "xtpl_stage1681_trace=xtpl_stage1681_trace_ecx_compare"
    "xTPLe=xTPLe_ecx_compare"
    "eval_3_isog_1x2x2x2w=eval_3_isog_1x2x2x2w_ecx_compare"
    "eval_3_isog_2x2x2x1w=eval_3_isog_2x2x2x1w_ecx_compare"
    "eval_3_isog_4x2x1x1w=eval_3_isog_4x2x1x1w_ecx_compare"
    "eval_3_isog_8x1x1x1w=eval_3_isog_8x1x1x1w_ecx_compare"
    "eval3isog_trace=eval3isog_trace_ecx_compare"
    "vec3isog_lazy_contract_trace=vec3isog_lazy_contract_trace_ecx_compare"
    "vec_3isog=vec_3isog_ecx_compare"
    "vec_3isog_strategy=vec_3isog_strategy_ecx_compare"
)

set(VEC3ISOG_COMPARE_SOURCES
    ${EC_VEC_ECX_DIR}/curve.c
    ${EC_VEC_ECX_DIR}/cubical_ladder_vec.c
    ${EC_VEC_ECX_DIR}/vec3isog.c
)

add_executable(vec3isog-protocol-diff.test_${SVARIANT_LOWER}
    ${PROJECT_SOURCE_DIR}/src/ec/avx512/test/vec3isog-protocol-diff-test.c
    ${VEC3ISOG_COMPARE_SOURCES}
)

set_source_files_properties(${VEC3ISOG_COMPARE_SOURCES} PROPERTIES
    COMPILE_DEFINITIONS "${VEC3ISOG_COMPARE_RENAMES}"
)

target_compile_definitions(vec3isog-protocol-diff.test_${SVARIANT_LOWER} PRIVATE
    VEC3ISOG_TEST_DUAL=1
)
target_include_directories(vec3isog-protocol-diff.test_${SVARIANT_LOWER} PRIVATE
    ${POKE_LVL1_TEST_INCLUDE_DIRS}
)
target_link_libraries(vec3isog-protocol-diff.test_${SVARIANT_LOWER}
    ${POKE_LVL1_TEST_LIBS}
)

add_test(NAME vec3isog-protocol-diff.test_${SVARIANT_LOWER}
    COMMAND vec3isog-protocol-diff.test_${SVARIANT_LOWER} --fixture-only
)
set_tests_properties(vec3isog-protocol-diff.test_${SVARIANT_LOWER} PROPERTIES
    LABELS "ec;poke_lvl1;vector;protocol-shaped;opt"
)

poke_lvl1_add_opt_test(xmul8-protocol.test ${PROJECT_SOURCE_DIR}/src/poke/avx512/test/xmul8-protocol-test.c)
target_link_options(xmul8-protocol.test_${SVARIANT_LOWER} PRIVATE -Wl,--wrap=xMUL_8x1x1x1w
    -Wl,--wrap=xMUL_4x2x1x1w -Wl,--wrap=xMUL_2x4x1x1w)
poke_lvl1_set_test_labels(xmul8-protocol.test "poke;poke_lvl1;vector;ec-protocol-shaped;opt")

# Compare batch alternatives and check production Decrypt dispatch.
poke_lvl1_add_opt_test(xmul-batch.test ${PROJECT_SOURCE_DIR}/src/poke/avx512/test/xmul-batch-test.c)
target_link_options(xmul-batch.test_${SVARIANT_LOWER} PRIVATE
    -Wl,--wrap=xMUL_8x1x1x1w -Wl,--wrap=xMUL_2x4x1x1w -Wl,--wrap=xMUL_4x2x1x1w)
poke_lvl1_set_test_labels(xmul-batch.test "poke;poke_lvl1;vector;ec-protocol-shaped;range;opt")

# Exercise raw lazy ranges and the tripling oracle across the torsion boundary.
foreach(VEC3_MODE IN ITEMS lazy-contract xtple-compare=extended)
    string(REPLACE "=" "-" VEC3_TEST_NAME "${VEC3_MODE}")
    add_test(NAME vec3isog-${VEC3_TEST_NAME}.test_${SVARIANT_LOWER}
        COMMAND vec3isog-protocol-diff.test_${SVARIANT_LOWER} --${VEC3_MODE})
    set_tests_properties(vec3isog-${VEC3_TEST_NAME}.test_${SVARIANT_LOWER}
        PROPERTIES LABELS "ec;${SVARIANT_LOWER};vector;correctness;range;opt")
endforeach()
