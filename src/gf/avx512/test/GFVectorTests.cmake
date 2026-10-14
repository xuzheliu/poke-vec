function(poke_add_r51_gf_test TEST_NAME TEST_SOURCE)
    set(GF_R51_TEST_DIR ${CMAKE_CURRENT_FUNCTION_LIST_DIR})
    add_executable(poke_test_gf_${SVARIANT_LOWER}_${TEST_NAME}
        ${GF_R51_TEST_DIR}/${TEST_SOURCE})
    target_link_libraries(poke_test_gf_${SVARIANT_LOWER}_${TEST_NAME}
        ${LIB_GF_${SVARIANT_UPPER}})
    target_include_directories(poke_test_gf_${SVARIANT_LOWER}_${TEST_NAME} PRIVATE
        ${INC_GF}
        ${INC_GF_${SVARIANT_UPPER}}
        ${INC_GF_R51_OPT}
        ${GF_R51_TEST_DIR}
        ${INC_COMMON}
        ${INC_PRECOMP_${SVARIANT_UPPER}}
        ${INC_PUBLIC}
    )
    add_test(NAME poke_test_gf_${SVARIANT_LOWER}_${TEST_NAME}
        COMMAND poke_test_gf_${SVARIANT_LOWER}_${TEST_NAME} ${ARGN})
    set_tests_properties(poke_test_gf_${SVARIANT_LOWER}_${TEST_NAME} PROPERTIES
        LABELS "gf;${SVARIANT_LOWER};vector;correctness;range;opt")
endfunction()

function(poke_add_r51_gf_tests)
    set(GF_R51_TEST_DIR ${CMAKE_CURRENT_FUNCTION_LIST_DIR})
    poke_add_r51_gf_test(fp8_51_vec_scalar test_fp8_51_vec_scalar.c 32)
    poke_add_r51_gf_test(fp2_51_vec_scalar test_fp2_51_vec_scalar.c 32)
    poke_add_r51_gf_test(fp2_sparse test_fp2_sparse.c)

    add_executable(poke_bench_gf_${SVARIANT_LOWER}_fp2_51_vec
        ${GF_R51_TEST_DIR}/bench_fp2_51_vec.c)
    target_link_libraries(poke_bench_gf_${SVARIANT_LOWER}_fp2_51_vec
        ${LIB_GF_${SVARIANT_UPPER}})
    target_include_directories(poke_bench_gf_${SVARIANT_LOWER}_fp2_51_vec PRIVATE
        ${INC_GF}
        ${INC_GF_${SVARIANT_UPPER}}
        ${INC_GF_R51_OPT}
        ${GF_R51_TEST_DIR}
        ${INC_COMMON}
        ${INC_PRECOMP_${SVARIANT_UPPER}}
        ${INC_PUBLIC}
    )
endfunction()
