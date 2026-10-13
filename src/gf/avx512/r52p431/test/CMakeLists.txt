set(GF_VECTOR_TEST_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../../test)

add_executable(poke_bench_gf_${SVARIANT_LOWER}_fp_interfaces ${GF_VECTOR_TEST_DIR}/bench_fp_interfaces.c)
target_link_libraries(poke_bench_gf_${SVARIANT_LOWER}_fp_interfaces ${LIB_EC_${SVARIANT_UPPER}} ${LIB_INTBIG} ${GMP} poke_common_sys ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_bench_gf_${SVARIANT_LOWER}_fp_interfaces PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_VEC_POKE_LVL1}
    ${PROJECT_SOURCE_DIR}/src/ec/avx512/r52p431/include
    ${PROJECT_SOURCE_DIR}/src/ec/ref/include
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)

add_executable(poke_bench_gf_${SVARIANT_LOWER}_fp2_interfaces ${GF_VECTOR_TEST_DIR}/bench_fp2_interfaces.c)
target_link_libraries(poke_bench_gf_${SVARIANT_LOWER}_fp2_interfaces ${LIB_EC_${SVARIANT_UPPER}} ${LIB_INTBIG} ${GMP} poke_common_sys ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_bench_gf_${SVARIANT_LOWER}_fp2_interfaces PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_VEC_POKE_LVL1}
    ${PROJECT_SOURCE_DIR}/src/ec/avx512/r52p431/include
    ${PROJECT_SOURCE_DIR}/src/ec/ref/include
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)

add_executable(poke_test_gf_${SVARIANT_LOWER}_fp2_sparse
    ${GF_VECTOR_TEST_DIR}/test_fp2_sparse.c)
target_link_libraries(poke_test_gf_${SVARIANT_LOWER}_fp2_sparse
    ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_test_gf_${SVARIANT_LOWER}_fp2_sparse PRIVATE
    ${INC_GF} ${INC_GF_${SVARIANT_UPPER}} ${INC_GF_R51_OPT}
    ${INC_GF_VEC_POKE_LVL1} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC})
target_compile_definitions(poke_test_gf_${SVARIANT_LOWER}_fp2_sparse
    PRIVATE POKE_TEST_RADIX52=1)
add_test(poke_test_gf_${SVARIANT_LOWER}_fp2_sparse
    poke_test_gf_${SVARIANT_LOWER}_fp2_sparse)
