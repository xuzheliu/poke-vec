if(POKE_LVL1_GF_BACKEND STREQUAL "r51p431")

add_executable(poke_test_gf_${SVARIANT_LOWER}_fp8_51_vec_scalar test_fp8_51_vec_scalar.c)
target_link_libraries(poke_test_gf_${SVARIANT_LOWER}_fp8_51_vec_scalar ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_test_gf_${SVARIANT_LOWER}_fp8_51_vec_scalar PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_R51_OPT}
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)
add_test(poke_test_gf_${SVARIANT_LOWER}_fp8_51_vec_scalar
    poke_test_gf_${SVARIANT_LOWER}_fp8_51_vec_scalar 32)

add_executable(poke_test_gf_${SVARIANT_LOWER}_fp2_51_vec_scalar test_fp2_51_vec_scalar.c)
target_link_libraries(poke_test_gf_${SVARIANT_LOWER}_fp2_51_vec_scalar ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_test_gf_${SVARIANT_LOWER}_fp2_51_vec_scalar PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_R51_OPT}
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)
add_test(poke_test_gf_${SVARIANT_LOWER}_fp2_51_vec_scalar
    poke_test_gf_${SVARIANT_LOWER}_fp2_51_vec_scalar 32)

add_executable(poke_bench_gf_${SVARIANT_LOWER}_fp2_51_vec bench_fp2_51_vec.c)
target_link_libraries(poke_bench_gf_${SVARIANT_LOWER}_fp2_51_vec ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_bench_gf_${SVARIANT_LOWER}_fp2_51_vec PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_R51_OPT}
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)

elseif(POKE_LVL1_GF_BACKEND STREQUAL "r52p431")

add_executable(poke_bench_gf_${SVARIANT_LOWER}_fp_interfaces bench_fp_interfaces.c)
target_link_libraries(poke_bench_gf_${SVARIANT_LOWER}_fp_interfaces ${LIB_EC_${SVARIANT_UPPER}} ${LIB_INTBIG} ${GMP} poke_common_sys ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_bench_gf_${SVARIANT_LOWER}_fp_interfaces PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_VEC_POKE_LVL1}
    ${PROJECT_SOURCE_DIR}/src/ec/r52p431/include
    ${PROJECT_SOURCE_DIR}/src/ec/ref/include
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)

add_executable(poke_bench_gf_${SVARIANT_LOWER}_fp2_interfaces bench_fp2_interfaces.c)
target_link_libraries(poke_bench_gf_${SVARIANT_LOWER}_fp2_interfaces ${LIB_EC_${SVARIANT_UPPER}} ${LIB_INTBIG} ${GMP} poke_common_sys ${LIB_GF_${SVARIANT_UPPER}})
target_include_directories(poke_bench_gf_${SVARIANT_LOWER}_fp2_interfaces PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_GF_VEC_POKE_LVL1}
    ${PROJECT_SOURCE_DIR}/src/ec/r52p431/include
    ${PROJECT_SOURCE_DIR}/src/ec/ref/include
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)

endif()

if(POKE_LVL1_GF_BACKEND MATCHES "^r(51|52)p431$")
    add_executable(poke_test_gf_${SVARIANT_LOWER}_fp2_sparse test_fp2_sparse.c)
    target_link_libraries(poke_test_gf_${SVARIANT_LOWER}_fp2_sparse
        ${LIB_GF_${SVARIANT_UPPER}})
    target_include_directories(poke_test_gf_${SVARIANT_LOWER}_fp2_sparse PRIVATE
        ${INC_GF} ${INC_GF_${SVARIANT_UPPER}} ${INC_GF_R51_OPT}
        ${INC_GF_VEC_POKE_LVL1} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC})
    if(POKE_LVL1_GF_BACKEND STREQUAL "r52p431")
        target_compile_definitions(poke_test_gf_${SVARIANT_LOWER}_fp2_sparse
            PRIVATE POKE_TEST_RADIX52=1)
    endif()
    add_test(poke_test_gf_${SVARIANT_LOWER}_fp2_sparse
        poke_test_gf_${SVARIANT_LOWER}_fp2_sparse)
endif()
