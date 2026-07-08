set(GF_REF_DIR ${PROJECT_SOURCE_DIR}/src/gf/ref)
set(GFX_DIR ${GF_REF_DIR}/gfx)
set(GF_OPT_DIR ${PROJECT_SOURCE_DIR}/src/gf/r52p431)
set(INC_GF ${GF_REF_DIR}/include CACHE INTERNAL "Reference GF public include directory")
set(INC_GF_OPT ${GF_OPT_DIR}/include CACHE INTERNAL "Optimized field helper include directory")
set(INC_GF_R51_OPT ${CMAKE_CURRENT_SOURCE_DIR} CACHE INTERNAL "POKE lvl5 RADIX-51 field include directory")
set(INC_GF_VEC_POKE_LVL1 ${CMAKE_CURRENT_SOURCE_DIR} CACHE INTERNAL "RADIX-51 compatibility include directory")

set(SVARIANT poke_lvl5)
set(SVARIANT_UPPER POKE_LVL5)
set(SVARIANT_LOWER poke_lvl5)
set(LIB_GF_${SVARIANT_UPPER} poke_gf_${SVARIANT} CACHE INTERNAL "LIB")
set(INC_GF_${SVARIANT_UPPER} ${CMAKE_CURRENT_SOURCE_DIR} CACHE INTERNAL "INC")

add_library(${LIB_GF_${SVARIANT_UPPER}}
    ${GFX_DIR}/fp.c
    ${GFX_DIR}/fp2.c
    ${GFX_DIR}/mp.c
    ${GF_REF_DIR}/${SVARIANT}/fp_p863.c
    fp863_r51_vec.c
    fp2_r51_vec.c
    fp2_51.c
)
target_include_directories(${LIB_GF_${SVARIANT_UPPER}} PRIVATE
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_GF}
    ${INC_GF_OPT}
    ${INC_GF_R51_OPT}
    ${INC_PUBLIC}
)
target_compile_options(${LIB_GF_${SVARIANT_UPPER}} PRIVATE ${C_OPT_FLAGS})

set(GF_R51_TEST_DIR ${GF_REF_DIR}/poke_lvl1/test)

function(add_r51_gf_test TEST_NAME TEST_SOURCE)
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
    if(TEST_NAME STREQUAL "fp2_51_lazy_range")
        target_compile_definitions(poke_test_gf_${SVARIANT_LOWER}_${TEST_NAME} PRIVATE
            FP2_R51_VEC_SOURCE="${CMAKE_CURRENT_SOURCE_DIR}/fp2_r51_vec.c")
    endif()
    add_test(poke_test_gf_${SVARIANT_LOWER}_${TEST_NAME}
        poke_test_gf_${SVARIANT_LOWER}_${TEST_NAME} 32)
endfunction()

add_r51_gf_test(fp8_51_vec_scalar test_fp8_51_vec_scalar.c)
add_r51_gf_test(fp8_51_rdcsgn test_fp8_51_rdcsgn.c)
add_r51_gf_test(fp4_51_rdcsgn test_fp4_51_rdcsgn.c)
add_r51_gf_test(fp2_51_vec_scalar test_fp2_51_vec_scalar.c)
add_r51_gf_test(fp2_51_scalar test_fp2_51_scalar.c)
add_r51_gf_test(fp2_51_lazy_range test_fp2_51_lazy_range.c)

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
