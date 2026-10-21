include(${PROJECT_SOURCE_DIR}/.cmake/VectorTests.cmake)
set(EC_TEST_DIR ${PROJECT_SOURCE_DIR}/src/ec/avx512/test)
set(EC_CHECK curve-correctness_${SVARIANT_LOWER})
set(EC_BENCH curve-bench_${SVARIANT_LOWER})
string(REGEX REPLACE "^poke_lvl" "" EC_LEVEL "${SVARIANT_LOWER}")
add_executable(${EC_CHECK} ${EC_TEST_DIR}/curve-correctness.c)
add_executable(${EC_BENCH} ${EC_TEST_DIR}/curve-bench.c)
foreach(TARGET ${EC_CHECK} ${EC_BENCH})
    target_include_directories(${TARGET} PRIVATE
        ${EC_TEST_DIR} ${INC_GF} ${INC_GF_${SVARIANT_UPPER}} ${INC_COMMON}
        ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_INTBIG} ${INC_QUATERNION}
        ${INC_EC} ${INC_EC_VEC} ${INC_PUBLIC} ${INC_GF_R51_OPT}
        ${INC_GF_OPT} ${INC_GF_VEC_POKE_LVL1} ${INC_GF_VEC_POKE_LVL3} ${INC_GF_VEC_POKE_LVL5})
    target_compile_definitions(${TARGET} PRIVATE POKE_TEST_LEVEL=${EC_LEVEL})
    target_link_libraries(${TARGET} ${LIB_EC_${SVARIANT_UPPER}} ${LIB_GF_${SVARIANT_UPPER}}
        ${LIB_INTBIG} ${LIB_QUATERNION} ${GMP} poke_common_sys)
endforeach()
target_link_options(${EC_CHECK} PRIVATE -Wl,--wrap=fp2_batched_inv)

if(EC_LEVEL EQUAL 5)
    set(EC_RANGE_RENAMES
        cladder_4x1x2x1w=bound_cladder4x1x2x1w
        cubical_ladder2x4x1x1w=bound_cubicalladder2x4x1x1w
        ladder2x_direct_2x1x4x1w=bound_ladder2xdirect2x1x4x1w
        ladder3pt_2x4x1x1w=bound_ladder3pt2x4x1x1w
        ladder_8x1x1x1w=bound_ladder8x1x1x1w
        lift_point_from_y_and_next_4x2x1w=bound_lift
        recover_y_from_p_and_pmQ_2x4x1w=bound_recover
        swap_points_2x4x1x1w=bound_swappoints2x4x1x1w
        vec_biscalar_8x1w=bound_vecbiscalar8x1w
        vec_biscalar_8x1w_precomputed=bound_biscalar_precomp
        vxadd_2x4x1x1w=bound_vxadd2x4x1x1w
        xADD_2x4x1x1w=bound_xadd2x4x1x1w
        xADD_4x1x2x1w=bound_xadd4x1x2x1w
        xADD_4x2x1x1w=bound_xadd4x2x1x1w
        xADD_8x1x1x1w=bound_xadd8x1x1x1w
        xDBLADD_2x4x1x1w=bound_xdbladd2x4x1x1w
        xDBLADD_4x1x2x1w=bound_xdbladd4x1x2x1w
        xDBLADD_4x2x1x1w=bound_xdbladd4x2x1x1w
        xDBLMUL_1x4x2x1w=bound_xdblmul1x4x2x1w
        xDBLMUL_1x4x2x1w_package=bound_xdbmul_package
        xDBLMUL_1x4x2x1w_prepare=bound_xdbmul_prepare1
        xDBLMUL_2x4x1x1w=bound_xdblmul2x4x1x1w
        xDBLMUL_2x4x1x1w_prepare=bound_xdbmul_prepare2
        xDBLMUL_4x1x2x1w=bound_xdblmul4x1x2x1w
        xDBLMUL_4x2x1x1w=bound_xdblmul4x2x1x1w
        xDBLMUL_8x1x1x1w=bound_xdblmul8x1x1x1w
        xDBL_4x1x2x1w=bound_xdbl4x1x2x1w
        xDBL_4x2x1x1w=bound_xdbl4x2x1x1w
        xDBL_8x1x1x1w=bound_xdbl8x1x1x1w
        xDBL_E0_8x1x1x1w=bound_xdble08x1x1x1w
        xMUL_2x4x1x1w=bound_xmul2x4x1x1w
        xMUL_4x1x2x1w=bound_xmul4x1x2x1w
        xMUL_4x2x1x1w=bound_xmul4x2x1x1w
        xMUL_8x1x1x1w=bound_xmul8x1x1x1w
        xMULv3_4x1x2x1w=bound_xmulv34x1x2x1w
    )
    poke_test_part(${EC_CHECK} range SOURCES ${EC_TEST_DIR}/curve-correctness.c
        DEFINITIONS EC_RANGE=1 ${EC_RANGE_RENAMES})
endif()
add_test(NAME ${EC_CHECK} COMMAND ${EC_CHECK} --loops 2)
add_test(NAME ${EC_BENCH} COMMAND ${EC_BENCH} --all 3 2)
set_tests_properties(${EC_CHECK} PROPERTIES LABELS "ec;${SVARIANT_LOWER};vector;correctness;range;opt")
set_tests_properties(${EC_BENCH} PROPERTIES LABELS "ec;${SVARIANT_LOWER};vector;benchmark;opt")
