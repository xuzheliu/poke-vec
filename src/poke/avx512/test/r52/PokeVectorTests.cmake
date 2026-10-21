set(PK_TEST_DIR ${PROJECT_SOURCE_DIR}/src/poke/avx512/test/r52)
set(PK_OTHER poke-other_${SVARIANT_LOWER})
string(REGEX REPLACE "^poke_lvl" "" POKE_TEST_LEVEL "${SVARIANT_LOWER}")
add_executable(${PK_OTHER} ${PK_TEST_DIR}/poke-other.c ${POKEX_REF_DIR}/test/poke-other.c)
target_include_directories(${PK_OTHER} PRIVATE
    ${PK_TEST_DIR} ${INC_POKE} ${INC_POKE_${SVARIANT_UPPER}} ${INC_EC} ${INC_EC_VEC}
    ${INC_GF} ${INC_GF_${SVARIANT_UPPER}} ${INC_GF_R51_OPT} ${INC_GF_OPT}
    ${INC_GF_VEC_POKE_LVL1} ${INC_GF_VEC_POKE_LVL3} ${INC_GF_VEC_POKE_LVL5}
    ${INC_INTBIG} ${INC_QUATERNION} ${INC_ID2ISO} ${INC_KLPT} ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_HD} ${INC_HD_OPT} ${INC_PUBLIC}
    ${PROJECT_SOURCE_DIR}/src/hd/ref/include)
target_compile_definitions(${PK_OTHER} PRIVATE
    POKE_TEST_LIBRARY=1 POKE_TEST_LEVEL=${POKE_TEST_LEVEL}
    POKE_BENCH_IMPL="vector" POKE_BENCH_LEVEL="${SVARIANT_LOWER}")
target_link_libraries(${PK_OTHER} ${LIB_POKE_${SVARIANT_UPPER}} ${LIB_EC_${SVARIANT_UPPER}}
    ${LIB_GF_${SVARIANT_UPPER}} ${LIB_ID2ISO_${SVARIANT_UPPER}} ${LIB_HD_${SVARIANT_UPPER}}
    ${LIB_KLPT_${SVARIANT_UPPER}} ${LIB_QUATERNION} ${LIB_INTBIG} ${GMP} poke_common_test)
set(PK_WRAPS xDBLMUL_1x4x2x1w_package xDBLMUL_2x4x1x1w)
if(POKE_TEST_RADIX52)
    target_compile_definitions(${PK_OTHER} PRIVATE POKE_TEST_RADIX52=1)
    list(APPEND PK_WRAPS cubical_ladder2x_2x4x1x1w)
else()
    list(APPEND PK_WRAPS cubical_ladder2x4x1x1w
        xMUL_2x4x1x1w xMUL_4x2x1x1w xMUL_8x1x1x1w)
    if(POKE_TEST_LEVEL EQUAL 5)
        list(APPEND PK_WRAPS vec_biscalar_8x1w)
    else()
        list(APPEND PK_WRAPS ec_dlog_weil_35_pairing_parallel_51 ec_dlog_weil_5_pairing_parallel_51)
    endif()
endif()
list(REMOVE_DUPLICATES PK_WRAPS)
foreach(SYMBOL IN LISTS PK_WRAPS)
    target_link_options(${PK_OTHER} PRIVATE -Wl,--wrap=${SYMBOL})
endforeach()
add_test(NAME ${PK_OTHER} COMMAND ${PK_OTHER} --case correctness)
set_tests_properties(${PK_OTHER} PROPERTIES LABELS "poke;${SVARIANT_LOWER};vector;correctness;regression;opt")
get_target_property(PK_INCLUDES ${PK_OTHER} INCLUDE_DIRECTORIES)
get_target_property(PK_LIBRARIES ${PK_OTHER} LINK_LIBRARIES)
set(PK_TEST poke-test_${SVARIANT_LOWER})
add_executable(${PK_TEST} ${POKEX_REF_DIR}/test/poke-test.c)
target_include_directories(${PK_TEST} PRIVATE ${PK_INCLUDES})
target_link_libraries(${PK_TEST} ${PK_LIBRARIES})
add_test(NAME ${PK_TEST} COMMAND ${PK_TEST} 1)
set_tests_properties(${PK_TEST} PROPERTIES LABELS "poke;${SVARIANT_LOWER};vector;correctness;opt")
foreach(KIND warmup vecbenefit)
    set(PK_BENCH poke-${KIND}_${SVARIANT_LOWER})
    add_executable(${PK_BENCH} ${POKEX_REF_DIR}/test/poke-${KIND}.c)
    target_include_directories(${PK_BENCH} PRIVATE ${PK_INCLUDES})
    target_link_libraries(${PK_BENCH} ${PK_LIBRARIES})
    target_compile_definitions(${PK_BENCH} PRIVATE
        POKE_BENCH_IMPL="vector" POKE_BENCH_LEVEL="${SVARIANT_LOWER}")
    add_test(NAME ${PK_BENCH} COMMAND ${PK_BENCH} 1)
    set_tests_properties(${PK_BENCH} PROPERTIES LABELS "poke;${SVARIANT_LOWER};vector;benchmark;opt")
endforeach()
target_link_options(poke-vecbenefit_${SVARIANT_LOWER} PRIVATE
    -Wl,--wrap=represent_integer
    -Wl,--wrap=ec_curve_to_basis_5 -Wl,--wrap=ec_curve_to_basis_35)
if(POKE_COMPONENT_PROFILE AND NOT POKE_TEST_RADIX52)
    set(PK_PROFILE poke-profile_${SVARIANT_LOWER})
    add_executable(${PK_PROFILE} ${POKEX_REF_DIR}/test/poke-profile.c)
    target_include_directories(${PK_PROFILE} PRIVATE ${PK_INCLUDES})
    target_link_libraries(${PK_PROFILE} ${PK_LIBRARIES})
    target_compile_definitions(${PK_PROFILE} PRIVATE
        POKE_COMPONENT_PROFILE=1 POKE_COMPONENT_PROFILE_VECTOR=1
        POKE_COMPONENT_PROFILE_LVL1=$<STREQUAL:${POKE_TEST_LEVEL},1>
        POKE_COMPONENT_PROFILE_IMPL="vector" POKE_COMPONENT_PROFILE_LEVEL="${SVARIANT_LOWER}")
    set(PK_WRAPS SHAKE256 represent_integer ec_curve_to_basis_5 ec_curve_to_basis_35
        ibz_invmod ladder3pt_2x4x1x1w vec_3isog_strategy vec_biscalar_8x1w
        xDBLMUL_1x4x2x1w_package xDBLMUL_1x4x2x1w xDBLMUL_2x4x1x1w
        xMUL_2x4x1x1w xMUL_4x2x1x1w xMUL_8x1x1x1w
        ec_dlog_weil_35_pairing_parallel_51 ec_dlog_weil_5_pairing_parallel_51)
    if(POKE_TEST_LEVEL EQUAL 1)
        list(APPEND PK_WRAPS theta_chain_run51)
    endif()
    foreach(SYMBOL IN LISTS PK_WRAPS)
        target_link_options(${PK_PROFILE} PRIVATE -Wl,--wrap=${SYMBOL})
    endforeach()
    add_test(NAME ${PK_PROFILE} COMMAND ${PK_PROFILE} 1)
    set_tests_properties(${PK_PROFILE} PROPERTIES LABELS "poke;${SVARIANT_LOWER};vector;profile;opt")
endif()
