set(PK_OTHER poke-other_${SVARIANT_LOWER})
add_executable(${PK_OTHER} ${POKEX_DIR}/test/poke-other.c)
target_include_directories(${PK_OTHER} PRIVATE
    ${INC_POKE} ${INC_POKE_${SVARIANT_UPPER}} ${INC_EC} ${INC_GF}
    ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC}
    ${INC_ID2ISO} ${INC_INTBIG} ${INC_KLPT} ${INC_QUATERNION} ${INC_HD})
target_link_libraries(${PK_OTHER}
    ${LIB_POKE_${SVARIANT_UPPER}} ${LIB_ID2ISO_${SVARIANT_UPPER}}
    ${LIB_HD_${SVARIANT_UPPER}} ${LIB_KLPT_${SVARIANT_UPPER}}
    ${GMP} ${LIB_QUATERNION} ${LIB_INTBIG} poke_common_sys)
set(PK_TEST poke-test_${SVARIANT_LOWER})
add_executable(${PK_TEST} ${POKEX_DIR}/test/poke-test.c)
get_target_property(PK_INCLUDES ${PK_OTHER} INCLUDE_DIRECTORIES)
get_target_property(PK_LIBRARIES ${PK_OTHER} LINK_LIBRARIES)
target_include_directories(${PK_TEST} PRIVATE ${PK_INCLUDES})
target_link_libraries(${PK_TEST} ${PK_LIBRARIES})
add_test(NAME ${PK_TEST} COMMAND ${PK_TEST} 1)

if(POKE_MATCHED_BASELINE)
    set(PK_IMPL scalar_matched)
else()
    set(PK_IMPL scalar_public)
endif()
if(POKE_BUILD_TYPE STREQUAL "asm")
    set(PK_IMPL "asm_${PK_IMPL}")
endif()
target_compile_definitions(${PK_OTHER} PRIVATE
    POKE_TEST_MATCHED=$<BOOL:${POKE_MATCHED_BASELINE}>
    POKE_TEST_LEVEL=${POKE_TEST_LEVEL}
    POKE_COMPONENT_PROFILE=$<BOOL:${POKE_COMPONENT_PROFILE}>)
add_test(NAME ${PK_OTHER} COMMAND ${PK_OTHER} --case kem 1)

set(PK_WARMUP poke-warmup_${SVARIANT_LOWER})
add_executable(${PK_WARMUP} ${POKEX_DIR}/test/poke-warmup.c)
target_include_directories(${PK_WARMUP} PRIVATE ${PK_INCLUDES})
target_link_libraries(${PK_WARMUP} ${PK_LIBRARIES})
target_compile_definitions(${PK_WARMUP} PRIVATE
    POKE_BENCH_IMPL="${PK_IMPL}" POKE_BENCH_LEVEL="${SVARIANT_LOWER}")
add_test(NAME ${PK_WARMUP} COMMAND ${PK_WARMUP} 1)

if(NOT MSVC)
    set(PK_BENEFIT poke-vecbenefit_${SVARIANT_LOWER})
    add_executable(${PK_BENEFIT} ${POKEX_DIR}/test/poke-vecbenefit.c)
    target_include_directories(${PK_BENEFIT} PRIVATE ${PK_INCLUDES})
    target_link_libraries(${PK_BENEFIT} ${PK_LIBRARIES})
    target_compile_definitions(${PK_BENEFIT} PRIVATE
        POKE_BENCH_IMPL="${PK_IMPL}" POKE_BENCH_LEVEL="${SVARIANT_LOWER}")
    target_link_options(${PK_BENEFIT} PRIVATE -Wl,--wrap=represent_integer
        -Wl,--wrap=ec_curve_to_basis_5 -Wl,--wrap=ec_curve_to_basis_35)
    add_test(NAME ${PK_BENEFIT} COMMAND ${PK_BENEFIT} 1)
endif()
if(POKE_MATCHED_BASELINE)
    target_link_options(${PK_OTHER} PRIVATE
        -Wl,--wrap=represent_integer -Wl,--wrap=ec_biscalar_mul_bounded -Wl,--wrap=xDBLMUL_bounded
        -Wl,--wrap=xMULv2 -Wl,--wrap=ec_curve_normalize_A24)
    foreach(CASE matrix ladder failure fairness)
        add_test(NAME poke-${CASE}_${SVARIANT_LOWER} COMMAND ${PK_OTHER} --case ${CASE})
    endforeach()
endif()
if(POKE_COMPONENT_PROFILE AND NOT MSVC)
    set(PK_PROFILE poke-profile_${SVARIANT_LOWER})
    add_executable(${PK_PROFILE} ${POKEX_DIR}/test/poke-profile.c)
    get_target_property(PK_INCLUDES ${PK_OTHER} INCLUDE_DIRECTORIES)
    get_target_property(PK_LIBRARIES ${PK_OTHER} LINK_LIBRARIES)
    target_include_directories(${PK_PROFILE} PRIVATE ${PK_INCLUDES})
    target_link_libraries(${PK_PROFILE} ${PK_LIBRARIES})
    target_compile_definitions(${PK_PROFILE} PRIVATE
        POKE_COMPONENT_PROFILE=1 POKE_COMPONENT_PROFILE_VECTOR=0
        POKE_COMPONENT_PROFILE_LVL1=$<STREQUAL:${POKE_TEST_LEVEL},1>
        POKE_COMPONENT_PROFILE_IMPL="${PK_IMPL}"
        POKE_COMPONENT_PROFILE_LEVEL="${SVARIANT_LOWER}")
    target_link_options(${PK_PROFILE} PRIVATE
        -Wl,--wrap=represent_integer
        -Wl,--wrap=ec_curve_to_basis_5 -Wl,--wrap=ec_curve_to_basis_35
        -Wl,--wrap=theta_chain_comput_strategy -Wl,--wrap=theta_chain_eval_special_case
        -Wl,--wrap=ec_eval_three -Wl,--wrap=ec_dlog_weil_5 -Wl,--wrap=ec_dlog_weil_35
        -Wl,--wrap=ibz_invmod -Wl,--wrap=SHAKE256)
    add_test(NAME ${PK_PROFILE} COMMAND ${PK_PROFILE} 1)
    add_test(NAME poke-stats_${SVARIANT_LOWER} COMMAND ${PK_PROFILE} --case stats)
endif()
if(POKE_REF_PROFILE AND POKE_TEST_LEVEL EQUAL 1)
    set(PK_REF poke-ref-profile_${SVARIANT_LOWER})
    add_executable(${PK_REF} ${POKEX_DIR}/test/poke-test.c)
    get_target_property(PK_INCLUDES ${PK_OTHER} INCLUDE_DIRECTORIES)
    target_include_directories(${PK_REF} PRIVATE ${PK_INCLUDES})
    target_link_libraries(${PK_REF} ${LIB_POKE_PROFILE_${SVARIANT_UPPER}}
        ${LIB_ID2ISO_${SVARIANT_UPPER}} ${LIB_HD_${SVARIANT_UPPER}}
        ${LIB_KLPT_${SVARIANT_UPPER}} ${GMP} ${LIB_QUATERNION} ${LIB_INTBIG} poke_common_sys)
    target_compile_definitions(${PK_REF} PRIVATE POKE_TEST_LEVEL=1)
    add_test(NAME poke-ref-profile_${SVARIANT_LOWER} COMMAND ${PK_REF} 1)
endif()
