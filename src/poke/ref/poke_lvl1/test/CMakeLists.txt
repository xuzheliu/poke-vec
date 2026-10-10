add_executable(poke-test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-test.c)
target_include_directories(poke-test_${SVARIANT_LOWER} PRIVATE ${INC_POKE} ${INC_POKE_${SVARIANT_UPPER}} ${INC_EC} ${INC_GF} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC})
target_link_libraries(poke-test_${SVARIANT_LOWER} ${LIB_POKE_${SVARIANT_UPPER}} ${LIB_ID2ISO_${SVARIANT_UPPER}} ${LIB_HD_${SVARIANT_UPPER}} ${GMP} poke_common_sys)

add_executable(poke-kem-test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-kem-test.c)
target_include_directories(poke-kem-test_${SVARIANT_LOWER} PRIVATE ${INC_POKE} ${INC_POKE_${SVARIANT_UPPER}} ${INC_EC} ${INC_GF} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC})
target_link_libraries(poke-kem-test_${SVARIANT_LOWER} ${LIB_POKE_${SVARIANT_UPPER}} ${LIB_ID2ISO_${SVARIANT_UPPER}} ${LIB_HD_${SVARIANT_UPPER}} ${GMP} poke_common_sys)

if(POKE_REF_PROFILE)
    add_executable(poke-profile_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-test.c)
    target_include_directories(poke-profile_${SVARIANT_LOWER} PRIVATE ${INC_POKE} ${INC_POKE_${SVARIANT_UPPER}} ${INC_EC} ${INC_GF} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC})
    target_link_libraries(poke-profile_${SVARIANT_LOWER} ${LIB_POKE_PROFILE_${SVARIANT_UPPER}} ${LIB_ID2ISO_${SVARIANT_UPPER}} ${LIB_HD_${SVARIANT_UPPER}} ${GMP} poke_common_sys)
endif()

add_test(poke-test_${SVARIANT_LOWER} poke-test_${SVARIANT_LOWER})
add_test(poke-kem-test_${SVARIANT_LOWER} poke-kem-test_${SVARIANT_LOWER} 100)
if(POKE_REF_PROFILE)
    add_test(poke-profile_${SVARIANT_LOWER} poke-profile_${SVARIANT_LOWER} 2)
endif()

if(POKE_MATCHED_BASELINE)
    add_executable(poke-modified-matrix-test_${SVARIANT_LOWER}
        ${POKEX_DIR}/test/poke-modified-matrix-test.c)
    target_include_directories(poke-modified-matrix-test_${SVARIANT_LOWER} PRIVATE
        ${INC_POKE} ${INC_POKE_${SVARIANT_UPPER}} ${INC_EC} ${INC_GF}
        ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC}
        ${INC_ID2ISO} ${INC_INTBIG} ${INC_KLPT} ${INC_QUATERNION})
    target_link_libraries(poke-modified-matrix-test_${SVARIANT_LOWER}
        ${LIB_POKE_${SVARIANT_UPPER}} ${LIB_ID2ISO_${SVARIANT_UPPER}}
        ${LIB_HD_${SVARIANT_UPPER}} ${GMP} ${LIB_QUATERNION}
        ${LIB_INTBIG} poke_common_sys)
    add_test(poke-modified-matrix-test_${SVARIANT_LOWER}
        poke-modified-matrix-test_${SVARIANT_LOWER})

    add_executable(poke-modified-ladder3pt-test_${SVARIANT_LOWER}
        ${POKEX_DIR}/test/poke-modified-ladder3pt-test.c)
    target_include_directories(
        poke-modified-ladder3pt-test_${SVARIANT_LOWER} PRIVATE
        ${INC_POKE} ${INC_POKE_${SVARIANT_UPPER}} ${INC_EC} ${INC_GF}
        ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC}
        ${INC_ID2ISO} ${INC_INTBIG} ${INC_KLPT} ${INC_QUATERNION})
    target_link_libraries(poke-modified-ladder3pt-test_${SVARIANT_LOWER}
        ${LIB_POKE_${SVARIANT_UPPER}} ${LIB_ID2ISO_${SVARIANT_UPPER}}
        ${LIB_HD_${SVARIANT_UPPER}} ${GMP} ${LIB_QUATERNION}
        ${LIB_INTBIG} poke_common_sys)
    add_test(poke-modified-ladder3pt-test_${SVARIANT_LOWER}
        poke-modified-ladder3pt-test_${SVARIANT_LOWER})

    add_executable(poke-modified-represent-failure-test_${SVARIANT_LOWER}
        ${POKEX_DIR}/test/poke-modified-represent-failure-test.c)
    target_include_directories(
        poke-modified-represent-failure-test_${SVARIANT_LOWER} PRIVATE
        ${INC_POKE} ${INC_POKE_${SVARIANT_UPPER}} ${INC_EC} ${INC_GF}
        ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC}
        ${INC_ID2ISO} ${INC_INTBIG} ${INC_KLPT} ${INC_QUATERNION})
    target_link_libraries(
        poke-modified-represent-failure-test_${SVARIANT_LOWER}
        ${LIB_POKE_${SVARIANT_UPPER}} ${LIB_ID2ISO_${SVARIANT_UPPER}}
        ${LIB_HD_${SVARIANT_UPPER}} ${LIB_KLPT_${SVARIANT_UPPER}}
        ${GMP} ${LIB_QUATERNION} ${LIB_INTBIG} poke_common_sys)
    target_link_options(
        poke-modified-represent-failure-test_${SVARIANT_LOWER} PRIVATE
        -Wl,--wrap=represent_integer)
    add_test(poke-modified-represent-failure-test_${SVARIANT_LOWER}
        poke-modified-represent-failure-test_${SVARIANT_LOWER})

    add_executable(poke-modified-encrypt-biscalar-boundary-test_${SVARIANT_LOWER}
        ${POKEX_DIR}/test/poke-modified-encrypt-biscalar-boundary-test.c)
    target_include_directories(
        poke-modified-encrypt-biscalar-boundary-test_${SVARIANT_LOWER} PRIVATE
        ${INC_POKE} ${INC_POKE_${SVARIANT_UPPER}} ${INC_EC} ${INC_GF}
        ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC}
        ${INC_ID2ISO} ${INC_INTBIG} ${INC_KLPT} ${INC_QUATERNION})
    target_link_libraries(
        poke-modified-encrypt-biscalar-boundary-test_${SVARIANT_LOWER}
        ${LIB_POKE_${SVARIANT_UPPER}} ${LIB_ID2ISO_${SVARIANT_UPPER}}
        ${LIB_HD_${SVARIANT_UPPER}} ${LIB_KLPT_${SVARIANT_UPPER}}
        ${GMP} ${LIB_QUATERNION} ${LIB_INTBIG} poke_common_sys)
    target_link_options(
        poke-modified-encrypt-biscalar-boundary-test_${SVARIANT_LOWER} PRIVATE
        -Wl,--wrap=ec_biscalar_mul_bounded
        -Wl,--wrap=xDBLMUL_bounded)
    add_test(NAME
        poke-modified-encrypt-biscalar-boundary-test_${SVARIANT_LOWER}
        COMMAND poke-modified-encrypt-biscalar-boundary-test_${SVARIANT_LOWER})
endif()

if(NOT MSVC)
    set(POKE_VECTOR_BENEFIT_BENCH
        poke-vector-benefit-bench_${SVARIANT_LOWER})
    add_executable(${POKE_VECTOR_BENEFIT_BENCH}
        ${POKEX_DIR}/test/poke-vector-benefit-bench.c)
    target_include_directories(${POKE_VECTOR_BENEFIT_BENCH} PRIVATE
        ${INC_POKE} ${INC_POKE_${SVARIANT_UPPER}} ${INC_EC} ${INC_GF}
        ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC}
        ${INC_ID2ISO} ${INC_INTBIG} ${INC_KLPT} ${INC_QUATERNION})
    target_link_libraries(${POKE_VECTOR_BENEFIT_BENCH}
        ${LIB_POKE_${SVARIANT_UPPER}} ${LIB_ID2ISO_${SVARIANT_UPPER}}
        ${LIB_HD_${SVARIANT_UPPER}} ${LIB_KLPT_${SVARIANT_UPPER}}
        ${GMP} ${LIB_QUATERNION} ${LIB_INTBIG} poke_common_sys)
    if(POKE_MATCHED_BASELINE)
        set(POKE_BENCH_IMPL scalar_matched)
    else()
        set(POKE_BENCH_IMPL scalar_public)
    endif()
    if(POKE_BUILD_TYPE STREQUAL "asm")
        set(POKE_BENCH_IMPL "asm_${POKE_BENCH_IMPL}")
    endif()
    target_compile_definitions(${POKE_VECTOR_BENEFIT_BENCH} PRIVATE
        POKE_BENCH_IMPL="${POKE_BENCH_IMPL}"
        POKE_BENCH_LEVEL="${SVARIANT_LOWER}")
    target_link_options(${POKE_VECTOR_BENEFIT_BENCH} PRIVATE
        -Wl,--wrap=represent_integer
        -Wl,--wrap=ec_curve_to_basis_5
        -Wl,--wrap=ec_curve_to_basis_35)
    add_test(NAME ${POKE_VECTOR_BENEFIT_BENCH}
        COMMAND ${POKE_VECTOR_BENEFIT_BENCH} 1)
endif()

if(POKE_COMPONENT_PROFILE AND NOT MSVC)
    set(POKE_COMPONENT_PROFILE_TARGET
        poke-component-profile_${SVARIANT_LOWER})
    add_executable(${POKE_COMPONENT_PROFILE_TARGET}
        ${POKEX_DIR}/test/poke-component-profile.c)
    target_include_directories(${POKE_COMPONENT_PROFILE_TARGET} PRIVATE
        ${INC_POKE} ${INC_POKE_${SVARIANT_UPPER}} ${INC_EC} ${INC_GF}
        ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC}
        ${INC_ID2ISO} ${INC_INTBIG} ${INC_KLPT} ${INC_QUATERNION} ${INC_HD})
    target_link_libraries(${POKE_COMPONENT_PROFILE_TARGET}
        ${LIB_POKE_${SVARIANT_UPPER}} ${LIB_ID2ISO_${SVARIANT_UPPER}}
        ${LIB_HD_${SVARIANT_UPPER}} ${LIB_KLPT_${SVARIANT_UPPER}}
        ${GMP} ${LIB_QUATERNION} ${LIB_INTBIG} poke_common_sys)
    target_compile_definitions(${POKE_COMPONENT_PROFILE_TARGET} PRIVATE
        POKE_COMPONENT_PROFILE=1
        POKE_COMPONENT_PROFILE_VECTOR=0
        POKE_COMPONENT_PROFILE_LVL1=1
        POKE_COMPONENT_PROFILE_IMPL="scalar_matched"
        POKE_COMPONENT_PROFILE_LEVEL="${SVARIANT_LOWER}")
    target_link_options(${POKE_COMPONENT_PROFILE_TARGET} PRIVATE
        -Wl,--wrap=represent_integer
        -Wl,--wrap=theta_chain_comput_strategy
        -Wl,--wrap=theta_chain_eval_special_case
        -Wl,--wrap=ec_eval_three
        -Wl,--wrap=ec_curve_to_basis_5
        -Wl,--wrap=ec_curve_to_basis_35
        -Wl,--wrap=ec_dlog_weil_5
        -Wl,--wrap=ec_dlog_weil_35
        -Wl,--wrap=ibz_invmod
        -Wl,--wrap=SHAKE256)
    add_test(NAME ${POKE_COMPONENT_PROFILE_TARGET}
        COMMAND ${POKE_COMPONENT_PROFILE_TARGET} 1)

    add_executable(poke-component-profile-stat.test_${SVARIANT_LOWER}
        ${POKEX_DIR}/test/poke-component-profile-stat-test.c
        ${POKEX_DIR}/poke_component_profile.c)
    target_include_directories(
        poke-component-profile-stat.test_${SVARIANT_LOWER} PRIVATE
        ${INC_POKE} ${INC_COMMON})
    target_compile_definitions(
        poke-component-profile-stat.test_${SVARIANT_LOWER} PRIVATE
        POKE_COMPONENT_PROFILE=1)
    target_link_libraries(poke-component-profile-stat.test_${SVARIANT_LOWER}
        poke_common_sys)
    add_test(NAME poke-component-profile-stat.test_${SVARIANT_LOWER}
        COMMAND poke-component-profile-stat.test_${SVARIANT_LOWER})
endif()

if(POKE_MATCHED_BASELINE)
    add_executable(poke-fairness-test_${SVARIANT_LOWER}
        ${POKEX_DIR}/test/poke-fairness-test.c)
    target_include_directories(poke-fairness-test_${SVARIANT_LOWER} PRIVATE
        ${INC_POKE} ${INC_POKE_${SVARIANT_UPPER}} ${INC_EC} ${INC_GF}
        ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC} ${INC_INTBIG})
    target_link_libraries(poke-fairness-test_${SVARIANT_LOWER}
        ${LIB_POKE_${SVARIANT_UPPER}} ${LIB_ID2ISO_${SVARIANT_UPPER}}
        ${LIB_HD_${SVARIANT_UPPER}} ${LIB_KLPT_${SVARIANT_UPPER}}
        ${GMP} ${LIB_QUATERNION} ${LIB_INTBIG} poke_common_sys)
    target_compile_definitions(poke-fairness-test_${SVARIANT_LOWER} PRIVATE
        POKE_COMPONENT_PROFILE=$<BOOL:${POKE_COMPONENT_PROFILE}>)
    target_link_options(poke-fairness-test_${SVARIANT_LOWER} PRIVATE
        -Wl,--wrap=ec_biscalar_mul_bounded -Wl,--wrap=xDBLMUL_bounded
        -Wl,--wrap=xMULv2 -Wl,--wrap=ec_curve_normalize_A24)
    add_test(NAME poke-fairness-test_${SVARIANT_LOWER}
        COMMAND poke-fairness-test_${SVARIANT_LOWER})
endif()
