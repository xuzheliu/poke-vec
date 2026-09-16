add_executable(poke-test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-test.c)
target_include_directories(poke-test_${SVARIANT_LOWER} PRIVATE ${INC_POKE} ${INC_POKE_${SVARIANT_UPPER}} ${INC_EC} ${INC_GF} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC})
target_link_libraries(poke-test_${SVARIANT_LOWER} ${LIB_POKE_${SVARIANT_UPPER}} ${LIB_ID2ISO_${SVARIANT_UPPER}} ${LIB_HD_${SVARIANT_UPPER}} ${GMP} poke_common_sys)

add_executable(poke-kem-test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-kem-test.c)
target_include_directories(poke-kem-test_${SVARIANT_LOWER} PRIVATE ${INC_POKE} ${INC_POKE_${SVARIANT_UPPER}} ${INC_EC} ${INC_GF} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC})
target_link_libraries(poke-kem-test_${SVARIANT_LOWER} ${LIB_POKE_${SVARIANT_UPPER}} ${LIB_ID2ISO_${SVARIANT_UPPER}} ${LIB_HD_${SVARIANT_UPPER}} ${GMP} poke_common_sys)

add_test(poke-test_${SVARIANT_LOWER} poke-test_${SVARIANT_LOWER})
add_test(poke-test-hard_${SVARIANT_LOWER} poke-test_${SVARIANT_LOWER} 1000)
add_test(poke-kem-test_${SVARIANT_LOWER} poke-kem-test_${SVARIANT_LOWER} 100)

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
