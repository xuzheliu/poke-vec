add_executable(poke-test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-test.c)
target_include_directories(poke-test_${SVARIANT_LOWER} PRIVATE ${INC_POKE} ${INC_POKE_${SVARIANT_UPPER}} ${INC_EC} ${INC_GF} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC})
target_link_libraries(poke-test_${SVARIANT_LOWER} ${LIB_POKE_${SVARIANT_UPPER}} ${LIB_ID2ISO_${SVARIANT_UPPER}} ${LIB_HD_${SVARIANT_UPPER}} ${LIB_INTBIG} ${GMP} poke_common_sys ${GMP})

add_executable(poke-kem-test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-kem-test.c)
target_include_directories(poke-kem-test_${SVARIANT_LOWER} PRIVATE ${INC_POKE} ${INC_POKE_${SVARIANT_UPPER}} ${INC_EC} ${INC_GF} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC})
target_link_libraries(poke-kem-test_${SVARIANT_LOWER} ${LIB_POKE_${SVARIANT_UPPER}} ${LIB_ID2ISO_${SVARIANT_UPPER}} ${LIB_HD_${SVARIANT_UPPER}} ${LIB_INTBIG} ${GMP} poke_common_sys ${GMP})

add_executable(xmul-layers-test_${SVARIANT_LOWER} ${POKEX_DIR}/test/xmul-layers-test.c)
target_include_directories(xmul-layers-test_${SVARIANT_LOWER} PRIVATE
    ${INC_POKE}
    ${INC_POKE_${SVARIANT_UPPER}}
    ${INC_EC}
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_INTBIG}
    ${INC_QUATERNION}
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
    ${PROJECT_SOURCE_DIR}/src/gf/ref/poke_lvl1
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/include
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/poke_lvl1
)
target_link_libraries(xmul-layers-test_${SVARIANT_LOWER}
    ${LIB_POKE_${SVARIANT_UPPER}}
    ${LIB_EC_${SVARIANT_UPPER}}
    ${LIB_GF_${SVARIANT_UPPER}}
    poke_gf_vec_${SVARIANT_LOWER}
    ${LIB_ID2ISO_${SVARIANT_UPPER}}
    ${LIB_HD_${SVARIANT_UPPER}}
    ${LIB_INTBIG}
    ${GMP}
    poke_common_sys
    ${GMP}
)

if(NOT MSVC)
    target_compile_options(xmul-layers-test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(xmul-layers-test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
endif()

add_test(poke-test_${SVARIANT_LOWER} poke-test_${SVARIANT_LOWER} 1)
add_test(poke-kem-test_${SVARIANT_LOWER} poke-kem-test_${SVARIANT_LOWER} 1)
add_test(xmul-layers-test_${SVARIANT_LOWER} xmul-layers-test_${SVARIANT_LOWER} 1)
