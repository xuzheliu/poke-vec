add_executable(inke-test_${SVARIANT_LOWER} ${INKEX_DIR}/test/inke-test.c)
target_include_directories(inke-test_${SVARIANT_LOWER} PRIVATE
    ${INC_POKE}
    ${INC_POKE_${SVARIANT_UPPER}}
    ${INC_EC}
    ${INC_GF}
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)
target_link_libraries(inke-test_${SVARIANT_LOWER}
    ${LIB_POKE_${SVARIANT_UPPER}}
    ${LIB_ID2ISO_${SVARIANT_UPPER}}
    ${LIB_HD_${SVARIANT_UPPER}}
    ${LIB_INTBIG}
    ${GMP}
    poke_common_sys
)

add_executable(inke-kem-test_${SVARIANT_LOWER} ${INKEX_DIR}/test/inke-kem-test.c)
target_include_directories(inke-kem-test_${SVARIANT_LOWER} PRIVATE
    ${INC_POKE}
    ${INC_POKE_${SVARIANT_UPPER}}
    ${INC_EC}
    ${INC_GF}
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_PUBLIC}
)
target_link_libraries(inke-kem-test_${SVARIANT_LOWER}
    ${LIB_POKE_${SVARIANT_UPPER}}
    ${LIB_ID2ISO_${SVARIANT_UPPER}}
    ${LIB_HD_${SVARIANT_UPPER}}
    ${LIB_INTBIG}
    ${GMP}
    poke_common_sys
)

add_test(NAME inke-test_${SVARIANT_LOWER} COMMAND inke-test_${SVARIANT_LOWER} 100)
add_test(NAME inke-kem-test_${SVARIANT_LOWER} COMMAND inke-kem-test_${SVARIANT_LOWER} 100)

set_tests_properties(inke-test_${SVARIANT_LOWER} PROPERTIES LABELS "inke;${SVARIANT_LOWER};protocol")
set_tests_properties(inke-kem-test_${SVARIANT_LOWER} PROPERTIES LABELS "inke;${SVARIANT_LOWER};kem")
