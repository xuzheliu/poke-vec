set(POKE_LVL1_TEST_INCLUDE_DIRS
    ${INC_POKE}
    ${INC_POKE_${SVARIANT_UPPER}}
    ${INC_EC}
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_INTBIG}
    ${INC_QUATERNION}
    ${INC_ID2ISO}
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_HD}
    ${INC_PUBLIC}
    ${PROJECT_SOURCE_DIR}/src/hd/ref/include
)

set(POKE_LVL1_TEST_LIBS
    ${LIB_POKE_${SVARIANT_UPPER}}
    ${LIB_EC_${SVARIANT_UPPER}}
    ${LIB_GF_${SVARIANT_UPPER}}
    ${LIB_ID2ISO_${SVARIANT_UPPER}}
    ${LIB_HD_${SVARIANT_UPPER}}
    ${LIB_INTBIG}
    ${GMP}
    poke_common_sys
)

function(poke_lvl1_add_ref_test TEST_NAME SOURCE_FILE)
    set(TEST_TARGET ${TEST_NAME}_${SVARIANT_LOWER})

    add_executable(${TEST_TARGET} ${POKEX_DIR}/test/${SOURCE_FILE})
    target_include_directories(${TEST_TARGET} PRIVATE ${POKE_LVL1_TEST_INCLUDE_DIRS})
    target_link_libraries(${TEST_TARGET} ${POKE_LVL1_TEST_LIBS})

    add_test(NAME ${TEST_TARGET} COMMAND ${TEST_TARGET} ${ARGN})
endfunction()

function(poke_lvl1_set_test_labels TEST_NAME LABELS)
    set_tests_properties(${TEST_NAME}_${SVARIANT_LOWER} PROPERTIES LABELS "${LABELS}")
endfunction()

poke_lvl1_add_ref_test(poke-test poke-test.c 100)
poke_lvl1_set_test_labels(poke-test "poke;poke_lvl1;smoke")

poke_lvl1_add_ref_test(poke-kem-test poke-kem-test.c 100)
poke_lvl1_set_test_labels(poke-kem-test "poke;poke_lvl1;kem")
