set(EC_POKE_LVL1_TEST_INCLUDE_DIRS
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_INTBIG}
    ${INC_QUATERNION}
    ${INC_EC}
    ${INC_PUBLIC}
    ${INC_GF_VEC_POKE_LVL1}
)

set(EC_POKE_LVL1_TEST_LIBS
    ${LIB_EC_${SVARIANT_UPPER}}
    ${LIB_GF_${SVARIANT_UPPER}}
    ${LIB_INTBIG}
    ${LIB_QUATERNION}
    ${GMP}
    poke_common_sys
)

function(ec_poke_lvl1_enable_avx512 TEST_TARGET)
    if(NOT MSVC)
        target_compile_options(${TEST_TARGET} PRIVATE
            -mavx512f -mavx512ifma -mavx512vl -mavx512dq
        )
    else()
        target_compile_options(${TEST_TARGET} PRIVATE /arch:AVX512)
    endif()
endfunction()

function(ec_poke_lvl1_add_test TEST_NAME SOURCE_FILE)
    set(TEST_TARGET ${TEST_NAME}_${SVARIANT_LOWER})

    add_executable(${TEST_TARGET} ${SOURCE_FILE})
    target_include_directories(${TEST_TARGET} PRIVATE ${EC_POKE_LVL1_TEST_INCLUDE_DIRS})
    target_link_libraries(${TEST_TARGET} ${EC_POKE_LVL1_TEST_LIBS})
    ec_poke_lvl1_enable_avx512(${TEST_TARGET})

    add_test(NAME ${TEST_TARGET} COMMAND ${TEST_TARGET} ${ARGN})
    set_tests_properties(${TEST_TARGET} PROPERTIES LABELS "ec;poke_lvl1;vector")
endfunction()

add_executable(biextension.test_${SVARIANT_LOWER} ${ECX_DIR}/test/biextension-test.c)
target_include_directories(biextension.test_${SVARIANT_LOWER} PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_INTBIG}
    ${INC_QUATERNION}
    ${INC_EC}
    ${INC_PUBLIC}
)
target_link_libraries(biextension.test_${SVARIANT_LOWER}
    ${LIB_INTBIG}
    ${LIB_EC_${SVARIANT_UPPER}}
    ${GMP}
    poke_common_sys
)
add_test(NAME biextension.test_${SVARIANT_LOWER} COMMAND biextension.test_${SVARIANT_LOWER} 10)
set_tests_properties(biextension.test_${SVARIANT_LOWER} PROPERTIES LABELS "ec;poke_lvl1;biextension")

ec_poke_lvl1_add_test(vec-ec.test vec-ec-test.c 10)
target_compile_definitions(vec-ec.test_${SVARIANT_LOWER} PRIVATE
    $<$<CONFIG:Debug>:VEC3_ISOG_TRACE=1>
)

ec_poke_lvl1_add_test(ladder3pt-compare.test ladder3pt-compare-test.c 200)

ec_poke_lvl1_add_test(biscalar-8x.test biscalar-8x-test.c 200)

# Deep layered ladder instrumentation is retained, but grouped as diagnostic.
ec_poke_lvl1_add_test(ladder3pt-deep.test ladder3pt-deep-test.c 5 300)
set_tests_properties(ladder3pt-deep.test_${SVARIANT_LOWER} PROPERTIES
    LABELS "ec;poke_lvl1;vector;diagnostic"
)
