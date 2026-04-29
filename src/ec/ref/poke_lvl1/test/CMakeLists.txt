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
