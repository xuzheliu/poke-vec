add_executable(add-components.test_${SVARIANT_LOWER} ${ECX_DIR}/test/add-components-test.c)
target_include_directories(add-components.test_${SVARIANT_LOWER} PRIVATE ${INC_GF} ${INC_GF_${SVARIANT_UPPER}} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_INTBIG} ${INC_QUATERNION} ${INC_EC} ${INC_PUBLIC})
target_link_libraries(add-components.test_${SVARIANT_LOWER} ${LIB_EC_${SVARIANT_UPPER}} ${LIB_INTBIG} ${GMP} poke_common_sys)

add_test(add-components.test_${SVARIANT_LOWER} add-components.test_${SVARIANT_LOWER} 10)
