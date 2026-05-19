# add_executable(basis-gen.test_${SVARIANT_LOWER} ${ECX_DIR}/test/basis-gen-test.c)
# target_include_directories(basis-gen.test_${SVARIANT_LOWER} PRIVATE ${INC_GF} ${INC_GF_${SVARIANT_UPPER}} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_INTBIG} ${INC_EC})
# target_link_libraries(basis-gen.test_${SVARIANT_LOWER} ${LIB_INTBIG} ${LIB_EC_${SVARIANT_UPPER}})

add_executable(biextension.test_${SVARIANT_LOWER} ${ECX_DIR}/test/biextension-test.c)
target_include_directories(biextension.test_${SVARIANT_LOWER} PRIVATE ${INC_GF} ${INC_GF_${SVARIANT_UPPER}} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_INTBIG} ${INC_QUATERNION} ${INC_EC} ${INC_PUBLIC})
target_link_libraries(biextension.test_${SVARIANT_LOWER} ${LIB_INTBIG} ${LIB_EC_${SVARIANT_UPPER}} ${GMP} poke_common_sys)

add_executable(biextension35-batched.test_${SVARIANT_LOWER} ${POKE_ECX_DIR}/test/biextension35-batched-test.c)
target_include_directories(biextension35-batched.test_${SVARIANT_LOWER} PRIVATE ${INC_GF} ${INC_GF_${SVARIANT_UPPER}} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_INTBIG} ${INC_QUATERNION} ${INC_EC} ${INC_PUBLIC})
target_link_libraries(biextension35-batched.test_${SVARIANT_LOWER} ${LIB_EC_${SVARIANT_UPPER}} ${LIB_INTBIG} ${GMP} poke_common_sys)

add_executable(weil-odd-biextdbl-qq4.test_${SVARIANT_LOWER} ${POKE_ECX_DIR}/test/weil-odd-biextdbl-qq4-test.c)
target_include_directories(weil-odd-biextdbl-qq4.test_${SVARIANT_LOWER} PRIVATE ${INC_GF} ${INC_GF_${SVARIANT_UPPER}} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_INTBIG} ${INC_QUATERNION} ${INC_EC} ${INC_PUBLIC})
target_link_libraries(weil-odd-biextdbl-qq4.test_${SVARIANT_LOWER} ${LIB_EC_${SVARIANT_UPPER}} ${LIB_INTBIG} ${GMP} poke_common_sys)

add_executable(xmulv3.test_${SVARIANT_LOWER} ${POKE_ECX_DIR}/test/xmulv3-test.c)
target_include_directories(xmulv3.test_${SVARIANT_LOWER} PRIVATE ${INC_GF} ${INC_GF_${SVARIANT_UPPER}} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_INTBIG} ${INC_QUATERNION} ${INC_EC} ${INC_PUBLIC})
target_link_libraries(xmulv3.test_${SVARIANT_LOWER} ${LIB_EC_${SVARIANT_UPPER}} ${LIB_INTBIG} ${GMP} poke_common_sys)

add_executable(add-components.test_${SVARIANT_LOWER} ${ECX_DIR}/test/add-components-test.c)
target_include_directories(add-components.test_${SVARIANT_LOWER} PRIVATE ${INC_GF} ${INC_GF_${SVARIANT_UPPER}} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_INTBIG} ${INC_QUATERNION} ${INC_EC} ${INC_PUBLIC})
target_link_libraries(add-components.test_${SVARIANT_LOWER} ${LIB_EC_${SVARIANT_UPPER}} ${LIB_INTBIG} ${GMP} poke_common_sys)

# add_test(basis-gen.test_${SVARIANT_LOWER} basis-gen.test_${SVARIANT_LOWER} 10)
add_test(biextension.test_${SVARIANT_LOWER} biextension.test_${SVARIANT_LOWER} 10)
add_test(biextension35-batched.test_${SVARIANT_LOWER} biextension35-batched.test_${SVARIANT_LOWER} 1)
add_test(weil-odd-biextdbl-qq4.test_${SVARIANT_LOWER} weil-odd-biextdbl-qq4.test_${SVARIANT_LOWER})
add_test(xmulv3.test_${SVARIANT_LOWER} xmulv3.test_${SVARIANT_LOWER})
add_test(add-components.test_${SVARIANT_LOWER} add-components.test_${SVARIANT_LOWER} 10)
