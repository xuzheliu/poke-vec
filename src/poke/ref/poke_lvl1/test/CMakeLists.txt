add_executable(poke-test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-test.c)
target_include_directories(poke-test_${SVARIANT_LOWER} PRIVATE ${INC_POKE} ${INC_POKE_${SVARIANT_UPPER}} ${INC_EC} ${INC_GF} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC})
target_link_libraries(poke-test_${SVARIANT_LOWER} ${LIB_POKE_${SVARIANT_UPPER}} ${LIB_ID2ISO_${SVARIANT_UPPER}} ${LIB_HD_${SVARIANT_UPPER}} ${LIB_INTBIG} ${GMP} poke_common_sys ${GMP})
#RW|
#XR|add_executable(poke-kem-test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-kem-test.c)
#MZ|target_include_directories(poke-kem-test_${SVARIANT_LOWER} PRIVATE ${INC_POKE} ${INC_POKE_${SVARIANT_UPPER}} ${INC_EC} ${INC_GF} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC})
#MJ|target_link_libraries(poke-kem-test_${SVARIANT_LOWER} ${LIB_POKE_${SVARIANT_UPPER}} ${LIB_ID2ISO_${SVARIANT_UPPER}} ${LIB_HD_${SVARIANT_UPPER}} ${LIB_INTBIG} ${GMP} poke_common_sys ${GMP})
#XW|
add_executable(xmul-layers-test_${SVARIANT_LOWER} ${POKEX_DIR}/test/xmul-layers-test.c)
target_include_directories(xmul-layers-test_${SVARIANT_LOWER} PRIVATE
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

add_executable(xmul-4way-protocol.test_${SVARIANT_LOWER} ${POKEX_DIR}/test/xmul-4way-protocol-test.c)
target_include_directories(xmul-4way-protocol.test_${SVARIANT_LOWER} PRIVATE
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
    ${PROJECT_SOURCE_DIR}/src/gf/ref/poke_lvl1
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/include
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/poke_lvl1
)
target_link_libraries(xmul-4way-protocol.test_${SVARIANT_LOWER}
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
    target_compile_options(xmul-4way-protocol.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(xmul-4way-protocol.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
endif()

add_test(xmul-4way-protocol.test_${SVARIANT_LOWER} xmul-4way-protocol.test_${SVARIANT_LOWER} 1)

add_executable(poke-encrypt-vec-tail.test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-encrypt-vec-tail-test.c)
target_include_directories(poke-encrypt-vec-tail.test_${SVARIANT_LOWER} PRIVATE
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
    ${PROJECT_SOURCE_DIR}/src/gf/ref/poke_lvl1
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/include
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/poke_lvl1
)
target_link_libraries(poke-encrypt-vec-tail.test_${SVARIANT_LOWER} 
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
    target_compile_options(poke-encrypt-vec-tail.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke-encrypt-vec-tail.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
endif()

add_test(poke-encrypt-vec-tail.test_${SVARIANT_LOWER} poke-encrypt-vec-tail.test_${SVARIANT_LOWER} 1)

add_executable(poke-encrypt-vec-diag.test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-encrypt-vec-diag-test.c)
target_include_directories(poke-encrypt-vec-diag.test_${SVARIANT_LOWER} PRIVATE
    ${INC_POKE}
    ${INC_POKE_${SVARIANT_UPPER}}
    ${INC_EC}
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_INTBIG}
    ${INC_QUATERNION}
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_HD}
    ${INC_PUBLIC}
    ${PROJECT_SOURCE_DIR}/src/hd/ref/include
    ${PROJECT_SOURCE_DIR}/src/gf/ref/poke_lvl1
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/include
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/poke_lvl1
)
target_link_libraries(poke-encrypt-vec-diag.test_${SVARIANT_LOWER} 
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
    target_compile_options(poke-encrypt-vec-diag.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke-encrypt-vec-diag.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
endif()

add_test(poke-encrypt-vec-diag.test_${SVARIANT_LOWER} poke-encrypt-vec-diag.test_${SVARIANT_LOWER} 1)
#KT|
#TH|target_include_directories(poke-encrypt-vec-layout.test_${SVARIANT_LOWER} PRIVATE
#XH|    ${INC_POKE}
#YT|    ${INC_POKE_${SVARIANT_UPPER}}
#RP|    ${INC_EC}
#TV|    ${INC_GF}
#JK|    ${INC_GF_${SVARIANT_UPPER}}
#YM|    ${INC_INTBIG}
#NK|    ${INC_QUATERNION}
#KS|    ${INC_COMMON}
#YN|    ${INC_PRECOMP_${SVARIANT_UPPER}}
#XW|    ${INC_PUBLIC}
#QT|    ${PROJECT_SOURCE_DIR}/src/gf/ref/poke_lvl1
#JR|    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/include
#PJ|    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/poke_lvl1
#YY|)
#BP|target_link_libraries(poke-encrypt-vec-layout.test_${SVARIANT_LOWER}
#VM|    ${LIB_POKE_${SVARIANT_UPPER}}
#NT|    ${LIB_EC_${SVARIANT_UPPER}}
#ZZ|    ${LIB_GF_${SVARIANT_UPPER}}
#VJ|    poke_gf_vec_${SVARIANT_LOWER}
#ZB|    ${LIB_ID2ISO_${SVARIANT_UPPER}}
#NS|    ${LIB_HD_${SVARIANT_UPPER}}
#YR|    ${LIB_INTBIG}
#HH|    ${GMP}
#KZ|    poke_common_sys
#HH|    ${GMP}
#BV|)
#HQ|
#JZ|if(NOT MSVC)
#WM|    target_compile_options(poke-encrypt-vec-layout.test_${SVARIANT_LOWER} PRIVATE
#JJ|        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
#RS|    )
#VN|else()
#TQ|    target_compile_options(poke-encrypt-vec-layout.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
#PM|endif()
#YR|
add_test(poke-test_${SVARIANT_LOWER} poke-test_${SVARIANT_LOWER} 100)
#XQ|add_test(poke-kem-test_${SVARIANT_LOWER} poke-kem-test_${SVARIANT_LOWER} 1)
add_test(xmul-layers-test_${SVARIANT_LOWER} xmul-layers-test_${SVARIANT_LOWER} 1)
#RR|add_test(poke-encrypt-vec-layout.test_${SVARIANT_LOWER} poke-encrypt-vec-layout.test_${SVARIANT_LOWER})

    add_executable(poke-encrypt-vec-layout.test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-encrypt-vec-layout-test.c)

    target_include_directories(poke-encrypt-vec-layout.test_${SVARIANT_LOWER} PRIVATE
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
target_link_libraries(poke-encrypt-vec-layout.test_${SVARIANT_LOWER}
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
    target_compile_options(poke-encrypt-vec-layout.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke-encrypt-vec-layout.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
endif()

add_test(poke-encrypt-vec-layout.test_${SVARIANT_LOWER} poke-encrypt-vec-layout.test_${SVARIANT_LOWER} 1)

add_executable(poke-encrypt-fixture.test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-encrypt-fixture.c)
target_include_directories(poke-encrypt-fixture.test_${SVARIANT_LOWER} PRIVATE ${INC_POKE} ${INC_POKE_${SVARIANT_UPPER}} ${INC_EC} ${INC_GF} ${INC_INTBIG} ${INC_QUATERNION} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC})
target_link_libraries(poke-encrypt-fixture.test_${SVARIANT_LOWER} ${LIB_POKE_${SVARIANT_UPPER}} ${LIB_ID2ISO_${SVARIANT_UPPER}} ${LIB_HD_${SVARIANT_UPPER}} ${LIB_INTBIG} ${GMP} poke_common_sys ${GMP})
add_test(poke-encrypt-fixture.test_${SVARIANT_LOWER} poke-encrypt-fixture.test_${SVARIANT_LOWER} 1)

add_executable(poke-encrypt-comparison.test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-encrypt-comparison.c)
target_include_directories(poke-encrypt-comparison.test_${SVARIANT_LOWER} PRIVATE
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
target_link_libraries(poke-encrypt-comparison.test_${SVARIANT_LOWER}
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
    target_compile_options(poke-encrypt-comparison.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke-encrypt-comparison.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
endif()
add_test(poke-encrypt-comparison.test_${SVARIANT_LOWER} poke-encrypt-comparison.test_${SVARIANT_LOWER} 1)

add_executable(poke-encrypt-stage-kernel.test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-encrypt-stage-kernel.c)
target_include_directories(poke-encrypt-stage-kernel.test_${SVARIANT_LOWER} PRIVATE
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
    ${PROJECT_SOURCE_DIR}/src/gf/ref/poke_lvl1
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/include
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/poke_lvl1
)
target_link_libraries(poke-encrypt-stage-kernel.test_${SVARIANT_LOWER}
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
    target_compile_options(poke-encrypt-stage-kernel.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke-encrypt-stage-kernel.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
endif()
add_test(poke-encrypt-stage-kernel.test_${SVARIANT_LOWER} poke-encrypt-stage-kernel.test_${SVARIANT_LOWER} 1)

add_executable(poke-encrypt-ladder-protocol-shape.test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-encrypt-ladder-protocol-shape.c)
target_include_directories(poke-encrypt-ladder-protocol-shape.test_${SVARIANT_LOWER} PRIVATE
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
    ${PROJECT_SOURCE_DIR}/src/gf/ref/poke_lvl1
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/include
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/poke_lvl1
)
target_link_libraries(poke-encrypt-ladder-protocol-shape.test_${SVARIANT_LOWER}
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
    target_compile_options(poke-encrypt-ladder-protocol-shape.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke-encrypt-ladder-protocol-shape.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
endif()
add_test(poke-encrypt-ladder-protocol-shape.test_${SVARIANT_LOWER} poke-encrypt-ladder-protocol-shape.test_${SVARIANT_LOWER} 1)
# Permanent ladder regression alias for protocol-shaped mixed-lane coverage.
add_test(ladder3pt-protocol-shaped-mixed-lane.test_${SVARIANT_LOWER} poke-encrypt-ladder-protocol-shape.test_${SVARIANT_LOWER} 1)

add_executable(poke-encrypt-ladder-lane-swap.test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-encrypt-ladder-lane-swap.c)
target_include_directories(poke-encrypt-ladder-lane-swap.test_${SVARIANT_LOWER} PRIVATE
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
    ${PROJECT_SOURCE_DIR}/src/gf/ref/poke_lvl1
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/include
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/poke_lvl1
)
target_link_libraries(poke-encrypt-ladder-lane-swap.test_${SVARIANT_LOWER}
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
    target_compile_options(poke-encrypt-ladder-lane-swap.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke-encrypt-ladder-lane-swap.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
endif()
add_test(poke-encrypt-ladder-lane-swap.test_${SVARIANT_LOWER} poke-encrypt-ladder-lane-swap.test_${SVARIANT_LOWER} 1)

add_executable(poke-encrypt-ladder-lane-decouple.test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-encrypt-ladder-lane-decouple.c)
target_include_directories(poke-encrypt-ladder-lane-decouple.test_${SVARIANT_LOWER} PRIVATE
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
    ${PROJECT_SOURCE_DIR}/src/gf/ref/poke_lvl1
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/include
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/poke_lvl1
)
target_link_libraries(poke-encrypt-ladder-lane-decouple.test_${SVARIANT_LOWER}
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
    target_compile_options(poke-encrypt-ladder-lane-decouple.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke-encrypt-ladder-lane-decouple.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
endif()
add_test(poke-encrypt-ladder-lane-decouple.test_${SVARIANT_LOWER} poke-encrypt-ladder-lane-decouple.test_${SVARIANT_LOWER} 1)

add_executable(poke-encrypt-ladder-scalar-shape.test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-encrypt-ladder-scalar-shape.c)
target_include_directories(poke-encrypt-ladder-scalar-shape.test_${SVARIANT_LOWER} PRIVATE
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
    ${PROJECT_SOURCE_DIR}/src/gf/ref/poke_lvl1
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/include
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/poke_lvl1
)
target_link_libraries(poke-encrypt-ladder-scalar-shape.test_${SVARIANT_LOWER}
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
    target_compile_options(poke-encrypt-ladder-scalar-shape.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke-encrypt-ladder-scalar-shape.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
endif()
add_test(poke-encrypt-ladder-scalar-shape.test_${SVARIANT_LOWER} poke-encrypt-ladder-scalar-shape.test_${SVARIANT_LOWER} 1)

add_executable(poke-encrypt-stage-isog.test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-encrypt-stage-isog.c)
target_include_directories(poke-encrypt-stage-isog.test_${SVARIANT_LOWER} PRIVATE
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
    ${PROJECT_SOURCE_DIR}/src/gf/ref/poke_lvl1
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/include
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/poke_lvl1
)
target_link_libraries(poke-encrypt-stage-isog.test_${SVARIANT_LOWER}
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
    target_compile_options(poke-encrypt-stage-isog.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke-encrypt-stage-isog.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
endif()
add_test(poke-encrypt-stage-isog.test_${SVARIANT_LOWER} poke-encrypt-stage-isog.test_${SVARIANT_LOWER} 1)

add_executable(poke-encrypt-stage-mask.test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-encrypt-stage-mask.c)
target_include_directories(poke-encrypt-stage-mask.test_${SVARIANT_LOWER} PRIVATE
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
    ${PROJECT_SOURCE_DIR}/src/gf/ref/poke_lvl1
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/include
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/poke_lvl1
)
target_link_libraries(poke-encrypt-stage-mask.test_${SVARIANT_LOWER}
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
    target_compile_options(poke-encrypt-stage-mask.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke-encrypt-stage-mask.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
endif()
add_test(poke-encrypt-stage-mask.test_${SVARIANT_LOWER} poke-encrypt-stage-mask.test_${SVARIANT_LOWER} 1)

add_executable(poke-vxadd-xadd.test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-vxadd-xadd-test.c)
target_include_directories(poke-vxadd-xadd.test_${SVARIANT_LOWER} PRIVATE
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
    ${PROJECT_SOURCE_DIR}/src/gf/ref/poke_lvl1
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/include
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/poke_lvl1
)
target_link_libraries(poke-vxadd-xadd.test_${SVARIANT_LOWER}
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
    target_compile_options(poke-vxadd-xadd.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke-vxadd-xadd.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
endif()
add_test(poke-vxadd-xadd.test_${SVARIANT_LOWER} poke-vxadd-xadd.test_${SVARIANT_LOWER})

add_executable(poke-encrypt-ct-fields.test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-encrypt-ct-fields.c)
target_include_directories(poke-encrypt-ct-fields.test_${SVARIANT_LOWER} PRIVATE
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
    ${PROJECT_SOURCE_DIR}/src/gf/ref/poke_lvl1
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/include
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/poke_lvl1
)
target_link_libraries(poke-encrypt-ct-fields.test_${SVARIANT_LOWER}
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
    target_compile_options(poke-encrypt-ct-fields.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke-encrypt-ct-fields.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
endif()
add_test(poke-encrypt-ct-fields.test_${SVARIANT_LOWER} poke-encrypt-ct-fields.test_${SVARIANT_LOWER} 1)

add_executable(poke-encrypt-full-diff.test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-encrypt-full-diff.c)
target_include_directories(poke-encrypt-full-diff.test_${SVARIANT_LOWER} PRIVATE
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
    ${PROJECT_SOURCE_DIR}/src/gf/ref/poke_lvl1
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/include
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/poke_lvl1
)
target_link_libraries(poke-encrypt-full-diff.test_${SVARIANT_LOWER}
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
    target_compile_options(poke-encrypt-full-diff.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke-encrypt-full-diff.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
endif()
add_test(poke-encrypt-full-diff.test_${SVARIANT_LOWER} poke-encrypt-full-diff.test_${SVARIANT_LOWER} 1)

add_executable(poke-encrypt-biscalar-tail.test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-encrypt-biscalar-tail-test.c)
target_include_directories(poke-encrypt-biscalar-tail.test_${SVARIANT_LOWER} PRIVATE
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
    ${PROJECT_SOURCE_DIR}/src/gf/ref/poke_lvl1
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/include
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/poke_lvl1
)
target_link_libraries(poke-encrypt-biscalar-tail.test_${SVARIANT_LOWER}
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
    target_compile_options(poke-encrypt-biscalar-tail.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke-encrypt-biscalar-tail.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
endif()
add_test(poke-encrypt-biscalar-tail.test_${SVARIANT_LOWER} poke-encrypt-biscalar-tail.test_${SVARIANT_LOWER} 6)

add_executable(poke-encrypt-decrypt-correlation.test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-encrypt-decrypt-correlation.c)
target_include_directories(poke-encrypt-decrypt-correlation.test_${SVARIANT_LOWER} PRIVATE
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
    ${PROJECT_SOURCE_DIR}/src/gf/ref/poke_lvl1
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/include
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/poke_lvl1
)
target_link_libraries(poke-encrypt-decrypt-correlation.test_${SVARIANT_LOWER}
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
    target_compile_options(poke-encrypt-decrypt-correlation.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
target_compile_options(poke-encrypt-decrypt-correlation.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
endif()
add_test(poke-encrypt-decrypt-correlation.test_${SVARIANT_LOWER} poke-encrypt-decrypt-correlation.test_${SVARIANT_LOWER} 1)

add_executable(poke-encrypt-ea-preconditions.test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-encrypt-ea-preconditions.c)
target_include_directories(poke-encrypt-ea-preconditions.test_${SVARIANT_LOWER} PRIVATE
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
    ${PROJECT_SOURCE_DIR}/src/gf/ref/poke_lvl1
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/include
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/poke_lvl1
)
target_link_libraries(poke-encrypt-ea-preconditions.test_${SVARIANT_LOWER}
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
target_compile_definitions(poke-encrypt-ea-preconditions.test_${SVARIANT_LOWER} PRIVATE
  TEST_SVARIANT_UPPER=${SVARIANT_UPPER}
  TEST_SVARIANT_LOWER=${SVARIANT_LOWER}
)
target_compile_options(poke-encrypt-ea-preconditions.test_${SVARIANT_LOWER} PRIVATE
  $<$<COMPILE_LANG_AND_ID:C,Clang>:-Wno-unused-function>
)
if(MSVC)
  target_compile_options(poke-encrypt-ea-preconditions.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
endif()
add_test(poke-encrypt-ea-preconditions.test_${SVARIANT_LOWER} poke-encrypt-ea-preconditions.test_${SVARIANT_LOWER} 1)
