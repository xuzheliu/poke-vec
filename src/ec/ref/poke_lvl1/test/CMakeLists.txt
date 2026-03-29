# add_executable(basis-gen.test_${SVARIANT_LOWER} ${ECX_DIR}/test/basis-gen-test.c)
# target_include_directories(basis-gen.test_${SVARIANT_LOWER} PRIVATE ${INC_GF} ${INC_GF_${SVARIANT_UPPER}} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_INTBIG} ${INC_EC})
# target_link_libraries(basis-gen.test_${SVARIANT_LOWER} ${LIB_INTBIG} ${LIB_EC_${SVARIANT_UPPER}})

add_executable(biextension.test_${SVARIANT_LOWER} ${ECX_DIR}/test/biextension-test.c)
target_include_directories(biextension.test_${SVARIANT_LOWER} PRIVATE ${INC_GF} ${INC_GF_${SVARIANT_UPPER}} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_INTBIG} ${INC_QUATERNION} ${INC_EC} ${INC_PUBLIC})
target_link_libraries(biextension.test_${SVARIANT_LOWER} ${LIB_INTBIG} ${LIB_EC_${SVARIANT_UPPER}} ${GMP} poke_common_sys)

# add_test(basis-gen.test_${SVARIANT_LOWER} basis-gen.test_${SVARIANT_LOWER} 10)
add_test(biextension.test_${SVARIANT_LOWER} biextension.test_${SVARIANT_LOWER} 10)

# ============================================================================
# Vectorized EC Operations Test (RADIX-52 vs RADIX-64 comparison)
# ============================================================================

# Include directories for gf_vec module
set(INC_GF_VEC ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/include)
set(INC_GF_VEC_PARAMS ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/poke_lvl1)
set(INC_FP431_VEC ${PROJECT_SOURCE_DIR}/src/gf/ref/poke_lvl1)

add_executable(vec-ec.test_${SVARIANT_LOWER} vec-ec-test.c)

target_compile_definitions(vec-ec.test_${SVARIANT_LOWER} PRIVATE
    $<$<CONFIG:Debug>:VEC3_ISOG_TRACE=1>
)

add_executable(ladder3pt-deep.test_${SVARIANT_LOWER} ladder3pt-deep-test.c)

add_executable(ladder3pt-compare.test_${SVARIANT_LOWER} ladder3pt-compare-test.c)

target_include_directories(vec-ec.test_${SVARIANT_LOWER} PRIVATE 
    ${INC_GF} 
    ${INC_GF_${SVARIANT_UPPER}} 
    ${INC_COMMON} 
    ${INC_PRECOMP_${SVARIANT_UPPER}} 
    ${INC_INTBIG} 
    ${INC_QUATERNION}
    ${INC_EC}
    ${INC_PUBLIC}
    ${INC_GF_VEC}
    ${INC_GF_VEC_PARAMS}
    ${INC_FP431_VEC}
)

target_include_directories(ladder3pt-deep.test_${SVARIANT_LOWER} PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_INTBIG}
    ${INC_QUATERNION}
    ${INC_EC}
    ${INC_PUBLIC}
    ${INC_GF_VEC}
    ${INC_GF_VEC_PARAMS}
    ${INC_FP431_VEC}
)

target_include_directories(ladder3pt-compare.test_${SVARIANT_LOWER} PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_INTBIG}
    ${INC_QUATERNION}
    ${INC_EC}
    ${INC_PUBLIC}
    ${INC_GF_VEC}
    ${INC_GF_VEC_PARAMS}
    ${INC_FP431_VEC}
)

target_link_libraries(vec-ec.test_${SVARIANT_LOWER} 
    ${LIB_EC_${SVARIANT_UPPER}} 
    ${LIB_INTBIG}
    ${LIB_QUATERNION}
    poke_gf_vec_${SVARIANT_LOWER}
    ${GMP} 
    poke_common_sys
    ${GMP}
)
target_link_options(vec-ec.test_${SVARIANT_LOWER} PRIVATE "LINKER:-Map=${CMAKE_CURRENT_BINARY_DIR}/vec-ec.test_${SVARIANT_LOWER}.map")

target_link_libraries(ladder3pt-deep.test_${SVARIANT_LOWER}
    ${LIB_EC_${SVARIANT_UPPER}}
    ${LIB_INTBIG}
    ${LIB_QUATERNION}
    poke_gf_vec_${SVARIANT_LOWER}
    ${GMP}
    poke_common_sys
    ${GMP}
)

target_link_libraries(ladder3pt-compare.test_${SVARIANT_LOWER}
    ${LIB_EC_${SVARIANT_UPPER}}
    ${LIB_INTBIG}
    ${LIB_QUATERNION}
    poke_gf_vec_${SVARIANT_LOWER}
    ${GMP}
    poke_common_sys
    ${GMP}
)

# Add AVX-512 compile flags for vectorized operations
if(NOT MSVC)
    target_compile_options(vec-ec.test_${SVARIANT_LOWER} PRIVATE 
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
    target_compile_options(ladder3pt-deep.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
    target_compile_options(ladder3pt-compare.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(vec-ec.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
    target_compile_options(ladder3pt-deep.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
    target_compile_options(ladder3pt-compare.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
endif()

add_test(vec-ec.test_${SVARIANT_LOWER} vec-ec.test_${SVARIANT_LOWER} 10)
add_test(ladder3pt-deep.test_${SVARIANT_LOWER} ladder3pt-deep.test_${SVARIANT_LOWER} 5 300)
add_test(ladder3pt-compare.test_${SVARIANT_LOWER} ladder3pt-compare.test_${SVARIANT_LOWER} 200)

add_executable(biscalar-8x.test_${SVARIANT_LOWER} biscalar-8x-test.c)

target_include_directories(biscalar-8x.test_${SVARIANT_LOWER} PRIVATE
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_INTBIG}
    ${INC_QUATERNION}
    ${INC_EC}
    ${INC_PUBLIC}
    ${INC_GF_VEC}
    ${INC_GF_VEC_PARAMS}
    ${INC_FP431_VEC}
)

target_link_libraries(biscalar-8x.test_${SVARIANT_LOWER}
    ${LIB_EC_${SVARIANT_UPPER}}
    ${LIB_INTBIG}
    ${LIB_QUATERNION}
    poke_gf_vec_${SVARIANT_LOWER}
    ${GMP}
    poke_common_sys
    ${GMP}
)

if(NOT MSVC)
    target_compile_options(biscalar-8x.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
endif()

add_test(biscalar-8x.test_${SVARIANT_LOWER} biscalar-8x.test_${SVARIANT_LOWER} 200)

# ============================================================================
# vec_3isog Protocol Parity Test (ecx vs poke_ecx comparison)
# ============================================================================

add_executable(vec3isog-protocol-diff.test_${SVARIANT_LOWER}
    vec3isog-protocol-diff-test.c
    ${CMAKE_SOURCE_DIR}/src/ec/ref/poke_ecx/curve.c
)

set_source_files_properties(${CMAKE_SOURCE_DIR}/src/ec/ref/poke_ecx/curve.c PROPERTIES
    COMPILE_DEFINITIONS "xDBLADD_4x1x1x2w=xDBLADD_4x1x1x2w_ecx_compare;xMUL_4x1x1x2w=xMUL_4x1x1x2w_ecx_compare;xADD_8x1x1x1w=xADD_8x1x1x1w_ecx_compare;xDBL_8x1x1x1w=xDBL_8x1x1x1w_ecx_compare;xDBLMUL_8x1x1x1w=xDBLMUL_8x1x1x1w_ecx_compare;vec_biscalar_8x1w=vec_biscalar_8x1w_ecx_compare;xDBLADD_2x4x1x1w=xDBLADD_2x4x1x1w_ecx_compare;xDBLADD_2x4x1x1w_trace=xDBLADD_2x4x1x1w_trace_ecx_compare;xADD_2x4x1x1w=xADD_2x4x1x1w_ecx_compare;vxadd_2x4x1x1w=vxadd_2x4x1x1w_ecx_compare;swap_points_2x4x1x1w=swap_points_2x4x1x1w_ecx_compare;ladder3pt_2x4x1x1w=ladder3pt_2x4x1x1w_ecx_compare;vec_blend_4x2w=vec_blend_4x2w_ecx_compare;mp_sub_p2_4x2w=mp_sub_p2_4x2w_ecx_compare;get_3_isog_1x2x2x2w=get_3_isog_1x2x2x2w_ecx_compare;xTPL_1x2x2x2w=xTPL_1x2x2x2w_ecx_compare;xTPLe=xTPLe_ecx_compare;eval_3_isog_8x1x1x1w=eval_3_isog_8x1x1x1w_ecx_compare;eval_3isog=eval_3isog_ecx_compare;vec_3isog=vec_3isog_ecx_compare;vec_3isog_poke_ecx_compare=vec_3isog_poke_ecx_shadow_compare"
)

target_compile_definitions(vec3isog-protocol-diff.test_${SVARIANT_LOWER} PRIVATE
    VEC3ISOG_TEST_DUAL=1
)

target_compile_definitions(${LIB_EC_${SVARIANT_UPPER}} PRIVATE
    VEC3ISOG_TEST_DUAL=1
)

target_include_directories(vec3isog-protocol-diff.test_${SVARIANT_LOWER} PRIVATE
    ${INC_POKE}
    ${INC_POKE_${SVARIANT_UPPER}}
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_INTBIG}
    ${INC_QUATERNION}
    ${INC_EC}
    ${INC_PUBLIC}
    ${INC_GF_VEC}
    ${INC_GF_VEC_PARAMS}
    ${INC_FP431_VEC}
)

target_link_libraries(vec3isog-protocol-diff.test_${SVARIANT_LOWER}
    ${LIB_POKE_${SVARIANT_UPPER}}
    ${LIB_ID2ISO_${SVARIANT_UPPER}}
    ${LIB_HD_${SVARIANT_UPPER}}
    ${LIB_EC_${SVARIANT_UPPER}}
    ${LIB_GF_${SVARIANT_UPPER}}
    ${LIB_INTBIG}
    ${LIB_QUATERNION}
    poke_gf_vec_${SVARIANT_LOWER}
    ${GMP}
    poke_common_sys
    ${GMP}
)

if(NOT MSVC)
    target_compile_options(vec3isog-protocol-diff.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
endif()

add_test(vec3isog-protocol-diff.test_${SVARIANT_LOWER} vec3isog-protocol-diff.test_${SVARIANT_LOWER} --fixture-only)
