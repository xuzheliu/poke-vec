# gf_vec test - poke_lvl1
# Basic test for vectorized Fp2 arithmetic

set(GF_VEC_TEST_SOURCES
    fp2_vec_test.c
)

add_executable(gf_vec_test_${SVARIANT_LOWER} ${GF_VEC_TEST_SOURCES})

target_include_directories(gf_vec_test_${SVARIANT_LOWER} PRIVATE
    ${INC_COMMON}
    ${INC_GF_VEC}
    ${CMAKE_CURRENT_SOURCE_DIR}/..
)

target_link_libraries(gf_vec_test_${SVARIANT_LOWER}
    ${LIB_GF_VEC_${SVARIANT_UPPER}}
)

# Add AVX-512 flags
if(NOT MSVC)
    target_compile_options(gf_vec_test_${SVARIANT_LOWER} PRIVATE 
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(gf_vec_test_${SVARIANT_LOWER} PRIVATE 
        /arch:AVX512
    )
endif()

add_test(NAME gf_vec_test_${SVARIANT_LOWER} COMMAND gf_vec_test_${SVARIANT_LOWER})
