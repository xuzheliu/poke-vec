# gf_vec poke_lvl1 variant
# Vectorized GF(p431) and GF(p431^2) arithmetic

set(INC_GF_VEC ${CMAKE_CURRENT_SOURCE_DIR}/../include)

set(SOURCE_FILES_GF_VEC_${SVARIANT_UPPER}
    fp2_vec.c
)

# Library target
set(LIB_GF_VEC_${SVARIANT_UPPER} poke_gf_vec_${SVARIANT_LOWER})
add_library(${LIB_GF_VEC_${SVARIANT_UPPER}} ${SOURCE_FILES_GF_VEC_${SVARIANT_UPPER}})

target_include_directories(${LIB_GF_VEC_${SVARIANT_UPPER}} PRIVATE 
    ${INC_COMMON} 
    ${INC_GF_VEC}
    ${CMAKE_CURRENT_SOURCE_DIR}
)

# Add AVX-512 flags
if(NOT MSVC)
    target_compile_options(${LIB_GF_VEC_${SVARIANT_UPPER}} PRIVATE 
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(${LIB_GF_VEC_${SVARIANT_UPPER}} PRIVATE 
        /arch:AVX512
    )
endif()

target_compile_options(${LIB_GF_VEC_${SVARIANT_UPPER}} PRIVATE ${C_OPT_FLAGS})

# Add test subdirectory
add_subdirectory(test)
