set(SOURCE_FILES_GF_${SVARIANT_UPPER}_REF
    ${GFX_DIR}/fp.c
    ${GFX_DIR}/fp2.c
    ${GFX_DIR}/mp.c
    fp_p431.c
    ${GFX_OPT_DIR}/fp2_vec.c
)

add_library(${LIB_GF_${SVARIANT_UPPER}} ${SOURCE_FILES_GF_${SVARIANT_UPPER}_REF})
target_include_directories(${LIB_GF_${SVARIANT_UPPER}} PRIVATE ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_GF} include ${PROJECT_SOURCE_DIR}/include ${INC_GF_VEC_POKE_LVL1})
target_compile_options(${LIB_GF_${SVARIANT_UPPER}} PRIVATE ${C_OPT_FLAGS})

# Add AVX-512 flags for vectorized source files
if(NOT MSVC)
    set_source_files_properties(${GFX_OPT_DIR}/fp2_vec.c PROPERTIES COMPILE_FLAGS "-mavx512f -mavx512ifma")
endif()

add_subdirectory(test)
