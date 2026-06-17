if(POKE_LVL1_GF_BACKEND STREQUAL "modarith52")
    set(POKE_LVL1_GF_SOURCE fp_p431_radix52.c)
    set(POKE_LVL1_GF_COMPILE_DEFS POKE_GF_BACKEND_RADIX52=1)
else()
    set(POKE_LVL1_GF_SOURCE fp_p431.c)
    set(POKE_LVL1_GF_COMPILE_DEFS)
endif()

set(SOURCE_FILES_GF_${SVARIANT_UPPER}_REF
    ${GFX_DIR}/fp2.c
    ${GFX_DIR}/mp.c
    ${POKE_LVL1_GF_SOURCE}
    ${PROJECT_SOURCE_DIR}/src/gf/opt/poke_lvl1/fp431_vec.c
    ${GFX_OPT_DIR}/fp2_52.c
    ${GFX_OPT_DIR}/fp2_vec.c
)

if(NOT POKE_LVL1_GF_BACKEND STREQUAL "modarith52")
    list(APPEND SOURCE_FILES_GF_${SVARIANT_UPPER}_REF ${GFX_DIR}/fp.c)
endif()

add_library(${LIB_GF_${SVARIANT_UPPER}} ${SOURCE_FILES_GF_${SVARIANT_UPPER}_REF})
target_include_directories(${LIB_GF_${SVARIANT_UPPER}} PRIVATE ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_GF} include ${PROJECT_SOURCE_DIR}/include ${INC_GF_OPT} ${INC_GF_VEC_POKE_LVL1})
target_compile_options(${LIB_GF_${SVARIANT_UPPER}} PRIVATE ${C_OPT_FLAGS})
target_compile_definitions(${LIB_GF_${SVARIANT_UPPER}} PRIVATE ${POKE_LVL1_GF_COMPILE_DEFS})

# Add AVX-512 flags for vectorized source files
if(NOT MSVC)
    set_source_files_properties(${PROJECT_SOURCE_DIR}/src/gf/opt/poke_lvl1/fp431_vec.c PROPERTIES COMPILE_FLAGS "-mavx512f -mavx512ifma")
    set_source_files_properties(${GFX_OPT_DIR}/fp2_52.c PROPERTIES COMPILE_FLAGS "-mavx512f -mavx512ifma -mavx512vl -mavx512dq")
    set_source_files_properties(${GFX_OPT_DIR}/fp2_vec.c PROPERTIES COMPILE_FLAGS "-mavx512f -mavx512ifma")
endif()

add_subdirectory(test)
