set(GF_REF_DIR ${PROJECT_SOURCE_DIR}/src/gf/ref)
set(GFX_DIR ${GF_REF_DIR}/gfx)
set(GF_OPT_DIR ${PROJECT_SOURCE_DIR}/src/gf/avx512/r52p431)
set(INC_GF ${GF_REF_DIR}/include CACHE INTERNAL "Reference GF public include directory")
set(INC_GF_OPT ${GF_OPT_DIR}/include CACHE INTERNAL "Optimized field helper include directory")
set(INC_GF_R51_OPT ${CMAKE_CURRENT_SOURCE_DIR} CACHE INTERNAL "POKE lvl1 RADIX-51 field include directory")
set(INC_GF_VEC_POKE_LVL1 ${CMAKE_CURRENT_SOURCE_DIR} CACHE INTERNAL "RADIX-51 compatibility include directory")

set(SVARIANT poke_lvl1)
set(SVARIANT_UPPER POKE_LVL1)
set(SVARIANT_LOWER poke_lvl1)
set(LIB_GF_${SVARIANT_UPPER} poke_gf_${SVARIANT} CACHE INTERNAL "LIB")
set(INC_GF_${SVARIANT_UPPER} ${CMAKE_CURRENT_SOURCE_DIR} CACHE INTERNAL "INC")

add_library(${LIB_GF_${SVARIANT_UPPER}}
    ${GFX_DIR}/fp.c
    ${GFX_DIR}/fp2.c
    ${GFX_DIR}/mp.c
    ${PROJECT_SOURCE_DIR}/src/gf/asm/${SVARIANT}/fp.S
    ${PROJECT_SOURCE_DIR}/src/gf/asm/${SVARIANT}/fp2.S
    ${PROJECT_SOURCE_DIR}/src/gf/asm/${SVARIANT}/constants.c
    ${PROJECT_SOURCE_DIR}/src/gf/asm/fp_exp.c
    fp431.c
    fp2.c
)
target_include_directories(${LIB_GF_${SVARIANT_UPPER}} PUBLIC
    ${PROJECT_SOURCE_DIR}/src/gf/avx512/include)
target_include_directories(${LIB_GF_${SVARIANT_UPPER}} PRIVATE
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_GF}
    ${INC_GF_OPT}
    ${INC_GF_R51_OPT}
    ${INC_PUBLIC}
)
target_compile_definitions(${LIB_GF_${SVARIANT_UPPER}} PRIVATE POKE_GF_ASM=1 POKE_GF_EXP_CHAIN=1)
target_compile_options(${LIB_GF_${SVARIANT_UPPER}} PRIVATE -mbmi2 -madx)

if(ENABLE_TESTS)
    add_subdirectory(test)
endif()
