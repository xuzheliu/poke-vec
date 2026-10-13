set(GF_REF_DIR ${PROJECT_SOURCE_DIR}/src/gf/ref)
set(GFX_DIR ${GF_REF_DIR}/gfx)
set(INC_GF ${GF_REF_DIR}/include CACHE INTERNAL "Reference GF public include directory")
set(INC_GF_OPT ${CMAKE_CURRENT_SOURCE_DIR}/include CACHE INTERNAL "RADIX-52 field include directory")
set(INC_GF_VEC_POKE_LVL1 ${CMAKE_CURRENT_SOURCE_DIR} CACHE INTERNAL "RADIX-52 field include directory")
set(SVARIANT poke_lvl1)
set(SVARIANT_UPPER POKE_LVL1)
set(SVARIANT_LOWER poke_lvl1)
set(LIB_GF_${SVARIANT_UPPER} poke_gf_${SVARIANT} CACHE INTERNAL "LIB")
set(INC_GF_${SVARIANT_UPPER} ${CMAKE_CURRENT_SOURCE_DIR} CACHE INTERNAL "INC")

add_library(${LIB_GF_${SVARIANT_UPPER}}
    ${GFX_DIR}/fp.c ${GFX_DIR}/fp2.c ${GFX_DIR}/mp.c
    ${GF_REF_DIR}/poke_lvl1/fp_p431.c
    fp431_vec.c gfx/fp2_52.c gfx/fp2_vec.c)
target_include_directories(${LIB_GF_${SVARIANT_UPPER}} PUBLIC
    ${PROJECT_SOURCE_DIR}/src/gf/avx512/include)
target_include_directories(${LIB_GF_${SVARIANT_UPPER}} PRIVATE
    ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_GF}
    ${INC_PUBLIC} ${INC_GF_OPT} ${INC_GF_VEC_POKE_LVL1})

if(ENABLE_TESTS)
    add_subdirectory(test)
endif()
