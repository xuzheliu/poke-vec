set(HD_REF_DIR ${PROJECT_SOURCE_DIR}/src/hd/ref)
set(HD_OPT_DIR ${CMAKE_CURRENT_SOURCE_DIR})
set(HDX_DIR ${HD_REF_DIR}/hdx CACHE INTERNAL "Reference HD shared source directory")
set(HDX_OPT_DIR ${HD_OPT_DIR}/hdx CACHE INTERNAL "Optimized HD shared source directory")
set(INC_HD ${HD_REF_DIR}/include CACHE INTERNAL "HD public include directory")
set(INC_HD_OPT ${HD_OPT_DIR}/include CACHE INTERNAL "Optimized HD include directory")

# Build reference HD targets for the explicitly enabled variants, then append
# the POKE lvl1 packed theta-chain sources when that variant is active.
foreach(SVARIANT ${SVARIANT_S})
    string(TOUPPER ${SVARIANT} SVARIANT_UPPER)
    string(TOLOWER ${SVARIANT} SVARIANT_LOWER)
    set(LIB_HD_${SVARIANT_UPPER} poke_hd_${SVARIANT} CACHE INTERNAL "LIB")
    set(INC_HD_${SVARIANT_UPPER} ${HD_REF_DIR}/${SVARIANT}/include CACHE INTERNAL "INC")
    add_subdirectory(${HD_REF_DIR}/${SVARIANT} ${CMAKE_CURRENT_BINARY_DIR}/${SVARIANT})
endforeach()

if(DEFINED LIB_HD_POKE_LVL1)
    target_sources(${LIB_HD_POKE_LVL1} PRIVATE
        ${HDX_OPT_DIR}/chain.c
        ${PROJECT_SOURCE_DIR}/src/hd/avx512/hdx/gluing_dbl.c
        ${PROJECT_SOURCE_DIR}/src/hd/avx512/hdx/gluing_ladder.c
        ${HDX_OPT_DIR}/generic_step.c
        ${HDX_OPT_DIR}/gluing_step.c
        ${HDX_OPT_DIR}/spiliting_step.c
    )
    target_include_directories(${LIB_HD_POKE_LVL1} PRIVATE
        ${PROJECT_SOURCE_DIR}/src/hd/avx512/hdx
        ${INC_HD_OPT}
        ${INC_EC_VEC}
        ${INC_GF_R51_OPT}
        ${INC_GF_OPT}
        ${INC_GF_VEC_POKE_LVL1}
    )
endif()

if(ENABLE_TESTS)
    add_subdirectory(test)
endif()
