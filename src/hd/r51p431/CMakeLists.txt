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
        ${PROJECT_SOURCE_DIR}/src/hd/vec/gluing_dbl.c
        ${PROJECT_SOURCE_DIR}/src/hd/vec/gluing_ladder.c
        ${HDX_OPT_DIR}/generic_step.c
        ${HDX_OPT_DIR}/gluing_step.c
        ${HDX_OPT_DIR}/spiliting_step.c
    )
    target_include_directories(${LIB_HD_POKE_LVL1} PRIVATE
        ${PROJECT_SOURCE_DIR}/src/hd/vec
        ${INC_HD_OPT}
        ${INC_EC_VEC}
        ${INC_GF_R51_OPT}
        ${INC_GF_OPT}
        ${INC_GF_VEC_POKE_LVL1}
    )
endif()

if(ENABLE_TESTS AND DEFINED LIB_HD_POKE_LVL1)
    include(${PROJECT_SOURCE_DIR}/src/hd/test/HDVectorTests.cmake)
    set(HD_R51P431_TEST_INCLUDE_DIRS
        ${INC_HD_OPT}
        ${INC_HD}
        ${HD_REF_DIR}/hdx
        ${INC_EC}
        ${INC_EC_VEC}
        ${INC_GF}
        ${INC_GF_POKE_LVL1}
        ${INC_GF_R51_OPT}
        ${INC_GF_OPT}
        ${INC_GF_VEC_POKE_LVL1}
        ${INC_INTBIG}
        ${INC_QUATERNION}
        ${INC_KLPT}
        ${INC_ID2ISO}
        ${INC_COMMON}
        ${INC_PRECOMP_POKE_LVL1}
        ${INC_PUBLIC}
    )
    set(HD_R51P431_TEST_LIBRARIES
        ${LIB_HD_POKE_LVL1}
        ${LIB_EC_POKE_LVL1}
        ${LIB_GF_POKE_LVL1}
        ${LIB_ID2ISO_POKE_LVL1}
        ${LIB_KLPT_POKE_LVL1}
        ${LIB_QUATERNION}
        ${LIB_INTBIG}
        ${GMP}
        poke_common_sys
    )
    poke_add_hd_vector_tests(
        RADIX51_SCHEDULES
        VARIANT poke_lvl1
        SOURCES
            ${HD_OPT_DIR}/test/generic-step-test.c
            ${HD_OPT_DIR}/test/gluing-step-test.c
        INCLUDE_DIRS ${HD_R51P431_TEST_INCLUDE_DIRS}
        LIBRARIES ${HD_R51P431_TEST_LIBRARIES}
    )
    if(UNIX)
        target_compile_definitions(hd-correctness.test_poke_lvl1 PRIVATE HD_DEBUG_CONTRACT_TEST=1)
        target_link_options(hd-correctness.test_poke_lvl1 PRIVATE
            "-Wl,--wrap=generic_codomain_8torsion1x4x2x1w")
    endif()
endif()
