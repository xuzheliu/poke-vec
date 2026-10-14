add_compile_definitions(POKE_TEST_LEVEL=1)

if(ENABLE_TESTS AND DEFINED LIB_HD_POKE_LVL1)
    include(${PROJECT_SOURCE_DIR}/src/hd/avx512/test/HDVectorTests.cmake)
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
            ${PROJECT_SOURCE_DIR}/src/hd/avx512/test/generic-step-test.c
            ${PROJECT_SOURCE_DIR}/src/hd/avx512/test/gluing-step-test.c
        INCLUDE_DIRS ${HD_R51P431_TEST_INCLUDE_DIRS}
        LIBRARIES ${HD_R51P431_TEST_LIBRARIES}
    )
    if(UNIX)
        target_compile_definitions(hd-correctness.test_poke_lvl1 PRIVATE HD_DEBUG_CONTRACT_TEST=1)
        target_link_options(hd-correctness.test_poke_lvl1 PRIVATE
            "-Wl,--wrap=generic_codomain_8torsion1x4x2x1w")
    endif()
endif()
