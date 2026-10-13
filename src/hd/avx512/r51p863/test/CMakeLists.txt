if(ENABLE_TESTS)
    include(${PROJECT_SOURCE_DIR}/src/hd/avx512/test/HDVectorTests.cmake)
    poke_add_hd_vector_tests(
        RADIX51_SCHEDULES
        LVL5_CONTRACTS
        VARIANT poke_lvl5
        SOURCES
            ${HD_OPT_DIR}/test/generic-step-test.c
            ${HD_OPT_DIR}/test/gluing-step-test.c
        CONTRACT_SOURCES
            ${HD_OPT_DIR}/test/boundary-test.c
            ${HD_OPT_DIR}/test/reduction-contract-test.c
        CONTRACT_DEFINITIONS
            HD_REDUCTION_CONTRACT_CHAIN_PATH=\"${HDX_OPT_DIR}/chain.c\"
            HD_REDUCTION_CONTRACT_POKE_PATH=\"${PROJECT_SOURCE_DIR}/src/poke/avx512/r51p863/pokex/poke.c\"
        INCLUDE_DIRS
            ${INC_HD_OPT}
            ${INC_HD}
            ${HD_REF_DIR}/hdx
            ${INC_EC}
            ${INC_EC_VEC}
            ${INC_GF}
            ${INC_GF_POKE_LVL5}
            ${INC_GF_R51_OPT}
            ${INC_GF_OPT}
            ${INC_GF_VEC_POKE_LVL1}
            ${INC_INTBIG}
            ${INC_QUATERNION}
            ${INC_KLPT}
            ${INC_ID2ISO}
            ${INC_COMMON}
            ${INC_PRECOMP_POKE_LVL5}
            ${INC_PUBLIC}
        LIBRARIES
            ${LIB_HD_POKE_LVL5}
            ${LIB_EC_POKE_LVL5}
            ${LIB_GF_POKE_LVL5}
            ${LIB_ID2ISO_POKE_LVL5}
            ${LIB_KLPT_POKE_LVL5}
            ${LIB_QUATERNION}
            ${LIB_INTBIG}
            ${GMP}
            poke_common_sys
    )
    # Fault injection is confined to the correctness runner. Production and
    # benchmark binaries keep the ordinary symbol bindings.
    if(UNIX)
        target_compile_definitions(hd-correctness.test_poke_lvl5 PRIVATE HD_DEBUG_CONTRACT_TEST=1)
        target_link_options(hd-correctness.test_poke_lvl5 PRIVATE
            "-Wl,--wrap=generic_codomain_8torsion1x4x2x1w")
    endif()
endif()
