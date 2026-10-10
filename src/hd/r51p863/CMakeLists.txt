set(HD_REF_DIR ${PROJECT_SOURCE_DIR}/src/hd/ref)
set(HD_OPT_DIR ${CMAKE_CURRENT_SOURCE_DIR})
set(HDX_DIR ${HD_REF_DIR}/hdx CACHE INTERNAL "Reference HD shared source directory")
set(HDX_OPT_DIR ${HD_OPT_DIR}/hdx CACHE INTERNAL "Optimized HD shared source directory")
set(INC_HD ${HD_REF_DIR}/include CACHE INTERNAL "HD public include directory")
set(INC_HD_OPT ${HD_OPT_DIR}/include CACHE INTERNAL "RADIX-51 HD compatibility include directory")

set(SVARIANT poke_lvl5)
set(SVARIANT_UPPER POKE_LVL5)
set(SVARIANT_LOWER poke_lvl5)
set(LIB_HD_${SVARIANT_UPPER} poke_hd_${SVARIANT} CACHE INTERNAL "LIB")
set(INC_HD_${SVARIANT_UPPER} ${HD_REF_DIR}/${SVARIANT}/include CACHE INTERNAL "INC")

add_subdirectory(${HD_REF_DIR}/${SVARIANT} ${CMAKE_CURRENT_BINARY_DIR}/${SVARIANT})

target_sources(${LIB_HD_${SVARIANT_UPPER}} PRIVATE
    ${HDX_OPT_DIR}/chain.c
        ${PROJECT_SOURCE_DIR}/src/hd/vec/gluing_dbl.c
        ${PROJECT_SOURCE_DIR}/src/hd/vec/gluing_ladder.c
    ${HDX_OPT_DIR}/generic_step.c
    ${HDX_OPT_DIR}/gluing_step.c
    ${HDX_OPT_DIR}/spiliting_step.c
)
target_include_directories(${LIB_HD_${SVARIANT_UPPER}} PRIVATE
    ${PROJECT_SOURCE_DIR}/src/hd/vec
        ${INC_HD_OPT}
    ${INC_EC_VEC}
    ${INC_GF_R51_OPT}
    ${INC_GF_OPT}
    ${INC_GF_VEC_POKE_LVL1}
)

if(ENABLE_TESTS)
    include(${PROJECT_SOURCE_DIR}/src/hd/test/HDVectorTests.cmake)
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
            HD_REDUCTION_CONTRACT_POKE_PATH=\"${PROJECT_SOURCE_DIR}/src/poke/r51p863/pokex/poke.c\"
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
    return()

    add_executable(hd-gluing-step.test_poke_lvl5
        ${HD_OPT_DIR}/test/gluing-step-test.c
    )
    target_include_directories(hd-gluing-step.test_poke_lvl5 PRIVATE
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
        ${INC_COMMON}
        ${INC_PRECOMP_POKE_LVL5}
        ${INC_PUBLIC}
    )
    target_link_libraries(hd-gluing-step.test_poke_lvl5
        ${LIB_HD_POKE_LVL5}
        ${LIB_EC_POKE_LVL5}
        ${LIB_GF_POKE_LVL5}
        ${LIB_INTBIG}
        ${GMP}
        poke_common_sys
    )
    add_test(NAME hd-gluing-step.test_poke_lvl5
        COMMAND hd-gluing-step.test_poke_lvl5
    )
    set_tests_properties(hd-gluing-step.test_poke_lvl5 PROPERTIES
        LABELS "hd;poke_lvl5;vector;gluing;product-to-theta;opt"
    )

    add_executable(hd-boundary.test_poke_lvl5
        ${HD_OPT_DIR}/test/boundary-test.c
    )
    target_include_directories(hd-boundary.test_poke_lvl5 PRIVATE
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
        ${INC_COMMON}
        ${INC_PRECOMP_POKE_LVL5}
        ${INC_PUBLIC}
    )
    target_link_libraries(hd-boundary.test_poke_lvl5
        ${LIB_HD_POKE_LVL5}
        ${LIB_EC_POKE_LVL5}
        ${LIB_GF_POKE_LVL5}
        ${LIB_INTBIG}
        poke_common_sys
    )
    add_test(NAME hd-boundary.test_poke_lvl5
        COMMAND hd-boundary.test_poke_lvl5
    )
    set_tests_properties(hd-boundary.test_poke_lvl5 PROPERTIES
        LABELS "hd;poke_lvl5;vector;boundary;lazy-reduction;opt"
    )

    add_executable(hd-reduction-contract.test_poke_lvl5
        ${HD_OPT_DIR}/test/reduction-contract-test.c
    )
    add_test(NAME hd-reduction-contract.test_poke_lvl5
        COMMAND hd-reduction-contract.test_poke_lvl5
            ${HDX_OPT_DIR}/chain.c
            ${PROJECT_SOURCE_DIR}/src/poke/r51p863/pokex/poke.c
    )
    set_tests_properties(hd-reduction-contract.test_poke_lvl5 PROPERTIES
        LABELS "hd;poke_lvl5;vector;boundary;lazy-reduction;opt"
    )

    add_executable(hd-generic-step.test_poke_lvl5
        ${HD_OPT_DIR}/test/generic-step-test.c
    )
    target_include_directories(hd-generic-step.test_poke_lvl5 PRIVATE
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
    )
    target_link_libraries(hd-generic-step.test_poke_lvl5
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
    add_test(NAME hd-generic-step.test_poke_lvl5
        COMMAND hd-generic-step.test_poke_lvl5 400
    )
    set_tests_properties(hd-generic-step.test_poke_lvl5 PROPERTIES
        LABELS "hd;poke_lvl5;vector;generic-step;theta-dbl;generic-eval;opt"
    )
endif()
