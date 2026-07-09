foreach(SVARIANT ${SVARIANT_S})
    string(TOUPPER ${SVARIANT} SVARIANT_UPPER)
    string(TOLOWER ${SVARIANT} SVARIANT_LOWER)

    if(SVARIANT_LOWER STREQUAL "poke_lvl1")
        set(KAT_LVL 1)
    elseif(SVARIANT_LOWER STREQUAL "poke_lvl3")
        set(KAT_LVL 3)
    elseif(SVARIANT_LOWER STREQUAL "poke_lvl5")
        set(KAT_LVL 5)
    else()
        continue()
    endif()

    set(KAT_INC_EC_VEC ${INC_EC_VEC})
    if(DEFINED INC_EC_VEC_${SVARIANT_UPPER})
        set(KAT_INC_EC_VEC ${INC_EC_VEC_${SVARIANT_UPPER}})
    endif()

    set(KAT_INC_GF_R51_OPT ${INC_GF_R51_OPT})
    if(DEFINED INC_GF_R51_OPT_${SVARIANT_UPPER})
        set(KAT_INC_GF_R51_OPT ${INC_GF_R51_OPT_${SVARIANT_UPPER}})
    endif()

    set(KAT_INC_GF_VEC ${INC_GF_VEC_${SVARIANT_UPPER}})
    if(SVARIANT_LOWER STREQUAL "poke_lvl1")
        if(POKE_BUILD_TYPE STREQUAL "r51p431" OR
           (POKE_BUILD_TYPE STREQUAL "opt" AND POKE_OPT_LVL1_BACKEND STREQUAL "r51p431"))
            set(KAT_INC_GF_VEC ${PROJECT_SOURCE_DIR}/src/gf/r51p431)
        else()
            set(KAT_INC_GF_VEC ${PROJECT_SOURCE_DIR}/src/gf/r52p431)
        endif()
    endif()

    set(KAT_INCS
        ${INC_POKE}
        ${INC_POKE_${SVARIANT_UPPER}}
        ${INC_EC}
        ${KAT_INC_EC_VEC}
        ${INC_GF}
        ${INC_GF_${SVARIANT_UPPER}}
        ${INC_GF_OPT}
        ${KAT_INC_GF_R51_OPT}
        ${INC_INTBIG}
        ${INC_QUATERNION}
        ${INC_ID2ISO}
        ${INC_COMMON}
        ${INC_PRECOMP_${SVARIANT_UPPER}}
        ${INC_HD}
        ${INC_PUBLIC}
        ${KAT_INC_GF_VEC}
        ${PROJECT_SOURCE_DIR}/src/hd/ref/include
    )

    set(KAT_LIBS
        ${LIB_POKE_${SVARIANT_UPPER}}
        ${LIB_EC_${SVARIANT_UPPER}}
        ${LIB_GF_${SVARIANT_UPPER}}
        ${LIB_ID2ISO_${SVARIANT_UPPER}}
        ${LIB_HD_${SVARIANT_UPPER}}
        ${LIB_INTBIG}
        ${GMP}
        poke_common_test
    )

    if(NOT POKE_BUILD_TYPE STREQUAL "ref")
        set(KAT_TARGET poke-pke-kat_${SVARIANT_LOWER})
        add_executable(${KAT_TARGET} poke_pke_kat.c)
        target_compile_definitions(${KAT_TARGET} PRIVATE POKE_KAT_LVL=${KAT_LVL})
        target_include_directories(${KAT_TARGET} PRIVATE ${KAT_INCS})
        target_link_libraries(${KAT_TARGET} ${KAT_LIBS})
        add_test(NAME ${KAT_TARGET} COMMAND ${KAT_TARGET})
        set_tests_properties(${KAT_TARGET} PROPERTIES LABELS "kat;poke;${SVARIANT_LOWER};pke")
    endif()

    if(POKE_BUILD_TYPE STREQUAL "ref")
        set(GEN_TARGET poke-pke-kat-generate_${SVARIANT_LOWER})
        add_executable(${GEN_TARGET} poke_pke_kat.c)
        target_compile_definitions(${GEN_TARGET} PRIVATE POKE_KAT_GEN=1 POKE_KAT_LVL=${KAT_LVL})
        target_include_directories(${GEN_TARGET} PRIVATE ${KAT_INCS})
        target_link_libraries(${GEN_TARGET} ${KAT_LIBS})
    endif()
endforeach()
