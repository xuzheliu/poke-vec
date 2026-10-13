set(EC_REF_DIR ${PROJECT_SOURCE_DIR}/src/ec/ref)
set(ECX_DIR ${EC_REF_DIR}/ecx CACHE INTERNAL "Reference EC shared source directory")
set(POKE_ECX_DIR ${EC_REF_DIR}/poke_ecx CACHE INTERNAL "Reference POKE EC source directory")
set(EC_VEC_ECX_DIR ${CMAKE_CURRENT_SOURCE_DIR}/vec_ecx CACHE INTERNAL "RADIX-51 vector EC source directory")
set(INC_EC ${EC_REF_DIR}/include CACHE INTERNAL "Reference EC public include directory")
set(INC_EC_VEC ${CMAKE_CURRENT_SOURCE_DIR}/include CACHE INTERNAL "RADIX-51 vector EC public include directory")

foreach(SVARIANT ${SVARIANT_S})
    string(TOUPPER ${SVARIANT} SVARIANT_UPPER)
    string(TOLOWER ${SVARIANT} SVARIANT_LOWER)
    set(LIB_EC_${SVARIANT_UPPER} poke_ec_${SVARIANT} CACHE INTERNAL "LIB")

    if(NOT SVARIANT STREQUAL "poke_lvl1")
        set(INC_EC_${SVARIANT_UPPER} ${EC_REF_DIR}/${SVARIANT}/include CACHE INTERNAL "INC")
        add_subdirectory(${EC_REF_DIR}/${SVARIANT} ${CMAKE_CURRENT_BINARY_DIR}/${SVARIANT})
        continue()
    endif()

    set(INC_EC_${SVARIANT_UPPER} ${CMAKE_CURRENT_SOURCE_DIR}/include CACHE INTERNAL "INC")
    set(SOURCE_FILES_EC_${SVARIANT_UPPER}_OPT
        ${POKE_ECX_DIR}/ec.c
        ${EC_VEC_ECX_DIR}/curve.c
    ${PROJECT_SOURCE_DIR}/src/ec/avx512/vec_ecx/xdbladd4.c
        ${EC_VEC_ECX_DIR}/cubical_ladder_vec.c
        ${EC_VEC_ECX_DIR}/vec3isog.c
        ${EC_VEC_ECX_DIR}/biextension_vec.c
        ${EC_VEC_ECX_DIR}/dlog_weil_parallel.c
        ${ECX_DIR}/kps.c
        ${ECX_DIR}/xisog.c
        ${ECX_DIR}/xeval.c
        ${ECX_DIR}/isog_chains.c
        ${POKE_ECX_DIR}/basis.c
        ${POKE_ECX_DIR}/biextension.c
        ${POKE_ECX_DIR}/biextension35_batched.c
    )

    add_library(${LIB_EC_${SVARIANT_UPPER}} ${SOURCE_FILES_EC_${SVARIANT_UPPER}_OPT})
    target_include_directories(${LIB_EC_${SVARIANT_UPPER}} PRIVATE
        ${INC_INTBIG}
        ${INC_PRECOMP_${SVARIANT_UPPER}}
        ${INC_PUBLIC}
        ${INC_GF}
        ${INC_GF_${SVARIANT_UPPER}}
        ${INC_COMMON}
        ${INC_EC}
        ${INC_EC_VEC}
        ${INC_GF_R51_OPT}
        ${INC_GF_OPT}
        ${INC_GF_VEC_POKE_LVL1}
    )
    target_link_libraries(${LIB_EC_${SVARIANT_UPPER}} ${LIB_PRECOMP_${SVARIANT_UPPER}} ${LIB_GF_${SVARIANT_UPPER}})

    add_subdirectory(test)
endforeach()
