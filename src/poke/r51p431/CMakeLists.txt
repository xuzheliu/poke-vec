set(POKE_REF_DIR ${PROJECT_SOURCE_DIR}/src/poke/ref)
set(POKEX_REF_DIR ${POKE_REF_DIR}/pokex CACHE INTERNAL "Reference POKE source directory")
set(POKEX_OPT_DIR ${CMAKE_CURRENT_SOURCE_DIR}/pokex CACHE INTERNAL "RADIX-51 POKE source directory")
set(INKEX_DIR ${POKE_REF_DIR}/inkex CACHE INTERNAL "Reference INKE source directory")
set(INC_POKE ${POKE_REF_DIR}/include CACHE INTERNAL "POKE public include directory")

foreach(SVARIANT ${SVARIANT_S})
    string(TOUPPER ${SVARIANT} SVARIANT_UPPER)
    string(TOLOWER ${SVARIANT} SVARIANT_LOWER)
    set(LIB_POKE_${SVARIANT_UPPER} poke_poke_${SVARIANT} CACHE INTERNAL "LIB")

    if(NOT SVARIANT STREQUAL "poke_lvl1")
        set(POKEX_DIR ${POKEX_REF_DIR})
        set(INC_POKE_${SVARIANT_UPPER} ${POKE_REF_DIR}/${SVARIANT}/include CACHE INTERNAL "INC")
        add_subdirectory(${POKE_REF_DIR}/${SVARIANT} ${CMAKE_CURRENT_BINARY_DIR}/${SVARIANT})
        continue()
    endif()

    set(POKEX_DIR ${POKEX_OPT_DIR})
    set(INC_POKE_${SVARIANT_UPPER} ${CMAKE_CURRENT_SOURCE_DIR} CACHE INTERNAL "INC")
    add_library(${LIB_POKE_${SVARIANT_UPPER}} ${POKEX_DIR}/poke.c)
    target_include_directories(${LIB_POKE_${SVARIANT_UPPER}} PRIVATE ${INC_GF} ${INC_GF_${SVARIANT_UPPER}} ${INC_GF_R51_OPT} ${INC_GF_VEC_POKE_LVL1} ${INC_GF_OPT} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_HD} ${INC_HD_OPT} ${INC_EC} ${INC_EC_VEC} ${INC_INTBIG} ${INC_PUBLIC} ${INC_QUATERNION} ${INC_KLPT} ${INC_ID2ISO} ${INC_POKE} ${INC_POKE_${SVARIANT_UPPER}})
    target_link_libraries(${LIB_POKE_${SVARIANT_UPPER}} PRIVATE ${LIB_EC_${SVARIANT_UPPER}} ${LIB_HD_${SVARIANT_UPPER}} ${LIB_INTBIG} ${LIB_KLPT_${SVARIANT_UPPER}} ${LIB_QUATERNION} ${LIB_ID2ISO_${SVARIANT_UPPER}})
    target_compile_options(${LIB_POKE_${SVARIANT_UPPER}} PRIVATE ${C_OPT_FLAGS})
    if(POKE_COMPONENT_PROFILE)
        target_sources(${LIB_POKE_${SVARIANT_UPPER}} PRIVATE
            ${POKEX_REF_DIR}/poke_component_profile.c)
        target_compile_definitions(${LIB_POKE_${SVARIANT_UPPER}} PRIVATE
            POKE_COMPONENT_PROFILE=1)
    endif()

    add_subdirectory(test)
endforeach()
