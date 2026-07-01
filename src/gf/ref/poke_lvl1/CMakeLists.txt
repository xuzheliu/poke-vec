if(POKE_LVL1_GF_BACKEND STREQUAL "modarith52")
    set(POKE_LVL1_GF_SOURCE fp_p431_radix52.c)
    set(POKE_LVL1_GF_COMPILE_DEFS POKE_GF_BACKEND_RADIX52=1)
elseif(POKE_LVL1_GF_BACKEND STREQUAL "radix51opt")
    set(POKE_LVL1_GF_SOURCE fp_p431.c)
    set(POKE_LVL1_GF_COMPILE_DEFS POKE_GF_BACKEND_RADIX51OPT=1)
else()
    set(POKE_LVL1_GF_SOURCE fp_p431.c)
    set(POKE_LVL1_GF_COMPILE_DEFS)
endif()

if(POKE_LVL1_GF_BACKEND STREQUAL "radix51opt")
    set(SOURCE_FILES_GF_${SVARIANT_UPPER}_REF
        ${GFX_DIR}/fp2.c
        ${GFX_DIR}/mp.c
        ${POKE_LVL1_GF_SOURCE}
        ${GFX_DIR}/fp.c
        ${GF_R51_OPT_DIR}/fp431_r51_vec.c
        ${GF_R51_OPT_DIR}/fp2_r51_vec.c
        ${GF_R51_OPT_DIR}/fp2_51.c
    )
else()
    set(SOURCE_FILES_GF_${SVARIANT_UPPER}_REF
        ${GFX_DIR}/fp2.c
        ${GFX_DIR}/mp.c
        ${POKE_LVL1_GF_SOURCE}
        ${PROJECT_SOURCE_DIR}/src/gf/opt/poke_lvl1/fp431_vec.c
        ${GFX_OPT_DIR}/fp2_52.c
        ${GFX_OPT_DIR}/fp2_vec.c
    )
endif()

if(NOT POKE_LVL1_GF_BACKEND STREQUAL "modarith52" AND
   NOT POKE_LVL1_GF_BACKEND STREQUAL "radix51opt")
    list(APPEND SOURCE_FILES_GF_${SVARIANT_UPPER}_REF ${GFX_DIR}/fp.c)
endif()

add_library(${LIB_GF_${SVARIANT_UPPER}} ${SOURCE_FILES_GF_${SVARIANT_UPPER}_REF})
target_include_directories(${LIB_GF_${SVARIANT_UPPER}} PRIVATE ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_GF} include ${PROJECT_SOURCE_DIR}/include ${INC_GF_OPT} ${INC_GF_VEC_POKE_LVL1} ${INC_GF_R51_OPT})
target_compile_options(${LIB_GF_${SVARIANT_UPPER}} PRIVATE ${C_OPT_FLAGS})
target_compile_definitions(${LIB_GF_${SVARIANT_UPPER}} PRIVATE ${POKE_LVL1_GF_COMPILE_DEFS})

add_subdirectory(test)
