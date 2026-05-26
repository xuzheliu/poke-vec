set(SOURCE_FILES_EC_${SVARIANT_UPPER}_OPT
    ${POKE_ECX_DIR}/ec.c
    ${EC_VEC_ECX_DIR}/curve.c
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
    ${INC_GF_OPT}
    ${INC_GF_VEC_POKE_LVL1}
)
target_link_libraries(${LIB_EC_${SVARIANT_UPPER}} ${LIB_PRECOMP_${SVARIANT_UPPER}} ${LIB_GF_${SVARIANT_UPPER}})

if(NOT MSVC)
    set_source_files_properties(${EC_VEC_ECX_DIR}/curve.c PROPERTIES COMPILE_FLAGS "-mavx512f -mavx512ifma")
    set_source_files_properties(${EC_VEC_ECX_DIR}/biextension_vec.c PROPERTIES COMPILE_FLAGS "-mavx512f -mavx512ifma")
    set_source_files_properties(${EC_VEC_ECX_DIR}/dlog_weil_parallel.c PROPERTIES COMPILE_FLAGS "-mavx512f -mavx512ifma -mavx512dq")
endif()

add_subdirectory(test)
