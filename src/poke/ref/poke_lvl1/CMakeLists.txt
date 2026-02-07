add_library(${LIB_POKE_${SVARIANT_UPPER}} ${POKEX_DIR}/poke.c)
target_include_directories(${LIB_POKE_${SVARIANT_UPPER}} PRIVATE ${INC_GF} ${INC_GF_${SVARIANT_UPPER}} ${PROJECT_SOURCE_DIR}/src/gf/ref/poke_lvl1 ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_HD} ${INC_EC} ${INC_INTBIG} ${INC_PUBLIC} ${INC_QUATERNION} ${INC_KLPT} ${INC_ID2ISO} ${INC_POKE} ${INC_POKE_${SVARIANT_UPPER}})
target_link_libraries(${LIB_POKE_${SVARIANT_UPPER}} PRIVATE ${LIB_EC_${SVARIANT_UPPER}} ${LIB_HD_${SVARIANT_UPPER}} ${LIB_INTBIG} ${LIB_KLPT_${SVARIANT_UPPER}} ${LIB_QUATERNION} ${LIB_ID2ISO_${SVARIANT_UPPER}})
target_compile_options(${LIB_POKE_${SVARIANT_UPPER}} PRIVATE ${C_OPT_FLAGS})

# Add AVX-512 flags for poke.c
if(NOT MSVC)
    set_source_files_properties(${POKEX_DIR}/poke.c PROPERTIES COMPILE_FLAGS "-mavx512f -mavx512ifma")
endif()

add_subdirectory(test)