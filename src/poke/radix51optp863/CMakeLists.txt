set(POKE_REF_DIR ${PROJECT_SOURCE_DIR}/src/poke/ref)
set(POKEX_REF_DIR ${POKE_REF_DIR}/pokex CACHE INTERNAL "Reference POKE source directory")
set(POKEX_OPT_DIR ${CMAKE_CURRENT_SOURCE_DIR}/pokex CACHE INTERNAL "RADIX-51 POKE work-in-progress source directory")
set(INKEX_DIR ${POKE_REF_DIR}/inkex CACHE INTERNAL "Reference INKE source directory")
set(INC_POKE ${POKE_REF_DIR}/include CACHE INTERNAL "POKE public include directory")

set(SVARIANT poke_lvl5)
set(SVARIANT_UPPER POKE_LVL5)
set(SVARIANT_LOWER poke_lvl5)
set(LIB_POKE_${SVARIANT_UPPER} poke_poke_${SVARIANT} CACHE INTERNAL "LIB")
set(POKEX_DIR ${POKEX_REF_DIR})
set(INC_POKE_${SVARIANT_UPPER} ${POKE_REF_DIR}/${SVARIANT}/include CACHE INTERNAL "INC")

# The copied opt protocol still calls lvl1-specific vector EC/HD entrypoints.
# Keep lvl5 on ref protocol until those upper kernels are widened.
add_subdirectory(${POKE_REF_DIR}/${SVARIANT} ${CMAKE_CURRENT_BINARY_DIR}/${SVARIANT})
