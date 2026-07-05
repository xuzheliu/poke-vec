set(HD_REF_DIR ${PROJECT_SOURCE_DIR}/src/hd/ref)
set(HD_OPT_DIR ${CMAKE_CURRENT_SOURCE_DIR})
set(HDX_DIR ${HD_REF_DIR}/hdx CACHE INTERNAL "Reference HD shared source directory")
set(HDX_OPT_DIR ${HD_OPT_DIR}/hdx CACHE INTERNAL "Optimized HD shared source directory")
set(INC_HD ${HD_REF_DIR}/include CACHE INTERNAL "HD public include directory")
set(INC_HD_OPT ${HD_OPT_DIR}/include CACHE INTERNAL "RADIX-51 HD compatibility include directory")

set(SVARIANT poke_lvl3)
set(SVARIANT_UPPER POKE_LVL3)
set(SVARIANT_LOWER poke_lvl3)
set(LIB_HD_${SVARIANT_UPPER} poke_hd_${SVARIANT} CACHE INTERNAL "LIB")
set(INC_HD_${SVARIANT_UPPER} ${HD_REF_DIR}/${SVARIANT}/include CACHE INTERNAL "INC")

# The HD opt sources consume the P431 5-word EC/GF vector schedule.  Keep lvl3
# on ref HD until the copied kernel islands are widened.
add_subdirectory(${HD_REF_DIR}/${SVARIANT} ${CMAKE_CURRENT_BINARY_DIR}/${SVARIANT})
