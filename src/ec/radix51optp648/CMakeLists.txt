set(EC_REF_DIR ${PROJECT_SOURCE_DIR}/src/ec/ref)
set(ECX_DIR ${EC_REF_DIR}/ecx CACHE INTERNAL "Reference EC shared source directory")
set(POKE_ECX_DIR ${EC_REF_DIR}/poke_ecx CACHE INTERNAL "Reference POKE EC source directory")
set(EC_VEC_ECX_DIR ${CMAKE_CURRENT_SOURCE_DIR}/vec_ecx CACHE INTERNAL "Optimized vector EC source directory")
set(INC_EC ${EC_REF_DIR}/include CACHE INTERNAL "Reference EC public include directory")
set(INC_EC_VEC ${CMAKE_CURRENT_SOURCE_DIR}/include CACHE INTERNAL "RADIX-51 vector EC compatibility include directory")

set(SVARIANT poke_lvl3)
set(SVARIANT_UPPER POKE_LVL3)
set(SVARIANT_LOWER poke_lvl3)
set(LIB_EC_${SVARIANT_UPPER} poke_ec_${SVARIANT} CACHE INTERNAL "LIB")
set(INC_EC_${SVARIANT_UPPER} ${EC_REF_DIR}/${SVARIANT}/include CACHE INTERNAL "INC")

# The copied AVXSIKE-style EC kernels still contain P431 5-word fp4 schedules.
# Keep lvl3 on ref EC until those kernel islands are widened deliberately.
add_subdirectory(${EC_REF_DIR}/${SVARIANT} ${CMAKE_CURRENT_BINARY_DIR}/${SVARIANT})
