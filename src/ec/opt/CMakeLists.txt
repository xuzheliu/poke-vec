set(EC_REF_DIR ${PROJECT_SOURCE_DIR}/src/ec/ref)
set(ECX_DIR ${EC_REF_DIR}/ecx CACHE INTERNAL "Reference EC shared source directory")
set(POKE_ECX_DIR ${EC_REF_DIR}/poke_ecx CACHE INTERNAL "Reference POKE EC source directory")
set(EC_VEC_ECX_DIR ${CMAKE_CURRENT_SOURCE_DIR}/vec_ecx CACHE INTERNAL "Optimized vector EC source directory")
set(INC_EC ${EC_REF_DIR}/include CACHE INTERNAL "Reference EC public include directory")
set(INC_EC_VEC ${CMAKE_CURRENT_SOURCE_DIR}/include CACHE INTERNAL "Optimized vector EC public include directory")

# Optimized curve code is currently POKE lvl1 only.
set(SVARIANT poke_lvl1)
string(TOUPPER ${SVARIANT} SVARIANT_UPPER)
string(TOLOWER ${SVARIANT} SVARIANT_LOWER)
set(LIB_EC_${SVARIANT_UPPER} poke_ec_${SVARIANT} CACHE INTERNAL "LIB")
set(INC_EC_${SVARIANT_UPPER} ${CMAKE_CURRENT_SOURCE_DIR}/${SVARIANT}/include CACHE INTERNAL "INC")
add_subdirectory(${SVARIANT})

# Other variants keep the reference EC implementation in opt builds.
foreach(SVARIANT poke_lvl3 poke_lvl5 inke_lvl1 inke_lvl3 inke_lvl5)
    string(TOUPPER ${SVARIANT} SVARIANT_UPPER)
    string(TOLOWER ${SVARIANT} SVARIANT_LOWER)
    set(LIB_EC_${SVARIANT_UPPER} poke_ec_${SVARIANT} CACHE INTERNAL "LIB")
    set(INC_EC_${SVARIANT_UPPER} ${EC_REF_DIR}/${SVARIANT}/include CACHE INTERNAL "INC")
    add_subdirectory(${EC_REF_DIR}/${SVARIANT} ${CMAKE_CURRENT_BINARY_DIR}/${SVARIANT})
endforeach()
