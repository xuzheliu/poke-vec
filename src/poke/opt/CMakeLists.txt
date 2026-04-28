set(POKE_REF_DIR ${PROJECT_SOURCE_DIR}/src/poke/ref)
set(POKEX_REF_DIR ${POKE_REF_DIR}/pokex CACHE INTERNAL "Reference POKE test source directory")
set(POKEX_DIR ${CMAKE_CURRENT_SOURCE_DIR}/pokex CACHE INTERNAL "Optimized POKE source directory")
set(INKEX_DIR ${POKE_REF_DIR}/inkex CACHE INTERNAL "Reference INKE source directory")
set(INC_POKE ${POKE_REF_DIR}/include CACHE INTERNAL "POKE public include directory")

# Optimized protocol code is currently lvl1-only.
set(SVARIANT poke_lvl1)
string(TOUPPER ${SVARIANT} SVARIANT_UPPER)
string(TOLOWER ${SVARIANT} SVARIANT_LOWER)
set(LIB_POKE_${SVARIANT_UPPER} poke_poke_${SVARIANT} CACHE INTERNAL "LIB")
set(INC_POKE_${SVARIANT_UPPER} ${CMAKE_CURRENT_SOURCE_DIR}/${SVARIANT}/include CACHE INTERNAL "INC")
add_subdirectory(${SVARIANT})

# INKE has no optimized protocol path; keep those variants available in opt builds.
foreach(SVARIANT inke_lvl1 inke_lvl3 inke_lvl5)
    string(TOUPPER ${SVARIANT} SVARIANT_UPPER)
    string(TOLOWER ${SVARIANT} SVARIANT_LOWER)
    set(LIB_POKE_${SVARIANT_UPPER} poke_poke_${SVARIANT} CACHE INTERNAL "LIB")
    set(INC_POKE_${SVARIANT_UPPER} ${POKE_REF_DIR}/${SVARIANT}/include CACHE INTERNAL "INC")
    add_subdirectory(${POKE_REF_DIR}/${SVARIANT} ${CMAKE_CURRENT_BINARY_DIR}/${SVARIANT})
endforeach()
