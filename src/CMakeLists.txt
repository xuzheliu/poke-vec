add_subdirectory(common)
add_subdirectory(intbig)
add_subdirectory(quaternion)
add_subdirectory(precomp)
add_subdirectory(klpt)
add_subdirectory(gf)

if(POKE_LVL1_GF_BACKEND STREQUAL "modarith52" OR
   (POKE_LVL1_GF_BACKEND STREQUAL "r51p431" AND
    NOT POKE_BUILD_TYPE STREQUAL "opt" AND
    NOT POKE_BUILD_TYPE STREQUAL "r51p431" AND
    NOT POKE_BUILD_TYPE STREQUAL "r52p431"))
    message(STATUS "POKE_LVL1_GF_BACKEND=${POKE_LVL1_GF_BACKEND} is currently GF-only; skipping EC, id2iso, HD, and protocol targets.")
    return()
endif()

add_subdirectory(ec)

add_subdirectory(id2iso)
add_subdirectory(hd)
add_subdirectory(poke)

if(ENABLE_TESTS)
    add_subdirectory(kat)
endif()
