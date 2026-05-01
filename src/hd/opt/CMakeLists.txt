set(HD_REF_DIR ${PROJECT_SOURCE_DIR}/src/hd/ref)
set(HD_OPT_DIR ${CMAKE_CURRENT_SOURCE_DIR})
set(HDX_DIR ${HD_REF_DIR}/hdx CACHE INTERNAL "Reference HD shared source directory")
set(HDX_OPT_DIR ${HD_OPT_DIR}/hdx CACHE INTERNAL "Optimized HD shared source directory")
set(INC_HD ${HD_REF_DIR}/include CACHE INTERNAL "HD public include directory")
set(INC_HD_OPT ${HD_OPT_DIR}/include CACHE INTERNAL "Optimized HD include directory")

# The HD opt tree is a planning skeleton for future AVX-512IFMA theta kernels.
# Until optimized HD kernels exist, keep all variants on the reference HD target
# so POKE_BUILD_TYPE=opt remains buildable.
foreach(SVARIANT ${SVARIANT_S})
    string(TOUPPER ${SVARIANT} SVARIANT_UPPER)
    string(TOLOWER ${SVARIANT} SVARIANT_LOWER)
    set(LIB_HD_${SVARIANT_UPPER} poke_hd_${SVARIANT} CACHE INTERNAL "LIB")
    set(INC_HD_${SVARIANT_UPPER} ${HD_REF_DIR}/${SVARIANT}/include CACHE INTERNAL "INC")
    add_subdirectory(${HD_REF_DIR}/${SVARIANT} ${CMAKE_CURRENT_BINARY_DIR}/${SVARIANT})
endforeach()
