set(GFX_DIR ${CMAKE_CURRENT_SOURCE_DIR}/gfx)
set(GF_OPT_DIR ${PROJECT_SOURCE_DIR}/src/gf/r52p431)
set(GFX_OPT_DIR ${GF_OPT_DIR}/gfx)
set(GF_R51_OPT_DIR ${PROJECT_SOURCE_DIR}/src/gf/r51p431)
set(INC_GF_OPT ${GF_OPT_DIR}/include CACHE INTERNAL "Optimized field helper include directory")
set(INC_GF_VEC_POKE_LVL1 ${GF_OPT_DIR} ${GF_OPT_DIR}/poke_lvl1 CACHE INTERNAL "POKE lvl1 vectorized field include directory")
set(INC_GF_R51_OPT ${GF_R51_OPT_DIR} CACHE INTERNAL "POKE lvl1 RADIX-51 vectorized field include directory")

include(${SELECT_POKE_VARIANT})
