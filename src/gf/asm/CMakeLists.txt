set(INC_GF ${PROJECT_SOURCE_DIR}/src/gf/ref/include CACHE INTERNAL "GF interface" FORCE)
set(GFX_DIR ${PROJECT_SOURCE_DIR}/src/gf/ref/gfx)
set(GF_ASM_DIR ${CMAKE_CURRENT_SOURCE_DIR})
include(${SELECT_POKE_VARIANT})

find_program(POKE_PYTHON_EXECUTABLE NAMES python3)
if(POKE_PYTHON_EXECUTABLE)
    add_custom_target(asm-generate
        COMMAND ${POKE_PYTHON_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/gen_fp_asm.py
        COMMENT "Regenerate scalar BMI2/ADX field kernels")
    add_custom_target(asm-check-generated
        COMMAND ${POKE_PYTHON_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/gen_fp_asm.py --check
        COMMENT "Check generated scalar field kernels")
endif()
