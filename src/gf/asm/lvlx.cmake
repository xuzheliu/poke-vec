add_library(${LIB_GF_${SVARIANT_UPPER}} STATIC
    fp.S fp2.S constants.c
    ${GFX_DIR}/fp.c ${GFX_DIR}/fp2.c ${GFX_DIR}/mp.c)
target_include_directories(${LIB_GF_${SVARIANT_UPPER}} PRIVATE
    ${INC_GF} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC})
target_compile_definitions(${LIB_GF_${SVARIANT_UPPER}} PRIVATE POKE_GF_ASM=1)
# Only this GF target needs BMI2/ADX. Do not inherit any vector field sources.
target_compile_options(${LIB_GF_${SVARIANT_UPPER}} PRIVATE
    -mbmi2 -madx -mno-avx -mno-avx2 -mno-avx512f)

if(ENABLE_TESTS)
    file(STRINGS ${PROJECT_SOURCE_DIR}/src/precomp/ref/${SVARIANT_LOWER}/poke_parameters.txt
        POKE_PRIME_LINE REGEX "^p = ")
    string(REPLACE "p = " "" POKE_TEST_PRIME "${POKE_PRIME_LINE}")
    add_executable(poke_test_gf_${SVARIANT_LOWER}_asm
        ${GF_ASM_DIR}/test/test_fp.c ${GF_ASM_DIR}/test/abi.S)
    target_include_directories(poke_test_gf_${SVARIANT_LOWER}_asm PRIVATE
        ${INC_GF} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC})
    target_compile_definitions(poke_test_gf_${SVARIANT_LOWER}_asm PRIVATE
        TEST_PRIME="${POKE_TEST_PRIME}")
    target_link_libraries(poke_test_gf_${SVARIANT_LOWER}_asm
        ${LIB_GF_${SVARIANT_UPPER}} ${GMP})
    add_test(NAME poke_test_gf_${SVARIANT_LOWER}_asm
        COMMAND poke_test_gf_${SVARIANT_LOWER}_asm)
    add_executable(poke_bench_gf_${SVARIANT_LOWER}_asm ${GF_ASM_DIR}/test/bench_fp.c)
    target_include_directories(poke_bench_gf_${SVARIANT_LOWER}_asm PRIVATE
        ${INC_GF} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC})
    target_link_libraries(poke_bench_gf_${SVARIANT_LOWER}_asm ${LIB_GF_${SVARIANT_UPPER}})
endif()
