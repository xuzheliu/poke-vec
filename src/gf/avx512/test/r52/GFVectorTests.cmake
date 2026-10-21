set(GF_TEST_DIR ${PROJECT_SOURCE_DIR}/src/gf/avx512/test/r52)
set(GF_CHECK gf-correctness_${SVARIANT_LOWER})
set(GF_BENCH gf-bench_${SVARIANT_LOWER})
add_executable(${GF_CHECK} ${GF_TEST_DIR}/gf-correctness.c)
set(GF_ORACLE gf-oracle_${SVARIANT_LOWER})
add_library(${GF_ORACLE} OBJECT ${GF_TEST_DIR}/gf-correctness.c)
target_compile_definitions(${GF_ORACLE} PRIVATE GF_BENCH_CHECK=1)
add_executable(${GF_BENCH} ${GF_TEST_DIR}/gf-bench.c $<TARGET_OBJECTS:${GF_ORACLE}>)
foreach(TARGET ${GF_CHECK} ${GF_BENCH} ${GF_ORACLE})
    target_include_directories(${TARGET} PRIVATE
        ${GF_TEST_DIR} ${INC_GF} ${INC_GF_${SVARIANT_UPPER}} ${INC_GF_R51_OPT}
        ${INC_GF_OPT} ${INC_GF_VEC_POKE_LVL1} ${INC_COMMON}
        ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC}
        ${PROJECT_SOURCE_DIR}/src/ec/avx512/r52p431/include
        ${PROJECT_SOURCE_DIR}/src/ec/ref/include)
    target_link_libraries(${TARGET} ${LIB_GF_${SVARIANT_UPPER}} ${GMP})
    if(POKE_TEST_RADIX52)
        target_compile_definitions(${TARGET} PRIVATE POKE_TEST_RADIX52=1)
    endif()
endforeach()
if(POKE_TEST_RADIX52)
    target_link_libraries(${GF_BENCH} ${LIB_EC_${SVARIANT_UPPER}} ${LIB_INTBIG} ${GMP} poke_common_sys)
endif()
add_test(NAME ${GF_CHECK} COMMAND ${GF_CHECK})
add_test(NAME ${GF_BENCH} COMMAND ${GF_BENCH} 1000)
set_tests_properties(${GF_CHECK} PROPERTIES LABELS "gf;${SVARIANT_LOWER};vector;correctness;range;opt")
set_tests_properties(${GF_BENCH} PROPERTIES LABELS "gf;${SVARIANT_LOWER};vector;benchmark;opt")
