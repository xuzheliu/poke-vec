set(HD_VECTOR_TESTS_DIR "${CMAKE_CURRENT_LIST_DIR}")

function(poke_add_hd_vector_tests)
    cmake_parse_arguments(HD_TEST
        "LVL5_CONTRACTS"
        "VARIANT"
        "SOURCES;CONTRACT_SOURCES;INCLUDE_DIRS;LIBRARIES;CONTRACT_DEFINITIONS"
        ${ARGN})

    if(NOT HD_TEST_VARIANT OR NOT HD_TEST_SOURCES)
        message(FATAL_ERROR "poke_add_hd_vector_tests requires VARIANT and SOURCES")
    endif()

    set(HD_CORRECTNESS_TARGET hd-correctness.test_${HD_TEST_VARIANT})
    add_executable(${HD_CORRECTNESS_TARGET}
        ${HD_VECTOR_TESTS_DIR}/hd-correctness-main.c
        ${HD_TEST_SOURCES}
        ${HD_TEST_CONTRACT_SOURCES}
    )
    target_include_directories(${HD_CORRECTNESS_TARGET} PRIVATE
        ${HD_VECTOR_TESTS_DIR}
        ${HD_TEST_INCLUDE_DIRS}
    )
    target_link_libraries(${HD_CORRECTNESS_TARGET} ${HD_TEST_LIBRARIES})
    target_compile_definitions(${HD_CORRECTNESS_TARGET} PRIVATE
        ${HD_TEST_CONTRACT_DEFINITIONS}
    )
    if(HD_TEST_LVL5_CONTRACTS)
        target_compile_definitions(${HD_CORRECTNESS_TARGET} PRIVATE HD_HAS_LVL5_CONTRACTS=1)
    endif()
    add_test(NAME ${HD_CORRECTNESS_TARGET} COMMAND ${HD_CORRECTNESS_TARGET})
    set_tests_properties(${HD_CORRECTNESS_TARGET} PROPERTIES
        LABELS "hd;${HD_TEST_VARIANT};vector;correctness;opt"
    )

    set(HD_BENCH_TARGET hd-bench_${HD_TEST_VARIANT})
    add_executable(${HD_BENCH_TARGET}
        ${HD_VECTOR_TESTS_DIR}/hd-bench-main.c
        ${HD_TEST_SOURCES}
    )
    target_include_directories(${HD_BENCH_TARGET} PRIVATE
        ${HD_VECTOR_TESTS_DIR}
        ${HD_TEST_INCLUDE_DIRS}
    )
    target_link_libraries(${HD_BENCH_TARGET} ${HD_TEST_LIBRARIES})
    target_compile_definitions(${HD_BENCH_TARGET} PRIVATE HD_TEST_BENCH=1)
endfunction()
