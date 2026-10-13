set(HD_VECTOR_TESTS_DIR "${CMAKE_CURRENT_LIST_DIR}")

function(poke_add_hd_vector_tests)
    cmake_parse_arguments(HD_TEST
        "LVL5_CONTRACTS;RADIX51_SCHEDULES"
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
    set(HD_BENCH_LIBRARIES ${HD_TEST_LIBRARIES})
    if(HD_TEST_RADIX51_SCHEDULES)
        # Only the benchmark executable needs reproducible, seeded fixtures.
        list(REMOVE_ITEM HD_BENCH_LIBRARIES poke_common_sys)
        list(APPEND HD_BENCH_LIBRARIES poke_common_test)
    endif()
    target_link_libraries(${HD_BENCH_TARGET} ${HD_BENCH_LIBRARIES})
    target_compile_definitions(${HD_BENCH_TARGET} PRIVATE HD_TEST_BENCH=1)

    if(HD_TEST_RADIX51_SCHEDULES)
        string(REGEX REPLACE "^poke_lvl" "" HD_FAIR_LEVEL "${HD_TEST_VARIANT}")
        target_compile_definitions(${HD_BENCH_TARGET} PRIVATE HD_FAIR_LEVEL=${HD_FAIR_LEVEL})
        find_package(Python3 REQUIRED COMPONENTS Interpreter)
        set(HD_BOUNDARY_DIR ${CMAKE_CURRENT_BINARY_DIR}/boundary-kernels)
        set(HD_BOUNDARY_SCRIPT ${PROJECT_SOURCE_DIR}/src/hd/avx512/test/hd_boundary_kernels.py)
        add_custom_command(
            OUTPUT ${HD_BOUNDARY_DIR}/basis-vector.h ${HD_BOUNDARY_DIR}/split-vector.h
            COMMAND ${Python3_EXECUTABLE} ${HD_BOUNDARY_SCRIPT}
                --backend ${HD_OPT_DIR} --output ${HD_BOUNDARY_DIR}
            DEPENDS ${HD_BOUNDARY_SCRIPT}
                ${HDX_OPT_DIR}/gluing_step.c
                ${HDX_OPT_DIR}/chain.c
                ${PROJECT_SOURCE_DIR}/src/poke/avx512/r51p648/pokex/poke.c
                ${PROJECT_SOURCE_DIR}/src/poke/avx512/r51p863/pokex/poke.c
            VERBATIM)
        target_sources(${HD_BENCH_TARGET} PRIVATE
            ${HD_BOUNDARY_DIR}/basis-vector.h ${HD_BOUNDARY_DIR}/split-vector.h)
        target_include_directories(${HD_BENCH_TARGET} PRIVATE ${HD_BOUNDARY_DIR})
        foreach(HD_FAIR_CASE fair-gluing fair-generic splitting-isogeny changeofbasis)
            add_test(NAME hd-${HD_FAIR_CASE}.test_${HD_TEST_VARIANT}
                COMMAND ${HD_BENCH_TARGET} --case ${HD_FAIR_CASE} 1 2 1)
            set_tests_properties(hd-${HD_FAIR_CASE}.test_${HD_TEST_VARIANT}
                PROPERTIES LABELS "hd;fair;${HD_TEST_VARIANT};correctness;opt")
        endforeach()
        target_sources(${HD_CORRECTNESS_TARGET} PRIVATE
            ${HD_VECTOR_TESTS_DIR}/gluing-dbl-dispatch.c
            ${HD_VECTOR_TESTS_DIR}/hadamard-test.c)
        target_compile_definitions(${HD_CORRECTNESS_TARGET} PRIVATE HD_HAS_DBLW=1)
        target_link_options(${HD_CORRECTNESS_TARGET} PRIVATE "-Wl,--wrap=gluing_dblw_iter" "-Wl,--wrap=xDBLADD_4x2x1x1w")
        set(HD_SCHEDULE_TARGET hd-sqisign-schedule_${HD_TEST_VARIANT})
        add_executable(${HD_SCHEDULE_TARGET}
            ${HD_VECTOR_TESTS_DIR}/sqisign-schedule-test.c
            ${HD_VECTOR_TESTS_DIR}/sqisign_schedule.c
        )
        target_include_directories(${HD_SCHEDULE_TARGET} PRIVATE
            ${HD_VECTOR_TESTS_DIR}
            ${HD_TEST_INCLUDE_DIRS}
        )
        target_link_libraries(${HD_SCHEDULE_TARGET} ${HD_TEST_LIBRARIES})
        add_test(NAME hd-sqisign-schedule.test_${HD_TEST_VARIANT}
                 COMMAND ${HD_SCHEDULE_TARGET})
        set_tests_properties(hd-sqisign-schedule.test_${HD_TEST_VARIANT} PROPERTIES
            LABELS "hd;${HD_TEST_VARIANT};vector;correctness;sqisign-schedule;opt"
        )
    endif()
endfunction()
