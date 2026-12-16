set(HD_VECTOR_TESTS_DIR ${CMAKE_CURRENT_LIST_DIR})
set(HD_TEST_VARIANT ${SVARIANT_LOWER})
string(REGEX REPLACE "^poke_lvl" "" HD_LEVEL "${HD_TEST_VARIANT}")
set(HD_TEST_INCLUDE_DIRS
    ${INC_HD_OPT} ${INC_HD} ${HD_REF_DIR}/hdx ${INC_EC} ${INC_EC_VEC}
    ${INC_GF} ${INC_GF_${SVARIANT_UPPER}} ${INC_GF_R51_OPT} ${INC_GF_OPT}
    ${INC_GF_VEC_${SVARIANT_UPPER}} ${INC_INTBIG} ${INC_QUATERNION}
    ${INC_KLPT} ${INC_ID2ISO} ${INC_COMMON} ${INC_PRECOMP_${SVARIANT_UPPER}} ${INC_PUBLIC})
set(HD_TEST_LIBRARIES
    ${LIB_HD_${SVARIANT_UPPER}} ${LIB_EC_${SVARIANT_UPPER}} ${LIB_GF_${SVARIANT_UPPER}}
    ${LIB_ID2ISO_${SVARIANT_UPPER}} ${LIB_KLPT_${SVARIANT_UPPER}}
    ${LIB_QUATERNION} ${LIB_INTBIG} ${GMP} poke_common_sys)


foreach(HD_PURPOSE correctness bench)
    set(HD_TARGET hd-${HD_PURPOSE}_${HD_TEST_VARIANT})
    add_executable(${HD_TARGET} ${HD_VECTOR_TESTS_DIR}/hd-${HD_PURPOSE}.c)
    target_include_directories(${HD_TARGET} PRIVATE ${HD_VECTOR_TESTS_DIR} ${HD_TEST_INCLUDE_DIRS})
    target_compile_definitions(${HD_TARGET} PRIVATE POKE_TEST_LEVEL=${HD_LEVEL})
    set(HD_LIBRARIES ${HD_TEST_LIBRARIES})
    if(HD_PURPOSE STREQUAL "bench")
        list(REMOVE_ITEM HD_LIBRARIES poke_common_sys)
        list(APPEND HD_LIBRARIES poke_common_test)
        target_compile_definitions(${HD_TARGET} PRIVATE HD_FAIR_LEVEL=${HD_LEVEL})
    endif()
    target_link_libraries(${HD_TARGET} ${HD_LIBRARIES})
    if(HD_PURPOSE STREQUAL "correctness")
        if(HD_LEVEL EQUAL 5)
            target_compile_definitions(${HD_TARGET} PRIVATE HD_HAS_LVL5_CONTRACTS=1)
        endif()
        target_compile_definitions(${HD_TARGET} PRIVATE HD_HAS_SCHEDULE=1 HD_HAS_DBLW=1)
        add_test(NAME ${HD_TARGET} COMMAND ${HD_TARGET} --all 1)
        set_tests_properties(${HD_TARGET} PROPERTIES LABELS "hd;${HD_TEST_VARIANT};vector;correctness;opt")
    else()
        add_test(NAME ${HD_TARGET} COMMAND ${HD_TARGET} --all 1 2 1)
        set_tests_properties(${HD_TARGET} PROPERTIES LABELS "hd;${HD_TEST_VARIANT};vector;benchmark;opt")
    endif()
endforeach()

if(EXISTS ${HD_VECTOR_TESTS_DIR}/comparesqisignonarm.c)
    set(HD_TARGET comparesqisignonarm_${HD_TEST_VARIANT})
    add_executable(${HD_TARGET} ${HD_VECTOR_TESTS_DIR}/comparesqisignonarm.c)
    target_include_directories(${HD_TARGET} PRIVATE ${HD_VECTOR_TESTS_DIR} ${HD_TEST_INCLUDE_DIRS})
    target_compile_definitions(${HD_TARGET} PRIVATE POKE_TEST_LEVEL=${HD_LEVEL} HD_FAIR_LEVEL=${HD_LEVEL})
    set(HD_LIBRARIES ${HD_TEST_LIBRARIES})
    list(REMOVE_ITEM HD_LIBRARIES poke_common_sys)
    list(APPEND HD_LIBRARIES poke_common_test)
    target_link_libraries(${HD_TARGET} ${HD_LIBRARIES})
endif()
