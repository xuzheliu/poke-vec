set(SOURCE_FILES_COMMON_SYS 
    randombytes_system.c 
    aes_c.c 
    fips202.c 
    # mem.c
    tools.c
)

add_library(poke_common_sys ${SOURCE_FILES_COMMON_SYS})
target_include_directories(poke_common_sys PRIVATE include ../../include)

set(SOURCE_FILES_COMMON_TEST 
    randombytes_ctrdrbg.c 
    aes_c.c 
    fips202.c 
    # mem.c
    tools.c
)

add_library(poke_common_test ${SOURCE_FILES_COMMON_TEST})
target_include_directories(poke_common_test PRIVATE include ../include)

if (ENABLE_CT_TESTING)
    target_compile_definitions(poke_common_sys PUBLIC ENABLE_CT_TESTING)
    target_compile_definitions(poke_common_test PUBLIC ENABLE_CT_TESTING)
endif()
