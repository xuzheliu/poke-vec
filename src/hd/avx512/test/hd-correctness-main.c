#include "hd-test-interface.h"

#include <stdio.h>

static int
run_case(const char *name, int (*run)(void))
{
    if (run() == 0) {
        return 0;
    }

    fprintf(stderr, "hd correctness failed: %s\n", name);
    return 1;
}

int
main(void)
{
    int failed = 0;

    failed |= run_case("generic", hd_generic_correctness);
    failed |= run_case("gluing", hd_gluing_correctness);
#ifdef HD_HAS_LVL5_CONTRACTS
    failed |= run_case("boundary", hd_boundary_correctness);
    failed |= run_case("reduction-contract", hd_reduction_contract_correctness);
#endif

#ifdef HD_HAS_DBLW
    extern int hd_gluing_dbl_dispatch(void);
    extern int hd_hadamard_correctness(void);
    failed |= run_case("hadamard", hd_hadamard_correctness);
    failed |= hd_gluing_dbl_dispatch();
#endif
    return failed;
}
