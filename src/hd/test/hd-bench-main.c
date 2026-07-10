#include "hd-test-interface.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int
parse_positive(const char *text, int *out)
{
    char *end = NULL;
    long value = strtol(text, &end, 10);

    if (*text == '\0' || *end != '\0' || value <= 0 || value > 1000000000L) {
        return 0;
    }

    *out = (int)value;
    return 1;
}

static void
usage(const char *program)
{
    fprintf(stderr,
            "usage: %s --case {generic|gluing|theta-chain-core|theta-chain-same-input} [reps [chain-reps]]\n",
            program);
}

int
main(int argc, char **argv)
{
    int reps = 400;
    int chain_reps = 10;

    if (argc < 3 || strcmp(argv[1], "--case") != 0) {
        usage(argv[0]);
        return 2;
    }
    if (argc > 3 && !parse_positive(argv[3], &reps)) {
        usage(argv[0]);
        return 2;
    }
    if (argc > 4 && !parse_positive(argv[4], &chain_reps)) {
        usage(argv[0]);
        return 2;
    }
    if (argc > 5) {
        usage(argv[0]);
        return 2;
    }

    if (strcmp(argv[2], "generic") == 0) {
        return hd_generic_bench(HD_BENCH_GENERIC, reps, chain_reps);
    }
    if (strcmp(argv[2], "gluing") == 0) {
        return hd_gluing_bench(reps);
    }
    if (strcmp(argv[2], "theta-chain-core") == 0) {
        return hd_generic_bench(HD_BENCH_THETA_CHAIN_CORE, reps, chain_reps);
    }
    if (strcmp(argv[2], "theta-chain-same-input") == 0) {
        return hd_generic_bench(HD_BENCH_THETA_CHAIN_SAME_INPUT, reps, chain_reps);
    }

    usage(argv[0]);
    return 2;
}
