#include "hd-test-interface.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <errno.h>
#ifdef HD_FAIR_LEVEL
#include <rng.h>
#endif

static int
parse_positive(const char *text, int *out)
{
    char *end = NULL;
    errno = 0;
    long value = strtol(text, &end, 10);

    if (errno || *text == '\0' || *end != '\0' || value <= 0 || value > 1000000L) {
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
#ifdef HD_FAIR_LEVEL
    fprintf(stderr, "       %s --case {fair-gluing|fair-generic|splitting-isogeny|changeofbasis} [reps=16 [samples=31 [warmup=8]]]\n", program);
#endif
}

int
main(int argc, char **argv)
{
#ifdef HD_FAIR_LEVEL
    /* This executable alone links the deterministic test CTR-DRBG. */
    unsigned char bench_seed[48] = "poke-hd-bench-v1";
    randombytes_init(bench_seed, NULL, 256);
#endif
    int reps = 400;
    int chain_reps = 10;

    if (argc < 3 || strcmp(argv[1], "--case") != 0) {
        usage(argv[0]);
        return 2;
    }
#ifdef HD_FAIR_LEVEL
    if (!strcmp(argv[2], "fair-gluing") || !strcmp(argv[2], "fair-generic") ||
        !strcmp(argv[2], "splitting-isogeny") || !strcmp(argv[2], "changeofbasis")) {
        int fair_reps = 16, samples = 31, warmup = 8;
        if (argc > 6 || (argc > 3 && !parse_positive(argv[3], &fair_reps)) ||
            (argc > 4 && !parse_positive(argv[4], &samples)) ||
            (argc > 5 && strcmp(argv[5], "0") && !parse_positive(argv[5], &warmup))) {
            usage(argv[0]);
            return 2;
        }
        if (argc > 5 && !strcmp(argv[5], "0")) warmup = 0;
        if (!strcmp(argv[2], "splitting-isogeny")) return hd_splitting_fair(fair_reps, samples, warmup);
        if (!strcmp(argv[2], "changeofbasis")) return hd_basis_fair(fair_reps, samples, warmup);
        return !strcmp(argv[2], "fair-gluing")
            ? hd_gluing_fair(fair_reps, samples, warmup)
            : hd_generic_fair(fair_reps, samples, warmup);
    }
#endif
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
