#include "curve.h"
#include "fp431_vec_impl.h"

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void
copy_fp52(fp52_t dst, const fp52_t src)
{
    memcpy(dst, src, sizeof(fp52_t));
}

static int
fp_exact_equal(const fp_t *a, const fp_t *b)
{
    for (size_t i = 0; i < NWORDS_FIELD; i++) {
        if ((*a)[i] != (*b)[i]) {
            return 0;
        }
    }
    return 1;
}

static void
set_carry_heavy(fp_t *x)
{
    fp_sub(x, (fp_t *)&ZERO, (fp_t *)&ONE);
}

static void
set_deterministic_value(fp_t *x, uint64_t seed)
{
    fp_t t0, t1;
    uint32_t lo = (uint32_t)(seed & 0xFFFFFFFFu);
    uint32_t hi = (uint32_t)((seed >> 32) & 0xFFFFFFFFu);

    fp_set_small(x, lo ^ 0x9e3779b9u);
    fp_set_small(&t0, hi ^ 0x85ebca6bu);
    fp_add(x, x, &t0);
    fp_mul(x, x, x);

    fp_set_small(&t1, (uint32_t)((seed * 0xbf58476d1ce4e5b9ULL) >> 32));
    fp_add(x, x, &t1);
    fp_mul(x, x, &t0);
}

static int
run_case(const fp_t *a64, const fp_t *b64, const char *label)
{
    fp_t scalar_ref, scalar_sqr, vec64;
    fp52_t a52, b52, lane52;
    fp52_t a_lanes[8], b_lanes[8];
    fp8_52 va, vb, vr;

    fp_mul(&scalar_ref, a64, b64);
    fp_sqr(&scalar_sqr, a64);

    mp_64to52(&a52, a64);
    mp_64to52(&b52, b64);

    for (size_t i = 0; i < 8; i++) {
        copy_fp52(a_lanes[i], a52);
        copy_fp52(b_lanes[i], b52);
    }

    fp8_pack_8elements(&va, a_lanes);
    fp8_pack_8elements(&vb, b_lanes);
    fp8_montgomery_mul(&vr, &va, &vb);

    get_channel_8x1w(lane52, &vr, 0);
    mp_52to64(&vec64, &lane52);

    if (!fp_exact_equal(&scalar_ref, &vec64)) {
        printf("[FAIL] %s mul\n", label);
        return 0;
    }

    fp8_montgomery_sqr(&vr, &va);

    get_channel_8x1w(lane52, &vr, 0);
    mp_52to64(&vec64, &lane52);

    if (!fp_exact_equal(&scalar_sqr, &vec64)) {
        printf("[FAIL] %s sqr\n", label);
        return 0;
    }

    return 1;
}

int
main(int argc, char **argv)
{
    size_t deterministic_loops = 32;
    size_t mismatches = 0;
    fp_t a, b;

    if (argc > 1) {
        deterministic_loops = (size_t)strtoul(argv[1], NULL, 10);
        if (deterministic_loops == 0) {
            deterministic_loops = 32;
        }
    }

    fp_set_zero(&a);
    fp_set_zero(&b);
    if (!run_case(&a, &b, "zero * zero")) {
        mismatches++;
    }

    fp_set_one(&a);
    fp_set_one(&b);
    if (!run_case(&a, &b, "one * one")) {
        mismatches++;
    }

    set_carry_heavy(&a);
    set_carry_heavy(&b);
    if (!run_case(&a, &b, "carry-heavy (p-1) * (p-1)")) {
        mismatches++;
    }

    for (size_t i = 0; i < deterministic_loops; i++) {
        uint64_t s0 = 0x243f6a8885a308d3ULL ^ (0x9e3779b97f4a7c15ULL * (i + 1));
        uint64_t s1 = 0x13198a2e03707344ULL ^ (0xbf58476d1ce4e5b9ULL * (i + 1));
        char label[96];

        set_deterministic_value(&a, s0);
        set_deterministic_value(&b, s1);
        (void)snprintf(label, sizeof(label), "deterministic-random-%zu", i);
        if (!run_case(&a, &b, label)) {
            mismatches++;
        }
    }

    if (mismatches != 0) {
        printf("fp8_vec_scalar mismatch count: %zu\n", mismatches);
        return 1;
    }

    printf("fp8_vec_scalar: all checks passed (%zu deterministic vectors)\n", deterministic_loops);
    return 0;
}
