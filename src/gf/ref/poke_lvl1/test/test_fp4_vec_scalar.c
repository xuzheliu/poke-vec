#include "curve.h"
#include "fp431_vec_impl.h"

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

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

static int
fp52_lt_p(const fp52_t a)
{
    for (int i = FP52_LIMBS - 1; i >= 0; i--) {
        if (a[i] < P52[i]) {
            return 1;
        }
        if (a[i] > P52[i]) {
            return 0;
        }
    }
    return 0;
}

static int
fp4_padding_lanes_zero(const fp4_52 *a)
{
    uint64_t lane[8];

    _mm512_storeu_si512((void *)lane, a->zmm[4]);
    return lane[1] == 0 && lane[3] == 0 && lane[5] == 0 && lane[7] == 0;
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
    const uint32_t lo = (uint32_t)(seed & 0xFFFFFFFFu);
    const uint32_t hi = (uint32_t)((seed >> 32) & 0xFFFFFFFFu);

    fp_set_small(x, lo ^ 0x9e3779b9u);
    fp_set_small(&t0, hi ^ 0x85ebca6bu);
    fp_add(x, x, &t0);
    fp_mul(x, x, x);

    fp_set_small(&t1, (uint32_t)((seed * 0xbf58476d1ce4e5b9ULL) >> 32));
    fp_add(x, x, &t1);
    fp_mul(x, x, &t0);
}

static void
copy_fp_t(fp_t *dst, const fp_t *src)
{
    memcpy(dst, src, sizeof(fp_t));
}

static int
run_case(const fp_t a64[4], const fp_t b64[4], const char *label)
{
    fp_t scalar_ref[4], scalar_sqr[4], vec64[4];
    fp52_t a52[4], b52[4], out52[4];
    fp4_52 va, vb, vr;
    int ok = 1;

    for (int lane = 0; lane < 4; lane++) {
        fp_mul(&scalar_ref[lane], &a64[lane], &b64[lane]);
        fp_sqr(&scalar_sqr[lane], &a64[lane]);
        mp_64to52(&a52[lane], &a64[lane]);
        mp_64to52(&b52[lane], &b64[lane]);
    }

    fp4_pack_4elements(&va, a52);
    fp4_pack_4elements(&vb, b52);
    fp4_mont_mul(&vr, &va, &vb);
    if (!fp4_padding_lanes_zero(&vr)) {
        printf("[FAIL] %s: fp4 result has nonzero zmm[4] padding lanes\n", label);
        ok = 0;
    }
    fp4_unpack_4elements(out52, &vr);

    for (int lane = 0; lane < 4; lane++) {
        if (!fp52_lt_p(out52[lane])) {
            printf("[FAIL] %s lane %d: fp4 result is not strictly less than p\n",
                   label, lane);
            ok = 0;
            continue;
        }

        mp_52to64(&vec64[lane], &out52[lane]);
        if (!fp_exact_equal(&scalar_ref[lane], &vec64[lane])) {
            printf("[FAIL] %s lane %d: scalar/vector mismatch\n", label, lane);
            printf("       scalar[0]=0x%016llx vec[0]=0x%016llx\n",
                   (unsigned long long)scalar_ref[lane][0],
                   (unsigned long long)vec64[lane][0]);
            ok = 0;
        }
    }

    fp4_montgomery_sqr(&vr, &va);
    if (!fp4_padding_lanes_zero(&vr)) {
        printf("[FAIL] %s: fp4 sqr result has nonzero zmm[4] padding lanes\n", label);
        ok = 0;
    }
    fp4_unpack_4elements(out52, &vr);

    for (int lane = 0; lane < 4; lane++) {
        if (!fp52_lt_p(out52[lane])) {
            printf("[FAIL] %s lane %d: fp4 sqr result is not strictly less than p\n",
                   label, lane);
            ok = 0;
            continue;
        }

        mp_52to64(&vec64[lane], &out52[lane]);
        if (!fp_exact_equal(&scalar_sqr[lane], &vec64[lane])) {
            printf("[FAIL] %s lane %d: scalar/vector sqr mismatch\n", label, lane);
            printf("       scalar[0]=0x%016llx vec[0]=0x%016llx\n",
                   (unsigned long long)scalar_sqr[lane][0],
                   (unsigned long long)vec64[lane][0]);
            ok = 0;
        }
    }

    return ok;
}

static int
run_alias_case(const fp_t a64[4], const fp_t b64[4], int alias_rhs, const char *label)
{
    fp_t scalar_ref[4], vec64[4];
    fp52_t a52[4], b52[4], out52[4];
    fp4_52 va, vb;
    int ok = 1;

    for (int lane = 0; lane < 4; lane++) {
        fp_mul(&scalar_ref[lane], &a64[lane], &b64[lane]);
        mp_64to52(&a52[lane], &a64[lane]);
        mp_64to52(&b52[lane], &b64[lane]);
    }

    fp4_pack_4elements(&va, a52);
    fp4_pack_4elements(&vb, b52);
    if (alias_rhs) {
        fp4_mont_mul(&vb, &va, &vb);
        if (!fp4_padding_lanes_zero(&vb)) {
            printf("[FAIL] %s: alias result has nonzero zmm[4] padding lanes\n", label);
            ok = 0;
        }
        fp4_unpack_4elements(out52, &vb);
    } else {
        fp4_mont_mul(&va, &va, &vb);
        if (!fp4_padding_lanes_zero(&va)) {
            printf("[FAIL] %s: alias result has nonzero zmm[4] padding lanes\n", label);
            ok = 0;
        }
        fp4_unpack_4elements(out52, &va);
    }

    for (int lane = 0; lane < 4; lane++) {
        if (!fp52_lt_p(out52[lane])) {
            printf("[FAIL] %s lane %d: alias result is not strictly less than p\n",
                   label, lane);
            ok = 0;
            continue;
        }

        mp_52to64(&vec64[lane], &out52[lane]);
        if (!fp_exact_equal(&scalar_ref[lane], &vec64[lane])) {
            printf("[FAIL] %s lane %d: alias scalar/vector mismatch\n",
                   label, lane);
            ok = 0;
        }
    }

    return ok;
}

int
main(int argc, char **argv)
{
    size_t deterministic_loops = 32;
    size_t mismatches = 0;
    fp_t a[4], b[4];

    if (argc > 1) {
        deterministic_loops = (size_t)strtoul(argv[1], NULL, 10);
        if (deterministic_loops == 0) {
            deterministic_loops = 32;
        }
    }

    for (int lane = 0; lane < 4; lane++) {
        fp_set_zero(&a[lane]);
        fp_set_zero(&b[lane]);
    }
    if (!run_case(a, b, "zero * zero")) {
        mismatches++;
    }

    for (int lane = 0; lane < 4; lane++) {
        fp_set_one(&a[lane]);
        fp_set_one(&b[lane]);
    }
    if (!run_case(a, b, "one * one")) {
        mismatches++;
    }

    for (int lane = 0; lane < 4; lane++) {
        set_carry_heavy(&a[lane]);
        set_carry_heavy(&b[lane]);
    }
    if (!run_case(a, b, "(p - 1) * (p - 1)")) {
        mismatches++;
    }

    fp_set_zero(&a[0]);
    fp_set_one(&a[1]);
    set_carry_heavy(&a[2]);
    set_deterministic_value(&a[3], 0x243f6a8885a308d3ULL);
    set_deterministic_value(&b[0], 0x13198a2e03707344ULL);
    set_carry_heavy(&b[1]);
    fp_set_one(&b[2]);
    fp_set_zero(&b[3]);
    if (!run_case(a, b, "mixed edge lanes")) {
        mismatches++;
    }

    for (size_t i = 0; i < deterministic_loops; i++) {
        char label[96];

        for (int lane = 0; lane < 4; lane++) {
            const uint64_t s0 = 0x243f6a8885a308d3ULL ^
                                (0x9e3779b97f4a7c15ULL * (i + 1 + (size_t)lane));
            const uint64_t s1 = 0x13198a2e03707344ULL ^
                                (0xbf58476d1ce4e5b9ULL * (i + 5 + (size_t)lane));
            set_deterministic_value(&a[lane], s0);
            set_deterministic_value(&b[lane], s1);
        }

        (void)snprintf(label, sizeof(label), "deterministic-random-%zu", i);
        if (!run_case(a, b, label)) {
            mismatches++;
        }

        (void)snprintf(label, sizeof(label), "alias-left-%zu", i);
        if (!run_alias_case(a, b, 0, label)) {
            mismatches++;
        }

        (void)snprintf(label, sizeof(label), "alias-right-%zu", i);
        if (!run_alias_case(a, b, 1, label)) {
            mismatches++;
        }

        for (int lane = 0; lane < 4; lane++) {
            fp_t tmp;
            copy_fp_t(&tmp, &a[lane]);
            copy_fp_t(&a[lane], &b[lane]);
            copy_fp_t(&b[lane], &tmp);
        }
        (void)snprintf(label, sizeof(label), "swapped-deterministic-%zu", i);
        if (!run_case(a, b, label)) {
            mismatches++;
        }
    }

    if (mismatches != 0) {
        printf("fp4_vec_scalar mismatch count: %zu\n", mismatches);
        return 1;
    }

    printf("fp4_vec_scalar: all checks passed (%zu deterministic vectors)\n",
           deterministic_loops);
    return 0;
}
