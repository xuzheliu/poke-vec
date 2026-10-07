#include "test_radix51_common.h"

#include <stdlib.h>
#include <gmp.h>
#include "../../../test/biased-sub-test.h"

/* Compare the raw Montgomery representative, before scalar conversion can
 * hide a conditional subtraction of p. Exercise all lanes and aliases. */
static int
check_mont_boundaries(void)
{
    fp_vec_t a[8], b[8], out[8];
    fp8_t va, vb, vr;
    mpz_t p, radix, inverse, t, u, expected, got;
    int ok = 1;
    static const unsigned multiple[8] = {0, 1, 2, 4, 8, 12, 12, 1};

    mpz_inits(p, radix, inverse, t, u, expected, got, NULL);
    mpz_import(p, FP51_LIMBS, -1, sizeof(uint64_t), 0, 64 - FP51_RADIX, P51);
    mpz_set_ui(radix, 1);
    mpz_mul_2exp(radix, radix, FP51_RADIX * FP51_LIMBS);
    mpz_invert(inverse, p, radix);
    for (int lane = 0; lane < 8; lane++) {
        /* Each operand is <=12p, so its product is <=144p^2. */
        for (int operand = 0; operand < 2; operand++) {
            fp_vec_t *x = operand ? &b[lane] : &a[lane];
            mpz_mul_ui(t, p, multiple[(lane + operand) % 8]);
            if (mpz_sgn(t)) mpz_sub_ui(t, t, 1);
            for (int i = 0; i < FP51_LIMBS; i++) {
                (*x)[i] = mpz_get_ui(t) & FP51_MASK;
                mpz_fdiv_q_2exp(t, t, FP51_RADIX);
            }
        }
    }
    test_fp8_pack_8elements(&va, a);
    test_fp8_pack_8elements(&vb, b);
    for (int square = 0; square < 2; square++) {
        for (int alias = 0; alias < (square ? 2 : 3); alias++) {
            vr = alias == 2 ? vb : va;
            const fp8_t *left = alias == 1 ? &vr : &va;
            const fp8_t *right = square ? left : (alias == 2 ? &vr : &vb);
            fpmul_mont_8x1w(&vr, left, right);
            test_fp8_unpack_8elements(out, &vr);
            for (int lane = 0; lane < 8; lane++) {
                mpz_import(t, FP51_LIMBS, -1, sizeof(uint64_t), 0,
                           64 - FP51_RADIX, a[lane]);
                mpz_import(u, FP51_LIMBS, -1, sizeof(uint64_t), 0,
                           64 - FP51_RADIX, square ? a[lane] : b[lane]);
                mpz_mul(t, t, u);
                /* REDC(T) = (T + ((-T/p) mod R)*p) / R. */
                mpz_mul(u, t, inverse);
                mpz_neg(u, u);
                mpz_mod(u, u, radix);
                mpz_mul(expected, u, p);
                mpz_add(expected, expected, t);
                mpz_fdiv_q_2exp(expected, expected, FP51_RADIX * FP51_LIMBS);
                mpz_import(got, FP51_LIMBS, -1, sizeof(uint64_t), 0,
                           64 - FP51_RADIX, out[lane]);
                for (int i = 0; i < FP51_LIMBS; i++) {
                    if (out[lane][i] > FP51_MASK) ok = 0;
                }
                if (mpz_cmp(got, expected)) {
                    printf("[FAIL] raw Montgomery square=%d alias=%d lane=%d\n",
                           square, alias, lane);
                    ok = 0;
                }
            }
        }
    }
    mpz_clears(p, radix, inverse, t, u, expected, got, NULL);
    return ok;
}

static int
run_case(const fp_t *a64, const fp_t *b64, const char *label)
{
    fp_t expected, expected_sqr, got;
    fp_vec_t a51, b51, lanes[8], out[8];
    fp8_t va, vb, vr;

    fp_add(&expected, a64, b64);
    r51_from64(&a51, a64);
    r51_from64(&b51, b64);
    for (int i = 0; i < 8; i++) {
        r51_copy(lanes[i], a51);
    }
    test_fp8_pack_8elements(&va, lanes);
    for (int i = 0; i < 8; i++) {
        r51_copy(lanes[i], b51);
    }
    test_fp8_pack_8elements(&vb, lanes);

    mp_add8x1w(&vr, &va, &vb);
    fp_condsub_8x1w(&vr, &vr, P51_X2);
    fp_condsub_8x1w(&vr, &vr, P51);
    test_fp8_unpack_8elements(out, &vr);
    r51_to64(&got, &out[0]);
    if (!r51_fp_equal(&got, &expected)) {
        printf("[FAIL] %s add\n", label);
        return 0;
    }

    fp_sub(&expected, a64, b64);
    mp_subadd8x1w(&vr, &va, &vb, P51_X2);
    fp_condsub_8x1w(&vr, &vr, P51_X2);
    fp_condsub_8x1w(&vr, &vr, P51);
    test_fp8_unpack_8elements(out, &vr);
    r51_to64(&got, &out[0]);
    if (!r51_fp_equal(&got, &expected)) {
        printf("[FAIL] %s sub\n", label);
        return 0;
    }

    fp_mul(&expected, a64, b64);
    fpmul_mont_8x1w(&vr, &va, &vb);
    test_fp8_unpack_8elements(out, &vr);
    r51_to64(&got, &out[0]);
    if (!r51_fp_equal(&got, &expected)) {
        printf("[FAIL] %s mul\n", label);
        return 0;
    }

    fp_sqr(&expected_sqr, a64);
    fpmul_mont_8x1w(&vr, &va, &va);
    test_fp8_unpack_8elements(out, &vr);
    r51_to64(&got, &out[0]);
    if (!r51_fp_equal(&got, &expected_sqr)) {
        printf("[FAIL] %s sqr\n", label);
        return 0;
    }

    return 1;
}

int
main(int argc, char **argv)
{
    size_t loops = 32;
    size_t mismatches = !test_biased_sub_carries();
    mismatches += !check_mont_boundaries();
    fp_t a, b;

    if (argc > 1) {
        loops = (size_t)strtoul(argv[1], NULL, 10);
        if (loops == 0) {
            loops = 32;
        }
    }

    fp_set_zero(&a);
    fp_set_zero(&b);
    mismatches += !run_case(&a, &b, "zero");

    fp_set_one(&a);
    fp_set_one(&b);
    mismatches += !run_case(&a, &b, "one");

    fp_sub(&a, (fp_t *)&ZERO, (fp_t *)&ONE);
    fp_sub(&b, (fp_t *)&ZERO, (fp_t *)&ONE);
    mismatches += !run_case(&a, &b, "p-1");

    for (size_t i = 0; i < loops; i++) {
        char label[80];
        r51_set_fp(&a, 0x9e3779b97f4a7c15ULL * (i + 1));
        r51_set_fp(&b, 0xbf58476d1ce4e5b9ULL * (i + 3));
        snprintf(label, sizeof(label), "deterministic-%zu", i);
        mismatches += !run_case(&a, &b, label);
    }

    if (mismatches != 0) {
        printf("fp8_vec_scalar mismatch count: %zu\n", mismatches);
        return 1;
    }
    printf("fp8_vec_scalar: all checks passed (%zu deterministic vectors)\n", loops);
    return 0;
}
