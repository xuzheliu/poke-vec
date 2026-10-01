#include <fpx.h>
#include <gmp.h>
#include <stdio.h>
#include <string.h>
#include "hd_opt.h"

/* Check raw integers, including the 2p/4p biases, rather than only mod p.
 * Wrong subtraction orientation, carry routing, or a point/component mix
 * must fail even if a later multiplication hides the redundant range. */
static void
get_lane(mpz_t z, const fp8_t *a, int lane)
{
    mpz_set_ui(z, 0);
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        uint64_t v[8];
        _mm512_storeu_si512(v, a->limb[i]);
        mpz_mul_2exp(z, z, FP51_RADIX);
        mpz_add_ui(z, z, v[lane]);
    }
}

static int
check_hadamard(const fp8_t *r, const fp8_t *a, int stride, const mpz_t p)
{
    mpz_t x[4], want, got, bound;
    for (int j = 0; j < 4; j++) mpz_init(x[j]);
    mpz_inits(want, got, bound, NULL);
    mpz_mul_ui(bound, p, 8);
    int ok = 1;
    for (int i = 0; i < FP51_LIMBS; i++) {
        uint64_t v[8];
        _mm512_storeu_si512(v, r->limb[i]);
        for (int j = 0; j < 8; j++) ok &= v[j] <= FP51_MASK;
    }
    for (int group = 0; group < 2; group++) {
        const int top = stride == 1 ? 7 - 4 * group : 7 - group;
        for (int j = 0; j < 4; j++) get_lane(x[j], a, top - stride * j);
        for (int j = 0; j < 4; j++) {
            mpz_set(want, x[0]);
            for (int k = 1; k < 4; k++) {
                if (__builtin_parity((unsigned)(j & k))) mpz_sub(want, want, x[k]);
                else mpz_add(want, want, x[k]);
            }
            if (j) { mpz_addmul_ui(want, p, 4); }
            get_lane(got, r, top - stride * j);
            ok &= mpz_cmp(got, want) == 0 && mpz_sgn(got) >= 0 && mpz_cmp(got, bound) < 0;
        }
    }
    for (int j = 0; j < 4; j++) mpz_clear(x[j]);
    mpz_clears(want, got, bound, NULL);
    return ok;
}

int
hd_hadamard_correctness(void)
{
    mpz_t p, z;
    mpz_inits(p, z, NULL);
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        mpz_mul_2exp(p, p, FP51_RADIX); mpz_add_ui(p, p, P51[i]);
    }
    uint64_t state = 0x826137ab;
    for (int round = 0; round < 256; round++) {
        vfp2_t a, r, alias, saved;
        for (int part = 0; part < 2; part++) {
            fp8_t *v = part ? &a.im : &a.re;
            uint64_t limbs[FP51_LIMBS][8];
            for (int lane = 0; lane < 8; lane++) {
                if (round < 8) {
                    int choice = (round + lane + part) % 5;
                    mpz_set_ui(z, 0);
                    if (choice) mpz_set(z, p);
                    if (choice == 1) mpz_sub_ui(z, z, 1);
                    if (choice == 3) mpz_add_ui(z, z, 1);
                    if (choice == 4) { mpz_mul_ui(z, z, 2); mpz_sub_ui(z, z, 1); }
                    for (int i = 0; i < FP51_LIMBS; i++) {
                        limbs[i][lane] = mpz_get_ui(z) & FP51_MASK;
                        mpz_fdiv_q_2exp(z, z, FP51_RADIX);
                    }
                } else for (int i = 0; i < FP51_LIMBS; i++) {
                    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
                    limbs[i][lane] = i == FP51_LIMBS - 1 ? state % (2 * P51[i]) : state & FP51_MASK;
                }
            }
            for (int i = 0; i < FP51_LIMBS; i++) v->limb[i] = _mm512_loadu_si512(limbs[i]);
        }
        saved = a; alias = a;
        theta_hadamard_2x(&r, &a); theta_hadamard_2x(&alias, &alias);
        int ok = !memcmp(&a, &saved, sizeof a) && !memcmp(&r, &alias, sizeof r);
        ok &= check_hadamard(&r.re, &a.re, 1, p) && check_hadamard(&r.im, &a.im, 1, p);
        theta_hadamard_4x2x1w(&r.re, &a.re);
        alias.re = a.re; theta_hadamard_4x2x1w(&alias.re, &alias.re);
        ok &= !memcmp(&r.re, &alias.re, sizeof r.re) && check_hadamard(&r.re, &a.re, 2, p);
        if (!ok) { fprintf(stderr, "Hadamard raw range/layout/alias round=%d\n", round); mpz_clears(p, z, NULL); return 1; }
    }
    mpz_clears(p, z, NULL);
    puts("Hadamard: 256 boundary/random cases, raw H+4p, carried limbs, component/point isolation, aliases");
    return 0;
}
