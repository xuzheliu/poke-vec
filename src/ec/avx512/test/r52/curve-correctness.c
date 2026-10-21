#ifdef EC_RANGE
#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "curve.h"
#include "fpx.h"

/* Include the actual kernels so their private rounds can be checked with
 * arbitrary carried representatives, including the enlarged loop invariant.
 * A wrong bias, signed REDC input, lane routing, or contraction is observable
 * here independently of whether a complete curve computation still agrees. */
static mpz_t prime, radix, inverse, limit;
static unsigned corrections, products;

static void fail(const char *what)
{
    fprintf(stderr, "ladder range: %s\n", what);
    exit(1);
}

static void get(mpz_t x, const fp8_t *a, int lane)
{
    uint64_t words[FP51_LIMBS];
    get_channel_8x1w(words, a, lane);
    mpz_set_ui(x, 0);
    for (int j = FP51_LIMBS - 1; j >= 0; j--) {
        if (words[j] > FP51_MASK) fail("uncarried or negative operand");
        mpz_mul_2exp(x, x, FP51_RADIX);
        mpz_add_ui(x, x, words[j]);
    }
}

static void checked_sub(fp8_t *r, const fp8_t *a, const fp8_t *b,
                        const uint64_t bias[FP51_LIMBS])
{
    mpz_t x, y, k, want[8];
    mpz_inits(x, y, k, NULL);
    for (int j = FP51_LIMBS - 1; j >= 0; j--) {
        mpz_mul_2exp(k, k, FP51_RADIX);
        mpz_add_ui(k, k, bias[j]);
    }
    for (int lane = 0; lane < 8; lane++) {
        mpz_init(want[lane]);
        get(x, a, lane); get(y, b, lane);
        mpz_sub(want[lane], x, y); mpz_add(want[lane], want[lane], k);
        if (mpz_sgn(want[lane]) < 0 || mpz_cmp(want[lane], radix) >= 0)
            fail("fixed-bias subtraction outside [0,R)");
    }
    mp_subadd8x1w(r, a, b, bias);
    for (int lane = 0; lane < 8; lane++) {
        get(x, r, lane);
        if (mpz_cmp(x, want[lane])) fail("fixed-bias subtraction value");
        mpz_clear(want[lane]);
    }
    mpz_clears(x, y, k, NULL);
}

static void checked_mul(vfp2_t *r, const vfp2_t *a, const vfp2_t *b)
{
    mpz_t ar, ai, br, bi, x, y, want[8][2];
    mpz_inits(ar, ai, br, bi, x, y, NULL);
    for (int lane = 0; lane < 8; lane++) {
        mpz_inits(want[lane][0], want[lane][1], NULL);
        get(ar, &a->re, lane); get(ai, &a->im, lane);
        get(br, &b->re, lane); get(bi, &b->im, lane);
        mpz_add(x, ar, ai); mpz_add(y, br, bi);
        if (mpz_cmp(x, radix) >= 0 || mpz_cmp(y, radix) >= 0)
            fail("Karatsuba sum outside [0,R)");
        mpz_mul(x, ar, br); mpz_mul(y, ai, bi);
        mpz_sub(want[lane][0], x, y);
        mpz_add(x, want[lane][0], limit);
        if (mpz_sgn(x) < 0) fail("signed product below -pR");
        mpz_mul(x, ar, bi); mpz_mul(y, ai, br);
        mpz_add(want[lane][1], x, y);
        for (int c = 0; c < 2; c++) {
            mpz_mul(want[lane][c], want[lane][c], inverse);
            mpz_mod(want[lane][c], want[lane][c], prime);
        }
    }
    fp2_mul_8x1x1w(r, a, b);
    products++;
    for (int lane = 0; lane < 8; lane++) {
        for (int c = 0; c < 2; c++) {
            get(x, c ? &r->im : &r->re, lane); mpz_mod(x, x, prime);
            if (mpz_cmp(x, want[lane][c])) fail("GMP multiplication mismatch");
            mpz_clear(want[lane][c]);
        }
    }
    mpz_clears(ar, ai, br, bi, x, y, NULL);
}

static void counted_sub(fp8_t *r, const fp8_t *a,
                        const uint64_t k[FP51_LIMBS])
{
    corrections++;
    fp_condsub_8x1w(r, a, k);
}

#define mp_subadd8x1w checked_sub
#define fp2_mul_8x1x1w checked_mul
#define fp_condsub_8x1w counted_sub
#include "../r51p863/vec_ecx/curve.c"
#include "../r51p863/vec_ecx/biextension_vec.c"
#include "../r51p863/vec_ecx/cubical_ladder_vec.c"
#undef mp_subadd8x1w
#undef fp2_mul_8x1x1w
#undef fp_condsub_8x1w

typedef struct { mpz_t r, i; } complex_t;

static void load(complex_t *a, const vfp2_t *v, int lane)
{
    get(a->r, &v->re, lane); get(a->i, &v->im, lane);
}
static void add(complex_t *r, const complex_t *a, const complex_t *b, int sub)
{
    if (sub) { mpz_sub(r->r, a->r, b->r); mpz_sub(r->i, a->i, b->i); }
    else { mpz_add(r->r, a->r, b->r); mpz_add(r->i, a->i, b->i); }
    mpz_mod(r->r, r->r, prime); mpz_mod(r->i, r->i, prime);
}
static void mul(complex_t *r, const complex_t *a, const complex_t *b)
{
    mpz_t x, y, z;
    mpz_inits(x, y, z, NULL);
    mpz_mul(x, a->r, b->r); mpz_mul(z, a->i, b->i); mpz_sub(x, x, z);
    mpz_mul(y, a->r, b->i); mpz_mul(z, a->i, b->r); mpz_add(y, y, z);
    mpz_mul(x, x, inverse); mpz_mul(y, y, inverse);
    mpz_mod(r->r, x, prime); mpz_mod(r->i, y, prime);
    mpz_clears(x, y, z, NULL);
}
static void equal(const complex_t *a, const vfp2_t *v, int lane)
{
    mpz_t x;
    mpz_init(x);
    get(x, &v->re, lane); mpz_mod(x, x, prime);
    if (mpz_cmp(x, a->r)) fail("round real component differs from GMP");
    get(x, &v->im, lane); mpz_mod(x, x, prime);
    if (mpz_cmp(x, a->i)) fail("round imaginary component differs from GMP");
    mpz_clear(x);
}
static void bound(const vfp2_t *a, int lane, unsigned k)
{
    mpz_t x, kp;
    mpz_inits(x, kp, NULL); mpz_mul_ui(kp, prime, k);
    get(x, &a->re, lane); if (mpz_cmp(x, kp) >= 0) fail("real loop bound");
    get(x, &a->im, lane); if (mpz_cmp(x, kp) >= 0) fail("imaginary loop bound");
    mpz_clears(x, kp, NULL);
}

static void oracle_add(complex_t *x, complex_t *z,
                       const complex_t *px, const complex_t *pz,
                       const complex_t *qx, const complex_t *qz,
                       const complex_t *ix)
{
    complex_t a, b, c, d;
    mpz_inits(a.r, a.i, NULL); mpz_inits(b.r, b.i, NULL); mpz_inits(c.r, c.i, NULL); mpz_inits(d.r, d.i, NULL);
    add(&a, px, pz, 0); add(&b, qx, qz, 1); mul(&c, &a, &b);
    add(&a, px, pz, 1); add(&b, qx, qz, 0); mul(&d, &a, &b);
    add(&a, &c, &d, 0); add(&b, &c, &d, 1);
    mul(x, &a, &a); mul(x, x, ix); mul(z, &b, &b);
    mpz_clears(a.r, a.i, NULL); mpz_clears(b.r, b.i, NULL); mpz_clears(c.r, c.i, NULL); mpz_clears(d.r, d.i, NULL);
}

static void oracle_double(complex_t *x, complex_t *z,
                          const complex_t *px, const complex_t *pz,
                          const complex_t *A, int fused)
{
    complex_t a, b, d, t;
    mpz_inits(a.r, a.i, NULL); mpz_inits(b.r, b.i, NULL); mpz_inits(d.r, d.i, NULL); mpz_inits(t.r, t.i, NULL);
    add(&a, px, pz, 0); mul(&a, &a, &a);
    add(&b, px, pz, 1); mul(&b, &b, &b);
    add(&d, &a, &b, 1);
    if (fused) {
        add(&t, &a, &b, 0);
        mul(x, &t, &t); mul(&a, &d, &d); add(x, x, &a, 1);
        add(&t, &t, &t, 0); mul(&b, A, &d); add(&t, &t, &b, 0);
        mul(z, &d, &t);
    } else {
        mul(x, &a, &b); mul(&t, A, &d); add(&t, &t, &b, 0);
        mul(z, &d, &t);
    }
    mpz_clears(a.r, a.i, NULL); mpz_clears(b.r, b.i, NULL); mpz_clears(d.r, d.i, NULL); mpz_clears(t.r, t.i, NULL);
}

static void oracle_xdouble(complex_t *x, complex_t *z,
                           const complex_t *px, const complex_t *pz,
                           const complex_t *A24, const complex_t *C24)
{
    complex_t u, v, d, t;
    mpz_inits(u.r, u.i, NULL); mpz_inits(v.r, v.i, NULL); mpz_inits(d.r, d.i, NULL); mpz_inits(t.r, t.i, NULL);
    add(&u, px, pz, 0); mul(&u, &u, &u);
    add(&v, px, pz, 1); mul(&v, &v, &v);
    add(&d, &u, &v, 1);
    mul(&v, &v, C24); mul(x, &u, &v);
    mul(&t, A24, &d); add(&t, &t, &v, 0); mul(z, &t, &d);
    mpz_clears(u.r, u.i, NULL); mpz_clears(v.r, v.i, NULL); mpz_clears(d.r, d.i, NULL); mpz_clears(t.r, t.i, NULL);
}

static void fill(vfp2_t *a, unsigned k, unsigned round, gmp_randstate_t rng)
{
    uint64_t words[2][FP51_LIMBS][8];
    mpz_t x, top;
    mpz_inits(x, top, NULL); mpz_mul_ui(top, prime, k);
    for (int c = 0; c < 2; c++) for (int lane = 0; lane < 8; lane++) {
        if (round < 8) {
            unsigned n = (round + lane + c) % 8;
            if (n < 2) mpz_set_ui(x, n);
            else if (n < 5) {
                mpz_set(x, prime);
                if (n == 2) mpz_sub_ui(x, x, 1);
                if (n == 4) mpz_add_ui(x, x, 1);
            } else { mpz_sub_ui(x, top, 8 - n); }
        } else mpz_urandomm(x, rng, top);
        for (int j = 0; j < FP51_LIMBS; j++) {
            words[c][j][lane] = mpz_get_ui(x) & FP51_MASK;
            mpz_fdiv_q_2exp(x, x, FP51_RADIX);
        }
    }
    for (int j = 0; j < FP51_LIMBS; j++) {
        a->re.limb[j] = _mm512_loadu_si512(words[0][j]);
        a->im.limb[j] = _mm512_loadu_si512(words[1][j]);
    }
    mpz_clears(x, top, NULL);
}

int ec_range(void)
{
    gmp_randstate_t rng;
    complex_t px, pz, qx, qz, A, ix, x, z;
    mpz_inits(prime, radix, inverse, limit, NULL);
    for (int j = FP51_LIMBS - 1; j >= 0; j--) {
        mpz_mul_2exp(prime, prime, FP51_RADIX); mpz_add_ui(prime, prime, P51[j]);
    }
    mpz_set_ui(radix, 1); mpz_mul_2exp(radix, radix, 867);
    mpz_invert(inverse, radix, prime); mpz_mul(limit, prime, radix);
    gmp_randinit_default(rng); gmp_randseed_ui(rng, 20261010);
    mpz_inits(px.r, px.i, NULL); mpz_inits(pz.r, pz.i, NULL); mpz_inits(qx.r, qx.i, NULL); mpz_inits(qz.r, qz.i, NULL); mpz_inits(A.r, A.i, NULL); mpz_inits(ix.r, ix.i, NULL); mpz_inits(x.r, x.i, NULL); mpz_inits(z.r, z.i, NULL);

    for (unsigned sample = 0; sample < 32; sample++) {
        vpoint_proj_t P, Q, out;
        vfp2_t constants, inv;
        fill(&P.X, 2, sample, rng); fill(&P.Z, sample < 16 ? 2 : 3, sample % 16, rng);
        fill(&Q.X, 2, sample + 1, rng); fill(&Q.Z, sample < 16 ? 2 : 3, (sample + 1) % 16, rng);
        fill(&constants, 2, sample + 2, rng); fill(&inv, 2, sample + 3, rng);
        for (unsigned step = 0; step < 24; step++) {
            cadd_8x1x1x1w(&out, &P, &Q, &inv);
            for (int lane = 0; lane < 8; lane++) {
                load(&px, &P.X, lane); load(&pz, &P.Z, lane);
                load(&qx, &Q.X, lane); load(&qz, &Q.Z, lane); load(&ix, &inv, lane);
                oracle_add(&x, &z, &px, &pz, &qx, &qz, &ix);
                equal(&x, &out.X, lane); equal(&z, &out.Z, lane);
                bound(&out.X, lane, 2); bound(&out.Z, lane, 3);
            }
            Q = out;
            cdbl_8x1x1x1w(&out, &P, &constants);
            for (int lane = 0; lane < 8; lane++) {
                load(&px, &P.X, lane); load(&pz, &P.Z, lane); load(&A, &constants, lane);
                oracle_double(&x, &z, &px, &pz, &A, 0);
                equal(&x, &out.X, lane); equal(&z, &out.Z, lane);
                bound(&out.X, lane, 2); bound(&out.Z, lane, 3);
            }
            P = out;
        }
    }
    printf("direct cubical: %u corrections, %u GMP-checked products\n", corrections, products);
    corrections = products = 0;

    for (unsigned sample = 0; sample < 32; sample++) {
        vpoint_proj_t P, Q, out;
        vfp2_t constants, inv;
        fill(&P.X, 2, sample % 16, rng); fill(&P.Z, 3, sample % 16, rng);
        fill(&Q.X, 2, sample % 16 + 1, rng); fill(&Q.Z, 3, sample % 16 + 1, rng);
        fill(&constants, 2, sample + 2, rng); fill(&inv, 2, sample + 3, rng);
        for (unsigned step = 0; step < 24; step++) {
            out = P;
            xADD_lazy_8x1x1x1w(&out, &Q, &constants, &inv);
            for (int lane = 0; lane < 8; lane++) {
                load(&px, &P.X, lane); load(&pz, &P.Z, lane);
                load(&qx, &Q.X, lane); load(&qz, &Q.Z, lane);
                load(&A, &constants, lane); load(&ix, &inv, lane);
                oracle_add(&x, &z, &px, &pz, &qx, &qz, &ix); mul(&z, &z, &A);
                equal(&x, &out.X, lane); equal(&z, &out.Z, lane);
                bound(&out.X, lane, 2); bound(&out.Z, lane, 2);
            }
            Q = out;
            out = P;
            xDBL_lazy_8x1x1x1w(&out, &out, &constants, &inv);
            for (int lane = 0; lane < 8; lane++) {
                load(&px, &P.X, lane); load(&pz, &P.Z, lane);
                load(&A, &constants, lane); load(&ix, &inv, lane);
                oracle_xdouble(&x, &z, &px, &pz, &A, &ix);
                equal(&x, &out.X, lane); equal(&z, &out.Z, lane);
                bound(&out.X, lane, 2); bound(&out.Z, lane, 3);
            }
            P = out;
        }
    }
    if (corrections != 0) fail("generic biscalar per-bit correction");
    printf("direct biscalar: %u corrections, %u GMP-checked products\n", corrections, products);
    corrections = products = 0;

    /* Count actual complete rounds, including mixed curve dispatch and the
     * final public contraction. A preparation must not add corrections/bit. */
    {
        const unsigned bits[] = { 1, 8, POWER_OF_2 };
        const __mmask8 masks[] = { 0, 0xff, 0x0f, 0xf0 };
        vpoint_proj_t P, Q, PQ, PpQ, out;
        vfp2_t A24, C24;
        uint64_t k[8][NWORDS_ORDER] = {{0}}, l[8][NWORDS_ORDER] = {{0}};
        fill(&P.X, 2, 3, rng); fill(&P.Z, 2, 4, rng);
        fill(&Q.X, 2, 5, rng); fill(&Q.Z, 2, 6, rng);
        fill(&PQ.X, 2, 7, rng); fill(&PQ.Z, 2, 8, rng);
        fill(&A24, 2, 9, rng); fill(&C24, 2, 10, rng);
        PpQ = P;
        xADD_lazy_8x1x1x1w(&PpQ, &Q, &PQ.X, &PQ.Z);
        for (unsigned b = 0; b < 3; b++) {
            for (int lane = 0; lane < 8; lane++) {
                k[lane][0] = (lane + 2) & (bits[b] == 1 ? 1 : 255);
                l[lane][0] = (lane + 3) & (bits[b] == 1 ? 1 : 255);
            }
            for (unsigned m = 0; m < 4; m++) {
                corrections = products = 0;
                xDBLMUL_8x1x1x1w_masked(&out, &P, (const uint64_t *)k,
                                         &Q, (const uint64_t *)l, &PQ, &PpQ,
                                         bits[b], &A24, &C24, masks[m]);
                if (corrections != 2 + (masks[m] ? bits[b] : 0))
                    fail("complete biscalar correction count");
                for (int lane = 0; lane < 8; lane++) {
                    bound(&out.X, lane, 2); bound(&out.Z, lane, 2);
                }
            }
        }
        puts("complete biscalar: generic 0/bit, E0/mixed 1/bit, final Z 2: PASS");
        corrections = products = 0;
    }

    for (unsigned sample = 0; sample < 32; sample++) {
        vfp2_t left, right, bases[2], sq, F, old_left, old_right, xs;
        fill(&left, 3, sample % 16, rng); fill(&right, 3, (sample + 1) % 16, rng);
        fill(&xs, 2, sample % 16, rng);
        fill(&bases[0], 2, sample + 2, rng); fill(&bases[1], 2, sample + 3, rng);
        /* Set X<2p, Z<3p, then duplicate each doubled point. */
        for (int j = 0; j < FP51_LIMBS; j++) {
            left.re.limb[j] = VMBLEND(0xaa, left.re.limb[j], xs.re.limb[j]);
            left.im.limb[j] = VMBLEND(0xaa, left.im.limb[j], xs.im.limb[j]);
            right.re.limb[j] = VMBLEND(0xaa, right.re.limb[j], xs.re.limb[j]);
            right.im.limb[j] = VMBLEND(0xaa, right.im.limb[j], xs.im.limb[j]);
            left.re.limb[j] = VPERM(left.re.limb[j], 0xee);
            left.im.limb[j] = VPERM(left.im.limb[j], 0xee);
        }
        for (unsigned step = 0; step < 32; step++) {
            old_left = left; old_right = right;
            CDBL2CADD_2x4x1x1w(&sq, &F, &left, &right, bases, step & 1);
            cubical_postmix_8x1w(&left, &right, &sq, &F);
            for (int hi = 3; hi <= 7; hi += 4) {
                load(&px, &old_left, hi); load(&pz, &old_left, hi - 1);
                load(&A, &bases[step & 1], hi - 3);
                oracle_double(&x, &z, &px, &pz, &A, 1);
                equal(&x, &left, hi); equal(&z, &left, hi - 1);
                equal(&x, &left, hi - 2); equal(&z, &left, hi - 3);
                for (int k = 0; k < 2; k++) {
                    load(&qx, &old_right, hi - 2*k); load(&qz, &old_right, hi - 2*k - 1);
                    load(&ix, &bases[step & 1], hi - k);
                    oracle_add(&x, &z, &px, &pz, &qx, &qz, &ix);
                    equal(&x, &right, hi - 2*k); equal(&z, &right, hi - 2*k - 1);
                }
            }
            for (int lane = 0; lane < 8; lane++) {
                bound(&left, lane, lane & 1 ? 2 : 3);
                bound(&right, lane, lane & 1 ? 2 : 3);
            }
        }
    }
    printf("fused cubical: %u corrections, %u GMP-checked products\n", corrections, products);
    mpz_clears(px.r, px.i, NULL); mpz_clears(pz.r, pz.i, NULL); mpz_clears(qx.r, qx.i, NULL); mpz_clears(qz.r, qz.i, NULL); mpz_clears(A.r, A.i, NULL); mpz_clears(ix.r, ix.i, NULL); mpz_clears(x.r, x.i, NULL); mpz_clears(z.r, z.i, NULL);
    gmp_randclear(rng); mpz_clears(prime, radix, inverse, limit, NULL);
    puts("ladder raw ranges, GMP rounds and repeated feedback: PASS");
    return 0;
}

#else
#include "curve-test.h"
#include <gmp.h>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <stdint.h>

#include <rng.h>

#include <ec.h>
#include <curve_extras.h>
#include <torsion_constants.h>
#include <ec_params.h>

#include <endomorphism_action.h>

#include <curve.h>

#define OMEGA_BITS      POWER_OF_2
#define BETA_BITS       THREEpF_bitlen

#define VEC_3ISOG_STRATEGY_LEN (POWER_OF_3 - 1)

#ifndef POKE_TEST_RADIX52
#if POKE_TEST_LEVEL == 1
#ifndef STRATEGY3_VEC_AVAILABLE
#error "POKE lvl1 opt build requires STRATEGY3_VEC"
#endif

#endif
#else
#ifndef STRATEGY3_VEC_AVAILABLE
#error "POKE lvl1 opt build requires STRATEGY3_VEC"
#endif

#endif
#ifdef STRATEGY3_VEC_STACK_BOUND
#define VEC_3ISOG_STRATEGY_STACK_BOUND STRATEGY3_VEC_STACK_BOUND
#else
#define VEC_3ISOG_STRATEGY_STACK_BOUND 16
#endif

#ifndef POKE_TEST_RADIX52
#if POKE_TEST_LEVEL == 1
#define VEC_3ISOG_STRATEGY STRATEGY3_VEC
#else
#ifdef STRATEGY3_VEC_AVAILABLE
#define VEC_3ISOG_STRATEGY STRATEGY3_VEC
#else
#define VEC_3ISOG_STRATEGY STRATEGY3
#endif
#endif
#else
#define VEC_3ISOG_STRATEGY STRATEGY3_VEC
#endif

typedef struct ec_strategy_stats_t {
    int consumed, max_stack, xtpl_steps;
    int batch8, batch4, batch2;
    int batch1;
} ec_strategy_stats_t;

static void
ec_add_strategy_eval_batches(ec_strategy_stats_t *stats, int total_targets)
{
    stats->batch8 += total_targets / 8;
    total_targets %= 8;
    if (total_targets > 4) {
        stats->batch8++;
    } else if (total_targets > 0) {
        stats->batch4++;
    }
}

static const char *
isog_order(ec_strategy_stats_t *stats)
{
    int stack_index[POWER_OF_3], index = 0, npts = 0;
    int max_npts = 0, ii = 0, xtpl_steps = 0;

    memset(stats, 0, sizeof(*stats));

    for (int row = 1; row < POWER_OF_3; row++) {
        const int target = POWER_OF_3 - row;

        while (index < target) {
            if (npts >= POWER_OF_3) {
                return "stack overflow";
            }
            stack_index[npts++] = index;
            if (npts > max_npts) {
                max_npts = npts;
            }
            if (max_npts > VEC_3ISOG_STRATEGY_STACK_BOUND) {
                return "max depth bound failure";
            }
            if (ii >= VEC_3ISOG_STRATEGY_LEN) {
                return "strategy exhaustion";
            }

            const uint8_t m = (uint8_t)VEC_3ISOG_STRATEGY[ii++];
            if (m == 0) {
                return "zero step";
            }
            if (index + (int)m > target) {
                return "row overshoot";
            }
            index += (int)m;
            xtpl_steps += (int)m;
        }

        if (npts == 0) {
            return "pop underflow";
        }
        ec_add_strategy_eval_batches(stats, npts + 6);
        index = stack_index[npts - 1];
        npts--;
    }
    ec_add_strategy_eval_batches(stats, npts + 6);

    if (npts != 0) {
        return "non-empty final stack";
    }
    if (ii != VEC_3ISOG_STRATEGY_LEN || ii != POWER_OF_3 - 1) {
        return "consumed count mismatch";
    }

    stats->consumed = ii;
    stats->max_stack = max_npts;
    stats->xtpl_steps = xtpl_steps;
    return NULL;
}

static int fp2_equal(const fp2_t *a, const fp2_t *b)
{
    fp2_t diff;

    fp2_sub(&diff, a, b);
    return fp2_is_zero(&diff);
}

static void
ec_scalar_exact(digit_t *scalar, unsigned actual_bits, uint64_t seed)
{
    uint64_t state = seed;

    memset(scalar, 0, NWORDS_ORDER * sizeof(digit_t));
    if (actual_bits == 0) {
        return;
    }

    for (unsigned i = 0; i < (actual_bits >> 6); i++) {
        scalar[i] = (digit_t)rng_next(&state);
    }

    if (actual_bits & 63u) {
        scalar[actual_bits >> 6] = (digit_t)rng_next(&state);
    }

    if (actual_bits & 63u) {
        unsigned rem = actual_bits & 63u;
        scalar[actual_bits >> 6] &= (((digit_t)1u << rem) - 1u);
    }
}

static void ec_ladder_bits(ec_point_t *r,
                                    const digit_t *m,
                                    size_t mbitlen,
                                    const ec_point_t *p,
                                    const ec_point_t *q,
                                    const ec_point_t *pq,
                                    const ec_curve_t *curve)
{
    ec_point_t x0, x1, x2;

    x0 = *q;
    x1 = *p;
    x2 = *pq;

    for (size_t i = 0; i < mbitlen; i++) {
        int bit = (m[i >> 6] >> (i & 63)) & 1;
        digit_t mask = 0 - (digit_t)(bit == 0);

        swap_points(&x1, &x2, mask);
        xDBLADD(&x0, &x1, &x0, &x1, &x2, &curve->A24);
        swap_points(&x1, &x2, mask);
    }

    *r = x1;
}

#ifndef POKE_TEST_RADIX52

#else

static void ec_to64(fp2_t *dst, const fp2_vec_t *src)
{
    fp_vec_t re, im;

    fp51_normalize_boundary(re, src->re);
    fp51_normalize_boundary(im, src->im);
    mp_51to64(&dst->re, &re);
    mp_51to64(&dst->im, &im);
}
#endif

static void
fp2_pack2(fp8_t *packed,
                     const fp2_vec_t *a0,
                     const fp2_vec_t *a1)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        packed->limb[i] = _SET(0, a1->im[i], 0, a1->re[i],
                               0, a0->im[i], 0, a0->re[i]);
    }
}

// Forward declarations for isog_chains functions

extern void ec_eval_three(ec_curve_t *image, const ec_isog_odd_t *phi,
                          ec_point_t *points, unsigned short length);

extern void AC_to_A24(ec_point_t *A24, const ec_curve_t *curve);
extern void A24_to_AC(ec_curve_t *curve, const ec_point_t *A24);

// Test 0: Conversion roundtrip test (ec64to51 -> ec51to64)

static int test_conversion(void)
{
#ifndef POKE_TEST_RADIX52
    printf("  Testing conversion roundtrip (64->51->64)... ");
#else
    printf("  Testing conversion roundtrip (64->52->64)... ");
#endif

    ec_point_t orig = BASIS_EVEN.P;
    ec_point_51t tmp;
    ec_point_t recovered;

#ifndef POKE_TEST_RADIX52
    // Convert to 51-bit
#else
    // Convert to 52-bit
#endif
    ec64to51(&tmp, &orig);

    // Convert back to 64-bit
    ec51to64(&recovered, &tmp);

    // Compare
    if (!point_equal(&orig, &recovered)) {
        printf("FAIL\n");
        point_dump("  orig", &orig);
        point_dump("  recovered", &recovered);
        return 0;
    }

#ifndef POKE_TEST_RADIX52
    /* Adding k*p must preserve the exact canonical scalar representation.
     * Exercise zero, +/-1, nonzero coordinates, and uncarried input limbs. */
    for (unsigned sample = 0; sample < 4; sample++) {
        ec_point_51t base = { 0 };
        ec_point_t expected;
        if (sample == 3) {
            ec64to51(&base, &orig);
        } else {
            uint64_t *v[4] = { base.X.re, base.X.im, base.Z.re, base.Z.im };
            for (int c = 0; c < 4; c++) {
                if (sample == 2) {
                    memcpy(v[c], P51, sizeof(fp_vec_t));
                    v[c][0]--;
                } else {
                    v[c][0] = sample;
                }
            }
        }
        ec51to64(&expected, &base);
        for (unsigned k = 0; k <= 12; k++) {
            for (unsigned carried = 0; carried < 2; carried++) {
                tmp = base;
                uint64_t *v[4] = { tmp.X.re, tmp.X.im, tmp.Z.re, tmp.Z.im };
                for (int c = 0; c < 4; c++) {
                    uint64_t carry = 0;
                    for (int i = 0; i < FP51_LIMBS; i++) {
                        v[c][i] += k * P51[i] + carry;
                        if (carried) {
                            carry = v[c][i] >> FP51_RADIX;
                            v[c][i] &= FP51_MASK;
                        }
                    }
                }
                ec51to64(&recovered, &tmp);
                if (memcmp(&recovered, &expected, sizeof(recovered)) != 0) {
                    printf("FAIL (lazy conversion sample=%u k=%u carried=%u)\n",
                           sample, k, carried);
                    return 0;
                }
            }
        }
    }

#endif
    printf("PASS\n");
    return 1;
}

// Test 0b: 4-way pack/unpack roundtrip test

// Test 1: vec_3isog vs ec_eval_three
static int test_strategy(void)
{
    printf("  Testing vec_3isog strategy walker invariants... ");

    ec_strategy_stats_t stats;
    const char *failure = isog_order(&stats);
    if (failure != NULL) {
        printf("FAIL (%s)\n", failure);
        return 0;
    }
    if (stats.consumed != POWER_OF_3 - 1 || stats.max_stack <= 0) {
        printf("FAIL (strategy walker stats consumed=%d max_stack=%d)\n",
               stats.consumed, stats.max_stack);
        return 0;
    }
#if POKE_TEST_LEVEL == 1
    const int eval_batches = stats.batch8 + stats.batch4;
    if (stats.xtpl_steps > 430 || eval_batches > 315 || stats.batch2 != 0 || stats.batch1 != 0 ||
        stats.max_stack > VEC_3ISOG_STRATEGY_STACK_BOUND) {
        printf("FAIL (strategy cost shape xtpl=%d max_stack=%d batches 8/4/2/1=%d/%d/%d/%d)\n",
#else
    const int eval_batches = stats.batch8 + stats.batch4 + stats.batch2 + stats.batch1;
    if (stats.xtpl_steps <= 0 || eval_batches <= 0 ||
        stats.max_stack > VEC_3ISOG_STRATEGY_STACK_BOUND) {
        printf("FAIL (strategy shape xtpl=%d max_stack=%d batches 8/4/2/1=%d/%d/%d/%d)\n",
#endif
               stats.xtpl_steps,
               stats.max_stack,
               stats.batch8,
               stats.batch4,
               stats.batch2,
               stats.batch1);
        return 0;
    }

    printf("PASS\n");
    return 1;
}

#ifndef POKE_TEST_RADIX52

#else
static void ec_pack4(fp4_t *packed, const ec_point_51t *point)
{
    for (int i = 0; i < 5; i++) {
        packed->zmm[i] = _SET(
            (i + 5 < FP51_LIMBS ? point->X.im[i + 5] : 0), point->X.im[i],
            (i + 5 < FP51_LIMBS ? point->X.re[i + 5] : 0), point->X.re[i],
            (i + 5 < FP51_LIMBS ? point->Z.im[i + 5] : 0), point->Z.im[i],
            (i + 5 < FP51_LIMBS ? point->Z.re[i + 5] : 0), point->Z.re[i]);
    }
}
#endif

#ifndef POKE_TEST_RADIX52
static void ec_pack4(fp4_t *packed, const ec_point_51t *point)
{
#if POKE_TEST_LEVEL == 1
    for (int i = 0; i < 5; i++) {
        packed->zmm[i] = _SET(
            (i + 5 < FP51_LIMBS ? point->X.im[i + 5] : 0), point->X.im[i],
            (i + 5 < FP51_LIMBS ? point->X.re[i + 5] : 0), point->X.re[i],
            (i + 5 < FP51_LIMBS ? point->Z.im[i + 5] : 0), point->Z.im[i],
            (i + 5 < FP51_LIMBS ? point->Z.re[i + 5] : 0), point->Z.re[i]);
#else
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        packed->zmm[i] = _SET(
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? point->X.im[i + FP51_PACKED_WORDS] : 0), point->X.im[i],
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? point->X.re[i + FP51_PACKED_WORDS] : 0), point->X.re[i],
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? point->Z.im[i + FP51_PACKED_WORDS] : 0), point->Z.im[i],
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? point->Z.re[i + FP51_PACKED_WORDS] : 0), point->Z.re[i]);
#endif
    }
}

static void a24_pack4(fp4_t *packed, const ec_point_51t *a24)
{
#if POKE_TEST_LEVEL == 1
    for (int i = 0; i < 5; i++) {
        packed->zmm[i] = _SET(
            (i + 5 < FP51_LIMBS ? a24->Z.im[i + 5] : 0), a24->Z.im[i],
            (i + 5 < FP51_LIMBS ? a24->Z.re[i + 5] : 0), a24->Z.re[i],
            (i + 5 < FP51_LIMBS ? a24->X.im[i + 5] : 0), a24->X.im[i],
            (i + 5 < FP51_LIMBS ? a24->X.re[i + 5] : 0), a24->X.re[i]);
#else
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        packed->zmm[i] = _SET(
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? a24->Z.im[i + FP51_PACKED_WORDS] : 0), a24->Z.im[i],
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? a24->Z.re[i + FP51_PACKED_WORDS] : 0), a24->Z.re[i],
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? a24->X.im[i + FP51_PACKED_WORDS] : 0), a24->X.im[i],
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? a24->X.re[i + FP51_PACKED_WORDS] : 0), a24->X.re[i]);
#endif
    }
}
#else
static void a24_pack4(fp4_t *packed, const ec_point_51t *a24)
{
    for (int i = 0; i < 5; i++) {
        packed->zmm[i] = _SET(
            (i + 5 < FP51_LIMBS ? a24->Z.im[i + 5] : 0), a24->Z.im[i],
            (i + 5 < FP51_LIMBS ? a24->Z.re[i + 5] : 0), a24->Z.re[i],
            (i + 5 < FP51_LIMBS ? a24->X.im[i + 5] : 0), a24->X.im[i],
            (i + 5 < FP51_LIMBS ? a24->X.re[i + 5] : 0), a24->X.re[i]);
    }
}
#endif

static void ec_unpack4(ec_point_51t *point, const fp4_t *packed)
{
    get_channel_4x2w(point->X.re, packed, 4);
    get_channel_4x2w(point->X.im, packed, 6);
    get_channel_4x2w(point->Z.re, packed, 0);
    get_channel_4x2w(point->Z.im, packed, 2);
}

static int point_equalv(const ec_point_51t *a, const ec_point_51t *b)
{
    ec_point_t a64, b64;

    ec51to64(&a64, a);
    ec51to64(&b64, b);
    return point_equal(&a64, &b64);
}

static void eval_unpack4(ec_point_51t points[4], const vfp2_t *packed)
{
    for (int i = 0; i < 4; i++) {
        int x_lane = 7 - (2 * i);
        int z_lane = x_lane - 1;
        get_channel_8x1w(points[i].X.re, &packed->re, x_lane);
        get_channel_8x1w(points[i].X.im, &packed->im, x_lane);
        get_channel_8x1w(points[i].Z.re, &packed->re, z_lane);
        get_channel_8x1w(points[i].Z.im, &packed->im, z_lane);
    }
}

#ifndef POKE_TEST_RADIX52
static void eval_pack(vfp2_t coeff8[2], vfp2_t *coeff4,
                                   fp8_t *coeff2, fp4_t *coeff1,
                                   const fp4_t *coeff1_0)
{
    fp_vec_t cf00, cf01, cf10, cf11;

    get_channel_4x2w(cf00, coeff1_0, 0);
    get_channel_4x2w(cf01, coeff1_0, 2);
    get_channel_4x2w(cf10, coeff1_0, 4);
    get_channel_4x2w(cf11, coeff1_0, 6);

    for (int i = 0; i < FP51_LIMBS; i++) {
        coeff8[0].re.limb[i] = VSET1(cf00[i]);
        coeff8[0].im.limb[i] = VSET1(cf01[i]);
        coeff8[1].re.limb[i] = VSET1(cf10[i]);
        coeff8[1].im.limb[i] = VSET1(cf11[i]);

        coeff4->re.limb[i] = _SET(cf00[i], cf10[i], cf00[i], cf10[i],
                                  cf00[i], cf10[i], cf00[i], cf10[i]);
        coeff4->im.limb[i] = _SET(cf01[i], cf11[i], cf01[i], cf11[i],
                                  cf01[i], cf11[i], cf01[i], cf11[i]);
        coeff2->limb[i] = _SET(cf01[i], cf00[i], cf11[i], cf10[i],
                               cf01[i], cf00[i], cf11[i], cf10[i]);
    }

#if POKE_TEST_LEVEL == 1
    for (int i = 0; i < 4; i++) {
        coeff1->zmm[i] = _SET(cf01[i + 5], cf01[i], cf00[i + 5], cf00[i],
                              cf11[i + 5], cf11[i], cf10[i + 5], cf10[i]);
    }
    coeff1->zmm[4] = _SET(0, cf01[4], 0, cf00[4], 0, cf11[4], 0, cf10[4]);
#else
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        const int hi = i + FP51_PACKED_WORDS;
        coeff1->zmm[i] = _SET((hi < FP51_LIMBS ? cf01[hi] : 0), cf01[i],
                              (hi < FP51_LIMBS ? cf00[hi] : 0), cf00[i],
                              (hi < FP51_LIMBS ? cf11[hi] : 0), cf11[i],
                              (hi < FP51_LIMBS ? cf10[hi] : 0), cf10[i]);
    }
#endif
}
#else
static void eval_pack(vfp2_t coeff8[2], vfp2_t *coeff4,
                                   fp8_t *coeff2, fp4_t *coeff1,
                                   const fp4_t *coeff1_0)
{
    fp_vec_t cf00, cf01, cf10, cf11;

    get_channel_4x2w(cf00, coeff1_0, 0);
    get_channel_4x2w(cf01, coeff1_0, 2);
    get_channel_4x2w(cf10, coeff1_0, 4);
    get_channel_4x2w(cf11, coeff1_0, 6);

    for (int i = 0; i < FP51_LIMBS; i++) {
        coeff8[0].re.limb[i] = VSET1(cf00[i]);
        coeff8[0].im.limb[i] = VSET1(cf01[i]);
        coeff8[1].re.limb[i] = VSET1(cf10[i]);
        coeff8[1].im.limb[i] = VSET1(cf11[i]);

        coeff4->re.limb[i] = _SET(cf00[i], cf10[i], cf00[i], cf10[i],
                                  cf00[i], cf10[i], cf00[i], cf10[i]);
        coeff4->im.limb[i] = _SET(cf01[i], cf11[i], cf01[i], cf11[i],
                                  cf01[i], cf11[i], cf01[i], cf11[i]);
        coeff2->limb[i] = _SET(cf01[i], cf00[i], cf11[i], cf10[i],
                               cf01[i], cf00[i], cf11[i], cf10[i]);
    }

    for (int i = 0; i < 4; i++) {
        coeff1->zmm[i] = _SET(cf01[i + 5], cf01[i], cf00[i + 5], cf00[i],
                              cf11[i + 5], cf11[i], cf10[i + 5], cf10[i]);
    }
    coeff1->zmm[4] = _SET(0, cf01[4], 0, cf00[4], 0, cf11[4], 0, cf10[4]);
}
#endif

static int test_isog_widths(void)
{
    printf("  Testing lower-width eval_3_isog kernels... ");

    ec_point_t A24_64;
    ec_point_51t a24_51, kernel_51;
    fp4_t c24_a24plus, kernel, coeff1_0, coeff1;
    vfp2_t coeff8[2], coeff4, eval4;
    fp8_t coeff2, eval2;
    vpoint_proj_t eval8;
    ec_point_51t points[4], oracle[4], got4[4], got2[2], got1;
    fp4_t eval1;

    AC_to_A24(&A24_64, &CURVE_E0);
    ec64to51(&a24_51, &A24_64);
    ec64to51(&kernel_51, &BASIS_THREE.P);
    a24_pack4(&c24_a24plus, &a24_51);
    ec_pack4(&kernel, &kernel_51);
    get_3_isog_1x2x2x2w(&kernel, &c24_a24plus, &coeff1_0);

    ec64to51(&points[0], &BASIS_EVEN.P);
    ec64to51(&points[1], &BASIS_EVEN.Q);
    ec64to51(&points[2], &BASIS_C.P);
    ec64to51(&points[3], &BASIS_C.Q);
    eval_pack(coeff8, &coeff4, &coeff2, &coeff1, &coeff1_0);

    {
        /* Preserve the kernel lane order at this boundary. */
        for (int i = 0; i < FP51_LIMBS; i++) {
            eval8.X.re.limb[i] = _SET(points[0].X.re[i], points[1].X.re[i],
                                         points[2].X.re[i], points[3].X.re[i],
                                         0, 0, 0, 0);
            eval8.X.im.limb[i] = _SET(points[0].X.im[i], points[1].X.im[i],
                                         points[2].X.im[i], points[3].X.im[i],
                                         0, 0, 0, 0);
            eval8.Z.re.limb[i] = _SET(points[0].Z.re[i], points[1].Z.re[i],
                                         points[2].Z.re[i], points[3].Z.re[i],
                                         0, 0, 0, 0);
            eval8.Z.im.limb[i] = _SET(points[0].Z.im[i], points[1].Z.im[i],
                                         points[2].Z.im[i], points[3].Z.im[i],
                                         0, 0, 0, 0);
        }
    }
    eval_3_isog_8x1x1x1w(&eval8, coeff8);
    {
        /* Preserve the kernel lane order at this boundary. */
        for (int i = 0; i < 4; i++) {
            int lane = 7 - i;
            get_channel_8x1w(oracle[i].X.re, &eval8.X.re, lane);
            get_channel_8x1w(oracle[i].X.im, &eval8.X.im, lane);
            get_channel_8x1w(oracle[i].Z.re, &eval8.Z.re, lane);
            get_channel_8x1w(oracle[i].Z.im, &eval8.Z.im, lane);
        }
    }

    point_pack4(&eval4, points);
    eval_3_isog_4x2x1x1w(&eval4, &coeff4);
    eval_unpack4(got4, &eval4);

    {
        /* Preserve the kernel lane order at this boundary. */
        for (int i = 0; i < FP51_LIMBS; i++) {
            eval2.limb[i] = _SET(points[0].X.im[i], points[0].X.re[i],
                                   points[0].Z.im[i], points[0].Z.re[i],
                                   points[1].X.im[i], points[1].X.re[i],
                                   points[1].Z.im[i], points[1].Z.re[i]);
        }
    }
    eval_3_isog_2x2x2x1w(&eval2, &coeff2);
    {
        /* Preserve the kernel lane order at this boundary. */
        get_channel_8x1w(got2[0].X.re, (&eval2), 6);
        get_channel_8x1w(got2[0].X.im, (&eval2), 7);
        get_channel_8x1w(got2[0].Z.re, (&eval2), 4);
        get_channel_8x1w(got2[0].Z.im, (&eval2), 5);
        get_channel_8x1w(got2[1].X.re, (&eval2), 2);
        get_channel_8x1w(got2[1].X.im, (&eval2), 3);
        get_channel_8x1w(got2[1].Z.re, (&eval2), 0);
        get_channel_8x1w(got2[1].Z.im, (&eval2), 1);
    }

    ec_pack4(&eval1, &points[0]);
    eval_3_isog_1x2x2x2w(&eval1, &coeff1);
    ec_unpack4(&got1, &eval1);

    for (int i = 0; i < 4; i++) {
        if (!point_equalv(&got4[i], &oracle[i])) {
            printf("FAIL (4-way point %d mismatch)\n", i);
            return 0;
        }
    }
    for (int i = 0; i < 2; i++) {
        if (!point_equalv(&got2[i], &oracle[i])) {
            ec_point_t oracle64, got64;
            ec51to64(&oracle64, &oracle[i]);
            ec51to64(&got64, &got2[i]);
            printf("FAIL (2-way point %d mismatch)\n", i);
            point_dump("  oracle", &oracle64);
            point_dump("  got2", &got64);
            return 0;
        }
    }
    if (!point_equalv(&got1, &oracle[0])) {
        printf("FAIL (1-way point mismatch)\n");
        return 0;
    }

#ifndef POKE_TEST_RADIX52
#if POKE_TEST_LEVEL == 5
    /* Use raw Montgomery representatives near 2p and coefficients near 4p.
     * Compare each in-place layout with the scalar formula and check raw bounds. */
    for (int round = 0; round < 4; round++) {
        ec_point_t coeff64, expected[4];
        uint64_t *cf[4] = { kernel_51.X.re, kernel_51.X.im,
                             kernel_51.Z.re, kernel_51.Z.im };
        for (int part = 0; part < 4; part++) {
            memcpy(cf[part], P51_X4, sizeof(fp_vec_t));
            cf[part][0] -= 1 + round + part;
        }
        for (int lane = 0; lane < 4; lane++) {
            uint64_t *parts[4] = { points[lane].X.re, points[lane].X.im,
                                  points[lane].Z.re, points[lane].Z.im };
            for (int part = 0; part < 4; part++) {
                memcpy(parts[part], P51_X2, sizeof(fp_vec_t));
                parts[part][0] -= 1 + round + lane + part;
                if (round == part) memset(parts[part], 0, sizeof(fp_vec_t));
            }
        }
        ec_pack4(&coeff1_0, &kernel_51);
        eval_pack(coeff8, &coeff4, &coeff2, &coeff1, &coeff1_0);
        ec51to64(&coeff64, &kernel_51); // (X,Z) holds (coeff1,coeff0).
        for (int lane = 0; lane < 4; lane++) {
            ec_point_t point;
            fp2_t u, v, sum, diff;
            ec51to64(&point, &points[lane]);
            fp2_add(&u, &point.x, &point.z);
            fp2_sub(&v, &point.x, &point.z);
            fp2_mul(&u, &u, &coeff64.z);
            fp2_mul(&v, &v, &coeff64.x);
            fp2_add(&sum, &u, &v);
            fp2_sub(&diff, &v, &u);
            fp2_sqr(&sum, &sum);
            fp2_sqr(&diff, &diff);
            fp2_mul(&expected[lane].x, &point.x, &sum);
            fp2_mul(&expected[lane].z, &point.z, &diff);
        }
        {
            /* Preserve the kernel lane order at this boundary. */
            for (int i = 0; i < FP51_LIMBS; i++) {
                eval8.X.re.limb[i] = _SET(points[0].X.re[i], points[1].X.re[i],
                                             points[2].X.re[i], points[3].X.re[i],
                                             0, 0, 0, 0);
                eval8.X.im.limb[i] = _SET(points[0].X.im[i], points[1].X.im[i],
                                             points[2].X.im[i], points[3].X.im[i],
                                             0, 0, 0, 0);
                eval8.Z.re.limb[i] = _SET(points[0].Z.re[i], points[1].Z.re[i],
                                             points[2].Z.re[i], points[3].Z.re[i],
                                             0, 0, 0, 0);
                eval8.Z.im.limb[i] = _SET(points[0].Z.im[i], points[1].Z.im[i],
                                             points[2].Z.im[i], points[3].Z.im[i],
                                             0, 0, 0, 0);
            }
        }
        eval_3_isog_8x1x1x1w(&eval8, coeff8);
        {
            /* Preserve the kernel lane order at this boundary. */
            for (int i = 0; i < 4; i++) {
                int lane = 7 - i;
                get_channel_8x1w(oracle[i].X.re, &eval8.X.re, lane);
                get_channel_8x1w(oracle[i].X.im, &eval8.X.im, lane);
                get_channel_8x1w(oracle[i].Z.re, &eval8.Z.re, lane);
                get_channel_8x1w(oracle[i].Z.im, &eval8.Z.im, lane);
            }
        }
        point_pack4(&eval4, points);
        eval_3_isog_4x2x1x1w(&eval4, &coeff4);
        eval_unpack4(got4, &eval4);
        {
            /* Preserve the kernel lane order at this boundary. */
            for (int i = 0; i < FP51_LIMBS; i++) {
                eval2.limb[i] = _SET(points[0].X.im[i], points[0].X.re[i],
                                       points[0].Z.im[i], points[0].Z.re[i],
                                       points[1].X.im[i], points[1].X.re[i],
                                       points[1].Z.im[i], points[1].Z.re[i]);
            }
        }
        eval_3_isog_2x2x2x1w(&eval2, &coeff2);
        {
            /* Preserve the kernel lane order at this boundary. */
            get_channel_8x1w(got2[0].X.re, (&eval2), 6);
            get_channel_8x1w(got2[0].X.im, (&eval2), 7);
            get_channel_8x1w(got2[0].Z.re, (&eval2), 4);
            get_channel_8x1w(got2[0].Z.im, (&eval2), 5);
            get_channel_8x1w(got2[1].X.re, (&eval2), 2);
            get_channel_8x1w(got2[1].X.im, (&eval2), 3);
            get_channel_8x1w(got2[1].Z.re, (&eval2), 0);
            get_channel_8x1w(got2[1].Z.im, (&eval2), 1);
        }
        ec_pack4(&eval1, &points[0]);
        eval_3_isog_1x2x2x2w(&eval1, &coeff1);
        ec_unpack4(&got1, &eval1);
        for (int layout = 0; layout < 4; layout++) {
            const ec_point_51t *got = layout == 0 ? oracle : layout == 1 ? got4 : layout == 2 ? got2 : &got1;
            const int count = layout < 2 ? 4 : layout == 2 ? 2 : 1;
            for (int lane = 0; lane < count; lane++) {
                ec_point_t actual;
                const uint64_t *parts[4] = { got[lane].X.re, got[lane].X.im,
                                            got[lane].Z.re, got[lane].Z.im };
                for (int part = 0; part < 4; part++) {
                    int limb = FP51_LIMBS - 1;
                    while (limb > 0 && parts[part][limb] == P51_X2[limb]) limb--;
                    if (parts[part][limb] >= P51_X2[limb]) return 0;
                    for (limb = 0; limb < FP51_LIMBS; limb++) {
                        if (parts[part][limb] > FP51_MASK) return 0;
                    }
                }
                ec51to64(&actual, &got[lane]);
                if (!fp2_is_equal(&actual.x, &expected[lane].x) ||
                    !fp2_is_equal(&actual.z, &expected[lane].z)) {
                    printf("FAIL (eval boundary round %d layout %d lane %d)\n", round, layout, lane);
                    return 0;
                }
            }
        }
        uint64_t padding[8];
        memcpy(padding, &eval1.zmm[FP51_PACKED_WORDS - 1], sizeof(padding));
        if (padding[1] || padding[3] || padding[5] || padding[7]) return 0;
    }

#endif
#endif
    printf("PASS\n");
    return 1;
}

static int test_isog(int round)
{
    printf("  Testing vec_3isog vs ec_eval_three... ");

    uint64_t seed = UINT64_C(0x3451a22f5f0d19c3) ^ (uint64_t)(round + 1);
    digit_t beta_scalar[NWORDS_ORDER] = {0}, one_scalar[NWORDS_ORDER] = {1};
    scalar_seed(beta_scalar, NWORDS_ORDER, seed);

    ec_isog_odd_t isog;
    isog.curve = CURVE_E0;
    isog.degree[0] = POWER_OF_3;
    for (int i = 1; i < P_LEN + M_LEN; i++) {
        isog.degree[i] = 0;
    }
    ec_set_zero(&isog.ker_minus);

    xDBLMUL(&isog.ker_plus, &BASIS_THREE.P, one_scalar,
            &BASIS_THREE.Q, beta_scalar, &BASIS_THREE.PmQ, &isog.curve);

    ec_point_t pts_template[6], scalar_pts[6], vector_pts_src[6];
    pts_template[0] = BASIS_EVEN.P;
    pts_template[1] = BASIS_EVEN.Q;
    pts_template[2] = BASIS_EVEN.PmQ;
    pts_template[3] = BASIS_C.P;
    pts_template[4] = BASIS_C.Q;
    pts_template[5] = BASIS_C.PmQ;
    for (int i = 0; i < 6; i++) {
        scalar_pts[i] = pts_template[i];
        vector_pts_src[i] = pts_template[i];
    }

    ec_curve_t EB_scalar;
    ec_eval_three(&EB_scalar, &isog, scalar_pts, 6);

    ec_point_51t K_vec;
    ec64to51(&K_vec, &isog.ker_plus);

    ec_point_t A24_64;
    AC_to_A24(&A24_64, &isog.curve);
    ec_point_51t A24_vec;
    ec64to51(&A24_vec, &A24_64);

    ec_point_51t vec_pts[6];
    for (int i = 0; i < 6; i++) {
        ec64to51(&vec_pts[i], &vector_pts_src[i]);
    }

    ec_point_51t K_strategy = K_vec, A24_strategy = A24_vec, strategy_pts[6];
    for (int i = 0; i < 6; i++) {
        strategy_pts[i] = vec_pts[i];
    }

    vec_3isog_strategy(&K_strategy, &A24_strategy, strategy_pts, 6, POWER_OF_3);
    vec_3isog(&K_vec, &A24_vec, vec_pts, POWER_OF_3);

    ec_point_t vec_result[6], strategy_result[6];
    for (int i = 0; i < 6; i++) {
        ec51to64(&vec_result[i], &vec_pts[i]);
        ec51to64(&strategy_result[i], &strategy_pts[i]);
    }

    int pass = 1;
    for (int i = 0; i < 6; i++) {
        if (pass && !point_equal(&scalar_pts[i], &vec_result[i])) {
            printf("FAIL (point %d mismatch)\n", i);
            point_dump("  scalar", &scalar_pts[i]);
            point_dump("  vector", &vec_result[i]);
            pass = 0;
            break;
        }
    }

    for (int i = 0; pass && i < 6; i++) {
        if (!point_equal(&scalar_pts[i], &strategy_result[i])) {
            printf("FAIL (strategy point %d mismatch)\n", i);
            point_dump("  scalar", &scalar_pts[i]);
            point_dump("  strategy", &strategy_result[i]);
            pass = 0;
            break;
        }
    }

    if (pass) {
        ec_point_t vec_a24, strategy_a24;
        ec51to64(&vec_a24, &A24_vec);
        ec51to64(&strategy_a24, &A24_strategy);
        if (!point_equal(&vec_a24, &strategy_a24)) {
            printf("FAIL (strategy A24 mismatch)\n");
            point_dump("  vector A24", &vec_a24);
            point_dump("  strategy A24", &strategy_a24);
            pass = 0;
        }
    }

    if (pass) {
        ec_point_t scalar_three_pts[3], strategy_three_result[3];
        ec_curve_t EB_three_scalar;
        ec_point_51t K_three_strategy, A24_three_strategy, strategy_three_pts[3];

        ec64to51(&K_three_strategy, &isog.ker_plus);
        ec64to51(&A24_three_strategy, &A24_64);
        for (int i = 0; i < 3; i++) {
            scalar_three_pts[i] = pts_template[i];
            ec64to51(&strategy_three_pts[i], &pts_template[i]);
        }

        ec_eval_three(&EB_three_scalar, &isog, scalar_three_pts, 3);
        vec_3isog_strategy(&K_three_strategy, &A24_three_strategy,
                           strategy_three_pts, 3, POWER_OF_3);

        for (int i = 0; i < 3; i++) {
            ec51to64(&strategy_three_result[i], &strategy_three_pts[i]);
            if (!point_equal(&scalar_three_pts[i], &strategy_three_result[i])) {
                printf("FAIL (strategy 3-point point %d mismatch)\n", i);
                point_dump("  scalar", &scalar_three_pts[i]);
                point_dump("  strategy", &strategy_three_result[i]);
                pass = 0;
                break;
            }
        }
    }

    if (pass) {
        printf("PASS\n");
    }
    return pass;
}
static int test_xmul2(int round)
{
    printf("  Testing xMUL_2x4x1x1w vs xMULv2...\n");

    uint64_t seed_w0 = UINT64_C(0xb893164a2d7c51e9) ^ (uint64_t)(round + 1);
    uint64_t seed_w1 = UINT64_C(0x4dc21f9708ab36f5) ^ (uint64_t)(round + 1);
    digit_t scalar0[NWORDS_ORDER] = {0}, scalar1[NWORDS_ORDER] = {0};
    unsigned bits0 = (unsigned)((round * 37) % (OMEGA_BITS + 1));
    unsigned bits1 = (unsigned)((round * 53 + 17) % (OMEGA_BITS + 1));

    ec_scalar_exact(scalar0, bits0, seed_w0);
    ec_scalar_exact(scalar1, bits1, seed_w1);

    ec_curve_t curve0 = CURVE_E0, curve1 = CURVE_E0;
    ec_point_t A24_0, A24_1;
    ec_curve_normalize_A24(&curve0);
    ec_curve_normalize_A24(&curve1);
    AC_to_A24(&A24_0, &curve0);
    AC_to_A24(&A24_1, &curve1);

    ec_point_t scalar_in0, scalar_in1;
    scalar_in0 = BASIS_EVEN.P;
    scalar_in1 = BASIS_EVEN.Q;

    ec_point_t scalar_R0, scalar_R1;
    xMULv2(&scalar_R0, &scalar_in0, scalar0, OMEGA_BITS, &A24_0);
    xMULv2(&scalar_R1, &scalar_in1, scalar1, OMEGA_BITS, &A24_1);

    ec_point_51t vec_P0, vec_P1;
    ec_point_51t vec_R0, vec_R1;
    fp2_vec_t A0_51, A1_51;

    ec64to51(&vec_P0, &scalar_in0);
    ec64to51(&vec_P1, &scalar_in1);
    fp2_from64(&A0_51, &curve0.A);
    fp2_from64(&A1_51, &curve1.A);

    xMUL_2x4x1x1w(&vec_R0, &vec_R1,
                  &vec_P0, &vec_P1,
                  scalar0, scalar1, OMEGA_BITS,
                  &A0_51, &A1_51);

    ec_point_t vec_result0, vec_result1;
    ec51to64(&vec_result0, &vec_R0);
    ec51to64(&vec_result1, &vec_R1);

    int pass0 = point_equal(&scalar_R0, &vec_result0);
    int pass1 = point_equal(&scalar_R1, &vec_result1);

    printf("    Lane0 ([k0]P0): %s\n", pass0 ? "PASS" : "FAIL");
    printf("    Lane1 ([k1]P1): %s\n", pass1 ? "PASS" : "FAIL");

    if (!pass0) {
        point_dump("    scalar lane0", &scalar_R0);
        point_dump("    vector lane0", &vec_result0);
    }
    if (!pass1) {
        point_dump("    scalar lane1", &scalar_R1);
        point_dump("    vector lane1", &vec_result1);
    }

    int pass = pass0 && pass1;
    printf("  xMUL_2x4x1x1w overall: %s\n", pass ? "PASS" : "FAIL");
    return pass;
}

static int
test_xmulv3(int round)
{
#if defined(POKE_TEST_RADIX52) || POKE_TEST_LEVEL == 1
    const unsigned bits = 64 * NWORDS_ORDER, words = NWORDS_ORDER;
#else
    const unsigned bits = OMEGA_BITS, words = (OMEGA_BITS + 63) / 64;
#endif
    digit_t scalar[2][NWORDS_ORDER] = {{0}};
    ec_curve_t curve = CURVE_E0;
    ec_point_t p[4] = {BASIS_EVEN.P, BASIS_EVEN.Q, BASIS_EVEN.P, BASIS_EVEN.Q};
    ec_point_t a24, want[4], next[4], got;
    ec_point_51t input[4], output[4], successor[4];
    fp2_vec_t a, c;
    int ok = 1;

    ec_scalar_exact(scalar[0], OMEGA_BITS, UINT64_C(0x7e11c0d97a42f531) ^ (round + 1));
    ec_scalar_exact(scalar[1], OMEGA_BITS, UINT64_C(0x5a88f91de063b72d) ^ (round + 1));
    AC_to_A24(&a24, &curve);
    fp2_from64(&a, &a24.x); fp2_from64(&c, &a24.z);
    for (int lane = 0; lane < 4; lane++) {
        ec64to51(&input[lane], &p[lane]);
        xMULv3(&want[lane], &next[lane], &p[lane], scalar[lane % 2], words, &curve);
    }
    xMULv3_4x1x2x1w(&output[0], &output[1], &output[2], &output[3],
                    &successor[0], &successor[1], &successor[2], &successor[3],
                    &input[0], &input[1], &input[2], &input[3],
                    scalar[0], scalar[1], bits, &a, &a, &c, &c);
    for (int lane = 0; lane < 4; lane++) {
        ec51to64(&got, &output[lane]); ok &= point_equal(&got, &want[lane]);
        ec51to64(&got, &successor[lane]); ok &= point_equal(&got, &next[lane]);
    }
#if POKE_TEST_LEVEL == 5
    if (round == 0) {
        const unsigned lengths[] = {0, 1, 63, 64, 65, OMEGA_BITS,
                                     64 * NWORDS_ORDER, 64 * NWORDS_ORDER + 1};
        for (unsigned t = 0; t < sizeof(lengths) / sizeof(*lengths); t++) {
            unsigned width = lengths[t];
            digit_t masked[NWORDS_ORDER] = {0}, dirty[NWORDS_ORDER] = {0};
            if (width >= 64 * NWORDS_ORDER) memset(masked, 0xff, sizeof(masked));
            else if (width) masked[0] = 1;
            memcpy(dirty, masked, sizeof(dirty));
            if (width < 64 * NWORDS_ORDER) dirty[width / 64] |= (digit_t)1 << (width % 64);
            xMULv3_4x1x2x1w(&output[0], &output[1], &output[2], &output[3],
                            &successor[0], &successor[1], &successor[2], &successor[3],
                            &input[0], &input[1], &input[2], &input[3],
                            dirty, dirty, width, &a, &a, &c, &c);
            for (int lane = 0; lane < 4; lane++) {
                xMULv3(&want[lane], &next[lane], &p[lane], masked, NWORDS_ORDER, &curve);
                ec51to64(&got, &output[lane]); ok &= point_equal(&got, &want[lane]);
                ec51to64(&got, &successor[lane]); ok &= point_equal(&got, &next[lane]);
            }
            memcpy(output, input, sizeof(output));
            xMUL_4x1x2x1w(&output[0], &output[1], &output[2], &output[3],
                (const digit_t *const[]){dirty, dirty, dirty, dirty}, width,
                (const fp2_vec_t *const[]){&a, &a, &a, &a},
                (const fp2_vec_t *const[]){&c, &c, &c, &c});
            for (int lane = 0; lane < 4; lane++) {
                ec51to64(&got, &output[lane]); ok &= point_equal(&got, &want[lane]);
            }
        }
    }
#endif
    printf("xMULv3 primary/successor and scalar widths: %s\n", ok ? "PASS" : "FAIL");
    return ok;
}

static int test_lift(int round)
{
    printf("  Testing lift_point_from_y_and_next_4x2x1w vs scalar recovery...\n");

    ec_curve_t curve = CURVE_E0;
    ec_point_t base_x[4];
    jac_point_t base[4];
    ec_point_t xS[4], xSp[4];
    jac_point_t scalar_S[4], got_S[4];
    digit_t scalar1[NWORDS_ORDER] = {0}, scalar2[NWORDS_ORDER] = {0};

    scalar1[0] = (digit_t)(7 + round);
    scalar2[0] = (digit_t)(13 + 2 * round);

    base_x[0] = BASIS_EVEN.P;
    base_x[1] = BASIS_EVEN.Q;
    base_x[2] = BASIS_EVEN.P;
    base_x[3] = BASIS_EVEN.Q;

    for (int lane = 0; lane < 4; lane++) {
        const digit_t *lane_scalar = (lane == 0 || lane == 2) ? scalar1 : scalar2;
        lift_point(&base[lane], &base_x[lane], &curve);
        xMULv3(&xS[lane], &xSp[lane], &base_x[lane], lane_scalar, NWORDS_ORDER, &curve);
        lift_point_from_y_and_next(&scalar_S[lane],
                                   &base[lane].x,
                                   &base[lane].y,
                                   &xS[lane],
                                   &xSp[lane],
                                   &curve);
    }

    fp2_vec_t xP51[4], yP51[4], xS51[4], zS51[4], xSp51[4], zSp51[4], A51[4];
    for (int lane = 0; lane < 4; lane++) {
        fp2_from64(&xP51[lane], &base[lane].x);
        fp2_from64(&yP51[lane], &base[lane].y);
        fp2_from64(&xS51[lane], &xS[lane].x);
        fp2_from64(&zS51[lane], &xS[lane].z);
        fp2_from64(&xSp51[lane], &xSp[lane].x);
        fp2_from64(&zSp51[lane], &xSp[lane].z);
        fp2_from64(&A51[lane], &curve.A);
    }

    fp8_t xP4, yP4, xS4, zS4, xSp4, zSp4, A4;
    fp8_t SX4, SY4, SZ4;
    fp2_vec_t SX51[4], SY51[4], SZ51[4];
    fp2_pack4(&xP4, &xP51[0], &xP51[1], &xP51[2], &xP51[3]);
    fp2_pack4(&yP4, &yP51[0], &yP51[1], &yP51[2], &yP51[3]);
    fp2_pack4(&xS4, &xS51[0], &xS51[1], &xS51[2], &xS51[3]);
    fp2_pack4(&zS4, &zS51[0], &zS51[1], &zS51[2], &zS51[3]);
    fp2_pack4(&xSp4, &xSp51[0], &xSp51[1], &xSp51[2], &xSp51[3]);
    fp2_pack4(&zSp4, &zSp51[0], &zSp51[1], &zSp51[2], &zSp51[3]);
    fp2_pack4(&A4, &A51[0], &A51[1], &A51[2], &A51[3]);

    lift_point_from_y_and_next_4x2x1w(&SX4, &SY4, &SZ4,
                                      &xP4, &yP4,
                                      &xS4, &zS4,
                                      &xSp4, &zSp4,
                                      &A4);

    fp2_unpack4(&SX51[0], &SX51[1], &SX51[2], &SX51[3], &SX4);
    fp2_unpack4(&SY51[0], &SY51[1], &SY51[2], &SY51[3], &SY4);
    fp2_unpack4(&SZ51[0], &SZ51[1], &SZ51[2], &SZ51[3], &SZ4);

    int pass = 1;
    for (int lane = 0; lane < 4; lane++) {
#ifdef POKE_TEST_RADIX52
        ec_to64(&got_S[lane].x, &SX51[lane]);
        ec_to64(&got_S[lane].y, &SY51[lane]);
        ec_to64(&got_S[lane].z, &SZ51[lane]);
#else
        fp2_51to64(&got_S[lane].x, &SX51[lane]);
        fp2_51to64(&got_S[lane].y, &SY51[lane]);
        fp2_51to64(&got_S[lane].z, &SZ51[lane]);
#endif
        if (!is_jac_equal(&got_S[lane], &scalar_S[lane])) {
            printf("    Lane%d recovery: FAIL\n", lane);
            pass = 0;
        } else {
            printf("    Lane%d recovery: PASS\n", lane);
        }
    }

    printf("  lift_point_from_y_and_next_4x2x1w overall: %s\n", pass ? "PASS" : "FAIL");
    return pass;
}

static void ec_affine_x(fp2_t *x, const ec_point_t *P)
{
    fp2_t iz;

    fp2_copy(&iz, &P->z);
    fp2_inv(&iz);
    fp2_mul(x, &P->x, &iz);
}

static void ec_rhs_recover(fp2_t *y, const fp2_t *x, const fp2_t *A)
{
    fp2_t x2, x3;

    fp2_sqr(&x2, x);
    fp2_mul(y, &x2, A);
    fp2_add(y, y, x);
    fp2_mul(&x3, &x2, x);
    fp2_add(y, y, &x3);
    fp2_sqrt(y);
}

static void ec_recover_scalar(fp2_t *yQ,
                                            const fp2_t *xP,
                                            const fp2_t *inv_2yP,
                                            const fp2_t *xQ,
                                            const fp2_t *xPmQ,
                                            const fp2_t *A)
{
    fp2_t v1, v2, v3, v4;

    fp2_add(&v2, xQ, xP);
    fp2_sub(&v3, xQ, xP);
    fp2_sqr(&v3, &v3);
    fp2_mul(&v3, &v3, xPmQ);

    fp2_add(&v1, A, A);
    fp2_add(&v2, &v2, &v1);
    fp2_mul(&v4, xP, xQ);
    fp2_set_one(yQ);
    fp2_add(&v4, &v4, yQ);
    fp2_mul(&v2, &v2, &v4);
    fp2_sub(&v2, &v2, &v1);
    fp2_sub(yQ, &v3, &v2);
    fp2_mul(yQ, yQ, inv_2yP);
}

static void ec_basis_recover(fp2_t *xP,
                                        fp2_t *inv_2yP,
                                        fp2_t *xQ,
                                        fp2_t *xPmQ,
                                        fp2_t *A,
                                        fp2_t *expected_yQ,
                                        const ec_basis_t *basis,
                                        const ec_curve_t *curve)
{
    fp2_t inv_2yP_work, yP;

    ec_affine_x(xP, &basis->P);
    ec_affine_x(xQ, &basis->Q);
    ec_affine_x(xPmQ, &basis->PmQ);

    fp2_copy(&inv_2yP_work, &curve->C);
    fp2_inv(&inv_2yP_work);
    fp2_mul(A, &curve->A, &inv_2yP_work);

    ec_rhs_recover(&yP, xP, A);
    fp2_add(inv_2yP, &yP, &yP);
    fp2_inv(inv_2yP);

    ec_recover_scalar(expected_yQ, xP, inv_2yP, xQ, xPmQ, A);
}

static int test_recover(int round)
{
    printf("  Testing recover_y_from_p_and_pmQ_2x4x1w vs scalar affine recovery...\n");

    ec_curve_t curve[2];
    ec_basis_t basis[2];
    fp2_t xP[2], inv_2yP[2], xQ[2], xPmQ[2], A[2], expected_yQ[2];
    fp2_vec_t xP51[2], inv_2yP51[2], xQ51[2], xPmQ51[2], A51[2];
    fp2_vec_t got51[2];
    fp8_t vxP, vinv_2yP, vxQ, vxPmQ, vA, vyQ;

    (void)round;
    curve[0] = CURVE_E0;
    basis[0] = BASIS_EVEN;

    ec_curve_init(&curve[1]);
    fp2_set_small(&curve[1].A, 6);
    fp2_set_one(&curve[1].C);
    ec_curve_normalize_A24(&curve[1]);
    ec_curve_to_basis_2(&basis[1], &curve[1], TORSION_PLUS_EVEN_POWER);

    for (int lane = 0; lane < 2; lane++) {
        ec_basis_recover(&xP[lane],
                                    &inv_2yP[lane],
                                    &xQ[lane],
                                    &xPmQ[lane],
                                    &A[lane],
                                    &expected_yQ[lane],
                                    &basis[lane],
                                    &curve[lane]);
        fp2_from64(&xP51[lane], &xP[lane]);
        fp2_from64(&inv_2yP51[lane], &inv_2yP[lane]);
        fp2_from64(&xQ51[lane], &xQ[lane]);
        fp2_from64(&xPmQ51[lane], &xPmQ[lane]);
        fp2_from64(&A51[lane], &A[lane]);
    }

    fp2_pack2(&vxP, &xP51[0], &xP51[1]);
    fp2_pack2(&vinv_2yP, &inv_2yP51[0], &inv_2yP51[1]);
    fp2_pack2(&vxQ, &xQ51[0], &xQ51[1]);
    fp2_pack2(&vxPmQ, &xPmQ51[0], &xPmQ51[1]);
    fp2_pack2(&vA, &A51[0], &A51[1]);

    int pass = 1;
    for (int lifted = 0; lifted < 2; lifted++) {
        for (int alias = 0; alias < 6; alias++) {
            fp8_t input[5] = { vxP, vinv_2yP, vxQ, vxPmQ, vA }, prime;
            fp8_t *out = alias ? &input[alias - 1] : &vyQ;

            for (int i = 0; i < FP51_LIMBS; i++) {
                prime.limb[i] = VSET(0, P51[i], 0, P51[i], 0, P51[i], 0, P51[i]);
            }
            for (int j = 0; j < 5; j++) {
#ifdef POKE_TEST_RADIX52
                fp_condsubp_8x1w(&input[j], &input[j]);
#else
                fp_condsub_8x1w(&input[j], &input[j], P51);
#endif
                if (lifted) mp_add8x1w(&input[j], &input[j], &prime);
            }
            recover_y_from_p_and_pmQ_2x4x1w(out, &input[0], &input[1], &input[2], &input[3], &input[4]);
            {
                /* Preserve the kernel lane order at this boundary. */
                get_channel_8x1w(got51[0].re, (out), 0);
                get_channel_8x1w(got51[0].im, (out), 2);
                get_channel_8x1w(got51[1].re, (out), 4);
                get_channel_8x1w(got51[1].im, (out), 6);
            }
            for (int lane = 0; lane < 2; lane++) {
                fp2_t got64;

#ifdef POKE_TEST_RADIX52
                ec_to64(&got64, &got51[lane]);
#else
                fp2_51to64(&got64, &got51[lane]);
#endif
                if (!fp2_is_equal(&got64, &expected_yQ[lane])) {
                    printf("    Recovery mismatch: lift=%d alias=%d lane=%d\n", lifted, alias, lane);
                    pass = 0;
                }
            }
            uint64_t limb[FP51_LIMBS][8];
            for (int i = 0; i < FP51_LIMBS; i++) memcpy(limb[i], &out->limb[i], sizeof(limb[i]));
            for (int lane = 0; lane < 8; lane++) {
                for (int i = 0; i < FP51_LIMBS; i++) {
                    if (limb[i][lane] > FP51_MASK || ((lane & 1) && limb[i][lane])) pass = 0;
                }
                if (!(lane & 1)) {
                    int i = FP51_LIMBS - 1;
                    while (i > 0 && limb[i][lane] == P51_X2[i]) i--;
                    if (limb[i][lane] >= P51_X2[i]) pass = 0;
                }
            }
        }
    }

    printf("  recover_y_from_p_and_pmQ_2x4x1w overall: %s\n", pass ? "PASS" : "FAIL");
    return pass;
}

// Test 3: vxadd_2x4x1x1w vs xADD

// Test 4: ladder3pt_2x4x1x1w vs ec_ladder3pt

// Test 5: vec_biscalar_8x1w vs xDBLMUL

#ifndef POKE_TEST_RADIX52
static int
test_biscalar_curves(void)
{
    ec_curve_t curves[2] = { CURVE_E0, CURVE_E0 };
    ec_basis_t basis[2];
    ec_point_t a24[2], expected, actual;
    fp2_vec_t a[2], c[2];
    ec_point_51t P[8], Q[8], PQ[8], PpQ[8], out[8];
    ec_point_t sum;
    digit_t k[8][NWORDS_ORDER] = {{0}}, l[8][NWORDS_ORDER] = {{0}};
    fp2_t scale;

    basis[0] = BASIS_EVEN;
    {
        ec_point_51t kernel, curve51, points[3];
        AC_to_A24(&a24[0], &curves[0]);
        ec64to51(&kernel, &BASIS_THREE.P);
        ec64to51(&curve51, &a24[0]);
        ec64to51(&points[0], &basis[0].P);
        ec64to51(&points[1], &basis[0].Q);
        ec64to51(&points[2], &basis[0].PmQ);
        vec_3isog_strategy(&kernel, &curve51, points, 3, POWER_OF_3);
        ec51to64(&a24[1], &curve51);
        A24_to_AC(&curves[1], &a24[1]);
        curves[1].is_A24_computed_and_normalized = false;
        ec_curve_normalize_A24(&curves[1]);
        ec51to64(&basis[1].P, &points[0]);
        ec51to64(&basis[1].Q, &points[1]);
        ec51to64(&basis[1].PmQ, &points[2]);
        if (fp2_is_zero(&curves[1].A)) return 0;
    }
    for (int j = 0; j < 2; j++) {
        AC_to_A24(&a24[j], &curves[j]);
        fp2_set_small(&scale, 3 + j);
        fp2_mul(&a24[j].x, &a24[j].x, &scale);
        fp2_mul(&a24[j].z, &a24[j].z, &scale);
        fp2_64to51(&a[j], &a24[j].x);
        fp2_64to51(&c[j], &a24[j].z);
    }
    /* Cover masks ff, f0, 0f, 00 with scaled projective curve constants. */
    for (int pattern = 0; pattern < 4; pattern++) {
        for (int lane = 0; lane < 8; lane++) {
            int j = (pattern >> (lane / 4)) & 1;
            ec64to51(&P[lane], &basis[j].P);
            ec64to51(&Q[lane], &basis[j].Q);
            ec64to51(&PQ[lane], &basis[j].PmQ);
            xADD(&sum, &basis[j].P, &basis[j].Q, &basis[j].PmQ);
            ec64to51(&PpQ[lane], &sum);
            k[lane][0] = lane + 2;
            l[lane][0] = 2 * lane + 1;
        }
        for (int mode = 0; mode < 3; mode++) {
        ec_point_51t *result = mode == 2 ? PpQ : out;
        if (mode == 0) vec_biscalar_8x1w(result, P, Q, PQ, (const uint64_t *)k, (const uint64_t *)l,
                           &a[pattern & 1], &c[pattern & 1], 8,
                           &a[pattern >> 1], &c[pattern >> 1]);
        else vec_biscalar_8x1w_precomputed(result, P, Q, PQ, PpQ,
                           (const uint64_t *)k, (const uint64_t *)l,
                           &a[pattern & 1], &c[pattern & 1], 8,
                           &a[pattern >> 1], &c[pattern >> 1]);
        for (int lane = 0; lane < 8; lane++) {
            int j = (pattern >> (lane / 4)) & 1;
            if (!xDBLMUL_bounded(&expected, &basis[j].P, k[lane], &basis[j].Q,
                                  l[lane], &basis[j].PmQ, &curves[j], 8)) return 0;
            ec51to64(&actual, &result[lane]);
            if (!point_equal(&actual, &expected)) {
                printf("FAIL biscalar curve pattern %d lane %d\n", pattern, lane);
                return 0;
            }
        }
        }
    }
    printf("Biscalar E0/generic curves and projective scales: PASS\n");
    return 1;
}

static int
test_e0_doubling(void)
{
    vpoint_proj_t P, Q, alias;
    ec_point_51t in[8], out;
    ec_curve_t curve = CURVE_E0;
    ec_point_t scalar, expected, actual, AC;
    AC.x = curve.A;
    AC.z = curve.C;

    for (int lane = 0; lane < 8; lane++) {
        scalar = (lane & 1) ? BASIS_EVEN.Q : BASIS_EVEN.P;
        if (lane == 0) ec_set_zero(&scalar);
        if (lane == 1) fp2_set_small(&scalar.x, 0);
        ec64to51(&in[lane], &scalar);
        if (lane >= 4) {
            for (int i = 0; i < FP51_LIMBS; i++) {
                in[lane].X.re[i] = P51_X2[i];
                in[lane].X.im[i] = P51_X2[i];
                in[lane].Z.re[i] = P51_X2[i];
                in[lane].Z.im[i] = P51_X2[i];
            }
            in[lane].X.re[0] -= lane;
            in[lane].X.im[0] -= lane + 1;
            in[lane].Z.re[0] -= lane + 2;
            in[lane].Z.im[0] -= lane + 3;
        }
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        P.X.re.limb[i] = _SET(in[7].X.re[i], in[6].X.re[i], in[5].X.re[i], in[4].X.re[i], in[3].X.re[i], in[2].X.re[i], in[1].X.re[i], in[0].X.re[i]);
        P.X.im.limb[i] = _SET(in[7].X.im[i], in[6].X.im[i], in[5].X.im[i], in[4].X.im[i], in[3].X.im[i], in[2].X.im[i], in[1].X.im[i], in[0].X.im[i]);
        P.Z.re.limb[i] = _SET(in[7].Z.re[i], in[6].Z.re[i], in[5].Z.re[i], in[4].Z.re[i], in[3].Z.re[i], in[2].Z.re[i], in[1].Z.re[i], in[0].Z.re[i]);
        P.Z.im.limb[i] = _SET(in[7].Z.im[i], in[6].Z.im[i], in[5].Z.im[i], in[4].Z.im[i], in[3].Z.im[i], in[2].Z.im[i], in[1].Z.im[i], in[0].Z.im[i]);
    }
#if POKE_TEST_LEVEL == 5
    vfp2_t A24plus, C24;
    ec_point_51t constants;
    ec_point_t a24;
    for (int i = 0; i < FP51_LIMBS; i++) {
        constants.X.re[i] = P51_X2[i]; constants.X.im[i] = P51_X2[i];
        constants.Z.re[i] = P51_X2[i]; constants.Z.im[i] = P51_X2[i];
    }
    constants.X.re[0] -= 1; constants.X.im[0] -= 2;
    constants.Z.re[0] -= 3; constants.Z.im[0] -= 4;
    for (int i = 0; i < FP51_LIMBS; i++) {
        A24plus.re.limb[i] = VSET1(constants.X.re[i]);
        A24plus.im.limb[i] = VSET1(constants.X.im[i]);
        C24.re.limb[i] = VSET1(constants.Z.re[i]);
        C24.im.limb[i] = VSET1(constants.Z.im[i]);
    }
    ec51to64(&a24, &constants);
    for (int operation = 0; operation < 2; operation++) {
        alias = P;
        if (operation) {
            xDBL_8x1x1x1w(&P, &Q, &A24plus, &C24);
            xDBL_8x1x1x1w(&alias, &alias, &A24plus, &C24);
        } else {
            xDBL_E0_8x1x1x1w(&P, &Q);
            xDBL_E0_8x1x1x1w(&alias, &alias);
        }
        if (memcmp(&Q, &alias, sizeof(Q)) != 0) return 0;
        for (int lane = 0; lane < 8; lane++) {
            get_channel_8x1w(out.X.re, &Q.X.re, lane);
            get_channel_8x1w(out.X.im, &Q.X.im, lane);
            get_channel_8x1w(out.Z.re, &Q.Z.re, lane);
            get_channel_8x1w(out.Z.im, &Q.Z.im, lane);
            const uint64_t *coord[4] = { out.X.re, out.X.im, out.Z.re, out.Z.im };
            for (int j = 0; j < 4; j++) {
                int i = FP51_LIMBS - 1;
                while (i > 0 && coord[j][i] == P51_X2[i]) i--;
                if (coord[j][i] >= P51_X2[i]) return 0;
                for (i = 0; i < FP51_LIMBS - 1; i++) {
                    if (coord[j][i] >> 51) return 0;
                }
            }
            ec51to64(&scalar, &in[lane]);
            if (operation) xDBL_A24(&expected, &scalar, &a24);
            else xDBL(&expected, &scalar, &AC);
            ec51to64(&actual, &out);
            if (!point_equal(&expected, &actual)) {
                printf("FAIL doubling operation %d lane %d\n", operation, lane);
                return 0;
            }
        }
    }
    printf("E0/generic doubling, boundary representatives and aliasing: PASS\n");
#else
    alias = P;
    xDBL_E0_8x1x1x1w(&P, &Q);
    xDBL_E0_8x1x1x1w(&alias, &alias);
    if (memcmp(&Q, &alias, sizeof(Q)) != 0) return 0;
    for (int lane = 0; lane < 8; lane++) {
        get_channel_8x1w(out.X.re, &Q.X.re, lane);
        get_channel_8x1w(out.X.im, &Q.X.im, lane);
        get_channel_8x1w(out.Z.re, &Q.Z.re, lane);
        get_channel_8x1w(out.Z.im, &Q.Z.im, lane);
        const uint64_t *coord[4] = { out.X.re, out.X.im, out.Z.re, out.Z.im };
        for (int j = 0; j < 4; j++) {
            int i = FP51_LIMBS - 1;
            while (i > 0 && coord[j][i] == P51_X2[i]) i--;
            if (coord[j][i] >= P51_X2[i]) return 0;
            for (i = 0; i < FP51_LIMBS - 1; i++) {
                if (coord[j][i] >> 51) return 0;
            }
        }
        ec51to64(&scalar, &in[lane]);
        xDBL(&expected, &scalar, &AC);
        ec51to64(&actual, &out);
        if (!point_equal(&expected, &actual)) {
            printf("FAIL E0 doubling lane %d\n", lane);
            return 0;
        }
    }
    printf("E0 doubling, boundary representatives and aliasing: PASS\n");
#endif
    return 1;
}

#endif

static int
test_vec(unsigned loops)
{
    int ok = test_conversion();
    ok &= test_strategy();
    ok &= test_isog_widths();
#ifndef POKE_TEST_RADIX52
    ok &= test_e0_doubling();
    ok &= test_biscalar_curves();
#endif
    for (unsigned round = 0; round < loops; round++) {
        ok &= test_xmul2(round);
        ok &= test_xmulv3(round);
        ok &= test_lift(round);
        ok &= test_recover(round);
        ok &= test_isog(round);
    }
    return !ok;
}

#undef BETA_BITS
#undef OMEGA_BITS
#undef VEC_3ISOG_STRATEGY
#undef VEC_3ISOG_STRATEGY_LEN
#undef VEC_3ISOG_STRATEGY_STACK_BOUND

#include <inttypes.h>

#define SCALAR_WORDS NWORDS_FIELD
#define SCALAR_BITS ((size_t)SCALAR_WORDS * RADIX)

static void
ladder3pt_scalar_seed(digit_t k[SCALAR_WORDS], uint64_t seed, uint64_t stream)
{
    uint64_t state = seed ^ stream;

    if (state == 0) {
        state = UINT64_C(0x243f6a8885a308d3);
    }

    scalar_seed(k, SCALAR_WORDS, state);
}

static void
scalar_dump(const char *label, const digit_t *k)
{
    printf("%s=0x", label);
    for (int i = SCALAR_WORDS - 1; i >= 0; i--) {
        printf("%016llx", (unsigned long long)k[i]);
    }
    printf("\n");
}

static int
ladder3pt_run_triple_case(const char *name,
                const ec_basis_t *basis,
                const ec_curve_t *curve,
                const digit_t k[SCALAR_WORDS],
                uint64_t seed, unsigned bits)
{
    digit_t ka[SCALAR_WORDS], kb[SCALAR_WORDS];
    ec_point_t ref_a, ref_b, out_a;
    ec_point_t out_b;
    ec_point_51t p51, q51, pmq51;
    ec_point_51t out_a51, out_b51;
    fp2_vec_t a0_51, a1_51;

    memcpy(ka, k, sizeof(ka));
    memcpy(kb, k, sizeof(kb));

    if (bits == SCALAR_BITS) {
        ec_ladder3pt(&ref_a, ka, &basis->P, &basis->Q, &basis->PmQ, curve);
        ec_ladder3pt(&ref_b, kb, &basis->Q, &basis->P, &basis->PmQ, curve);
    } else {
        ec_ladder_bits(&ref_a, ka, bits, &basis->P, &basis->Q, &basis->PmQ, curve);
        ec_ladder_bits(&ref_b, kb, bits, &basis->Q, &basis->P, &basis->PmQ, curve);
    }

    ec64to51(&p51, &basis->P);
    ec64to51(&q51, &basis->Q);
    ec64to51(&pmq51, &basis->PmQ);
    fp2_from64(&a0_51, &curve->A);
    fp2_from64(&a1_51, &curve->A);

    ladder3pt_2x4x1x1w(&out_a51,
                       &out_b51,
                       &p51,
                       &q51,
                       &pmq51,
                       &q51,
                       &p51,
                       &pmq51,
                       &a0_51,
                       &a1_51,
                       k,
                       bits);

    ec51to64(&out_a, &out_a51);
    ec51to64(&out_b, &out_b51);

    if (point_equal(&out_a, &ref_a) && point_equal(&out_b, &ref_b))

        return 1;

    printf("FAIL mismatch in %s\n", name);
    printf("seed=0x%016" PRIx64 "\n", seed);
    scalar_dump("k", k);
    point_dump("ref_a", &ref_a);
    point_dump("ref_b", &ref_b);
    point_dump("out_a", &out_a);
    point_dump("out_b", &out_b);
    return 0;
}

static int
test_ladder3pt(unsigned loops)
{
    ec_curve_t curve = CURVE_E0;

    printf("COVERAGE_CLASS=SAME_CURVE_SANITY\n");
    printf("SAME_CURVE_SANITY loops=%u\n", loops);

    ec_curve_normalize_A24(&curve);

    for (unsigned i = 0; i < loops; i++) {
        uint64_t seed = 0;
        digit_t k1[SCALAR_WORDS], k2[SCALAR_WORDS];
        int rng_ok = randombytes((unsigned char *)&seed, sizeof(seed));

        if (rng_ok != 0) {
            seed = UINT64_C(0x4d595df4d0f33173) ^ (uint64_t)i;
        }

        ladder3pt_scalar_seed(k1, seed, UINT64_C(0x6a09e667f3bcc909));
        ladder3pt_scalar_seed(k2, seed, UINT64_C(0xbb67ae8584caa73b));

        if (!ladder3pt_run_triple_case("T1=BASIS_THREE", &BASIS_THREE, &curve, k1, seed, SCALAR_BITS)) {
            return 1;
        }

        if (!ladder3pt_run_triple_case("T2=BASIS_C", &BASIS_C, &curve, k2, seed, SCALAR_BITS)) {
            return 1;
        }
        if (!ladder3pt_run_triple_case("THREE-short", &BASIS_THREE, &curve,
                                      k1, seed, THREEpF_bitlen)) return 1;
    }

    printf("SAME_CURVE_SANITY result=PASS loops=%u\n", loops);
    return 0;
}

#undef SCALAR_BITS
#undef SCALAR_WORDS

#include <fp2.h>

void to_cubical_odd_i(ec_point_t *P, ec_point_t *Q, ec_point_t *PQ, fp2_t *ixP, fp2_t *ixQ, fp2_t *ixPQ);
void biext_ladder(const digit_t *n,
                  const int n_bitlen,
                  ec_point_t *QnP,
                  ec_point_t *nP,
                  ec_point_t const *P,
                  ec_point_t const *Q,
                  ec_point_t const *PQ,
                  fp2_t const *ixP,
                  fp2_t const *ixQ,
                  fp2_t const *ixPQ,
                  ec_point_t const *A24);
void biext_ladder_qq4_reference(const digit_t *n,
                                const int n_bitlen,
                                ec_point_t *QnP,
                                ec_point_t *nP,
                                ec_point_t const *P,
                                ec_point_t const *Q,
                                ec_point_t const *PQ,
                                fp2_t const *ixP,
                                fp2_t const *ixQ,
                                fp2_t const *ixPQ,
                                ec_point_t const *A24);
void ratio(fp2_t *r, ec_point_t const *PnQ, ec_point_t const *nQ, ec_point_t const *P);
void weil_odd(fp2_t *r, const digit_t *n, const int n_bitlen, ec_point_t *P, ec_point_t *Q, ec_point_t *PQ, const ec_point_t *A24);

typedef void (*cubical2x_fn)(ec_point_51t *QnP,
                                    ec_point_51t *nP,
                                    ec_point_51t *PnQ,
                                    ec_point_51t *nQ,
                                    const ec_point_51t *P,
                                    const ec_point_51t *Q,
                                    const ec_point_51t *PQ,
                                    const fp2_vec_t *ixP,
                                    const fp2_vec_t *ixQ,
                                    const fp2_vec_t *ixPQ,
                                    const fp2_vec_t *A,
                                    const digit_t *m,
                                    size_t mbitlen);

static void
cubical_error(const char *label, const fp2_t *expected, const fp2_t *actual)
{
    (void)expected;
    (void)actual;
    printf("%s result=FAIL\n", label);
}

static int
point_exact(const ec_point_t *a, const ec_point_t *b)
{
    return fp2_is_equal(&a->x, &b->x) && fp2_is_equal(&a->z, &b->z);
}

static int
cubical_check2(const char *label,
                    const ec_point_51t *QnP51,
                    const ec_point_51t *nP51,
                    const ec_point_51t *PnQ51,
                    const ec_point_51t *nQ51,
                    const ec_point_t *ref_QnP,
                    const ec_point_t *ref_nP,
                    const ec_point_t *ref_PnQ,
                    const ec_point_t *ref_nQ)
{
    ec_point_t QnP, nP, PnQ;
    ec_point_t nQ;
    int projective_ok, exact_ok;

    ec51to64(&QnP, QnP51);
    ec51to64(&nP, nP51);
    ec51to64(&PnQ, PnQ51);
    ec51to64(&nQ, nQ51);

    projective_ok = point_eq_inf(&QnP, ref_QnP) &&
                    point_eq_inf(&nP, ref_nP) &&
                    point_eq_inf(&PnQ, ref_PnQ) &&
                    point_eq_inf(&nQ, ref_nQ);
    exact_ok = point_exact(&QnP, ref_QnP) &&
               point_exact(&nP, ref_nP) &&
               point_exact(&PnQ, ref_PnQ) &&
               point_exact(&nQ, ref_nQ);

    printf("%s projective QnP=%s nP=%s PnQ=%s nQ=%s\n",
           label,
           point_eq_inf(&QnP, ref_QnP) ? "PASS" : "FAIL",
           point_eq_inf(&nP, ref_nP) ? "PASS" : "FAIL",
           point_eq_inf(&PnQ, ref_PnQ) ? "PASS" : "FAIL",
           point_eq_inf(&nQ, ref_nQ) ? "PASS" : "FAIL");
    printf("%s exact QnP=%s nP=%s PnQ=%s nQ=%s\n",
           label,
           point_exact(&QnP, ref_QnP) ? "PASS" : "FAIL",
           point_exact(&nP, ref_nP) ? "PASS" : "FAIL",
           point_exact(&PnQ, ref_PnQ) ? "PASS" : "FAIL",
           point_exact(&nQ, ref_nQ) ? "PASS" : "FAIL");
    return projective_ok && exact_ok;
}

static int
direct_ladder_boundaries(void)
{
    ec_curve_t curve = CURVE_E0;
    ec_point_t P = BASIS_THREE.P, Q = BASIS_THREE.Q, PQ = BASIS_THREE.PmQ, expected[4];
    fp2_t ix[3];
    ec_point_51t base[3];
    fp2_vec_t constants[4];
    const digit_t values[] = { 0, 1, 2, 3, 0xa5, 0x100 };
    const unsigned bits[] = { 0, 1, 2, 2, 8, 9 };

    ec_curve_normalize_A24(&curve);
    to_cubical_odd_i(&P, &Q, &PQ, &ix[0], &ix[1], &ix[2]);
    ec64to51(&base[0], &P); ec64to51(&base[1], &Q); ec64to51(&base[2], &PQ);
    for (int i = 0; i < 3; i++) fp2_from64(&constants[i], &ix[i]);
    fp2_from64(&constants[3], &curve.A24.x);

    for (unsigned c = 0; c < sizeof(bits) / sizeof(bits[0]); c++) {
        digit_t scalar[NWORDS_ORDER] = { 0 };
        scalar[0] = values[c];
        biext_ladder(scalar, bits[c], &expected[0], &expected[1],
                     &P, &Q, &PQ, &ix[0], &ix[1], &ix[2], &curve.A24);
        biext_ladder(scalar, bits[c], &expected[2], &expected[3],
                     &Q, &P, &PQ, &ix[1], &ix[0], &ix[2], &curve.A24);
        for (int rep = 0; rep < 2; rep++) {
            for (int alias = -1; alias < 12; alias++) {
                ec_point_51t input[3], output[4];
                fp2_vec_t k[4];
                ec_point_51t *out[4] = { &output[0], &output[1], &output[2], &output[3] };
                memcpy(input, base, sizeof(input));
                memcpy(k, constants, sizeof(k));
                if (rep) {
                    for (int i = 0; i < 5; i++) {
                        uint64_t *part[4];
                        if (i < 3) {
                            part[0] = input[i].X.re; part[1] = input[i].X.im;
                            part[2] = input[i].Z.re; part[3] = input[i].Z.im;
                        } else {
                            part[0] = k[2 * (i - 3)].re; part[1] = k[2 * (i - 3)].im;
                            part[2] = k[2 * (i - 3) + 1].re; part[3] = k[2 * (i - 3) + 1].im;
                        }
                        for (int j = 0; j < 4; j++) {
                            uint64_t carry = 0;
                            for (int limb = 0; limb < FP51_LIMBS; limb++) {
                                const uint64_t value = part[j][limb] + P51[limb] + carry;
                                part[j][limb] = value & FP51_MASK;
                                carry = value >> FP51_RADIX;
                            }
                        }
                    }
                }
                if (alias >= 0) out[alias / 3] = &input[alias % 3];
                ladder2x_direct_2x1x4x1w(out[0], out[1], out[2], out[3],
                                         &input[0], &input[1], &input[2],
                                         &k[0], &k[1], &k[2], &k[3], scalar, bits[c]);
                for (int i = 0; i < 4; i++) {
                    ec_point_t actual;
                    const uint64_t *part[4] = { out[i]->X.re, out[i]->X.im,
                                               out[i]->Z.re, out[i]->Z.im };
                    for (int j = 0; j < 4; j++) {
                        int limb = FP51_LIMBS - 1;
                        while (limb > 0 && part[j][limb] == P51_X2[limb]) limb--;
                        if (part[j][limb] >= P51_X2[limb]) return 0;
                        for (limb = 0; limb < FP51_LIMBS; limb++) {
                            if (part[j][limb] > FP51_MASK) return 0;
                        }
                    }
                    ec51to64(&actual, out[i]);
                    if (!point_exact(&actual, &expected[i])) {
                        printf("direct ladder boundary failure bits=%u rep=%d alias=%d out=%d\n",
                               bits[c], rep, alias, i);
                        return 0;
                    }
                }
            }
        }
    }
    printf("Direct 2x ladder ranges, zero-bit output and aliases: PASS\n");
    return 1;
}

#if POKE_TEST_LEVEL == 1
static int
cubical_range_cases(cubical2x_fn ladder)
{
    ec_curve_t curve = CURVE_E0;
    ec_point_t P = BASIS_THREE.P, Q = BASIS_THREE.Q, PQ = BASIS_THREE.PmQ;
    fp2_t ixP, ixQ, ixPQ;
    const int bits[8] = { 0, 1, 1, 2, 2, 65, 65, THREEpF_bitlen };

    ec_curve_normalize_A24(&curve);
    to_cubical_odd_i(&P, &Q, &PQ, &ixP, &ixQ, &ixPQ);
    for (int test = 0; test < 8; test++) {
        digit_t m[NWORDS_ORDER] = { 0 };
        ec_point_t expected[4];
        if (test == 2) m[0] = 1;
        if (test == 3) m[0] = 2;
        if (test == 4) m[0] = 3;
        if (test == 5) { m[0] = UINT64_MAX; m[1] = 1; }
        if (test == 6) { m[0] = UINT64_C(0xaaaaaaaaaaaaaaaa); m[1] = 1; }
        if (test == 7) memcpy(m, THREEpF, sizeof(m));
        biext_ladder_qq4_reference(m, bits[test], &expected[0], &expected[1],
                                    &P, &Q, &PQ, &ixP, &ixQ, &ixPQ, &curve.A24);
        biext_ladder_qq4_reference(m, bits[test], &expected[2], &expected[3],
                                    &Q, &P, &PQ, &ixQ, &ixP, &ixPQ, &curve.A24);
        for (int lift = 0; lift < 2; lift++) {
            ec_point_51t input[3];
            fp2_vec_t inverse[3], coefficient;
            ec64to51(&input[0], &P);
            ec64to51(&input[1], &Q);
            ec64to51(&input[2], &PQ);
            fp2_from64(&inverse[0], &ixP);
            fp2_from64(&inverse[1], &ixQ);
            fp2_from64(&inverse[2], &ixPQ);
            fp2_from64(&coefficient, &curve.A);
            fp2_vec_t *parts[10] = { &input[0].X, &input[0].Z, &input[1].X, &input[1].Z,
                                &input[2].X, &input[2].Z, &inverse[0], &inverse[1],
                                &inverse[2], &coefficient };
            for (int part = 0; part < 10; part++) {
#ifdef POKE_TEST_RADIX52
                fp2_51_normalize(parts[part]);
#else
                fp2_vec_normalize(parts[part]);
#endif
                if (lift) {
                    uint64_t *words[2] = { parts[part]->re, parts[part]->im };
                    for (int component = 0; component < 2; component++) {
                        uint64_t carry = 0;
                        for (int limb = 0; limb < FP51_LIMBS; limb++) {
                            const uint64_t sum = words[component][limb] + P51[limb] + carry;
                            words[component][limb] = sum & FP51_MASK;
                            carry = sum >> FP51_RADIX;
                        }
                    }
                }
            }
            for (int alias = 0; alias < 2; alias++) {
                ec_point_51t points[3] = { input[0], input[1], input[2] }, output[4];
                if (alias) {
                    ladder(&points[0], &output[1], &points[1], &output[3],
                           &points[0], &points[1], &points[2], &inverse[0], &inverse[1],
                           &inverse[2], &coefficient, m, (size_t)bits[test]);
                    output[0] = points[0]; output[2] = points[1];
                } else {
                    ladder(&output[0], &output[1], &output[2], &output[3],
                           &points[0], &points[1], &points[2], &inverse[0], &inverse[1],
                           &inverse[2], &coefficient, m, (size_t)bits[test]);
                }
                for (int point = 0; point < 4; point++) {
                    const uint64_t *coordinates[4] = { output[point].X.re, output[point].X.im,
                                                       output[point].Z.re, output[point].Z.im };
                    for (int component = 0; component < 4; component++) {
                        const uint64_t *a = coordinates[component];
                        for (int limb = 0; limb < FP51_LIMBS; limb++) {
                            if (a[limb] > FP51_MASK) {
                                printf("cubical uncarried test=%d lift=%d alias=%d point=%d\n",
                                       test, lift, alias, point);
                                return 0;
                            }
                        }
                        int limb = FP51_LIMBS - 1;
                        while (limb > 0 && a[limb] == P51_X2[limb]) limb--;
                        if (a[limb] >= P51_X2[limb]) {
                            printf("cubical output >=2p test=%d lift=%d alias=%d point=%d\n",
                                   test, lift, alias, point);
                            return 0;
                        }
                    }
                    ec_point_t actual;
                    ec51to64(&actual, &output[point]);
                    if (!point_exact(&actual, &expected[point])) {
                        printf("cubical exact mismatch test=%d lift=%d alias=%d point=%d\n",
                               test, lift, alias, point);
                        return 0;
                    }
                }
            }
        }
    }
    return 1;
}
#endif

static int
cubical_weil(const char *label, cubical2x_fn ladder, int qq4, int use_a24,
             const digit_t *m, int bits)
{
    ec_curve_t curve = CURVE_E0;
    ec_point_t P = BASIS_THREE.P, Q = BASIS_THREE.Q, PQ = BASIS_THREE.PmQ;
    ec_point_t refP = P, refQ = Q, refPQ = PQ, expected[4];
    ec_point_51t input[3], output[4];
    fp2_t inverse[3], want, got;
    fp2_vec_t iv[3], A;

    ec_curve_normalize_A24(&curve);
    to_cubical_odd_i(&P, &Q, &PQ, &inverse[0], &inverse[1], &inverse[2]);
    if (qq4) {
        biext_ladder_qq4_reference(m, bits, &expected[0], &expected[1], &P, &Q, &PQ,
                                    &inverse[0], &inverse[1], &inverse[2], &curve.A24);
        biext_ladder_qq4_reference(m, bits, &expected[2], &expected[3], &Q, &P, &PQ,
                                    &inverse[1], &inverse[0], &inverse[2], &curve.A24);
    } else {
        biext_ladder(m, bits, &expected[0], &expected[1], &P, &Q, &PQ,
                     &inverse[0], &inverse[1], &inverse[2], &curve.A24);
        biext_ladder(m, bits, &expected[2], &expected[3], &Q, &P, &PQ,
                     &inverse[1], &inverse[0], &inverse[2], &curve.A24);
    }
    ec64to51(&input[0], &P); ec64to51(&input[1], &Q); ec64to51(&input[2], &PQ);
    for (int i = 0; i < 3; i++) fp2_from64(&iv[i], &inverse[i]);
    fp2_from64(&A, use_a24 ? &curve.A24.x : &curve.A);
    ladder(&output[0], &output[1], &output[2], &output[3],
           &input[0], &input[1], &input[2], &iv[0], &iv[1], &iv[2], &A, m, (size_t)bits);
    int ok = cubical_check2(label, &output[0], &output[1], &output[2], &output[3],
                            &expected[0], &expected[1], &expected[2], &expected[3]);
    /* Pairing requires [m]P=[m]Q=0; m=1,2,3 checks only ladder outputs. */
    if (bits <= 2) return ok;
    weil_odd(&want, m, bits, &refP, &refQ, &refPQ, &curve.A24);
    basis_weil(&got, &output[0], &output[1], &output[2], &output[3], &P, &Q);
    if (ok && fp2_is_equal(&got, &want)) {
        printf("%s result=PASS\n", label);
        return 1;
    }
    cubical_error(label, &want, &got);
    return 0;
}

#ifndef POKE_TEST_RADIX52
int
test_cubical2(void)
{
#if POKE_TEST_LEVEL == 1
    int ok = 1;

    ok &= cubical_range_cases(cubical_ladder2x4x1x1w);
    ok &= cubical_range_cases(cubical_ladder2x_mixed_2x4x1x1w);
    ok &= cubical_weil("cubical_ladder2x_weil_odd", cubical_ladder2x4x1x1w, 1, 0, THREEpF, THREEpF_bitlen);
    ok &= cubical_weil("cubical_ladder2x_mixed_weil_odd", cubical_ladder2x_mixed_2x4x1x1w, 1, 0, THREEpF, THREEpF_bitlen);
    ok &= cubical_weil("ladder2x_direct_2x1x4x1w_weil_odd", ladder2x_direct_2x1x4x1w, 0, 1, THREEpF, THREEpF_bitlen);
    ok &= direct_ladder_boundaries();
#else
#if POKE_TEST_LEVEL == 5
    const digit_t one[NWORDS_ORDER] = { 1 }, two[NWORDS_ORDER] = { 2 }, three[NWORDS_ORDER] = { 3 };
    int ok = 1;

    ok &= cubical_weil("cubical_ladder2x_weil_odd_m1", cubical_ladder2x4x1x1w, 1, 0, one, 1);
    ok &= cubical_weil("cubical_ladder2x_weil_odd_m2", cubical_ladder2x4x1x1w, 1, 0, two, 2);
    ok &= cubical_weil("cubical_ladder2x_weil_odd_m3", cubical_ladder2x4x1x1w, 1, 0, three, 2);
    ok &= cubical_weil("cubical_ladder2x_weil_odd", cubical_ladder2x4x1x1w, 1, 0, THREEpF, THREEpF_bitlen);
    ok &= cubical_weil("ladder2x_direct_2x1x4x1w_weil_odd", ladder2x_direct_2x1x4x1w, 0, 1, THREEpF, THREEpF_bitlen);
#else
    int ok = 1;

    ok &= cubical_weil("cubical_ladder2x_weil_odd", cubical_ladder2x4x1x1w, 1, 0, THREEpF, THREEpF_bitlen);
    ok &= cubical_weil("ladder2x_direct_2x1x4x1w_weil_odd", ladder2x_direct_2x1x4x1w, 0, 1, THREEpF, THREEpF_bitlen);
    ok &= direct_ladder_boundaries();
#endif
#endif

    return ok ? 0 : 1;
}
#else

/* Zero-length, both swaps, word crossing and lazy representatives share the
 * same exact QQ*4 reference. Check raw output before scalar conversion. */

int
test_cubical2(void)
{
    int ok = 1;

    ok &= cubical_range_cases(cubical_ladder2x_2x4x1x1w);
    ok &= cubical_range_cases(cubical_ladder2x_fused_2x4x1x1w);
    ok &= cubical_weil("cubical_ladder2x_weil_odd", cubical_ladder2x_2x4x1x1w, 1, 0, THREEpF, THREEpF_bitlen);
    ok &= cubical_weil("cubical_ladder2x_fused_weil_odd", cubical_ladder2x_fused_2x4x1x1w, 1, 0, THREEpF, THREEpF_bitlen);
    ok &= cubical_weil("ladder2x_direct_2x1x4x1w_weil_odd", ladder2x_direct_2x1x4x1w, 0, 1, THREEpF, THREEpF_bitlen);
    ok &= direct_ladder_boundaries();

    return ok ? 0 : 1;
}
#endif

void to_cubical_odd_i(ec_point_t *P, ec_point_t *Q, ec_point_t *PQ, fp2_t *ixP, fp2_t *ixQ, fp2_t *ixPQ);
void biext_ladder(const digit_t *n,
                  const int n_bitlen,
                  ec_point_t *QnP,
                  ec_point_t *nP,
                  ec_point_t const *P,
                  ec_point_t const *Q,
                  ec_point_t const *PQ,
                  fp2_t const *ixP,
                  fp2_t const *ixQ,
                  fp2_t const *ixPQ,
                  ec_point_t const *A24);
void ratio(fp2_t *r, ec_point_t const *PnQ, ec_point_t const *nQ, ec_point_t const *P);
void weil_odd(fp2_t *r, const digit_t *n, const int n_bitlen, ec_point_t *P, ec_point_t *Q, ec_point_t *PQ, const ec_point_t *A24);

#ifndef POKE_TEST_RADIX52
static void
#if POKE_TEST_LEVEL == 5
cubical_lane(ec_point_51t *Pv,
             ec_point_51t *Qv,
             ec_point_51t *PQv,
#else
cubical_lane(ec_point_51t *P51,
             ec_point_51t *Q51,
             ec_point_51t *PQ51,
#endif
             fp2_vec_t *ixP51,
             fp2_vec_t *ixQ51,
             fp2_vec_t *ixPQ51,
             fp2_vec_t *A2451,
             ec_point_t *ref_QnP,
             ec_point_t *ref_nP,
             const ec_basis_t *basis,
             int swap,
             const digit_t *n,
             int n_bitlen,
             const ec_point_t *A24)
{
    ec_point_t P = swap ? basis->Q : basis->P, Q = swap ? basis->P : basis->Q, PQ = basis->PmQ;
    fp2_t ixP, ixQ, ixPQ;

    to_cubical_odd_i(&P, &Q, &PQ, &ixP, &ixQ, &ixPQ);
    biext_ladder(n, n_bitlen, ref_QnP, ref_nP, &P, &Q, &PQ, &ixP, &ixQ, &ixPQ, A24);

#if POKE_TEST_LEVEL == 5
    ec64to51(Pv, &P);
    ec64to51(Qv, &Q);
    ec64to51(PQv, &PQ);
#else
    ec64to51(P51, &P);
    ec64to51(Q51, &Q);
    ec64to51(PQ51, &PQ);
#endif
    fp2_from64(ixP51, &ixP);
    fp2_from64(ixQ51, &ixQ);
    fp2_from64(ixPQ51, &ixPQ);
    fp2_from64(A2451, &A24->x);
#if POKE_TEST_LEVEL == 5
    /* Alternate canonical and +p representatives across physical lanes. */
    if (swap) {
        uint64_t *part[] = { Pv->X.re, Pv->X.im, Pv->Z.re, Pv->Z.im,
                             Qv->X.re, Qv->X.im, Qv->Z.re, Qv->Z.im,
                             PQv->X.re, PQv->X.im, PQv->Z.re, PQv->Z.im,
                             ixP51->re, ixP51->im, ixQ51->re, ixQ51->im,
                             ixPQ51->re, ixPQ51->im, A2451->re, A2451->im };
        for (unsigned j = 0; j < sizeof(part) / sizeof(part[0]); j++) {
            uint64_t carry = 0;
            for (int limb = 0; limb < FP51_LIMBS; limb++) {
                const uint64_t value = part[j][limb] + P51[limb] + carry;
                part[j][limb] = value & FP51_MASK;
                carry = value >> FP51_RADIX;
            }
        }
    }
#endif
}
#else
static void
cubical_lane(ec_point_51t *P51,
             ec_point_51t *Q51,
             ec_point_51t *PQ51,
             fp2_vec_t *ixP51,
             fp2_vec_t *ixQ51,
             fp2_vec_t *ixPQ51,
             fp2_vec_t *A2451,
             ec_point_t *ref_QnP,
             ec_point_t *ref_nP,
             const ec_basis_t *basis,
             int swap,
             const digit_t *n,
             int n_bitlen,
             const ec_point_t *A24)
{
    ec_point_t P = swap ? basis->Q : basis->P, Q = swap ? basis->P : basis->Q, PQ = basis->PmQ;
    fp2_t ixP, ixQ, ixPQ;

    to_cubical_odd_i(&P, &Q, &PQ, &ixP, &ixQ, &ixPQ);
    biext_ladder(n, n_bitlen, ref_QnP, ref_nP, &P, &Q, &PQ, &ixP, &ixQ, &ixPQ, A24);

    ec64to51(P51, &P);
    ec64to51(Q51, &Q);
    ec64to51(PQ51, &PQ);
    fp2_from64(ixP51, &ixP);
    fp2_from64(ixQ51, &ixQ);
    fp2_from64(ixPQ51, &ixPQ);
    fp2_from64(A2451, &A24->x);
}
#endif

static int
cubical_check_lane(int lane, const ec_point_51t *QnP51, const ec_point_51t *nP51, const ec_point_t *ref_QnP, const ec_point_t *ref_nP)
{
    ec_point_t QnP, nP;
    int ok;

#ifndef POKE_TEST_RADIX52
#if POKE_TEST_LEVEL == 5
    const uint64_t *part[] = { QnP51->X.re, QnP51->X.im, QnP51->Z.re, QnP51->Z.im,
                               nP51->X.re, nP51->X.im, nP51->Z.re, nP51->Z.im };
    for (unsigned j = 0; j < sizeof(part) / sizeof(part[0]); j++) {
        int limb = FP51_LIMBS - 1;
        while (limb > 0 && part[j][limb] == P51_X2[limb]) limb--;
        if (part[j][limb] >= P51_X2[limb]) return 0;
        for (limb = 0; limb < FP51_LIMBS; limb++) {
            if (part[j][limb] > FP51_MASK) return 0;
        }
    }
#endif
#endif
    ec51to64(&QnP, QnP51);
    ec51to64(&nP, nP51);
    ok = point_eq_inf(&QnP, ref_QnP) && point_eq_inf(&nP, ref_nP);
    printf("ladder_8x1x1x1w lane=%d result=%s\n", lane, ok ? "PASS" : "FAIL");
    return ok;
}

static int
cubical_ratio(const char *label, const ec_basis_t *basis, const digit_t *n, int n_bitlen)
{
    ec_curve_t curve = CURVE_E0;
#ifdef POKE_TEST_RADIX52
    ec_point_t order_P, order_Q;

    // The Weil ratio requires P,Q in E[n], even in Release test builds.
    ec_mul(&order_P, &curve, n, &basis->P);
    ec_mul(&order_Q, &curve, n, &basis->Q);
    if (!ec_is_zero(&order_P) || !ec_is_zero(&order_Q)) {
        printf("%s: invalid pairing fixture, [n]P or [n]Q is nonzero\n", label);
        return 0;
    }

#endif
    ec_point_51t P[8], Q[8], PQ[8];
    ec_point_51t QnP[8], nP[8];
    ec_point_t ref_QnP[8], ref_nP[8];
    fp2_vec_t ixP[8], ixQ[8], ixPQ[8];
    fp2_vec_t A24[8];
    int ok = 1;

    ec_curve_normalize_A24(&curve);
    for (int i = 0; i < 8; i++) {
        cubical_lane(&P[i],
                     &Q[i],
                     &PQ[i],
                     &ixP[i],
                     &ixQ[i],
                     &ixPQ[i],
                     &A24[i],
                     &ref_QnP[i],
                     &ref_nP[i],
                     basis,
                     i & 1,
                     n,
                     n_bitlen,
                     &curve.A24);
    }

    ladder_8x1x1x1w(QnP, nP, P, Q, PQ, ixP, ixQ, ixPQ, A24, n, n_bitlen);

    for (int i = 0; i < 4; i++) {
        fp2_t expected, actual;
        ec_point_t expected_P = basis->P, expected_Q = basis->Q, expected_PQ = basis->PmQ;
        ec_point_t cubical_P, cubical_Q;

        ec51to64(&cubical_P, &P[2 * i]);
        ec51to64(&cubical_Q, &Q[2 * i]);
        weil_odd(&expected, n, n_bitlen, &expected_P, &expected_Q, &expected_PQ, &curve.A24);
        basis_weil(&actual,
                              &QnP[2 * i],
                              &nP[2 * i],
                              &QnP[2 * i + 1],
                              &nP[2 * i + 1],
                              &cubical_P,
                              &cubical_Q);
        if (!fp2_is_equal(&actual, &expected)) {
            printf("ladder_8x1x1x1w %s pair=%d weil-ratio=FAIL\n", label, i);
            ok = 0;
        } else {
            printf("ladder_8x1x1x1w %s pair=%d weil-ratio=PASS\n", label, i);
        }
    }

    return ok;
}

static int
cubical_case4(const ec_basis_t *basis, const digit_t *n, int n_bitlen)
{
    ec_curve_t curve = CURVE_E0;
    ec_point_51t P[4], Q[4], PQ[4];
    ec_point_51t QnP[4], nP[4];
    ec_point_t ref_QnP[4], ref_nP[4];
    fp2_vec_t ixP[4], ixQ[4], ixPQ[4];
    fp2_vec_t A24[4];
    int ok = 1;

    ec_curve_normalize_A24(&curve);
    for (int i = 0; i < 4; i++) {
        cubical_lane(&P[i],
                     &Q[i],
                     &PQ[i],
                     &ixP[i],
                     &ixQ[i],
                     &ixPQ[i],
                     &A24[i],
                     &ref_QnP[i],
                     &ref_nP[i],
                     basis,
                     i & 1,
                     n,
                     n_bitlen,
                     &curve.A24);
    }

    cladder_4x1x2x1w(QnP, nP, P, Q, PQ, ixP, ixQ, ixPQ, A24, n, n_bitlen);

    for (int i = 0; i < 4; i++) {
        ok &= cubical_check_lane(i, &QnP[i], &nP[i], &ref_QnP[i], &ref_nP[i]);
    }
#ifndef POKE_TEST_RADIX52
#if POKE_TEST_LEVEL == 5
    cladder_4x1x2x1w(P, Q, P, Q, PQ, ixP, ixQ, ixPQ, A24, n, n_bitlen);
    for (int i = 0; i < 4; i++) {
        ok &= cubical_check_lane(i, &P[i], &Q[i], &ref_QnP[i], &ref_nP[i]);
    }
#endif
#endif

    return ok;
}

int
test_cubical8(void)
{
    const ec_basis_t *basis[4] = { &BASIS_THREE, &BASIS_C, &BASIS_EVEN, &BASIS_ODD_PLUS };
    ec_curve_t curve = CURVE_E0;
    ec_point_51t P[8], Q[8], PQ[8];
    ec_point_51t QnP[8], nP[8];
    ec_point_t ref_QnP[8], ref_nP[8];
    fp2_vec_t ixP[8], ixQ[8], ixPQ[8];
    fp2_vec_t A24[8];
    int ok = 1;

    ec_curve_normalize_A24(&curve);
    for (int i = 0; i < 8; i++) {
        cubical_lane(&P[i],
                     &Q[i],
                     &PQ[i],
                     &ixP[i],
                     &ixQ[i],
                     &ixPQ[i],
                     &A24[i],
                     &ref_QnP[i],
                     &ref_nP[i],
                     basis[i >> 1],
                     i & 1,
                     THREEpF,
                     THREEpF_bitlen,
                     &curve.A24);
    }

    ladder_8x1x1x1w(QnP, nP, P, Q, PQ, ixP, ixQ, ixPQ, A24, THREEpF, THREEpF_bitlen);

    for (int i = 0; i < 8; i++) {
        ok &= cubical_check_lane(i, &QnP[i], &nP[i], &ref_QnP[i], &ref_nP[i]);
    }

#ifndef POKE_TEST_RADIX52
#if POKE_TEST_LEVEL == 5
    ladder_8x1x1x1w(P, Q, P, Q, PQ, ixP, ixQ, ixPQ, A24, THREEpF, THREEpF_bitlen);
    for (int i = 0; i < 8; i++) {
        ok &= cubical_check_lane(i, &P[i], &Q[i], &ref_QnP[i], &ref_nP[i]);
    }

    ok &= cubical_ratio("THREEpF", &BASIS_THREE, THREEpF, THREEpF_bitlen);
    ok &= cubical_ratio("FIVEpF", &BASIS_C, FIVEpF, FIVEpF_bitlen);
    // BASIS_CHALLENGE is 2-power torsion. Remove the 547 cofactor from the
    // odd basis to obtain the 3^f*5^g torsion required by this pairing case.
    ec_basis_t basis35;
    const digit_t cofactor[NWORDS_ORDER] = { 547 };
#else
    ok &= cubical_ratio("THREEpF", &BASIS_THREE, THREEpF, THREEpF_bitlen);
    ok &= cubical_ratio("FIVEpF", &BASIS_C, FIVEpF, FIVEpF_bitlen);
    // The 3^f*5^g pairing requires odd torsion; BASIS_CHALLENGE is 2-power torsion.
    ec_basis_t basis35;
    const digit_t cofactor[NWORDS_ORDER] = { p_cofactor_for_235fgh[0] };
#endif
#else
    ok &= cubical_ratio("THREEpF", &BASIS_THREE, THREEpF, THREEpF_bitlen);
    ok &= cubical_ratio("FIVEpF", &BASIS_C, FIVEpF, FIVEpF_bitlen);
    // The 3^f*5^g pairing requires odd torsion; BASIS_CHALLENGE is 2-power torsion.
    ec_basis_t basis35;
    const digit_t cofactor[NWORDS_ORDER] = { p_cofactor_for_235fgh[0] };
#endif
    ec_mul(&basis35.P, &curve, cofactor, &BASIS_ODD_PLUS.P);
    ec_mul(&basis35.Q, &curve, cofactor, &BASIS_ODD_PLUS.Q);
    ec_mul(&basis35.PmQ, &curve, cofactor, &BASIS_ODD_PLUS.PmQ);
    ok &= cubical_ratio("THREE_FIVE_pF", &basis35, THREE_FIVE_pF, THREE_FIVE_bitlen);
    ok &= cubical_case4(&BASIS_CHALLENGE, THREE_FIVE_pF, THREE_FIVE_bitlen);

    return ok ? 0 : 1;
}

#include "curve.h"

#include <biextension.h>
#include <mp.h>

#include <stdbool.h>

bool fp2_dlog_5e(digit_t *scal, const fp2_t *f, const fp2_t *g, int e);
bool fp2_dlog_3e(digit_t *scal, const fp2_t *f, const fp2_t *g, int e);
bool fp2_dlog_35(digit_t *scal, const fp2_t *f, const fp2_t *g);
bool fp2_dlog_5e_4x(digit_t *scal[4], const fp2_t f[4], const fp2_t *g, int e);
bool fp2_dlog_35_4x(digit_t *scal[4], const fp2_t f[4], const fp2_t *g);
bool fp2_dlog_5e_4x51(digit_t *scal[4], const fp2_vec_t f[4], const fp2_vec_t *g, int e);
bool fp2_dlog_35_4x51(digit_t *scal[4], const fp2_vec_t f[4], const fp2_vec_t *g);
unsigned fp2_is_one_mask_4x_packed(const fp8_t *a);
unsigned fp2_is_one_mask_4x_packed_2p(const fp8_t *a);
void fp2_pow3(fp2_t *a, const fp2_t *b);
void fp2_pow5(fp2_t *a, const fp2_t *b);
void weil_odd(fp2_t *r,
              const digit_t *n,
              const int n_bitlen,
              ec_point_t *P,
              ec_point_t *Q,
              ec_point_t *PQ,
              const ec_point_t *A24);

typedef void (*dlog_fn_t)(digit_t *scalarP1,
                          digit_t *scalarQ1,
                          digit_t *scalarP2,
                          digit_t *scalarQ2,
                          ec_basis_t *PQ,
                          ec_basis_t *basis,
                          ec_curve_t *curve);
typedef void (*dlog_dlog_51_fn_t)(digit_t *scalarP1,
                             digit_t *scalarQ1,
                             digit_t *scalarP2,
                             digit_t *scalarQ2,
                             ec_basis_51t *PQ,
                             ec_basis_51t *basis,
                             ec_point_51t *curve);

static int
dlog_one_mask(void)
{
    fp2_t values[4];
    fp8_t packed, p_all;
    unsigned mask;

    fp2_set_one(&values[0]);
    fp2_copy(&values[1], &BASIS_C.P.x);
    fp2_set_one(&values[2]);
    fp2_copy(&values[3], &BASIS_C.Q.x);

    fp2_vec_t lanes[4];
    for (int i = 0; i < 4; i++) fp2_from64(&lanes[i], &values[i]);
    fp2_pack4(&packed, &lanes[0], &lanes[1], &lanes[2], &lanes[3]);
    mask = fp2_is_one_mask_4x_packed(&packed);
    if (mask != 0x5) {
        printf("fp2_is_one_mask_4x result=FAIL canonical mask=0x%x\n", mask);
        return 0;
    }

    for (int i = 0; i < FP51_LIMBS; i++) {
        p_all.limb[i] = _SET(P51[i], P51[i],
                             P51[i], P51[i],
                             P51[i], P51[i],
                             P51[i], P51[i]);
    }
    mp_add8x1w(&packed, &packed, &p_all);

    mask = fp2_is_one_mask_4x_packed(&packed);
    if (mask != 0x5) {
        printf("fp2_is_one_mask_4x result=FAIL noncanonical mask=0x%x\n", mask);
        return 0;
    }

    mask = fp2_is_one_mask_4x_packed_2p(&packed);
    if (mask != 0x5) {
        printf("fp2_is_one_mask_4x_2p result=FAIL noncanonical mask=0x%x\n", mask);
        return 0;
    }

    printf("fp2_is_one_mask_4x result=PASS\n");
    printf("fp2_is_one_mask_4x_2p result=PASS\n");
    return 1;
}

static int
dlog_roots(void)
{
    fp2_t g, inv, conj;

    basis_generator35(&g);
    fp2_copy(&inv, &g);
    fp2_inv(&inv);
    fp2_conj(&conj, &g);
    if (!fp2_is_equal(&inv, &conj)) {
        printf("fp2 root inverse result=FAIL\n");
        return 0;
    }

    for (int i = 0; i < POWER_OF_5; i++) {
        fp2_pow5(&g, &g);
    }
    fp2_copy(&inv, &g);
    fp2_inv(&inv);
    fp2_conj(&conj, &g);
    if (!fp2_is_equal(&inv, &conj)) {
        printf("fp2 root inverse after pow5 result=FAIL\n");
        return 0;
    }

    printf("fp2 root inverse result=PASS\n");
    return 1;
}

static int
dlog_direct(int mixed)
{
    static const digit_t offsets[4] = { 7, 17, 103, 409 };
    const digit_t *order = mixed ? THREE_FIVE_pF : FIVEpF;
    const char *name = mixed ? "fp2_dlog_35" : "fp2_dlog_5e";
    fp2_t g, f[4];
    fp2_vec_t gv, fv[4];
    digit_t expected[4][NWORDS_ORDER] = {0};
    digit_t packed[4][NWORDS_ORDER] = {0}, native[4][NWORDS_ORDER] = {0};
    digit_t *packed_ptr[4] = {packed[0], packed[1], packed[2], packed[3]};
    digit_t *native_ptr[4] = {native[0], native[1], native[2], native[3]};

    if (mixed) basis_generator35(&g);
    else basis_generator(&g, &BASIS_C, FIVEpF, FIVEpF_bitlen);
    fp2_from64(&gv, &g);
    for (int i = 0; i < 4; i++) {
        digit_t exp[NWORDS_ORDER] = {0};
        order_sub(exp, order, offsets[i]);
        fp2_pow_vartime(&f[i], &g, exp, NWORDS_ORDER);
        fp2_from64(&fv[i], &f[i]);
        int ok = mixed ? fp2_dlog_35(expected[i], &f[i], &g)
                       : fp2_dlog_5e(expected[i], &f[i], &g, POWER_OF_5);
        if (!ok) {
            printf("%s scalar result=FAIL lane=%d\n", name, i);
            return 0;
        }
    }
    int packed_ok = mixed ? fp2_dlog_35_4x(packed_ptr, f, &g)
                          : fp2_dlog_5e_4x(packed_ptr, f, &g, POWER_OF_5);
    int native_ok = mixed ? fp2_dlog_35_4x51(native_ptr, fv, &gv)
                          : fp2_dlog_5e_4x51(native_ptr, fv, &gv, POWER_OF_5);
    if (!packed_ok || !native_ok) {
        printf("%s vector result=FAIL packed=%d native=%d\n", name, packed_ok, native_ok);
        return 0;
    }
    for (int i = 0; i < 4; i++) {
        if (!scalar_equal(packed[i], expected[i]) || !scalar_equal(native[i], expected[i])) {
            printf("%s result=FAIL lane=%d\n", name, i);
            scalar_dump("expected", expected[i]);
            scalar_dump("packed", packed[i]);
            scalar_dump("native", native[i]);
            return 0;
        }
    }
    printf("%s packed/native result=PASS\n", name);
    return 1;
}

static int
dlog_run_case(const char *label, const ec_basis_t *source, dlog_fn_t scalar_fn, dlog_fn_t parallel_fn)
{
    digit_t scalar_p1[NWORDS_ORDER] = { 0 }, scalar_q1[NWORDS_ORDER] = { 0 }, scalar_p2[NWORDS_ORDER] = { 0 };
    digit_t scalar_q2[NWORDS_ORDER] = { 0 }, parallel_p1[NWORDS_ORDER] = { 0 };
    digit_t parallel_q1[NWORDS_ORDER] = { 0 }, parallel_p2[NWORDS_ORDER] = { 0 };
    digit_t parallel_q2[NWORDS_ORDER] = { 0 };
    ec_basis_t scalar_pq, scalar_basis;
    ec_curve_t scalar_curve;
    ec_basis_t parallel_pq, parallel_basis;
    ec_curve_t parallel_curve;

    dlog_fixture(&scalar_pq,
                    &scalar_basis,
                    &scalar_curve,
                    source,
                    source == &BASIS_C ? FIVEpF : THREE_FIVE_pF);
    parallel_pq = scalar_pq;
    parallel_basis = scalar_basis;
    parallel_curve = scalar_curve;

    scalar_fn(scalar_p1, scalar_q1, scalar_p2, scalar_q2, &scalar_pq, &scalar_basis, &scalar_curve);
    parallel_fn(parallel_p1, parallel_q1, parallel_p2, parallel_q2, &parallel_pq, &parallel_basis, &parallel_curve);

    if (!scalar_equal(scalar_p1, parallel_p1) ||
        !scalar_equal(scalar_q1, parallel_q1) ||
        !scalar_equal(scalar_p2, parallel_p2) ||
        !scalar_equal(scalar_q2, parallel_q2)) {
        printf("%s result=FAIL\n", label);
        scalar_dump("scalar_p1", scalar_p1);
        scalar_dump("parallel_p1", parallel_p1);
        scalar_dump("scalar_q1", scalar_q1);
        scalar_dump("parallel_q1", parallel_q1);
        scalar_dump("scalar_p2", scalar_p2);
        scalar_dump("parallel_p2", parallel_p2);
        scalar_dump("scalar_q2", scalar_q2);
        scalar_dump("parallel_q2", parallel_q2);
        return 0;
    }

    printf("%s result=PASS\n", label);
    return 1;
}

static void
dlog_basis_to51(ec_basis_51t *dst, const ec_basis_t *src)
{
    ec64to51(&dst->P, &src->P);
    ec64to51(&dst->Q, &src->Q);
    ec64to51(&dst->PmQ, &src->PmQ);
}

static void
dlog_curve_to51(ec_point_51t *dst, const ec_curve_t *src)
{
    mp_64to51(&dst->X.re, &src->A.re);
    mp_64to51(&dst->X.im, &src->A.im);
    mp_64to51(&dst->Z.re, &src->C.re);
    mp_64to51(&dst->Z.im, &src->C.im);
}

static void
dlog_dirty_fp2_51_raw(fp2_vec_t *x)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        x->re[i] += P51[i];
        x->im[i] += P51[i];
    }
}

static void
dlog_dirty_point_51_raw(ec_point_51t *P)
{
    dlog_dirty_fp2_51_raw(&P->X);
    dlog_dirty_fp2_51_raw(&P->Z);
}

static void
dlog_dirty_basis_51_raw(ec_basis_51t *basis)
{
    dlog_dirty_point_51_raw(&basis->P);
    dlog_dirty_point_51_raw(&basis->Q);
    dlog_dirty_point_51_raw(&basis->PmQ);
}

static int
dlog_native(const char *label,
                    const ec_basis_t *source,
                    dlog_fn_t parallel_fn,
                    dlog_dlog_51_fn_t parallel_51_fn,
                    int dirty_raw)
{
    digit_t baseline_p1[NWORDS_ORDER] = { 0 }, baseline_q1[NWORDS_ORDER] = { 0 };
    digit_t baseline_p2[NWORDS_ORDER] = { 0 }, baseline_q2[NWORDS_ORDER] = { 0 }, got_p1[NWORDS_ORDER] = { 0 };
    digit_t got_q1[NWORDS_ORDER] = { 0 }, got_p2[NWORDS_ORDER] = { 0 }, got_q2[NWORDS_ORDER] = { 0 };
    ec_basis_t pq, basis;
    ec_curve_t curve;
    ec_basis_t baseline_pq, baseline_basis;
    ec_curve_t baseline_curve;
    ec_basis_51t pq51, basis51;
    ec_point_51t curve51;

    dlog_fixture(&pq,
                    &basis,
                    &curve,
                    source,
                    source == &BASIS_C ? FIVEpF : THREE_FIVE_pF);
    baseline_pq = pq;
    baseline_basis = basis;
    baseline_curve = curve;

    parallel_fn(baseline_p1,
                baseline_q1,
                baseline_p2,
                baseline_q2,
                &baseline_pq,
                &baseline_basis,
                &baseline_curve);

    dlog_basis_to51(&pq51, &pq);
    dlog_basis_to51(&basis51, &basis);
    dlog_curve_to51(&curve51, &curve);
    if (dirty_raw) {
        dlog_dirty_basis_51_raw(&pq51);
        dlog_dirty_basis_51_raw(&basis51);
        dlog_dirty_point_51_raw(&curve51);
    }
    parallel_51_fn(got_p1, got_q1, got_p2, got_q2, &pq51, &basis51, &curve51);

    if (!scalar_equal(baseline_p1, got_p1) ||
        !scalar_equal(baseline_q1, got_q1) ||
        !scalar_equal(baseline_p2, got_p2) ||
        !scalar_equal(baseline_q2, got_q2)) {
        printf("%s result=FAIL\n", label);
        scalar_dump("baseline_p1", baseline_p1);
        scalar_dump("got_p1", got_p1);
        scalar_dump("baseline_q1", baseline_q1);
        scalar_dump("got_q1", got_q1);
        scalar_dump("baseline_p2", baseline_p2);
        scalar_dump("got_p2", got_p2);
        scalar_dump("baseline_q2", baseline_q2);
        scalar_dump("got_q2", got_q2);
        return 0;
    }

    printf("%s result=PASS\n", label);
    return 1;
}

#ifndef POKE_TEST_RADIX52
#if POKE_TEST_LEVEL == 1 || POKE_TEST_LEVEL == 3
static int
dlog_coordinates(const digit_t *p1,
                       const digit_t *q1,
                       const digit_t *p2,
                       const digit_t *q2,
                       const ec_basis_t *source,
                       const ec_basis_t *target,
                       const ec_curve_t *curve,
                       const digit_t *order)
{
    digit_t p1_minus_p2[NWORDS_ORDER], q1_minus_q2[NWORDS_ORDER];
    ec_point_t reconstructed;

    ec_biscalar_mul(&reconstructed, curve, p1, q1, source);
    if (!ec_is_equal(&reconstructed, &target->P)) {
        return 0;
    }

    ec_biscalar_mul(&reconstructed, curve, p2, q2, source);
    if (!ec_is_equal(&reconstructed, &target->Q)) {
        return 0;
    }

    scalar_sub(p1_minus_p2, p1, p2, order);
    scalar_sub(q1_minus_q2, q1, q2, order);
    ec_biscalar_mul(&reconstructed, curve, p1_minus_p2, q1_minus_q2, source);
    return ec_is_equal(&reconstructed, &target->PmQ);
}

static int
dlog_tate(const char *label,
                 const digit_t *order,
                 bool is_5_power)
{
    const tate_ladder_layout_t layouts[2] = {
        TATE_LADDER_8X,
        TATE_LADDER_4X2X
    };
    ec_basis_t source, pq, target;
    ec_curve_t curve = CURVE_E0;

    if (is_5_power) {
        ec_curve_to_basis_5(&source, &curve);
    } else {
        ec_curve_to_basis_35(&source, &curve);
    }
    dlog_fixture(&pq, &target, &curve, &source, order);

    for (size_t i = 0; i < sizeof(layouts) / sizeof(layouts[0]); i++) {
        digit_t p1[NWORDS_ORDER] = { 0 }, q1[NWORDS_ORDER] = { 0 }, p2[NWORDS_ORDER] = { 0 };
        digit_t q2[NWORDS_ORDER] = { 0 };
        ec_basis_51t pq51, target51;
        ec_point_51t curve51;
        tate_dlog_profile_t profile;
        bool ok;

        dlog_basis_to51(&pq51, &pq);
        dlog_basis_to51(&target51, &target);
        dlog_curve_to51(&curve51, &curve);

        if (is_5_power) {
            ok = ec_dlog_tate_5_51(p1, q1, p2, q2,
                                   &pq51, &target51, &curve51,
                                   layouts[i], &profile);
        } else {
            ok = ec_dlog_tate_35_51(p1, q1, p2, q2,
                                    &pq51, &target51, &curve51,
                                    layouts[i], &profile);
        }

        if (!ok) {
            printf("%s layout=%s result=FAIL stage=%s\n",
                   label,
                   layouts[i] == TATE_LADDER_8X ? "8x" : "4x2x",
                   profile.recovery == 0 ? "field-dlog" : "recovery");
            return 0;
        }
        if (!dlog_coordinates(p1, q1, p2, q2,
                                    &pq, &target, &curve, order)) {
            digit_t expected_p1[NWORDS_ORDER], expected_q1[NWORDS_ORDER], expected_p2[NWORDS_ORDER];
            digit_t expected_q2[NWORDS_ORDER];

            printf("%s layout=%s result=FAIL stage=reconstruction\n",
                   label,
                   layouts[i] == TATE_LADDER_8X ? "8x" : "4x2x");
            order_sub(expected_p1, order, 7);
            order_sub(expected_q1, order, 17);
            order_sub(expected_p2, order, 103);
            order_sub(expected_q2, order, 409);
            scalar_dump("expected_p1", expected_p1);
            scalar_dump("got_p1", p1);
            scalar_dump("expected_q1", expected_q1);
            scalar_dump("got_q1", q1);
            scalar_dump("expected_p2", expected_p2);
            scalar_dump("got_p2", p2);
            scalar_dump("expected_q2", expected_q2);
            scalar_dump("got_q2", q2);
            return 0;
        }
    }

    printf("%s result=PASS\n", label);
    return 1;
}

#endif
#endif

static int
test_dlog(void)
{
    int ok = dlog_one_mask();
    ok &= dlog_roots();
    ok &= dlog_direct(0);
    ok &= dlog_direct(1);
    ec_curve_t curve = CURVE_E0;
    ec_basis_t basis35;
#if POKE_TEST_LEVEL == 5
    const digit_t cofactor[NWORDS_ORDER] = {547};
#else
    const digit_t cofactor[NWORDS_ORDER] = {p_cofactor_for_235fgh[0]};
#endif
    ec_mul(&basis35.P, &curve, cofactor, &BASIS_ODD_PLUS.P);
    ec_mul(&basis35.Q, &curve, cofactor, &BASIS_ODD_PLUS.Q);
    ec_mul(&basis35.PmQ, &curve, cofactor, &BASIS_ODD_PLUS.PmQ);
    ok &= dlog_run_case("weil5 parallel", &BASIS_C,
                       ec_dlog_weil_5, ec_dlog_weil_5_pairing_parallel);
    ok &= dlog_run_case("weil35 parallel", &basis35,
                       ec_dlog_weil_35, ec_dlog_weil_35_pairing_parallel);
    ok &= dlog_native("weil5 native", &BASIS_C,
              ec_dlog_weil_5_pairing_parallel, ec_dlog_weil_5_pairing_parallel_51, 0);
    ok &= dlog_native("weil35 native", &basis35,
              ec_dlog_weil_35_pairing_parallel, ec_dlog_weil_35_pairing_parallel_51, 0);
    ok &= dlog_native("weil35 native raw", &basis35,
              ec_dlog_weil_35_pairing_parallel, ec_dlog_weil_35_pairing_parallel_51, 1);
#if !defined(POKE_TEST_RADIX52) && (POKE_TEST_LEVEL == 1 || POKE_TEST_LEVEL == 3)
    ok &= dlog_tate("tate5 native", FIVEpF, true);
    ok &= dlog_tate("tate35 native", THREE_FIVE_pF, false);
#endif
    return !ok;
}

enum {
    XDBLMUL_SMALL_BITS = POWER_OF_2,
    XDBLMUL_PROTOCOL_BITS = THREE_FIVE_bitlen
};

static void
xdbmul_small(ec_point_t *dst,
                      const ec_point_t *P,
                      const digit_t *k,
                      const ec_point_t *Q,
                      const digit_t *l,
                      const ec_point_t *PmQ)
{
    const digit_t bitk = k[0] & 1u, bitl = l[0] & 1u;

    if (bitk == 0 && bitl == 0) {
        ec_point_init(dst);
    } else if (bitk == 1 && bitl == 0) {
        *dst = *P;
    } else if (bitk == 0 && bitl == 1) {
        *dst = *Q;
    } else {
        *dst = *PmQ;
    }
}

static void
xdbmul2_fixture(ec_point_t P[2],
               ec_point_t Q[2],
               ec_point_t PmQ[2],
               ec_point_51t P51[2],
               ec_point_51t Q51[2],
               ec_point_51t PmQ51[2],
               fp2_vec_t A24plus[2],
               fp2_vec_t C24[2],
               ec_curve_t curve[2])
{
    ec_point_t A24;

    for (int lane = 0; lane < 2; lane++) {
        curve[lane] = CURVE_E0;
        AC_to_A24(&A24, &curve[lane]);
        fp2_from64(&A24plus[lane], &A24.x);
        fp2_from64(&C24[lane], &A24.z);
    }

    P[0] = BASIS_EVEN.P;
    Q[0] = BASIS_EVEN.Q;
    PmQ[0] = BASIS_EVEN.PmQ;
    P[1] = BASIS_C.P;
    Q[1] = BASIS_C.Q;
    PmQ[1] = BASIS_C.PmQ;

    for (int lane = 0; lane < 2; lane++) {
        ec64to51(&P51[lane], &P[lane]);
        ec64to51(&Q51[lane], &Q[lane]);
        ec64to51(&PmQ51[lane], &PmQ[lane]);
    }
}

static int
xdbmul1_check(const char *name,
             const digit_t k[NWORDS_ORDER],
             const digit_t l[NWORDS_ORDER],
             unsigned kbits)
{
    ec_curve_t curve[2];
    ec_point_t P[2], Q[2], PmQ[2], scalar_R, vector_R64;
#ifndef POKE_TEST_RADIX52
    ec_point_51t P_vec[2], Q51[2], PmQ51[2], vector_R51;
#else
    ec_point_51t P51[2], Q51[2], PmQ51[2], vector_R51;
#endif
    fp2_vec_t A24plus[2], C24[2];
    xdbmul_1x4x2x1w_package_t pack;

#ifndef POKE_TEST_RADIX52
    xdbmul2_fixture(P, Q, PmQ, P_vec, Q51, PmQ51, A24plus, C24, curve);
#else
    xdbmul2_fixture(P, Q, PmQ, P51, Q51, PmQ51, A24plus, C24, curve);
#endif
    if (kbits == 1) {
        xdbmul_small(&scalar_R, &P[0], k, &Q[0], l, &PmQ[0]);
    } else if (!xDBLMUL_bounded(&scalar_R, &P[0], k, &Q[0], l, &PmQ[0], &curve[0], (int)kbits)) {
        printf("1x4 %s: scalar oracle rejected input\n", name);
        return 0;
    }
#ifndef POKE_TEST_RADIX52
    if (!xDBLMUL_1x4x2x1w_prepare(&pack, &P_vec[0], k, &Q51[0], l,
#else
    if (!xDBLMUL_1x4x2x1w_prepare(&pack, &P51[0], k, &Q51[0], l,
#endif
                                  &PmQ51[0], kbits, &A24plus[0], &C24[0])) {
        printf("1x4 %s: prepare rejected input\n", name);
        return 0;
    }
    if (!xDBLMUL_1x4x2x1w(&vector_R51, &pack)) {
        printf("1x4 %s: vector rejected input\n", name);
        return 0;
    }

#ifndef POKE_TEST_RADIX52
    {
        const uint64_t *v[4] = { vector_R51.X.re, vector_R51.X.im, vector_R51.Z.re, vector_R51.Z.im };
        for (int c = 0; c < 4; c++) {
            int less = 0, greater = 0;
            for (int i = FP51_LIMBS - 1; i >= 0; i--) {
                if (v[c][i] > FP51_MASK) {
                    printf("xDBLMUL %s: uncarried output\n", name);
                    return 0;
                }
                if (!less && !greater) {
                    less = v[c][i] < P51[i];
                    greater = v[c][i] > P51[i];
                }
            }
            if (!less) {
                printf("xDBLMUL %s: noncanonical output\n", name);
                return 0;
            }
        }
    }
#endif
    ec51to64(&vector_R64, &vector_R51);
    if (!ec_is_equal(&scalar_R, &vector_R64)) {
        printf("1x4 %s: mismatch\n", name);
        return 0;
    }

    return 1;
}

static int
xdbmul2_check(const char *name,
             const digit_t k[2][NWORDS_ORDER],
             const digit_t l[2][NWORDS_ORDER],
             const unsigned kbits[2])
{
    ec_curve_t curve[2];
    ec_point_t P[2], Q[2], PmQ[2], scalar_R[2], vector_R64[2];
#ifndef POKE_TEST_RADIX52
    ec_point_51t P_vec[2], Q51[2], PmQ51[2], vector_R51[2];
    ec_point_51t P_norm[2], Q_norm[2], PpQ_norm[2], PmQ_norm[2];
    fp2_vec_t A24plus[2], C24[2], A_affine[2];

    xdbmul2_fixture(P, Q, PmQ, P_vec, Q51, PmQ51, A24plus, C24, curve);
#else
    ec_point_51t P51[2], Q51[2], PmQ51[2], vector_R51[2];
    ec_point_51t P_norm[2], Q_norm[2], PpQ_norm[2], PmQ_norm[2];
    fp2_vec_t A24plus[2], C24[2], A_affine[2];

    xdbmul2_fixture(P, Q, PmQ, P51, Q51, PmQ51, A24plus, C24, curve);
#endif
    for (int lane = 0; lane < 2; lane++) {
        if (kbits[lane] == 1) {
            xdbmul_small(&scalar_R[lane], &P[lane], k[lane], &Q[lane],
                                  l[lane], &PmQ[lane]);
        } else if (!xDBLMUL_bounded(&scalar_R[lane], &P[lane], k[lane], &Q[lane], l[lane],
                                    &PmQ[lane], &curve[lane], (int)kbits[lane])) {
            printf("2x4 %s lane %d: scalar oracle rejected input\n", name, lane);
            return 0;
        }
    }
    if (!xDBLMUL_2x4x1x1w_prepare(P_norm, Q_norm, PpQ_norm, PmQ_norm, A_affine,
#ifndef POKE_TEST_RADIX52
                                      P_vec, Q51, PmQ51, A24plus, C24)) {
        printf("2x4 %s: prepare rejected input\n", name);
        return 0;
    }
    if (!xDBLMUL_2x4x1x1w(vector_R51, P_norm, k, Q_norm, l, PpQ_norm,
#else
                                      P51, Q51, PmQ51, A24plus, C24)) {
        printf("2x4 %s: prepare rejected input\n", name);
        return 0;
    }
    if (!xDBLMUL_2x4x1x1w(vector_R51, P_norm, k, Q_norm, l, PpQ_norm,
#endif
                          PmQ_norm, kbits, A_affine)) {
        printf("2x4 %s: vector rejected input\n", name);
        return 0;
    }

    for (int lane = 0; lane < 2; lane++) {
#ifndef POKE_TEST_RADIX52
        {
            const uint64_t *v[4] = { vector_R51[lane].X.re, vector_R51[lane].X.im,
                                     vector_R51[lane].Z.re, vector_R51[lane].Z.im };
            for (int c = 0; c < 4; c++) {
                int less = 0, greater = 0;
                for (int i = FP51_LIMBS - 1; i >= 0; i--) {
                    if (v[c][i] > FP51_MASK) {
                        printf("xDBLMUL %s: uncarried output\n", name);
                        return 0;
                    }
                    if (!less && !greater) {
                        less = v[c][i] < P51[i];
                        greater = v[c][i] > P51[i];
                    }
                }
                if (!less) {
                    printf("xDBLMUL %s: noncanonical output\n", name);
                    return 0;
                }
            }
        }
#endif
        ec51to64(&vector_R64[lane], &vector_R51[lane]);
        if (!ec_is_equal(&scalar_R[lane], &vector_R64[lane])) {
            printf("2x4 %s lane %d: mismatch\n", name, lane);
            return 0;
        }
    }

    return 1;
}

static int
xdbmul2_edges(void)
{
    digit_t k[2][NWORDS_ORDER], l[2][NWORDS_ORDER];
    unsigned kbits[2] = { XDBLMUL_SMALL_BITS, XDBLMUL_SMALL_BITS };
#ifndef POKE_TEST_RADIX52

    /* Force either xADD output coordinate to zero, in every packed point.
     * P=Q gives Z=0; (X_Q:Z_Q)=(Z_P:X_P) gives X=0. Inputs are nonzero. */
    for (unsigned coord = 0; coord < 2; coord++) {
        for (unsigned bad = 0; bad < 4; bad++) {
            ec_curve_t curve[2];
            ec_point_t P[2], Q[2], D[2], exceptional;
            ec_point_51t pv[4], qv[4], dv[4], out[4];
            ec_point_51t pn[2], qn[2], sn[2], dn[2];
            fp2_vec_t a[4], c[4], affine[2];
            digit_t km[4][NWORDS_ORDER] = {{0}}, lm[4][NWORDS_ORDER] = {{0}};
            xdbmul_1x4x2x1w_package_t pack;

            xdbmul2_fixture(P, Q, D, pv, qv, dv, a, c, curve);
            for (unsigned lane = 0; lane < 4; lane++) {
                if (lane >= 2) {
                    pv[lane] = pv[lane - 2]; qv[lane] = qv[lane - 2];
                    dv[lane] = dv[lane - 2];
                    a[lane] = a[lane - 2]; c[lane] = c[lane - 2];
                }
                km[lane][0] = 2; lm[lane][0] = 4;
            }
            exceptional = P[bad % 2];
            if (coord == 0) {
                exceptional.x = P[bad % 2].z;
                exceptional.z = P[bad % 2].x;
            }
            ec64to51(&qv[bad], &exceptional);
            if (xDBLMUL_1x4x2x1w_prepare(&pack, &pv[bad], km[bad],
                                         &qv[bad], lm[bad], &dv[bad], 8,
                                         &a[bad], &c[bad]) ||
                xDBLMUL_2x4x1x1w_prepare(pn, qn, sn, dn, affine,
                                         &pv[bad & 2u], &qv[bad & 2u],
                                         &dv[bad & 2u], &a[bad & 2u], &c[bad & 2u]) ||
                xDBLMUL_4x1x2x1w(out, pv, km, qv, lm, dv, 8, a, c)) {
                printf("FAIL (xADD zero coordinate=%u point=%u)\n", coord, bad);
                return 0;
            }
        }
    }
#endif

    memset(k[0], 0, NWORDS_ORDER * sizeof(digit_t)); (k[0])[0] = 2;
    memset(l[0], 0, NWORDS_ORDER * sizeof(digit_t)); (l[0])[0] = 4;
    memset(k[1], 0, NWORDS_ORDER * sizeof(digit_t)); (k[1])[0] = 7;
    memset(l[1], 0, NWORDS_ORDER * sizeof(digit_t)); (l[1])[0] = 5;

    if (!xdbmul1_check("both-even", k[0], l[0], XDBLMUL_SMALL_BITS)) {
        return 0;
    }
    if (!xdbmul1_check("both-odd", k[1], l[1], XDBLMUL_SMALL_BITS)) {
        return 0;
    }
    if (!xdbmul2_check("parity-mix", k, l, kbits)) {
        return 0;
    }

#ifndef POKE_TEST_RADIX52
    /* Opposite lane patterns exercise q, next_b1, and both difference selectors
     * across word boundaries and at the first/last recoded bits. */
    const digit_t patterns[4] = { UINT64_C(0), UINT64_MAX,
                                 UINT64_C(0xaaaaaaaaaaaaaaaa), UINT64_C(0x5555555555555555) };
    kbits[0] = kbits[1] = XDBLMUL_PROTOCOL_BITS;
    for (unsigned a = 0; a < 4; a++) {
        for (unsigned b = 0; b < 4; b++) {
            for (unsigned lane = 0; lane < 2; lane++) {
                for (unsigned w = 0; w < NWORDS_ORDER; w++) {
                    k[lane][w] = patterns[a ^ (3 * lane)];
                    l[lane][w] = patterns[b ^ (3 * lane)];
                }
                scalar_mask(k[lane], XDBLMUL_PROTOCOL_BITS);
                scalar_mask(l[lane], XDBLMUL_PROTOCOL_BITS);
                k[lane][0] |= 2;
                l[lane][0] |= 2;
                if (!xdbmul1_check("routing-pattern", k[lane], l[lane], XDBLMUL_PROTOCOL_BITS)) {
                    return 0;
                }
            }
            if (!xdbmul2_check("routing-pattern", k, l, kbits)) {
                return 0;
            }
        }
    }

#endif
    kbits[0] = 1;
    kbits[1] = 1;
    memset(k[0], 0, NWORDS_ORDER * sizeof(digit_t)); (k[0])[0] = 0;
    memset(l[0], 0, NWORDS_ORDER * sizeof(digit_t)); (l[0])[0] = 1;
    memset(k[1], 0, NWORDS_ORDER * sizeof(digit_t)); (k[1])[0] = 1;
    memset(l[1], 0, NWORDS_ORDER * sizeof(digit_t)); (l[1])[0] = 1;

    if (!xdbmul1_check("kbits1", k[0], l[0], 1)) {
        return 0;
    }
    return xdbmul2_check("kbits1", k, l, kbits);
}

static int
xdbmul2_random(unsigned loops, unsigned bits, const char *name)
{
    digit_t k[2][NWORDS_ORDER], l[2][NWORDS_ORDER];
    unsigned kbits[2] = { bits, bits };

    for (unsigned round = 0; round < loops; round++) {
        for (int lane = 0; lane < 2; lane++) {
            randombytes((unsigned char *)k[lane], sizeof(k[lane]));
            randombytes((unsigned char *)l[lane], sizeof(l[lane]));
            scalar_mask(k[lane], bits);
            scalar_mask(l[lane], bits);
            k[lane][0] |= 2;
            l[lane][0] |= 2;
        }

        if (!xdbmul1_check(name, k[0], l[0], bits)) {
            printf("1x4 %s round %u failed\n", name, round);
            return 0;
        }
        if (!xdbmul2_check(name, k, l, kbits)) {
            printf("2x4 %s round %u failed\n", name, round);
            return 0;
        }
    }

    return 1;
}

static int
test_xdbmul2(unsigned loops)
{
    unsigned protocol_loops;

    protocol_loops = (loops < 3) ? loops : 3;

    if (!xdbmul2_edges()) {
        return 1;
    }
    if (!xdbmul2_random(loops, XDBLMUL_SMALL_BITS, "random")) {
        return 1;
    }
    if (!xdbmul2_random(protocol_loops, XDBLMUL_PROTOCOL_BITS, "three-five-width")) {
        return 1;
    }

    printf("xDBLMUL_1x4x2x1w / xDBLMUL_2x4x1x1w correctness: PASS (%u random rounds, %u protocol-width rounds)\n",
           loops, protocol_loops);
    return 0;
}

#ifndef POKE_TEST_RADIX52
#include <gmp.h>

static int
xdbmul4_range(const vfp2_t *a)
{
    mpz_t p, value;
    uint64_t limbs[FP51_LIMBS];
    int ok = 1;
    mpz_inits(p, value, NULL);
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        mpz_mul_2exp(p, p, 51);
        mpz_add_ui(p, p, P51[i]);
    }
    mpz_mul_2exp(p, p, 1);
    for (int component = 0; component < 2; component++) {
        const fp8_t *v = component ? &a->im : &a->re;
        for (int lane = 0; lane < 8; lane++) {
            get_channel_8x1w(limbs, v, lane);
            mpz_set_ui(value, 0);
            for (int i = FP51_LIMBS - 1; i >= 0; i--) {
                ok &= limbs[i] <= ((UINT64_C(1) << 51) - 1);
                mpz_mul_2exp(value, value, 51);
                mpz_add_ui(value, value, limbs[i]);
            }
            ok &= mpz_cmp(value, p) < 0;
        }
    }
    mpz_clears(p, value, NULL);
    return ok;
}

// Raw Montgomery representatives at both sides of p and the [2p] boundary.
static int
xdbmul4_boundaries(void)
{
    mpz_t prime, values[7], word;
    ec_point_51t raw[4][4], output[4];
    vfp2_t packed[4], result;
    mpz_inits(prime, word, NULL);
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        mpz_mul_2exp(prime, prime, 51);
        mpz_add_ui(prime, prime, P51[i]);
    }
    for (int i = 0; i < 7; i++) mpz_init(values[i]);
    mpz_set_ui(values[0], 0);
    mpz_set_ui(values[1], 1);
    mpz_sub_ui(values[2], prime, 1);
    mpz_set(values[3], prime);
    mpz_add_ui(values[4], prime, 1);
    mpz_mul_2exp(values[5], prime, 1);
    mpz_sub_ui(values[5], values[5], 2);
    mpz_add_ui(values[6], values[5], 1);

    for (int round = 0; round < 8; round++) {
        for (int input = 0; input < 4; input++) {
            for (int lane = 0; lane < 4; lane++) {
                uint64_t *parts[4] = { raw[input][lane].X.re, raw[input][lane].X.im,
                                       raw[input][lane].Z.re, raw[input][lane].Z.im };
                for (int component = 0; component < 4; component++) {
                    mpz_set(word, values[(round + input + lane + component) % 7]);
                    for (int limb = 0; limb < FP51_LIMBS; limb++) {
                        parts[component][limb] = mpz_get_ui(word) & FP51_MASK;
                        mpz_tdiv_q_2exp(word, word, 51);
                    }
                }
            }
            point_pack4(&packed[input], raw[input]);
        }
        if (round == 7) {
            ec_point_t points[3][4];
            const ec_point_t AC = { CURVE_E0.A, CURVE_E0.C };
            points[0][0] = BASIS_EVEN.P; points[1][0] = BASIS_EVEN.Q; points[2][0] = BASIS_EVEN.PmQ;
            points[0][1] = BASIS_C.P; points[1][1] = BASIS_C.Q; points[2][1] = BASIS_C.PmQ;
            for (int input = 0; input < 3; input++) {
                xDBL(&points[input][2], &points[input][0], &AC);
                xDBL(&points[input][3], &points[input][1], &AC);
                for (int lane = 0; lane < 4; lane++) ec64to51(&raw[input][lane], &points[input][lane]);
                point_pack4(&packed[input], raw[input]);
            }
        }
        // Input 3 supplies (A+2C,4C). Test formulas even for arbitrary coordinates.
        for (int operation = 0; operation < 2; operation++) {
            for (int alias = -1; alias < (operation ? 2 : 3); alias++) {
                vfp2_t inputs[4];
                memcpy(inputs, packed, sizeof(inputs));
                int dst_slot = alias < 0 ? -1 : (operation && alias == 1 ? 3 : alias);
                vfp2_t *dst = dst_slot < 0 ? &result : &inputs[dst_slot];
                if (operation) xDBL_4x2x1x1w(dst, &inputs[0], &inputs[3]);
                else xADD_4x2x1x1w(dst, &inputs[0], &inputs[1], &inputs[2]);
                if (!xdbmul4_range(dst)) {
                    printf("packed formula range failure round=%d op=%d alias=%d\n",
                           round, operation, alias);
                    goto fail;
                }
                eval_unpack4(output, dst);
                for (int lane = 0; lane < 4; lane++) {
                    ec_point_t P, Q, D, A24, expected, actual;
                    ec51to64(&P, &raw[0][lane]);
                    ec51to64(&Q, &raw[1][lane]);
                    ec51to64(&D, &raw[2][lane]);
                    ec51to64(&A24, &raw[3][lane]);
                    ec51to64(&actual, &output[lane]);
                    if (operation) xDBL_A24(&expected, &P, &A24);
                    else xADD(&expected, &P, &Q, &D);
                    if (!fp2_is_equal(&expected.x, &actual.x) ||
                        !fp2_is_equal(&expected.z, &actual.z)) {
                        printf("packed formula oracle failure round=%d op=%d lane=%d alias=%d\n",
                               round, operation, lane, alias);
                        goto fail;
                    }
                }
            }
        }
#if POKE_TEST_LEVEL == 5
        /* The independent four-way xADD keeps M and S8 outputs above 2p
         * until its final multiplication. Exercise every input lane with
         * noncanonical representatives and exact P/Q output aliasing. */
        for (int alias = -1; alias < 2; alias++) {
            fp8_t px[3], pz[3], rx, rz;
            for (int input = 0; input < 3; input++) {
                for (int limb = 0; limb < FP51_LIMBS; limb++) {
                    uint64_t x[8], z[8];
                    for (int lane = 0; lane < 4; lane++) {
                        x[2 * lane] = raw[input][lane].X.re[limb];
                        x[2 * lane + 1] = raw[input][lane].X.im[limb];
                        z[2 * lane] = raw[input][lane].Z.re[limb];
                        z[2 * lane + 1] = raw[input][lane].Z.im[limb];
                    }
                    memcpy(&px[input].limb[limb], x, sizeof(x));
                    memcpy(&pz[input].limb[limb], z, sizeof(z));
                }
            }
            fp8_t *dst_x = alias < 0 ? &rx : &px[alias];
            fp8_t *dst_z = alias < 0 ? &rz : &pz[alias];
            xADD_4x1x2x1w(dst_x, dst_z, &px[0], &pz[0], &px[1], &pz[1], &px[2], &pz[2]);
            result.re = *dst_x;
            result.im = *dst_z;
            if (!xdbmul4_range(&result)) {
                printf("four-way xADD range failure round=%d alias=%d\n", round, alias);
                goto fail;
            }
            for (int lane = 0; lane < 4; lane++) {
                ec_point_t P, Q, D, expected, actual;
                get_channel_8x1w(output[lane].X.re, dst_x, 2 * lane);
                get_channel_8x1w(output[lane].X.im, dst_x, 2 * lane + 1);
                get_channel_8x1w(output[lane].Z.re, dst_z, 2 * lane);
                get_channel_8x1w(output[lane].Z.im, dst_z, 2 * lane + 1);
                ec51to64(&P, &raw[0][lane]);
                ec51to64(&Q, &raw[1][lane]);
                ec51to64(&D, &raw[2][lane]);
                ec51to64(&actual, &output[lane]);
                xADD(&expected, &P, &Q, &D);
                if (!fp2_is_equal(&expected.x, &actual.x) ||
                    !fp2_is_equal(&expected.z, &actual.z)) {
                    printf("four-way xADD oracle failure round=%d lane=%d alias=%d\n",
                           round, lane, alias);
                    goto fail;
                }
            }
        }
#endif
    }
    for (int i = 0; i < 7; i++) mpz_clear(values[i]);
    mpz_clears(prime, word, NULL);
    return 1;
fail:
    for (int i = 0; i < 7; i++) mpz_clear(values[i]);
    mpz_clears(prime, word, NULL);
    return 0;
}

static void
xdbmul4_add_p(vfp2_t *a)
{
    for (int component = 0; component < 2; component++) {
        fp8_t *v = component ? &a->im : &a->re;
        __m512i carry = VZERO;
        for (int i = 0; i < FP51_LIMBS; i++) {
            __m512i sum = VADD(VADD(v->limb[i], VSET1(P51[i])), carry);
            carry = VSRA(sum, 51);
            v->limb[i] = VAND(sum, VSET1((UINT64_C(1) << 51) - 1));
        }
    }
}

#endif
enum {
    XDBLMUL4_LANES = 4,
    XDBLMUL4_BITS = POWER_OF_2
};

static int
xdbmul4_fixture(ec_point_t P[XDBLMUL4_LANES],
                ec_point_t Q[XDBLMUL4_LANES],
                ec_point_t PmQ[XDBLMUL4_LANES],
#ifndef POKE_TEST_RADIX52
                ec_point_51t points_P51[XDBLMUL4_LANES],
#else
                ec_point_51t points_P51[XDBLMUL4_LANES],
#endif
                ec_point_51t Q51[XDBLMUL4_LANES],
                ec_point_51t PmQ51[XDBLMUL4_LANES],
                fp2_vec_t A24plus[XDBLMUL4_LANES],
                fp2_vec_t C24[XDBLMUL4_LANES],
                ec_curve_t curve[XDBLMUL4_LANES])
{
    ec_point_t A24;

    for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
        curve[lane] = CURVE_E0;
        AC_to_A24(&A24, &curve[lane]);
        fp2_from64(&A24plus[lane], &A24.x);
        fp2_from64(&C24[lane], &A24.z);
    }

    P[0] = BASIS_EVEN.P;
    Q[0] = BASIS_EVEN.Q;
    PmQ[0] = BASIS_EVEN.PmQ;
    P[1] = BASIS_EVEN.Q;
    Q[1] = BASIS_EVEN.P;
    PmQ[1] = BASIS_EVEN.PmQ;
    P[2] = BASIS_C.P;
    Q[2] = BASIS_C.Q;
    PmQ[2] = BASIS_C.PmQ;
    P[3] = BASIS_C.Q;
    Q[3] = BASIS_C.P;
    PmQ[3] = BASIS_C.PmQ;

    for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
#ifndef POKE_TEST_RADIX52
        ec64to51(&points_P51[lane], &P[lane]);
#else
        ec64to51(&points_P51[lane], &P[lane]);
#endif
        ec64to51(&Q51[lane], &Q[lane]);
        ec64to51(&PmQ51[lane], &PmQ[lane]);
    }

    return 1;
}

#ifndef POKE_TEST_RADIX52
static int
xdbmul4_check(const char *name,
         digit_t k[XDBLMUL4_LANES][NWORDS_ORDER],
         digit_t l[XDBLMUL4_LANES][NWORDS_ORDER],
         unsigned kbits)
{
    ec_curve_t curve[XDBLMUL4_LANES];
    ec_point_t P[XDBLMUL4_LANES], Q[XDBLMUL4_LANES], PmQ[XDBLMUL4_LANES];
    ec_point_t scalar_R[XDBLMUL4_LANES], vector_R64[XDBLMUL4_LANES], packed_R64[XDBLMUL4_LANES];
    ec_point_51t points_P51[XDBLMUL4_LANES], Q51[XDBLMUL4_LANES], PmQ51[XDBLMUL4_LANES];
    ec_point_51t vector_R51[XDBLMUL4_LANES], packed_R51[XDBLMUL4_LANES], A24_51[XDBLMUL4_LANES];
    fp2_vec_t A24plus[XDBLMUL4_LANES], C24[XDBLMUL4_LANES];
    vfp2_t vP, vQ, vxPQ, vA24plus_C24, vS;

    xdbmul4_fixture(P, Q, PmQ, points_P51, Q51, PmQ51, A24plus, C24, curve);
    if (strcmp(name, "mixed-curves") == 0) {
        ec_isog_odd_t phi;
        ec_curve_t image;
        ec_point_t points[12];
        phi.curve = CURVE_E0;
        phi.ker_plus = BASIS_THREE.P;
        ec_set_zero(&phi.ker_minus);
        for (int i = 0; i < P_LEN + M_LEN; i++) phi.degree[i] = 0;
        phi.degree[0] = POWER_OF_3;
        for (int lane = 0; lane < 4; lane++) {
            points[3*lane] = P[lane];
            points[3*lane+1] = Q[lane];
            points[3*lane+2] = PmQ[lane];
        }
        ec_eval_three(&image, &phi, points, 12);
        if (fp2_is_zero(&image.A)) return 0;
        for (int lane = 1; lane < 4; lane += 2) {
            ec_point_t A24;
            P[lane] = points[3*lane];
            Q[lane] = points[3*lane+1];
            PmQ[lane] = points[3*lane+2];
            curve[lane] = image;
            ec_curve_normalize_A24(&curve[lane]); // scalar biladder requires cached affine A24.
            ec64to51(&points_P51[lane], &P[lane]);
            ec64to51(&Q51[lane], &Q[lane]);
            ec64to51(&PmQ51[lane], &PmQ[lane]);
            AC_to_A24(&A24, &curve[lane]);
            fp2_from64(&A24plus[lane], &A24.x);
            fp2_from64(&C24[lane], &A24.z);
        }
    }

    for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
        if (!xDBLMUL_bounded(&scalar_R[lane], &P[lane], k[lane], &Q[lane], l[lane],
                             &PmQ[lane], &curve[lane], (int)kbits)) {
            printf("case %s lane %d: scalar oracle rejected input\n", name, lane);
            return 0;
        }
    }

    if (!xDBLMUL_4x1x2x1w(vector_R51, points_P51, k, Q51, l, PmQ51, kbits, A24plus, C24)) {
        printf("case %s: vector xDBLMUL_4x rejected input\n", name);
        return 0;
    }

    for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
        A24_51[lane].X = A24plus[lane];
        A24_51[lane].Z = C24[lane];
    }
    point_pack4(&vP, points_P51);
    point_pack4(&vQ, Q51);
    point_pack4(&vxPQ, PmQ51);
    point_pack4(&vA24plus_C24, A24_51);
    xDBLMUL_4x2x1x1w(&vS, &vP, k, &vQ, l, &vxPQ, kbits, &vA24plus_C24);
    eval_unpack4(packed_R51, &vS);
    if (!xdbmul4_range(&vS)) {
        printf("case %s: packed output exceeds carried [2p] contract\n", name);
        return 0;
    }

    for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
        ec51to64(&vector_R64[lane], &vector_R51[lane]);
        if (!ec_is_equal(&scalar_R[lane], &vector_R64[lane])) {
            printf("case %s lane %d: mismatch\n", name, lane);
            return 0;
        }
        ec51to64(&packed_R64[lane], &packed_R51[lane]);
        if (!ec_is_equal(&scalar_R[lane], &packed_R64[lane])) {
            printf("case %s packed lane %d: mismatch\n", name, lane);
            return 0;
        }
    }

    for (int alias = 0; alias < 4; alias++) {
        vfp2_t pp = vP, qq = vQ, dd = vxPQ, aa = vA24plus_C24;
        vfp2_t *dst = alias == 0 ? &pp : (alias == 1 ? &qq : (alias == 2 ? &dd : &aa));
        xDBLMUL_4x2x1x1w(dst, &pp, k, &qq, l, &dd, kbits, &aa);
        eval_unpack4(packed_R51, dst);
        if (!xdbmul4_range(dst)) return 0;
        for (int lane = 0; lane < 4; lane++) {
            ec51to64(&packed_R64[lane], &packed_R51[lane]);
            if (!ec_is_equal(&scalar_R[lane], &packed_R64[lane])) {
                printf("case %s alias %d lane %d: mismatch\n", name, alias, lane);
                return 0;
            }
        }
    }
    fp_condsub_8x1w(&vP.re, &vP.re, P51);
    fp_condsub_8x1w(&vP.im, &vP.im, P51);
    fp_condsub_8x1w(&vQ.re, &vQ.re, P51);
    fp_condsub_8x1w(&vQ.im, &vQ.im, P51);
    fp_condsub_8x1w(&vxPQ.re, &vxPQ.re, P51);
    fp_condsub_8x1w(&vxPQ.im, &vxPQ.im, P51);
    fp_condsub_8x1w(&vA24plus_C24.re, &vA24plus_C24.re, P51);
    fp_condsub_8x1w(&vA24plus_C24.im, &vA24plus_C24.im, P51);
    xdbmul4_add_p(&vP); xdbmul4_add_p(&vQ);
    xdbmul4_add_p(&vxPQ); xdbmul4_add_p(&vA24plus_C24);
    xDBLMUL_4x2x1x1w(&vS, &vP, k, &vQ, l, &vxPQ, kbits, &vA24plus_C24);
    eval_unpack4(packed_R51, &vS);
    if (!xdbmul4_range(&vS)) return 0;
    for (int lane = 0; lane < 4; lane++) {
        ec51to64(&packed_R64[lane], &packed_R51[lane]);
        if (!ec_is_equal(&scalar_R[lane], &packed_R64[lane])) {
            printf("case %s lazy lane %d: mismatch\n", name, lane);
            return 0;
        }
    }
    return 1;
}
#else
static int
xdbmul4_check(const char *name,
         digit_t k[XDBLMUL4_LANES][NWORDS_ORDER],
         digit_t l[XDBLMUL4_LANES][NWORDS_ORDER],
         unsigned kbits)
{
    ec_curve_t curve[XDBLMUL4_LANES];
    ec_point_t P[XDBLMUL4_LANES], Q[XDBLMUL4_LANES], PmQ[XDBLMUL4_LANES];
    ec_point_t scalar_R[XDBLMUL4_LANES], vector_R64[XDBLMUL4_LANES];
    ec_point_51t P51[XDBLMUL4_LANES], Q51[XDBLMUL4_LANES], PmQ51[XDBLMUL4_LANES];
    ec_point_51t vector_R51[XDBLMUL4_LANES];
    fp2_vec_t A24plus[XDBLMUL4_LANES], C24[XDBLMUL4_LANES];

    xdbmul4_fixture(P, Q, PmQ, P51, Q51, PmQ51, A24plus, C24, curve);

    for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
        if (!xDBLMUL_bounded(&scalar_R[lane], &P[lane], k[lane], &Q[lane], l[lane],
                             &PmQ[lane], &curve[lane], (int)kbits)) {
            printf("case %s lane %d: scalar oracle rejected input\n", name, lane);
            return 0;
        }
    }

    if (!xDBLMUL_4x1x2x1w(vector_R51, P51, k, Q51, l, PmQ51, kbits, A24plus, C24)) {
        printf("case %s: vector xDBLMUL_4x rejected input\n", name);
        return 0;
    }

    for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
        ec51to64(&vector_R64[lane], &vector_R51[lane]);
        if (!ec_is_equal(&scalar_R[lane], &vector_R64[lane])) {
            printf("case %s lane %d: mismatch\n", name, lane);
            return 0;
        }
    }

    return 1;
}
#endif

static int
xdbmul4_parity(void)
{
    digit_t k[XDBLMUL4_LANES][NWORDS_ORDER], l[XDBLMUL4_LANES][NWORDS_ORDER];

    memset(k[0], 0, NWORDS_ORDER * sizeof(digit_t)); (k[0])[0] = 2;
    memset(l[0], 0, NWORDS_ORDER * sizeof(digit_t)); (l[0])[0] = 4;
    memset(k[1], 0, NWORDS_ORDER * sizeof(digit_t)); (k[1])[0] = 2;
    memset(l[1], 0, NWORDS_ORDER * sizeof(digit_t)); (l[1])[0] = 5;
    memset(k[2], 0, NWORDS_ORDER * sizeof(digit_t)); (k[2])[0] = 7;
    memset(l[2], 0, NWORDS_ORDER * sizeof(digit_t)); (l[2])[0] = 4;
    memset(k[3], 0, NWORDS_ORDER * sizeof(digit_t)); (k[3])[0] = 7;
    memset(l[3], 0, NWORDS_ORDER * sizeof(digit_t)); (l[3])[0] = 5;

    return xdbmul4_check("parity-kats", k, l, XDBLMUL4_BITS);
}

static int
xdbmul4_random(unsigned loops)
{
    digit_t k[XDBLMUL4_LANES][NWORDS_ORDER], l[XDBLMUL4_LANES][NWORDS_ORDER];

    for (unsigned round = 0; round < loops; round++) {
        for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
            randombytes((unsigned char *)k[lane], sizeof(k[lane]));
            randombytes((unsigned char *)l[lane], sizeof(l[lane]));
#ifndef POKE_TEST_RADIX52
            scalar_mask(k[lane], THREEpF_bitlen);
            scalar_mask(l[lane], THREEpF_bitlen);
#else
            scalar_mask(k[lane], XDBLMUL4_BITS);
            scalar_mask(l[lane], XDBLMUL4_BITS);
#endif
            k[lane][0] |= 2;
            l[lane][0] |= 2;
        }

#ifndef POKE_TEST_RADIX52
        if (!xdbmul4_check("random-long", k, l, THREEpF_bitlen)) {
            printf("random round %u failed\n", round);
            return 0;
        }
#else
        if (!xdbmul4_check("random", k, l, XDBLMUL4_BITS)) {
            printf("random round %u failed\n", round);
            return 0;
        }
#endif
    }

    return 1;
}

static int
test_xdbmul4(unsigned loops)
{
#ifndef POKE_TEST_RADIX52

    if (!xdbmul4_boundaries()) return 1;
    {
        digit_t k[4][NWORDS_ORDER] = {{0}}, l[4][NWORDS_ORDER] = {{0}};
        k[1][0] = 1; l[2][0] = 1; k[3][0] = 1; l[3][0] = 1;
        if (!xdbmul4_check("zero-and-one-bit", k, l, 1)) return 1;
        for (int lane = 0; lane < 4; lane++) { k[lane][0] = 11+lane; l[lane][0] = 21+lane; }
        if (!xdbmul4_check("mixed-curves", k, l, THREEpF_bitlen)) return 1;
    }
#endif

    if (!xdbmul4_parity()) {
        return 1;
    }

    if (!xdbmul4_random(loops)) {
        return 1;
    }

#ifndef POKE_TEST_RADIX52
    printf("xDBLMUL_4x1x2x1w / xDBLMUL_4x2x1x1w correctness: PASS (%u random rounds)\n", loops);
#else
    printf("xDBLMUL_4x1x2x1w correctness: PASS (%u random rounds)\n", loops);
#endif
    return 0;
}

#define BISCALAR_TEST_BITS POWER_OF_2

static int scalar_check(const digit_t *scalar, int nwords)
{
    const int used_words = (BISCALAR_TEST_BITS + 63) / 64;
    const uint64_t top_mask = UINT64_MAX >> ((64 - (BISCALAR_TEST_BITS % 64)) % 64);
    const uint64_t top_limb = (uint64_t)scalar[used_words - 1];

    if ((top_limb & ~top_mask) != 0) {
        printf("ERROR: Scalar violates %d-bit contract\n", BISCALAR_TEST_BITS);
        printf("  top_limb = 0x%016llx, top_mask = 0x%016llx\n",
               (unsigned long long)top_limb, (unsigned long long)top_mask);
        return 0;
    }
    for (int i = used_words; i < nwords; i++) {
        if (scalar[i] != 0) {
            printf("ERROR: Scalar violates %d-bit contract (word %d is nonzero)\n",
                   BISCALAR_TEST_BITS, i);
            return 0;
        }
    }
    return 1;
}

typedef struct {
    const char *name;
    digit_t k[NWORDS_ORDER], l[NWORDS_ORDER];
    const char *expected_parity;
} biscalar_kat_t;

static biscalar_kat_t kat_vectors[] = {
    // Mixed parity (exactly one even)
    {"mixed_k2_l1", {2}, {1}, "mixed"},
    {"mixed_k1_l2", {1}, {2}, "mixed"},

    // Both odd
    {"bothodd_k1_l1", {1}, {1}, "both-odd"},
    {"bothodd_k3_l3", {3}, {3}, "both-odd"},

    // Both even (non-zero)
    {"botheven_k2_l2", {2}, {2}, "both-even"},
    {"botheven_k6_l4", {6}, {4}, "both-even"},

    // Alternating bits
    {"altbits_A5_5A", {0xAAAAAAAAAAAAAAAAULL},
                       {0x5555555555555555ULL}, "mixed"},

    // Word boundary patterns
    {"wordbound_highlow", {0x8000000000000001ULL},
                           {0x7FFFFFFFFFFFFFFFULL}, "both-odd"},
#ifndef POKE_TEST_RADIX52
#if POKE_TEST_LEVEL == 5

    {"captured_mixed_round1", {0x2fd08a4a8249afc0ULL, 0x61e9263b9c3e7ac8ULL,
                               0x657256babd4a23d2ULL, 0x575640483b2b6277ULL},
                              {0x7c9e61bc90bb4a9dULL, 0x6d5fcfab99f22e34ULL,
                               0x85c565a428accf83ULL, 0x1ccc9eb532d32efcULL}, "mixed"},
    {"captured_topbit_round1", {0x2fd08a4a8249afc0ULL, 0x61e9263b9c3e7ac8ULL,
                                0x657256babd4a23d2ULL, 0xd75640483b2b6277ULL},
                               {0x7c9e61bc90bb4a9dULL, 0x6d5fcfab99f22e34ULL,
                                0x85c565a428accf83ULL, 0x1ccc9eb532d32efcULL}, "mixed"},
    {"captured_even_bothodd_round13", {0xde376f335bd1018dULL, 0x51c032950c8a581eULL,
                                       0xd592bf84bc14feb8ULL, 0x49be2a935329a89dULL},
                                      {0x392b2d1a5a35a0c5ULL, 0xa7cb5858f1844831ULL,
                                       0xe0c8933302f4e14cULL, 0x53b66f52008bbc8aULL}, "both-odd"},
    {"captured_even_mixed_round17", {0x335e9d4f1a5154d5ULL, 0xdc321854e5828318ULL,
                                     0xc12370ab07c2dcd5ULL, 0x7eae47055ce1dc84ULL},
                                    {0xe75c49fbc8cd5866ULL, 0xe9d3785f27022cbaULL,
                                     0xa0e8e52904b06aadULL, 0xa12c79a875f8025fULL}, "mixed"},
    {"captured_even_mixed_round163", {0x56e0042d57bac0ccULL, 0x3c5b806e2bcb356fULL,
                                      0x03ad1142817fdbcaeULL, 0x24d4246e457096c4ULL},
                                     {0x9a094cf1a79a197bULL, 0xc625a1a2328598ceULL,
                                      0xeb0e1871866efd46ULL, 0x94068081ce881dd2ULL}, "mixed"},
#endif
#endif
};

#define NUM_KAT_VECTORS (sizeof(kat_vectors) / sizeof(kat_vectors[0]))

static int
biscalar_check(const biscalar_kat_t *kat, int fixture)
{
    ec_curve_t curve = CURVE_E0;
    ec_point_t A24, P[8], Q[8], D[8], expected, actual;
    ec_point_51t pv[8], qv[8], dv[8], result[8];
    fp2_vec_t a, c;
    digit_t k[8][NWORDS_ORDER] = {{0}}, l[8][NWORDS_ORDER] = {{0}};
    const unsigned bits = fixture ? POWER_OF_2 - 2 : POWER_OF_2;
    const digit_t left[4] = {0x1d, 3, 0xd, 0x15}, right[4] = {0x25, 9, 0x11, 0x19};

    AC_to_A24(&A24, &curve);
    fp2_from64(&a, &A24.x); fp2_from64(&c, &A24.z);
    for (int lane = 0; lane < 8; lane++) {
        const ec_basis_t *basis = lane < 4 ? &BASIS_EVEN : &BASIS_C;
        if (fixture) {
            basis = lane == 0 || lane > 4 ? &BASIS_EVEN :
                    lane == 4 ? &BASIS_C : &BASIS_THREE;
            k[lane][0] = left[lane % 4]; l[lane][0] = right[lane % 4];
        } else if (kat) {
            memcpy(k[lane], kat->k, sizeof(k[lane]));
            memcpy(l[lane], kat->l, sizeof(l[lane]));
#if POKE_TEST_LEVEL == 5
            scalar_mask(k[lane], POWER_OF_2);
            scalar_mask(l[lane], POWER_OF_2);
#endif
        } else {
            randombytes((unsigned char *)k[lane], sizeof(k[lane]));
            randombytes((unsigned char *)l[lane], sizeof(l[lane]));
            scalar_mask(k[lane], POWER_OF_2);
            scalar_mask(l[lane], POWER_OF_2);
            if (!scalar_check(k[lane], NWORDS_ORDER) ||
                !scalar_check(l[lane], NWORDS_ORDER)) return 0;
        }
        P[lane] = basis->P; Q[lane] = basis->Q; D[lane] = basis->PmQ;
        ec64to51(&pv[lane], &P[lane]); ec64to51(&qv[lane], &Q[lane]);
        ec64to51(&dv[lane], &D[lane]);
    }
    if (fixture) {
        /* Slots 0 and 4 consume P+Q; the other slots retain P-Q. */
        ec_point_51t sum[2];
        vxadd_2x4x1x1w(&sum[0], &sum[1], &pv[0], &qv[0], &dv[0],
                       &pv[4], &qv[4], &dv[4]);
        dv[0] = sum[0]; dv[4] = sum[1];
        for (int lane = 0; lane < 8; lane += 4) {
            xADD(&expected, &P[lane], &Q[lane], &D[lane]);
            D[lane] = expected;
            ec51to64(&actual, &dv[lane]);
            if (!point_equal(&actual, &D[lane])) return 0;
        }
    }
    vec_biscalar_8x1w(result, pv, qv, dv, (const uint64_t *)k, (const uint64_t *)l,
                       &a, &c, bits, &a, &c);
    for (int lane = 0; lane < 8; lane++) {
        if (!xDBLMUL_bounded(&expected, &P[lane], k[lane], &Q[lane], l[lane],
                             &D[lane], &curve, bits)) return 0;
        ec51to64(&actual, &result[lane]);
        if (!point_equal(&actual, &expected)) {
            printf("biscalar fixture=%d lane=%d: FAIL\n", fixture, lane);
            scalar_dump("k", k[lane]);
            scalar_dump("l", l[lane]);
            point_dump("scalar", &expected); point_dump("vector", &actual);
            return 0;
        }
    }
    if (kat) {
        const char *parity = (k[0][0] & 1) && (l[0][0] & 1) ? "both-odd" :
                             !(k[0][0] & 1) && !(l[0][0] & 1) ? "both-even" : "mixed";
        if (strcmp(parity, kat->expected_parity)) return 0;
    }
    printf("biscalar %s: PASS\n", kat ? kat->name : fixture ? "mixed-basis slots" : "random scalars");
    return 1;
}

static int
test_biscalar(unsigned loops)
{
    int ok = 1;
    for (size_t i = 0; i < NUM_KAT_VECTORS; i++) ok &= biscalar_check(&kat_vectors[i], 0);
    ok &= biscalar_check(NULL, 1);
    for (unsigned i = 0; i < loops; i++) ok &= biscalar_check(NULL, 0);
    return !ok;
}

#undef BISCALAR_TEST_BITS
#undef NUM_KAT_VECTORS

static int
test_carry(void)
{
    int ok = 1;

    for (unsigned xcase = 0; xcase < 4; xcase++) {
        for (unsigned zcase = 0; zcase < 4; zcase++) {
            ec_point_51t point = { 0 }, got;
            ec_point_t scalar_point, scalar_got;
            fp4_t packed, codomain, coeff;
            fp2_t x2, z2, xz, a, c, factor, tmp;

            point.X.re[0] = xcase & 1;
            point.X.im[0] = xcase >> 1;
            point.Z.re[0] = 1 + (zcase & 1);
            point.Z.im[0] = zcase >> 1;
            ec51to64(&scalar_point, &point);

            /* C24 = -16 X Z^3; A24plus = (3X^2-2XZ-Z^2)(3X+Z)^2. */
            fp2_sqr(&x2, &scalar_point.x);
            fp2_sqr(&z2, &scalar_point.z);
            fp2_mul(&xz, &scalar_point.x, &scalar_point.z);
            fp2_mul(&c, &xz, &z2);
            for (int i = 0; i < 4; i++) {
                fp2_add(&c, &c, &c);
            }
            fp2_neg(&c, &c);
            fp2_add(&a, &x2, &x2);
            fp2_add(&a, &a, &x2);
            fp2_add(&tmp, &xz, &xz);
            fp2_sub(&a, &a, &tmp);
            fp2_sub(&a, &a, &z2);
            fp2_add(&factor, &scalar_point.x, &scalar_point.x);
            fp2_add(&factor, &factor, &scalar_point.x);
            fp2_add(&factor, &factor, &scalar_point.z);
            fp2_sqr(&factor, &factor);
            fp2_mul(&a, &a, &factor);

            ec_pack4(&packed, &point);
            get_3_isog_1x2x2x2w(&packed, &codomain, &coeff);
            ec_unpack4(&got, &codomain);
            ec51to64(&scalar_got, &got);
            if (!fp2_equal(&c, &scalar_got.x) ||
                !fp2_equal(&a, &scalar_got.z)) {
                printf("FAIL (get3 small carry X=%u Z=%u)\n", xcase, zcase);
                ok = 0;
            }
        }
    }
    return ok ? 0 : 1;
}

/* A linker wrapper counts normalization inversions in projective kernels. */
static unsigned ec_inversions;
void __real_fp2_batched_inv(fp2_t *, int);
void __wrap_fp2_batched_inv(fp2_t *x, int len)
{
    ec_inversions++;
    __real_fp2_batched_inv(x, len);
}
static void
field_raise(uint64_t a[FP51_LIMBS])
{
    uint64_t carry = 0;
    for (int i = 0; i < FP51_LIMBS; i++) {
        uint64_t t = a[i] + P51[i] + carry;
        a[i] = t & ((UINT64_C(1) << FP51_RADIX) - 1);
        carry = t >> FP51_RADIX;
    }
}

static int
field_below2p(const uint64_t a[FP51_LIMBS])
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        if (a[i] >> FP51_RADIX) return 0;
    }
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        if (a[i] != P51_X2[i]) return a[i] < P51_X2[i];
    }
    return 0;
}

static int
test_xmul(int mode)
{
    const int lanes = mode == 2 ? 8 : 4;
    const unsigned widths[] = {0, 1, 63, 64, 65, POWER_OF_2,
                               THREE_FIVE_bitlen, 64*NWORDS_ORDER, 64*NWORDS_ORDER+1};
    ec_point_t p[8], a24[8], want[8], got;
    ec_point_51t in[8], out[8], alias[8];
    fp2_vec_t a[8], c[8];
    digit_t k[8][NWORDS_ORDER];
    unsigned failures = 0;
    uint64_t seed = UINT64_C(0xab37182bf045def1);

    for (int fixture = 0; fixture < 4; fixture++) {
        for (int lane = 0; lane < lanes; lane++) {
            ec_curve_t curve = CURVE_E0;
            fp2_t scale;
            p[lane] = (lane & 1) ? BASIS_EVEN.Q : BASIS_EVEN.P;
            if (fixture == 1 || fixture == 2) {
                /* Distinct nonsingular curves, x-coordinates on curves/twists. */
                fp2_set_small(&curve.A, 3 + lane);
                fp_set_small(&curve.A.im, 1 + lane);
                fp2_set_one(&curve.C);
                fp2_set_small(&p[lane].x, 11 + lane);
                fp_set_small(&p[lane].x.im, 2 + lane);
                fp2_set_one(&p[lane].z);
            }
            if (fixture == 3) {
                const ec_point_t points[8] = { BASIS_EVEN.P, BASIS_EVEN.Q, BASIS_EVEN.PmQ,
                    BASIS_C.P, BASIS_C.Q, BASIS_C.PmQ, BASIS_EVEN.P, BASIS_C.Q };
                p[lane] = points[lane];
            }
            AC_to_A24(&a24[lane], &curve);
            fp2_set_small(&scale, lane + 2);
            fp_set_small(&scale.im, lane + 1);
            fp2_mul(&p[lane].x, &p[lane].x, &scale);
            fp2_mul(&p[lane].z, &p[lane].z, &scale);
            fp2_mul(&a24[lane].x, &a24[lane].x, &scale);
            fp2_mul(&a24[lane].z, &a24[lane].z, &scale);
            ec64to51(&in[lane], &p[lane]);
            fp2_from64(&a[lane], &a24[lane].x);
            fp2_from64(&c[lane], &a24[lane].z);
            if (fixture == 2) {
                field_raise(in[lane].X.re); field_raise(in[lane].X.im);
                field_raise(in[lane].Z.re); field_raise(in[lane].Z.im);
                field_raise(a[lane].re); field_raise(a[lane].im);
                field_raise(c[lane].re); field_raise(c[lane].im);
            }
            for (int w = 0; w < NWORDS_ORDER; w++) {
                const uint64_t word = rng_next(&seed);
                k[lane][w] = lane < 2 ? 0 : word;
            }
            if (lane == 1) k[lane][0] = 1;
            if (lane == 2) memset(k[lane], 0xff, sizeof(k[lane]));
            if (fixture == 3) {
                ec_scalar_exact(k[lane], (lane * 29u) % (POWER_OF_2 + 1u),
                                UINT64_C(0xc42ef6a35b91d70f) ^ (31u + lane));
            }
        }
        for (unsigned test = 0; test < sizeof(widths)/sizeof(widths[0]); test++) {
            unsigned bits = widths[test], bounded = bits > 64*NWORDS_ORDER ? 64*NWORDS_ORDER : bits;
            for (int lane = 0; lane < lanes; lane++) {
                xMULv2(&want[lane], &p[lane], k[lane], bounded, &a24[lane]);
            }
            ec_inversions = 0;
            memcpy(out, in, sizeof(out));
            memcpy(alias, in, sizeof(alias));
            if (mode == 2) {
                xMUL_8x1x1x1w(out, in, k, bits, a, c);
                xMUL_8x1x1x1w(alias, alias, k, bits, a, c);
            } else
            {
                const digit_t *kp[4] = {k[0], k[1], k[2], k[3]};
                const fp2_vec_t *ap[4] = {&a[0], &a[1], &a[2], &a[3]};
                const fp2_vec_t *cp[4] = {&c[0], &c[1], &c[2], &c[3]};
#ifndef POKE_TEST_RADIX52
                if (mode == 1) {
                    xMUL_4x2x1x1w(&out[0], &out[1], &out[2], &out[3], kp, bits, ap, cp);
                } else
#endif
                {
                    xMUL_4x1x2x1w(&out[0], &out[1], &out[2], &out[3], kp, bits, ap, cp);
                }
            }
            if (ec_inversions) {
                printf("FAIL fixture=%d bits=%u: projective xMUL performed %u batch ec_inversions\n",
                       fixture, bits, ec_inversions);
                failures++;
            }
            for (int lane = 0; lane < lanes; lane++) {
                ec51to64(&got, &out[lane]);
                if (!point_equal(&got, &want[lane])) {
                    printf("FAIL fixture=%d bits=%u lane=%d oracle\n", fixture, bits, lane);
                    failures++;
                }
                if (mode == 2) {
                    ec51to64(&got, &alias[lane]);
                    if (!point_equal(&got, &want[lane])) {
                        printf("FAIL fixture=%d bits=%u lane=%d alias\n", fixture, bits, lane);
                        failures++;
                    }
                }
                if (!field_below2p(out[lane].X.re) || !field_below2p(out[lane].X.im) ||
                    !field_below2p(out[lane].Z.re) || !field_below2p(out[lane].Z.im)) {
                    printf("FAIL fixture=%d bits=%u lane=%d output range\n", fixture, bits, lane);
                    failures++;
                }
            }
        }
    }
    printf("xmul%d mode=%d projective/alias/range/no-inversion: %s (%u failures)\n",
           lanes, mode, failures ? "FAIL" : "PASS", failures);
    return failures != 0;
}

#ifndef POKE_TEST_RADIX52
#include <curve.h>
#include <gmp.h>
#include <stdio.h>

/* Independent integer oracle in Montgomery representation. */
typedef struct { mpz_t re, im; } dbl_complex_t;
static mpz_t dbl_prime, dbl_twice_prime, dbl_rinv;

static void dbl_add(dbl_complex_t *r, const dbl_complex_t *a, const dbl_complex_t *b)
{
    mpz_add(r->re, a->re, b->re);
    mpz_add(r->im, a->im, b->im);
}
static void dbl_sub(dbl_complex_t *r, const dbl_complex_t *a, const dbl_complex_t *b)
{
    mpz_sub(r->re, a->re, b->re);
    mpz_sub(r->im, a->im, b->im);
}
static void dbl_mul(dbl_complex_t *r, const dbl_complex_t *a, const dbl_complex_t *b)
{
    mpz_t re, im, t;
    mpz_inits(re, im, t, NULL);
    mpz_mul(re, a->re, b->re); mpz_mul(t, a->im, b->im); mpz_sub(re, re, t);
    mpz_mul(im, a->re, b->im); mpz_mul(t, a->im, b->re); mpz_add(im, im, t);
    mpz_mul(re, re, dbl_rinv); mpz_mod(r->re, re, dbl_prime);
    mpz_mul(im, im, dbl_rinv); mpz_mod(r->im, im, dbl_prime);
    mpz_clears(re, im, t, NULL);
}
static int dbl_load(mpz_t r, const fp8_t *a, int lane)
{
    uint64_t limbs[FP51_LIMBS];
    get_channel_8x1w(limbs, a, lane);
    mpz_set_ui(r, 0);
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        if (limbs[i] > FP51_MASK) return 0;
        mpz_mul_2exp(r, r, 51); mpz_add_ui(r, r, limbs[i]);
    }
    return mpz_cmp(r, dbl_twice_prime) < 0;
}
static void dbl_store(fp8_t *a, int lane, const mpz_t value)
{
    mpz_t t;
    mpz_init_set(t, value);
    for (int i = 0; i < FP51_LIMBS; i++) {
        a->limb[i] = _mm512_mask_set1_epi64(a->limb[i], 1u << lane,
                                          mpz_get_ui(t) & FP51_MASK);
        mpz_fdiv_q_2exp(t, t, 51);
    }
    mpz_clear(t);
}
static int dbl_check(const vfp2_t before[4], const vfp2_t *P, const vfp2_t *Q)
{
    dbl_complex_t in[8], a, b, c, d, U, V, e, f, g, u, v, expected[4], got;
    dbl_complex_t *temps[] = {&a,&b,&c,&d,&U,&V,&e,&f,&g,&u,&v,&got};
    for (int i = 0; i < 8; i++) mpz_inits(in[i].re, in[i].im, NULL);
    for (int i = 0; i < 4; i++) mpz_inits(expected[i].re, expected[i].im, NULL);
    for (unsigned i = 0; i < sizeof(temps)/sizeof(*temps); i++) mpz_inits((temps[i])->re, (temps[i])->im, NULL);
    int ok = 1;
    for (int lane = 0; lane < 4; lane++) {
        for (int j = 0; j < 8; j++) {
            ok &= dbl_load(in[j].re, &before[j/2].re, 7-2*lane-(j&1));
            ok &= dbl_load(in[j].im, &before[j/2].im, 7-2*lane-(j&1));
        }
        dbl_add(&a,&in[0],&in[1]); dbl_sub(&b,&in[0],&in[1]);
        dbl_add(&c,&in[2],&in[3]); dbl_sub(&d,&in[2],&in[3]);
        dbl_mul(&U,&a,&a); dbl_mul(&V,&b,&b); dbl_sub(&e,&U,&V);
        dbl_mul(&f,&in[7],&V); dbl_mul(&g,&in[6],&e);
        dbl_mul(&expected[0],&U,&f); dbl_add(&g,&g,&f); dbl_mul(&expected[1],&e,&g);
        dbl_mul(&u,&a,&d); dbl_mul(&v,&b,&c); dbl_add(&a,&u,&v); dbl_sub(&b,&u,&v);
        dbl_mul(&a,&a,&a); dbl_mul(&b,&b,&b);
        dbl_mul(&expected[2],&in[5],&a); dbl_mul(&expected[3],&in[4],&b);
        for (int j = 0; j < 4; j++) {
            const vfp2_t *out = j < 2 ? P : Q;
            ok &= dbl_load(got.re,&out->re,7-2*lane-(j&1));
            ok &= dbl_load(got.im,&out->im,7-2*lane-(j&1));
            mpz_mod(got.re,got.re,dbl_prime); mpz_mod(got.im,got.im,dbl_prime);
            ok &= mpz_cmp(got.re,expected[j].re)==0 && mpz_cmp(got.im,expected[j].im)==0;
        }
    }
    for (int i = 0; i < 8; i++) mpz_clears(in[i].re, in[i].im, NULL);
    for (int i = 0; i < 4; i++) mpz_clears(expected[i].re, expected[i].im, NULL);
    for (unsigned i = 0; i < sizeof(temps)/sizeof(*temps); i++) mpz_clears((temps[i])->re, (temps[i])->im, NULL);
    return ok;
}
static int test_dbladd(void)
{
    vfp2_t in[4] = {0}, before[4], P, Q;
    mpz_t value, edge[6];
    mpz_inits(dbl_prime,dbl_twice_prime,dbl_rinv,value,NULL);
    for (int i = FP51_LIMBS-1; i >= 0; i--) {
        mpz_mul_2exp(dbl_prime,dbl_prime,51); mpz_add_ui(dbl_prime,dbl_prime,P51[i]);
    }
    mpz_mul_ui(dbl_twice_prime,dbl_prime,2);
    mpz_set_ui(dbl_rinv,1); mpz_mul_2exp(dbl_rinv,dbl_rinv,51*FP51_LIMBS); mpz_invert(dbl_rinv,dbl_rinv,dbl_prime);
    for (int i = 0; i < 6; i++) mpz_init(edge[i]);
    mpz_set_ui(edge[1],1); mpz_sub_ui(edge[2],dbl_prime,1); mpz_set(edge[3],dbl_prime);
    mpz_add_ui(edge[4],dbl_prime,1); mpz_sub_ui(edge[5],dbl_twice_prime,1);
    gmp_randstate_t rng;
    gmp_randinit_default(rng); gmp_randseed_ui(rng,0x1db1add4);
    unsigned failures = 0, cases = 0;
    {
        const ec_point_t points[4] = {BASIS_EVEN.P, BASIS_EVEN.Q, BASIS_C.P, BASIS_C.Q};
        const ec_point_t AC = {CURVE_E0.A, CURVE_E0.C};
        ec_point_t A24, expected, actual;
        ec_point_51t inputs[4], constants[4], outputs[4];
        vfp2_t input, constant, output;
        AC_to_A24(&A24, &CURVE_E0);
        for (int i = 0; i < 4; i++) {
            ec64to51(&inputs[i], &points[i]);
            ec64to51(&constants[i], &A24);
        }
        point_pack4(&input, inputs); point_pack4(&constant, constants);
        xDBL_4x2x1x1w(&output, &input, &constant);
        eval_unpack4(outputs, &output);
        for (int i = 0; i < 4; i++) {
            xDBL(&expected, &points[i], &AC);
            ec51to64(&actual, &outputs[i]);
            failures += !point_equal(&expected, &actual);
            cases++;
        }
    }

    /* Exhaust all six boundary values in X.re, X.im, Z.re, Z.im, with
     * other lanes and inputs rotated to catch lane/real/imag swaps. */
    for (unsigned test = 0; test < 1296+512+256; test++) {
        if (test < 1296+512) {
            unsigned digits[4], t = test;
            for (int i = 0; i < 4; i++) { digits[i] = t%6; t /= 6; }
            for (int j = 0; j < 4; j++) for (int lane = 0; lane < 8; lane++) {
                if (test < 1296) mpz_set(value,edge[(digits[(lane&1)*2]+lane/2+j)%6]);
                else mpz_urandomm(value,rng,dbl_twice_prime);
                dbl_store(&in[j].re,lane,value);
                if (test < 1296) mpz_set(value,edge[(digits[(lane&1)*2+1]+lane/2+j)%6]);
                else mpz_urandomm(value,rng,dbl_twice_prime);
                dbl_store(&in[j].im,lane,value);
            }
        } else if (test&1) {
            vfp2_t tmp = in[0]; in[0] = in[1]; in[1] = tmp;
        }
        memcpy(before,in,sizeof(in)); P=in[0]; Q=in[1];
        xDBLADD_4x2x1x1w(&P,&Q,&in[2],&in[3]);
        failures += !dbl_check(before,&P,&Q) || memcmp(before,in,sizeof(in))!=0;
        cases++;
        vfp2_t doubled = before[0];
        xDBL_4x2x1x1w(&doubled, test&1 ? &doubled : &before[0], &before[3]);
        failures += !dbl_check(before,&doubled,&Q); cases++;
        if (test < 64) {
            /* Both constant inputs may alias either in-place output. */
            before[2]=before[0]; before[3]=before[1];
            vfp2_t AP=before[0], AQ=before[1];
            xDBLADD_4x2x1x1w(&AP,&AQ,&AP,&AQ);
            failures += !dbl_check(before,&AP,&AQ); cases++;
        }
        in[0]=P; in[1]=Q;
    }
    printf("xDBLADD_4x2x1x1w GMP/boundary/alias/recurrent: %s (%u cases, %u failures)\n",
           failures ? "FAIL" : "PASS", cases, failures);
    for (int i = 0; i < 6; i++) mpz_clear(edge[i]);
    mpz_clears(dbl_prime,dbl_twice_prime,dbl_rinv,value,NULL); gmp_randclear(rng);
    return failures != 0;
}

#if POKE_TEST_LEVEL == 5
int ec_range(void);
#include <stdio.h>
#include <stdlib.h>
#include <gmp.h>

/* All q_values are multiples of p. Unsigned REDC(T) < p+T/R;
 * signed REDC requires T >= -pR. Keep correlated products together. */
static mpq_t q_values[1024];
static unsigned q_used, q_checks;

static mpq_ptr
q_next(void)
{
    if (q_used == sizeof(q_values) / sizeof(q_values[0])) {
        fputs("ladder range: rational workspace exhausted\n", stderr);
        exit(1);
    }
    mpq_init(q_values[q_used]);
    return q_values[q_used++];
}

static mpq_srcptr
q_q(unsigned long n)
{
    mpq_ptr r = q_next();
    mpq_set_ui(r, n, 1);
    return r;
}

static mpq_srcptr
q_add(mpq_srcptr a, mpq_srcptr b)
{
    mpq_ptr r = q_next();
    mpq_add(r, a, b);
    return r;
}

static mpq_srcptr
q_sub(mpq_srcptr a, mpq_srcptr b)
{
    mpq_ptr r = q_next();
    mpq_sub(r, a, b);
    return r;
}

static mpq_srcptr
q_mul(mpq_srcptr a, mpq_srcptr b)
{
    mpq_ptr r = q_next();
    mpq_mul(r, a, b);
    return r;
}

static mpq_srcptr
q_quot(mpq_srcptr a, mpq_srcptr b)
{
    mpq_ptr r = q_next();
    mpq_div(r, a, b);
    return r;
}

static mpq_srcptr
q_sqr(mpq_srcptr a)
{
    return q_mul(a, a);
}

static mpq_srcptr
q_max(mpq_srcptr a, mpq_srcptr b)
{
    return mpq_cmp(a, b) > 0 ? a : b;
}

static void
q_below(mpq_srcptr value, mpq_srcptr bound)
{
    q_checks++;
    if (mpq_cmp(value, bound) >= 0) {
        gmp_fprintf(stderr, "ladder range inequality %u: %Qd >= %Qd\n",
                    q_checks, value, bound);
        exit(1);
    }
}

static int
test_proof(void)
{
    mpz_t p, t;
    mpz_inits(p, t, NULL);
    mpz_ui_pow_ui(p, 3, 324);
    mpz_mul_2exp(p, p, 256);
    mpz_ui_pow_ui(t, 5, 36);
    mpz_mul(p, p, t);
    mpz_mul_ui(p, p, 547);
    mpz_sub_ui(p, p, 1);

    mpq_ptr rho = q_next();
    mpz_set_ui(mpq_numref(rho), 1);
    mpz_mul_2exp(mpq_numref(rho), mpq_numref(rho), 867);
    mpz_set(mpq_denref(rho), p);
    mpq_canonicalize(rho);

    mpq_srcptr r = q_add(q_q(1), q_quot(q_q(64), rho));
    mpq_srcptr i = q_add(q_q(1), q_quot(q_q(50), rho));

    /* X<2, Z<3: linear forms biased by 3 are <5. */
    q_below(q_q(25), rho);
    q_below(i, q_q(3));

    /* After multiplication: re<4, im<3+i; S6 gives (ar,ai). */
    mpq_srcptr ar = q_add(q_q(1), q_quot(q_q(49), rho));
    mpq_srcptr ai = q_add(q_q(1), q_quot(q_mul(q_q(8), q_add(q_q(3), i)), rho));
    q_below(ar, q_q(3));
    q_below(ai, q_q(3));
    q_below(q_mul(q_q(2), q_max(ar, ai)), rho);
    q_below(q_mul(q_q(2), q_add(ar, ai)), rho);

    /* S6 on <5p linear forms gives (r,i); X=u*v remains <2p. */
    q_below(r, q_q(4));
    q_below(i, q_q(4));
    q_below(q_add(r, i), rho);
    q_below(q_max(q_sqr(r), q_sqr(i)), rho);
    q_below(q_mul(q_mul(q_q(2), r), i), rho);

    /* d=u-v+4 and t=A*d: retain the correlation between v and d. */
    mpq_srcptr j = q_add(q_q(1), q_quot(q_mul(q_q(2), q_add(q_add(r, i), q_q(8))), rho));
    mpq_srcptr negative = q_add(q_mul(q_q(4), i), q_mul(j, q_add(i, q_q(4))));
    mpq_srcptr positive = q_add(q_quot(q_sqr(q_add(r, q_q(4))), q_q(4)), q_mul(q_q(2), q_add(r, q_q(4))));
    mpq_srcptr mixed = q_max(q_max(q_mul(r, q_add(i, q_q(4))), q_mul(i, q_add(r, q_q(4)))),
                          q_mul(q_q(4), q_add(r, i)));
    mpq_srcptr imaginary = q_add(q_add(q_mul(q_q(2), q_add(i, q_q(4))), q_mul(j, q_add(r, q_q(4)))), mixed);
    q_below(negative, rho);
    q_below(positive, q_mul(q_q(2), rho));
    q_below(imaginary, q_mul(q_q(2), rho));

    /* Projective doubling: t=C*v+A*d has re<4, im<j0+j. */
    mpq_srcptr j0 = q_add(q_q(1), q_quot(q_mul(q_q(2), q_add(r, i)), rho));
    q_below(q_mul(q_q(2), r), rho);
    q_below(q_mul(q_q(2), q_add(r, i)), rho);
    q_below(q_mul(q_q(2), r), rho);
    q_below(q_mul(j0, i), rho);
    q_below(q_add(q_mul(q_q(2), i), q_mul(j0, r)), rho);
    q_below(q_mul(q_add(j0, j), q_add(i, q_q(4))), rho);
    q_below(q_mul(q_q(4), q_add(r, q_q(4))), q_mul(q_q(2), rho));
    q_below(q_add(q_mul(q_q(4), q_add(i, q_q(4))), q_mul(q_add(j0, j), q_add(r, q_q(4)))), q_mul(q_q(2), rho));

    /* Fused round: contract sq0.re to <2; retain sq0.im<i. */
    q_below(r, q_q(4));
    q_below(q_mul(q_q(2), i), q_q(6));
    q_below(q_add(i, q_q(3)), q_q(6));
    q_below(q_q(9), rho);
    q_below(q_sqr(q_add(i, q_quot(q_q(3), q_q(2)))), rho);
    mpq_srcptr cross = q_add(q_add(q_add(q_mul(q_q(4), i), q_q(6)), q_mul(q_q(2), i)),
                          q_max(q_max(q_q(6), q_mul(q_q(2), i)), q_sub(q_q(6), q_mul(q_q(2), i))));
    mpq_srcptr f_im = q_add(q_q(1), q_quot(cross, rho));
    mpq_srcptr g_im = q_add(q_q(1), q_quot(q_mul(q_q(2), q_add(ar, ai)), rho));
    q_below(q_add(q_mul(q_q(2), f_im), g_im), q_q(6));
    q_below(q_add(ar, q_q(3)), q_q(6));
    q_below(q_add(ai, q_q(3)), q_q(6));

    /* E0: S4 on <2p inputs gives (e,f); bias the raw difference by 4p. */
    mpq_srcptr e = q_add(q_q(1), q_quot(q_q(36), rho));
    mpq_srcptr f = q_add(q_q(1), q_quot(q_q(32), rho));
    q_below(q_mul(q_mul(q_q(2), e), e), rho);
    q_below(q_mul(q_mul(q_q(2), f), f), rho);
    q_below(q_mul(q_mul(q_q(4), e), f), rho);
    q_below(q_sqr(q_add(e, q_q(2))), rho);
    q_below(q_sqr(q_add(f, q_q(2))), rho);
    mpq_srcptr ef = q_mul(q_mul(q_q(2), e), f);
    mpq_srcptr sum = q_mul(q_q(4), q_add(e, f));
    q_below(q_add(q_add(ef, sum), q_max(q_max(q_mul(q_q(4), e), q_mul(q_q(4), f)), q_sub(sum, ef))),
          q_mul(q_q(2), rho));

    /* Karatsuba sums <R, products <=144p^2, column additions <2^63. */
    q_below(q_q(10), rho);
    q_below(q_add(q_add(r, i), q_q(8)), rho);
    q_below(q_add(q_add(q_add(q_q(2), r), j), i), rho);
    q_below(q_add(q_add(q_q(4), j0), j), rho);
    q_below(q_add(q_q(4), q_mul(q_q(2), i)), rho);
    q_below(q_add(q_add(q_q(4), i), q_q(3)), rho);
    q_below(q_mul(q_add(r, q_q(2)), q_add(r, q_q(4))), q_q(144));
    q_below(q_mul(q_add(i, j), q_add(i, q_q(4))), q_q(144));
    mpq_ptr column = q_next(), word = q_next();
    mpq_set_ui(column, 8 * 17, 1);
    mpq_mul_2exp(column, column, 52);
    mpq_set_ui(word, 1, 1);
    mpq_mul_2exp(word, word, 63);
    q_below(column, word);

    printf("LV5 exact ladder range proof: PASS (%u inequalities)\n", q_checks);
    puts("loop invariant: X<2p, Z<3p; signed REDC inputs >=-pR");
    for (unsigned k = 0; k < q_used; k++) mpq_clear(q_values[k]);
    mpz_clears(p, t, NULL);
    return 0;
}

#endif
#endif

static int
tripling_check(void)
{
    const unsigned counts[] = {0, 1, 2, 3, 5, 10, 20, 40, 80,
                                POWER_OF_3 - 1, POWER_OF_3, POWER_OF_3 + 1};
    int ok = 1;
    for (int fixture = 0; fixture < 2; fixture++) {
        ec_curve_t curve = CURVE_E0;
        ec_basis_t basis[3] = {BASIS_EVEN, BASIS_C, BASIS_THREE};
        ec_point_t a24, a3;
        ec_point_51t av;
        fp4_t packed_a;
        if (fixture) curve_fixture(&curve, basis);
        AC_to_A24(&a24, &curve);
        a3.x = a24.x; fp2_sub(&a3.z, &a24.x, &a24.z);
        ec64to51(&av, &a24); a24_pack4(&packed_a, &av);
        const ec_point_t points[] = {basis[0].P, basis[1].P, basis[2].P, basis[2].Q};
        for (unsigned p = 0; p < sizeof(points)/sizeof(*points); p++) {
            for (unsigned i = 0; i < sizeof(counts)/sizeof(*counts); i++) {
                ec_point_t mul = points[p], tpl = points[p], got;
                ec_point_51t input, output;
                fp4_t packed;
                for (unsigned j = 0; j < counts[i]; j++) {
                    /* Keep [3]O=O once the 3-power order is exhausted. */
                    if (!fp2_is_zero(&mul.z)) {
                        xMULv2(&mul, &mul, &TORSION_ODD_PRIMES[0], p_plus_minus_bitlength[0], &a24);
                    }
                    xTPL(&tpl, &tpl, &a3);
                }
                ec64to51(&input, &points[p]); ec_pack4(&packed, &input);
                xTPLe(&packed, &output, &packed_a, counts[i]); ec51to64(&got, &output);
                int pass = !(fp2_is_zero(&mul.x) && fp2_is_zero(&mul.z)) &&
                           !(fp2_is_zero(&tpl.x) && fp2_is_zero(&tpl.z)) &&
                           !(fp2_is_zero(&got.x) && fp2_is_zero(&got.z)) &&
                           point_equal(&mul, &got) && point_equal(&tpl, &got);
                if (!pass) printf("tripling fixture=%d point=%u count=%u: FAIL\n", fixture, p, counts[i]);
                ok &= pass;
            }
        }
    }
    printf("tripling scalar xMUL/xTPL oracles and order boundaries: %s\n", ok ? "PASS" : "FAIL");
    return !ok;
}

int
main(int argc, char **argv)
{
    const char *selected = NULL;
    unsigned loops = 2;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--case") && i + 1 < argc) selected = argv[++i];
        else if (!strcmp(argv[i], "--loops") && i + 1 < argc) {
            char *end;
            unsigned long n = strtoul(argv[++i], &end, 10);
            if (!n || *end || n > UINT32_MAX) return 2;
            loops = n;
        } else return 2;
    }
    const char *cases[] = {"vec", "ladder3pt", "cubical", "dlog", "xdbmul", "biscalar",
                          "packed-carry", "xmul4", "xmul8", "tripling",
#ifndef POKE_TEST_RADIX52
                          "packed", "dbladd",
#if POKE_TEST_LEVEL == 5
                          "range", "proof",
#endif
#endif
    };
    int failed = 0, found = 0;
    for (unsigned i = 0; i < sizeof(cases)/sizeof(*cases); i++) {
        const char *name = cases[i];
        if (selected && strcmp(selected, "curve") && strcmp(selected, name)) continue;
        found = 1;
        int status = 0;
        if (!strcmp(name, "vec")) status = test_vec(loops);
        else if (!strcmp(name, "ladder3pt")) {
            status = test_ladder3pt(loops);
        } else if (!strcmp(name, "cubical")) {
            status = test_cubical2(); status |= test_cubical8();
        } else if (!strcmp(name, "dlog")) status = test_dlog();
        else if (!strcmp(name, "xdbmul")) {
            status = test_xdbmul2(loops); status |= test_xdbmul4(loops);
        } else if (!strcmp(name, "biscalar")) {
            status = test_biscalar(loops);
        } else if (!strcmp(name, "packed-carry")) status = test_carry();
        else if (!strcmp(name, "xmul4")) status = test_xmul(0);
        else if (!strcmp(name, "xmul8")) status = test_xmul(2);
        else if (!strcmp(name, "tripling")) status = tripling_check();
#ifndef POKE_TEST_RADIX52
        else if (!strcmp(name, "packed")) status = test_xmul(1);
        else if (!strcmp(name, "dbladd")) status = test_dbladd();
#if POKE_TEST_LEVEL == 5
        else if (!strcmp(name, "range")) status = ec_range();
        else if (!strcmp(name, "proof")) status = test_proof();
#endif
#endif
        printf("curve correctness %s: %s\n", name, status ? "FAIL" : "PASS");
        failed |= status;
    }
    if (!found) {
        fprintf(stderr, "usage: %s [--case NAME] [--loops N]\n", argv[0]);
        return 2;
    }
    return !!failed;
}

#endif
