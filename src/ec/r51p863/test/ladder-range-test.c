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
#include "../vec_ecx/curve.c"
#include "../vec_ecx/biextension_vec.c"
#include "../vec_ecx/cubical_ladder_vec.c"
#undef mp_subadd8x1w
#undef fp2_mul_8x1x1w
#undef fp_condsub_8x1w

typedef struct { mpz_t r, i; } complex_t;

static void init(complex_t *a) { mpz_inits(a->r, a->i, NULL); }
static void clear(complex_t *a) { mpz_clears(a->r, a->i, NULL); }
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
    init(&a); init(&b); init(&c); init(&d);
    add(&a, px, pz, 0); add(&b, qx, qz, 1); mul(&c, &a, &b);
    add(&a, px, pz, 1); add(&b, qx, qz, 0); mul(&d, &a, &b);
    add(&a, &c, &d, 0); add(&b, &c, &d, 1);
    mul(x, &a, &a); mul(x, x, ix); mul(z, &b, &b);
    clear(&a); clear(&b); clear(&c); clear(&d);
}

static void oracle_double(complex_t *x, complex_t *z,
                          const complex_t *px, const complex_t *pz,
                          const complex_t *A, int fused)
{
    complex_t a, b, d, t;
    init(&a); init(&b); init(&d); init(&t);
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
    clear(&a); clear(&b); clear(&d); clear(&t);
}

static void oracle_xdouble(complex_t *x, complex_t *z,
                           const complex_t *px, const complex_t *pz,
                           const complex_t *A24, const complex_t *C24)
{
    complex_t u, v, d, t;
    init(&u); init(&v); init(&d); init(&t);
    add(&u, px, pz, 0); mul(&u, &u, &u);
    add(&v, px, pz, 1); mul(&v, &v, &v);
    add(&d, &u, &v, 1);
    mul(&v, &v, C24); mul(x, &u, &v);
    mul(&t, A24, &d); add(&t, &t, &v, 0); mul(z, &t, &d);
    clear(&u); clear(&v); clear(&d); clear(&t);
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

int main(void)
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
    init(&px); init(&pz); init(&qx); init(&qz); init(&A); init(&ix); init(&x); init(&z);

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
    clear(&px); clear(&pz); clear(&qx); clear(&qz); clear(&A); clear(&ix); clear(&x); clear(&z);
    gmp_randclear(rng); mpz_clears(prime, radix, inverse, limit, NULL);
    puts("ladder raw ranges, GMP rounds and repeated feedback: PASS");
    return 0;
}
