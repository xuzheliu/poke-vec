#include <curve.h>
#include <gmp.h>
#include <stdio.h>

/* Independent integer oracle in Montgomery representation. */
typedef struct { mpz_t re, im; } complex_t;
static mpz_t prime, twice_prime, rinv;

static void init(complex_t *a) { mpz_inits(a->re, a->im, NULL); }
static void clear(complex_t *a) { mpz_clears(a->re, a->im, NULL); }
static void add(complex_t *r, const complex_t *a, const complex_t *b)
{
    mpz_add(r->re, a->re, b->re);
    mpz_add(r->im, a->im, b->im);
}
static void sub(complex_t *r, const complex_t *a, const complex_t *b)
{
    mpz_sub(r->re, a->re, b->re);
    mpz_sub(r->im, a->im, b->im);
}
static void mul(complex_t *r, const complex_t *a, const complex_t *b)
{
    mpz_t re, im, t;
    mpz_inits(re, im, t, NULL);
    mpz_mul(re, a->re, b->re); mpz_mul(t, a->im, b->im); mpz_sub(re, re, t);
    mpz_mul(im, a->re, b->im); mpz_mul(t, a->im, b->re); mpz_add(im, im, t);
    mpz_mul(re, re, rinv); mpz_mod(r->re, re, prime);
    mpz_mul(im, im, rinv); mpz_mod(r->im, im, prime);
    mpz_clears(re, im, t, NULL);
}
static int load(mpz_t r, const fp8_t *a, int lane)
{
    uint64_t limbs[FP51_LIMBS];
    get_channel_8x1w(limbs, a, lane);
    mpz_set_ui(r, 0);
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        if (limbs[i] > FP51_MASK) return 0;
        mpz_mul_2exp(r, r, 51); mpz_add_ui(r, r, limbs[i]);
    }
    return mpz_cmp(r, twice_prime) < 0;
}
static void store(fp8_t *a, int lane, const mpz_t value)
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
static int check(const vfp2_t before[4], const vfp2_t *P, const vfp2_t *Q)
{
    complex_t in[8], a, b, c, d, U, V, e, f, g, u, v, expected[4], got;
    complex_t *temps[] = {&a,&b,&c,&d,&U,&V,&e,&f,&g,&u,&v,&got};
    for (int i = 0; i < 8; i++) init(&in[i]);
    for (int i = 0; i < 4; i++) init(&expected[i]);
    for (unsigned i = 0; i < sizeof(temps)/sizeof(*temps); i++) init(temps[i]);
    int ok = 1;
    for (int lane = 0; lane < 4; lane++) {
        for (int j = 0; j < 8; j++) {
            ok &= load(in[j].re, &before[j/2].re, 7-2*lane-(j&1));
            ok &= load(in[j].im, &before[j/2].im, 7-2*lane-(j&1));
        }
        add(&a,&in[0],&in[1]); sub(&b,&in[0],&in[1]);
        add(&c,&in[2],&in[3]); sub(&d,&in[2],&in[3]);
        mul(&U,&a,&a); mul(&V,&b,&b); sub(&e,&U,&V);
        mul(&f,&in[7],&V); mul(&g,&in[6],&e);
        mul(&expected[0],&U,&f); add(&g,&g,&f); mul(&expected[1],&e,&g);
        mul(&u,&a,&d); mul(&v,&b,&c); add(&a,&u,&v); sub(&b,&u,&v);
        mul(&a,&a,&a); mul(&b,&b,&b);
        mul(&expected[2],&in[5],&a); mul(&expected[3],&in[4],&b);
        for (int j = 0; j < 4; j++) {
            const vfp2_t *out = j < 2 ? P : Q;
            ok &= load(got.re,&out->re,7-2*lane-(j&1));
            ok &= load(got.im,&out->im,7-2*lane-(j&1));
            mpz_mod(got.re,got.re,prime); mpz_mod(got.im,got.im,prime);
            ok &= mpz_cmp(got.re,expected[j].re)==0 && mpz_cmp(got.im,expected[j].im)==0;
        }
    }
    for (int i = 0; i < 8; i++) clear(&in[i]);
    for (int i = 0; i < 4; i++) clear(&expected[i]);
    for (unsigned i = 0; i < sizeof(temps)/sizeof(*temps); i++) clear(temps[i]);
    return ok;
}
int main(void)
{
    vfp2_t in[4] = {0}, before[4], P, Q;
    mpz_t value, edge[6];
    mpz_inits(prime,twice_prime,rinv,value,NULL);
    for (int i = FP51_LIMBS-1; i >= 0; i--) {
        mpz_mul_2exp(prime,prime,51); mpz_add_ui(prime,prime,P51[i]);
    }
    mpz_mul_ui(twice_prime,prime,2);
    mpz_set_ui(rinv,1); mpz_mul_2exp(rinv,rinv,51*FP51_LIMBS); mpz_invert(rinv,rinv,prime);
    for (int i = 0; i < 6; i++) mpz_init(edge[i]);
    mpz_set_ui(edge[1],1); mpz_sub_ui(edge[2],prime,1); mpz_set(edge[3],prime);
    mpz_add_ui(edge[4],prime,1); mpz_sub_ui(edge[5],twice_prime,1);
    gmp_randstate_t rng;
    gmp_randinit_default(rng); gmp_randseed_ui(rng,0x1db1add4);
    unsigned failures = 0, cases = 0;
    /* Exhaust all six boundary values in X.re, X.im, Z.re, Z.im, with
     * other lanes and inputs rotated to catch lane/real/imag swaps. */
    for (unsigned test = 0; test < 1296+512+256; test++) {
        if (test < 1296+512) {
            unsigned digits[4], t = test;
            for (int i = 0; i < 4; i++) { digits[i] = t%6; t /= 6; }
            for (int j = 0; j < 4; j++) for (int lane = 0; lane < 8; lane++) {
                if (test < 1296) mpz_set(value,edge[(digits[(lane&1)*2]+lane/2+j)%6]);
                else mpz_urandomm(value,rng,twice_prime);
                store(&in[j].re,lane,value);
                if (test < 1296) mpz_set(value,edge[(digits[(lane&1)*2+1]+lane/2+j)%6]);
                else mpz_urandomm(value,rng,twice_prime);
                store(&in[j].im,lane,value);
            }
        } else if (test&1) {
            vfp2_t tmp = in[0]; in[0] = in[1]; in[1] = tmp;
        }
        memcpy(before,in,sizeof(in)); P=in[0]; Q=in[1];
        xDBLADD_4x2x1x1w(&P,&Q,&in[2],&in[3]);
        failures += !check(before,&P,&Q) || memcmp(before,in,sizeof(in))!=0;
        cases++;
        vfp2_t doubled = before[0];
        xDBL_4x2x1x1w(&doubled, test&1 ? &doubled : &before[0], &before[3]);
        failures += !check(before,&doubled,&Q); cases++;
        if (test < 64) {
            /* Both constant inputs may alias either in-place output. */
            before[2]=before[0]; before[3]=before[1];
            vfp2_t AP=before[0], AQ=before[1];
            xDBLADD_4x2x1x1w(&AP,&AQ,&AP,&AQ);
            failures += !check(before,&AP,&AQ); cases++;
        }
        in[0]=P; in[1]=Q;
    }
    printf("xDBLADD_4x2x1x1w GMP/boundary/alias/recurrent: %s (%u cases, %u failures)\n",
           failures ? "FAIL" : "PASS", cases, failures);
    for (int i = 0; i < 6; i++) mpz_clear(edge[i]);
    mpz_clears(prime,twice_prime,rinv,value,NULL); gmp_randclear(rng);
    return failures != 0;
}
