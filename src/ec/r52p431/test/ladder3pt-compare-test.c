#include <curve.h>
#include <ec.h>
#include <endomorphism_action.h>
#include <rng.h>
#include <torsion_constants.h>

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define DEFAULT_ITERS 200U
#define SCALAR_WORDS NWORDS_FIELD
#define SCALAR_BITS ((size_t)SCALAR_WORDS * RADIX)

static uint64_t
xorshift64(uint64_t *state)
{
    uint64_t x = *state;

    if (x == 0) {
        x = UINT64_C(0x9e3779b97f4a7c15);
    }

    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    return x;
}

static void
gen_scalar_from_seed(digit_t k[SCALAR_WORDS], uint64_t seed, uint64_t stream)
{
    uint64_t state = seed ^ stream;

    if (state == 0) {
        state = UINT64_C(0x243f6a8885a308d3);
    }

    for (size_t i = 0; i < SCALAR_WORDS; i++) {
        k[i] = (digit_t)xorshift64(&state);
    }
}

static void
fp2_64to52_local(fp2_52t *dst, const fp2_t *src)
{
    mp_64to52(&dst->re, &src->re);
    mp_64to52(&dst->im, &src->im);
}

static int
xz_projective_equal(const ec_point_t *a, const ec_point_t *b)
{
    int a_zero = fp2_is_zero(&a->x) && fp2_is_zero(&a->z);
    int b_zero = fp2_is_zero(&b->x) && fp2_is_zero(&b->z);
    fp2_t lhs;
    fp2_t rhs;

    if (a_zero || b_zero) {
        return a_zero && b_zero;
    }

    fp2_mul(&lhs, &a->x, &b->z);
    fp2_mul(&rhs, &b->x, &a->z);
    fp2_sub(&lhs, &lhs, &rhs);
    return fp2_is_zero(&lhs);
}

static void
print_scalar(const char *label, const digit_t k[SCALAR_WORDS])
{
    printf("%s=0x", label);
    for (int i = SCALAR_WORDS - 1; i >= 0; i--) {
        printf("%016llx", (unsigned long long)k[i]);
    }
    printf("\n");
}

static void
print_fp(const fp_t *a)
{
    printf("[");
    for (int i = NWORDS_FIELD - 1; i >= 0; i--) {
        printf("%016llx", (unsigned long long)(*a)[i]);
        if (i != 0) {
            printf(" ");
        }
    }
    printf("]");
}

static void
print_fp2(const fp2_t *a)
{
    printf("{re=");
    print_fp(&a->re);
    printf(", im=");
    print_fp(&a->im);
    printf("}");
}

static void
print_xz(const char *label, const ec_point_t *p)
{
    printf("%s X=", label);
    print_fp2(&p->x);
    printf(" Z=");
    print_fp2(&p->z);
    printf("\n");
}

static int
run_triple_case(const char *name,
                const ec_basis_t *basis,
                const ec_curve_t *curve,
                const digit_t k[SCALAR_WORDS],
                uint64_t seed)
{
    digit_t ka[SCALAR_WORDS];
    digit_t kb[SCALAR_WORDS];
    ec_point_t ref_a;
    ec_point_t ref_b;
    ec_point_t out_a;
    ec_point_t out_b;
    ec_point_52t p52;
    ec_point_52t q52;
    ec_point_52t pmq52;
    ec_point_52t out_a52;
    ec_point_52t out_b52;
    fp2_52t a0_52;
    fp2_52t a1_52;

    memcpy(ka, k, sizeof(ka));
    memcpy(kb, k, sizeof(kb));

    ec_ladder3pt(&ref_a, ka, &basis->P, &basis->Q, &basis->PmQ, curve);
    ec_ladder3pt(&ref_b, kb, &basis->Q, &basis->P, &basis->PmQ, curve);

    ec64to52(&p52, &basis->P);
    ec64to52(&q52, &basis->Q);
    ec64to52(&pmq52, &basis->PmQ);
    fp2_64to52_local(&a0_52, &curve->A);
    fp2_64to52_local(&a1_52, &curve->A);

    ladder3pt_2x4x1x1w(&out_a52,
                       &out_b52,
                       &p52,
                       &q52,
                       &pmq52,
                       &q52,
                       &p52,
                       &pmq52,
                       &a0_52,
                       &a1_52,
                       k,
                       SCALAR_BITS);

    ec52to64(&out_a, &out_a52);
    ec52to64(&out_b, &out_b52);

    if (xz_projective_equal(&out_a, &ref_a) && xz_projective_equal(&out_b, &ref_b)) 
        //(xz_projective_equal(&out_a, &ref_b) && xz_projective_equal(&out_b, &ref_a))) 
    
        return 1;
    

    printf("FAIL mismatch in %s\n", name);
    printf("seed=0x%016" PRIx64 "\n", seed);
    print_scalar("k", k);
    print_xz("ref_a", &ref_a);
    print_xz("ref_b", &ref_b);
    print_xz("out_a", &out_a);
    print_xz("out_b", &out_b);
    return 0;
}

int
main(int argc, char **argv)
{
    unsigned loops = DEFAULT_ITERS;
    ec_curve_t curve = CURVE_E0;

    if (argc > 2) {
        fprintf(stderr, "usage: %s [loops]\n", argv[0]);
        return 2;
    }

    if (argc == 2) {
        char *endptr = NULL;
        unsigned long parsed = strtoul(argv[1], &endptr, 10);
        if ((endptr == argv[1]) || (*endptr != '\0') || (parsed == 0)) {
            fprintf(stderr, "invalid loops: %s\n", argv[1]);
            return 2;
        }
        loops = (unsigned)parsed;
    }

    printf("COVERAGE_CLASS=SAME_CURVE_SANITY\n");
    printf("SAME_CURVE_SANITY loops=%u\n", loops);

    ec_curve_normalize_A24(&curve);

    for (unsigned i = 0; i < loops; i++) {
        uint64_t seed = 0;
        digit_t k1[SCALAR_WORDS];
        digit_t k2[SCALAR_WORDS];
        int rng_ok = randombytes((unsigned char *)&seed, sizeof(seed));

        if (rng_ok != 0) {
            seed = UINT64_C(0x4d595df4d0f33173) ^ (uint64_t)i;
        }

        gen_scalar_from_seed(k1, seed, UINT64_C(0x6a09e667f3bcc909));
        gen_scalar_from_seed(k2, seed, UINT64_C(0xbb67ae8584caa73b));

        if (!run_triple_case("T1=BASIS_THREE", &BASIS_THREE, &curve, k1, seed)) {
            return 1;
        }

        if (!run_triple_case("T2=BASIS_C", &BASIS_C, &curve, k2, seed)) {
            return 1;
        }
    }

    printf("SAME_CURVE_SANITY result=PASS loops=%u\n", loops);
    return 0;
}
