#ifndef CURVE_TEST_H
#define CURVE_TEST_H

#include <stdlib.h>
#include <bench.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <mp.h>
#include <torsion_constants.h>
#include <biextension.h>
#include <curve.h>
#include <curve_extras.h>
#include <endomorphism_action.h>
#ifdef POKE_TEST_RADIX52
#include <fp2_52.h>
#include <fp431_vec.h>
#define fp2_vec_t fp2_52t
#define fp_vec_t fp52_t
#define fp4_t fp4_52
#define fp8_t fp8_52
#define ec_point_51t ec_point_52t
#define ec_basis_51t ec_basis_52t
#define FP51_LIMBS FP52_LIMBS
#define FP51_MASK FP52_MASK
#define FP51_RADIX FP52_RADIX
#define P51 P52
#define P51_X2 P52_X2
#define P51_X4 P52_X4
#define P51_X8 P52_X8
#define ec64to51 ec64to52
#define ec51to64 ec52to64
#define mp_64to51 mp_64to52
#define mp_51to64 mp_52to64
#define fp51_normalize_boundary fp52_normalize_boundary
#define fp2_51_normalize fp2_52_normalize
#define fp2_51_is_equal fp2_52_is_equal
#define fp2_51_sqr fp2_52_sqr
#define fp2_51_add fp2_52_add
#define fp2_51_mul fp2_52_mul
#define fp2_51_select fp2_52_select
#define fp2_51_set_zero fp2_52_set_zero
#define fp2_51_set_one fp2_52_set_one
#define fp2_51_sqrt fp2_52_sqrt
#define fp2_sqrt_radix51 fp2_sqrt_radix52
#define recover_y_radix51 recover_y_radix52
#define recover_y_radix64_from51_sharedA recover_y_radix64_from52_sharedA
#define ec_dlog_weil_35_pairing_parallel_51 ec_dlog_weil_35_pairing_parallel_52
#define ec_dlog_weil_35_pairing_parallel_51_dirty_raw ec_dlog_weil_35_pairing_parallel_52_dirty_raw
#define ec_dlog_weil_5_pairing_parallel_51 ec_dlog_weil_5_pairing_parallel_52
#define fp2_dlog_35_4x51 fp2_dlog_35_4x52
#define fp2_dlog_5e_4x51 fp2_dlog_5e_4x52
#else
#include <fpx.h>
#endif

void ratio(fp2_t *, const ec_point_t *, const ec_point_t *, const ec_point_t *);
void weil_odd(fp2_t *, const digit_t *, int, ec_point_t *, ec_point_t *, ec_point_t *, const ec_point_t *);

static inline uint64_t
rng_next(uint64_t *state)
{
    uint64_t x = *state;

    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    return x;
}

static inline int
point_equal(const ec_point_t *a, const ec_point_t *b)
{
    int a_zero = fp2_is_zero(&a->x) && fp2_is_zero(&a->z);
    int b_zero = fp2_is_zero(&b->x) && fp2_is_zero(&b->z);
    fp2_t lhs, rhs;

    if (a_zero || b_zero) {
        return a_zero && b_zero;
    }

    fp2_mul(&lhs, &a->x, &b->z);
    fp2_mul(&rhs, &b->x, &a->z);
    fp2_sub(&lhs, &lhs, &rhs);
    return fp2_is_zero(&lhs);
}

static inline void
point_dump(const char *name, const ec_point_t *point)
{
    const digit_t *coord[4] = {point->x.re, point->x.im, point->z.re, point->z.im};
    const char *label[4] = {"x.re", "x.im", "z.re", "z.im"};
    printf("%s:\n", name);
    for (int c = 0; c < 4; c++) {
        printf("  %s = [", label[c]);
        for (int i = 0; i < NWORDS_FIELD; i++)
            printf("%s0x%016llx", i ? ", " : "", (unsigned long long)coord[c][i]);
        puts("]");
    }
}

#ifdef POKE_TEST_RADIX52
static inline void fp2_from64(fp2_vec_t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}
#else
#define fp2_from64 fp2_64to51
#endif

static inline void
fp2_pack4(fp8_t *packed,
                     const fp2_vec_t *a0,
                     const fp2_vec_t *a1,
                     const fp2_vec_t *a2,
                     const fp2_vec_t *a3)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        packed->limb[i] = _SET(a0->im[i], a0->re[i],
                               a1->im[i], a1->re[i],
                               a2->im[i], a2->re[i],
                               a3->im[i], a3->re[i]);
    }
}

static inline void
fp2_unpack4(fp2_vec_t *a0,
                       fp2_vec_t *a1,
                       fp2_vec_t *a2,
                       fp2_vec_t *a3,
                       const fp8_t *packed)
{
    get_channel_8x1w(a0->re, packed, 6);
    get_channel_8x1w(a0->im, packed, 7);
    get_channel_8x1w(a1->re, packed, 4);
    get_channel_8x1w(a1->im, packed, 5);
    get_channel_8x1w(a2->re, packed, 2);
    get_channel_8x1w(a2->im, packed, 3);
    get_channel_8x1w(a3->re, packed, 0);
    get_channel_8x1w(a3->im, packed, 1);
}

static inline void point_pack4(vfp2_t *packed, const ec_point_51t points[4])
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        packed->re.limb[i] = _SET(points[0].X.re[i], points[0].Z.re[i],
                                  points[1].X.re[i], points[1].Z.re[i],
                                  points[2].X.re[i], points[2].Z.re[i],
                                  points[3].X.re[i], points[3].Z.re[i]);
        packed->im.limb[i] = _SET(points[0].X.im[i], points[0].Z.im[i],
                                  points[1].X.im[i], points[1].Z.im[i],
                                  points[2].X.im[i], points[2].Z.im[i],
                                  points[3].X.im[i], points[3].Z.im[i]);
    }
}

static inline int
point_eq_inf(const ec_point_t *a, const ec_point_t *b)
{
    fp2_t lhs, rhs;

    if (ec_is_zero(a) || ec_is_zero(b)) {
        return ec_is_zero(a) && ec_is_zero(b);
    }

    fp2_mul(&lhs, &a->x, &b->z);
    fp2_mul(&rhs, &b->x, &a->z);
    fp2_sub(&lhs, &lhs, &rhs);
    return fp2_is_zero(&lhs);
}

static inline void
basis_weil(fp2_t *r,
                         const ec_point_51t *QnP51,
                         const ec_point_51t *nP51,
                         const ec_point_51t *PnQ51,
                         const ec_point_51t *nQ51,
                         const ec_point_t *P,
                         const ec_point_t *Q)
{
    fp2_t qnp_ratio, pnq_ratio;
    ec_point_t QnP, nP, PnQ;
    ec_point_t nQ;

    ec51to64(&QnP, QnP51);
    ec51to64(&nP, nP51);
    ec51to64(&PnQ, PnQ51);
    ec51to64(&nQ, nQ51);

    ratio(&qnp_ratio, &QnP, &nP, Q);
    ratio(&pnq_ratio, &PnQ, &nQ, P);
    fp2_inv(&pnq_ratio);
    fp2_mul(r, &qnp_ratio, &pnq_ratio);
}

static inline int
scalar_equal(const digit_t *a, const digit_t *b)
{
    return memcmp(a, b, NWORDS_ORDER * sizeof(digit_t)) == 0;
}

static inline void
basis_generator(fp2_t *g, const ec_basis_t *source, const digit_t *n, int n_bitlen)
{
    ec_basis_t PQ = *source;
    ec_curve_t curve = CURVE_E0;
    ec_point_t AC, A24;

    fp2_copy(&AC.x, &curve.A);
    fp2_copy(&AC.z, &curve.C);
    A24_from_AC(&A24, &AC);
    weil_odd(g, n, n_bitlen, &PQ.P, &PQ.Q, &PQ.PmQ, &A24);
}

static inline void
basis_generator35(fp2_t *g)
{
    fp2_t g3, g5;

    basis_generator(&g3, &BASIS_THREE, THREEpF, THREEpF_bitlen);
    basis_generator(&g5, &BASIS_C, FIVEpF, FIVEpF_bitlen);
    fp2_mul(g, &g3, &g5);
}

static inline void
scalar_mask(digit_t scalar[NWORDS_ORDER], unsigned bits)
{
    const unsigned used_words = (bits + 63u) / 64u;
    const unsigned top_bits = bits - 64u * (used_words - 1u);
    const digit_t top_mask = (top_bits == 64u) ? ~(digit_t)0 : (((digit_t)1 << top_bits) - 1u);

    scalar[used_words - 1u] &= top_mask;
    for (unsigned i = used_words; i < NWORDS_ORDER; i++) {
        scalar[i] = 0;
    }
}

static inline uint64_t
hash_word(uint64_t acc, uint64_t x)
{
    acc ^= x + UINT64_C(0x9e3779b97f4a7c15) + (acc << 6) + (acc >> 2);
    return acc;
}

static inline void
curve_fixture(ec_curve_t *curve, ec_basis_t basis[3])
{
    ec_isog_odd_t isog = { 0 };
    digit_t scalar[NWORDS_ORDER] = { 0 };
    ibz_t order, remainder;
    ec_point_t a24;

    ibz_init(&order);
    ibz_init(&remainder);
    ibz_div(&order, &remainder, &TORSION_PLUS_3POWER, &ibz_const_three);
    ibz_to_digits(scalar, &order);
    isog.curve = CURVE_E0;
    AC_to_A24(&a24, &isog.curve);
    xMULv2(&isog.ker_plus, &BASIS_THREE.P, scalar, ibz_bitsize(&order), &a24);
    ec_set_zero(&isog.ker_minus);
    isog.degree[0] = 1;
    basis[0] = BASIS_EVEN;
    basis[1] = BASIS_C;
    basis[2] = BASIS_THREE;
    ec_point_t points[9];
    for (int i = 0; i < 3; i++) {
        points[3 * i] = basis[i].P;
        points[3 * i + 1] = basis[i].Q;
        points[3 * i + 2] = basis[i].PmQ;
    }
    ec_eval_three(curve, &isog, points, 9);
    for (int i = 0; i < 3; i++) {
        basis[i].P = points[3 * i];
        basis[i].Q = points[3 * i + 1];
        basis[i].PmQ = points[3 * i + 2];
    }
    if (fp2_is_zero(&curve->A)) {
        fprintf(stderr, "general-curve fixture has A=0\n");
        abort();
    }
    fp2_inv(&curve->C);
    fp2_mul(&curve->A, &curve->A, &curve->C);
    fp2_set_one(&curve->C);
    curve->is_A24_computed_and_normalized = false;
    ec_curve_normalize_A24(curve);
    ibz_finalize(&remainder);
    ibz_finalize(&order);
}

static inline void
scalar_seed(digit_t *scalar, int nwords, uint64_t seed)
{
    uint64_t state = seed;

    for (int i = 0; i < nwords; i++) {
        scalar[i] = (digit_t)rng_next(&state);
    }
}

static inline void
scalar_sub(digit_t *out, const digit_t *a, const digit_t *b, const digit_t *order)
{
    digit_t tmp[NWORDS_ORDER], ca[NWORDS_ORDER], cb[NWORDS_ORDER];

    memcpy(ca, a, sizeof(ca));
    memcpy(cb, b, sizeof(cb));
    if (mp_compare(ca, cb, NWORDS_ORDER) >= 0) {
        mp_sub(out, a, b, NWORDS_ORDER);
        return;
    }

    mp_add(tmp, a, order, NWORDS_ORDER);
    mp_sub(out, tmp, b, NWORDS_ORDER);
}

#ifdef POKE_TEST_RADIX52
static inline void
fp2_to64(fp2_t *dst, const fp2_vec_t *src)
{
    mp_51to64(&dst->re, &src->re);
    mp_51to64(&dst->im, &src->im);
}
#else
#define fp2_to64 fp2_51to64
#endif

static inline uint64_t
fp2_hashv(const fp2_vec_t *a)
{
    uint64_t acc = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        acc = hash_word(acc, a->re[i]);
        acc = hash_word(acc, a->im[i]);
    }

    return acc;
}

static inline uint64_t
fp2_hash(const fp2_t *a)
{
    uint64_t acc = 0;

    for (int i = 0; i < NWORDS_FIELD; i++) {
        acc = hash_word(acc, a->re[i]);
        acc = hash_word(acc, a->im[i]);
    }

    return acc;
}

static inline uint64_t
fp_hashv(const fp_vec_t a)
{
    uint64_t acc = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        acc = hash_word(acc, a[i]);
    }

    return acc;
}

static void
order_sub(digit_t *scalar, const digit_t *order, digit_t value)
{
    digit_t small[NWORDS_ORDER];

    memset(small, 0, NWORDS_ORDER * sizeof(digit_t)); (small)[0] = value;
    mp_sub(scalar, order, small, NWORDS_ORDER);
}

static void
dlog_fixture(ec_basis_t *PQ, ec_basis_t *basis, ec_curve_t *curve, const ec_basis_t *source, const digit_t *order)
{
    digit_t p1[NWORDS_ORDER], q1[NWORDS_ORDER], p2[NWORDS_ORDER];
    digit_t q2[NWORDS_ORDER], pmq_p[NWORDS_ORDER], pmq_q[NWORDS_ORDER];

    *curve = CURVE_E0;
    *PQ = *source;

    order_sub(p1, order, 7);
    order_sub(q1, order, 17);
    order_sub(p2, order, 103);
    order_sub(q2, order, 409);
    scalar_sub(pmq_p, p1, p2, order);
    scalar_sub(pmq_q, q1, q2, order);

    ec_biscalar_mul(&basis->P, curve, p1, q1, PQ);
    ec_biscalar_mul(&basis->Q, curve, p2, q2, PQ);
    ec_biscalar_mul(&basis->PmQ, curve, pmq_p, pmq_q, PQ);
}

#endif
