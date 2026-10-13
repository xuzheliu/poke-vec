#include "../hdx/gluing_dbl.h"
#include <bench.h>
#include <curve.h>
#include <ec_params.h>
#include <hd_opt.h>
#include "sqisign_schedule.h"

#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if FP51_LIMBS == 9
#include <fpx.h>
#define BACKEND_NAME "r51p431"
#define STACK_XDBL xDBL_4x1x2x1w
#elif FP51_LIMBS == 13
#include <fpx.h>
#define BACKEND_NAME "r51p648"
#define STACK_XDBL xDBL_4x1x2x1w
#elif FP51_LIMBS == 17
#include <fpx.h>
#define BACKEND_NAME "r51p863"
#define STACK_XDBL xDBL_4x1x2x1w
#else
#error Unsupported RADIX-51 backend
#endif

extern const ec_basis_t BASIS_EVEN;
extern const ec_curve_t CURVE_E0;

enum { LANES = 4, STACK_CAPACITY = POWER_OF_2 + 1 };

typedef struct {
    fp8_t X, Y, Z;
} packed_jacobian_t;

typedef struct {
    const char *name;
    ec_curve_t curve[LANES];
    jac_point_t affine[LANES];
    fp2_vec_t x[LANES], y[LANES], one[LANES], A[LANES];
    fp2_vec_t A24[LANES], C24[LANES];
} fixture_t;

static volatile uint64_t bench_sink;

static void
set_small_pair(fp2_t *out, unsigned re, unsigned im)
{
    fp_set_small(&out->re, re);
    fp_set_small(&out->im, im);
}

/* Match the production 4x2x1w ABI: point 0 occupies physical lanes 6/7. */
static void
pack4(fp8_t *out, const fp2_vec_t values[LANES])
{
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        out->limb[limb] = _mm512_set_epi64(
            values[0].im[limb], values[0].re[limb],
            values[1].im[limb], values[1].re[limb],
            values[2].im[limb], values[2].re[limb],
            values[3].im[limb], values[3].re[limb]);
    }
}

static void
unpack4(fp2_t out[LANES], const fp8_t *in)
{
    fp2_vec_t values[LANES];
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        uint64_t words[8];
        _mm512_storeu_si512(words, in->limb[limb]);
        for (int lane = 0; lane < LANES; lane++) {
            values[lane].re[limb] = words[6 - 2 * lane];
            values[lane].im[limb] = words[7 - 2 * lane];
        }
    }
    for (int lane = 0; lane < LANES; lane++) {
        fp2_51to64(&out[lane], &values[lane]);
    }
}

static void
pack_jacobian(packed_jacobian_t *out, const jac_point_t points[LANES])
{
    fp2_vec_t x[LANES], y[LANES], z[LANES];
    for (int lane = 0; lane < LANES; lane++) {
        fp2_64to51(&x[lane], &points[lane].x);
        fp2_64to51(&y[lane], &points[lane].y);
        fp2_64to51(&z[lane], &points[lane].z);
    }
    pack4(&out->X, x);
    pack4(&out->Y, y);
    pack4(&out->Z, z);
}

static int
compare_jacobian(const char *label, const packed_jacobian_t *got,
                 const jac_point_t want[LANES], int index)
{
    fp2_t x[LANES], y[LANES], z[LANES];
    unpack4(x, &got->X);
    unpack4(y, &got->Y);
    unpack4(z, &got->Z);
    for (int lane = 0; lane < LANES; lane++) {
        jac_point_t point = { .x = x[lane], .y = y[lane], .z = z[lane] };
        /* Reject zero triples: cross-multiplication alone would accept them. */
        if ((fp2_is_zero(&point.x) && fp2_is_zero(&point.y) && fp2_is_zero(&point.z)) ||
            !is_jac_equal(&point, &want[lane]) ||
            (!!fp2_is_zero(&point.z) != !!fp2_is_zero(&want[lane].z))) {
            fprintf(stderr, "%s mismatch index=%d lane=%d\n", label, index, lane);
            return 0;
        }
    }
    return 1;
}

static void
finish_fixture(fixture_t *fixture)
{
    for (int lane = 0; lane < LANES; lane++) {
        fp2_t a24, c24;
        fp2_64to51(&fixture->x[lane], &fixture->affine[lane].x);
        fp2_64to51(&fixture->y[lane], &fixture->affine[lane].y);
        fp2_64to51(&fixture->one[lane], &fixture->affine[lane].z);
        fp2_64to51(&fixture->A[lane], &fixture->curve[lane].A);
        set_small_pair(&c24, 2, 0);
        fp2_add(&a24, &fixture->curve[lane].A, &c24);
        set_small_pair(&c24, 4, 0);
        fp2_64to51(&fixture->A24[lane], &a24);
        fp2_64to51(&fixture->C24[lane], &c24);
    }
}

static int
make_fixture(fixture_t *fixture, int nonzero_A)
{
    fixture->name = nonzero_A ? "nonzero_A" : "E0_even_basis";
    for (int lane = 0; lane < LANES; lane++) {
        fixture->curve[lane] = CURVE_E0;
        if (!nonzero_A) {
            ec_point_t point = (lane & 1) ? BASIS_EVEN.Q : BASIS_EVEN.P;
            lift_point(&fixture->affine[lane], &point, &fixture->curve[lane]);
            if (lane >= 2) {
                fp2_neg(&fixture->affine[lane].y, &fixture->affine[lane].y);
            }
        } else {
            fp2_t square, rhs, check;
            set_small_pair(&fixture->curve[lane].A, 5 + 2 * lane, 1 + lane);
            fp2_set_one(&fixture->curve[lane].C);
            int found = 0;
            for (unsigned candidate = 2; candidate < 512; candidate++) {
                set_small_pair(&fixture->affine[lane].x, candidate, 3 + lane);
                fp2_sqr(&square, &fixture->affine[lane].x);
                fp2_mul(&rhs, &square, &fixture->curve[lane].A);
                fp2_mul(&square, &square, &fixture->affine[lane].x);
                fp2_add(&rhs, &rhs, &square);
                fp2_add(&rhs, &rhs, &fixture->affine[lane].x);
                if (!fp2_is_zero(&rhs) && fp2_is_square(&rhs)) {
                    fixture->affine[lane].y = rhs;
                    fp2_sqrt(&fixture->affine[lane].y);
                    fp2_sqr(&check, &fixture->affine[lane].y);
                    if (!fp2_is_equal(&check, &rhs)) {
                        return 0;
                    }
                    fp2_set_one(&fixture->affine[lane].z);
                    found = 1;
                    break;
                }
            }
            if (!found) {
                return 0;
            }
        }
    }
    finish_fixture(fixture);
    return 1;
}

/* Distinct projective scales catch mistaken X/Z versus X/Z^2 conversions. */
static void
rescale_points(jac_point_t out[LANES], const fixture_t *fixture, unsigned round)
{
    for (int lane = 0; lane < LANES; lane++) {
        fp2_t z, z2, z3;
        if (round == 0) {
            fp2_set_one(&z);
        } else {
            set_small_pair(&z, 2 + lane + round, lane + round);
        }
        fp2_sqr(&z2, &z);
        fp2_mul(&z3, &z2, &z);
        fp2_mul(&out[lane].x, &fixture->affine[lane].x, &z2);
        fp2_mul(&out[lane].y, &fixture->affine[lane].y, &z3);
        out[lane].z = z;
    }
}

/* Each component holds [X0,Y0,X1,Y1,X2,Y2,X3,Y3], high lane first. */
static void
to_four(vfp2_t *xy, vfp2_t *tz, const packed_jacobian_t *in)
{
    const __m512i re = VSET(6, 14, 4, 12, 2, 10, 0, 8);
    const __m512i im = VSET(7, 15, 5, 13, 3, 11, 1, 9);
    const __m512i zr = VSET(0, 6, 0, 4, 0, 2, 0, 0);
    const __m512i zi = VSET(0, 7, 0, 5, 0, 3, 0, 1);
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        xy->re.limb[limb] = _mm512_permutex2var_epi64(in->X.limb[limb], re, in->Y.limb[limb]);
        xy->im.limb[limb] = _mm512_permutex2var_epi64(in->X.limb[limb], im, in->Y.limb[limb]);
        tz->re.limb[limb] = _mm512_maskz_permutexvar_epi64(0x55, zr, in->Z.limb[limb]);
        tz->im.limb[limb] = _mm512_maskz_permutexvar_epi64(0x55, zi, in->Z.limb[limb]);
    }
}

static void
from_four(packed_jacobian_t *out, const vfp2_t *xy, const vfp2_t *tz)
{
    const __m512i x = VSET(15, 7, 13, 5, 11, 3, 9, 1);
    const __m512i yz = VSET(14, 6, 12, 4, 10, 2, 8, 0);
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        out->X.limb[limb] = _mm512_permutex2var_epi64(xy->re.limb[limb], x, xy->im.limb[limb]);
        out->Y.limb[limb] = _mm512_permutex2var_epi64(xy->re.limb[limb], yz, xy->im.limb[limb]);
        out->Z.limb[limb] = _mm512_permutex2var_epi64(tz->re.limb[limb], yz, tz->im.limb[limb]);
    }
}

typedef void (*double_iter_fn)(vfp2_t *, vfp2_t *, const vfp2_t *, const vfp2_t *,
                               const vfp2_t *, const fp8_t *, const vfp2_t *, unsigned);

static void
init_curves(vfp2_t *A, fp8_t *inv3, vfp2_t *one, const fixture_t *fixture)
{
    fp2_t three;
    fp2_vec_t third;
    fp2_set_zero(&three);
    fp_set_small(&three.re, 3);
    fp_inv(&three.re);
    fp2_64to51(&third, &three);
    for (int i = 0; i < FP51_LIMBS; ++i) {
        inv3->limb[i] = VSET1(third.re[i]);
        one->re.limb[i] = VSET1(R51[i]);
        one->im.limb[i] = VZERO;
        A->re.limb[i] = VSET(fixture->A[0].re[i], fixture->A[1].re[i],
                            fixture->A[0].re[i], fixture->A[1].re[i],
                            fixture->A[2].re[i], fixture->A[3].re[i],
                            fixture->A[2].re[i], fixture->A[3].re[i]);
        A->im.limb[i] = VSET(fixture->A[0].im[i], fixture->A[1].im[i],
                            fixture->A[0].im[i], fixture->A[1].im[i],
                            fixture->A[2].im[i], fixture->A[3].im[i],
                            fixture->A[2].im[i], fixture->A[3].im[i]);
    }
}

/* Use a+p for each base-field value, retaining normalized limbs and [0,2p). */
static void
add_modulus_representative(fp8_t *value)
{
    uint64_t words[FP51_LIMBS][8];
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        _mm512_storeu_si512(words[limb], value->limb[limb]);
    }
    for (int lane = 0; lane < 8; lane++) {
        int compare = 0;
        for (int limb = FP51_LIMBS - 1; limb >= 0 && compare == 0; limb--) {
            compare = (words[limb][lane] > P51[limb]) - (words[limb][lane] < P51[limb]);
        }
        if (compare >= 0) {
            int64_t borrow = 0;
            for (int limb = 0; limb < FP51_LIMBS; limb++) {
                int64_t difference = (int64_t)words[limb][lane] - (int64_t)P51[limb] - borrow;
                borrow = difference < 0;
                words[limb][lane] = (uint64_t)(difference + (borrow << FP51_RADIX));
            }
        }
        uint64_t carry = 0;
        for (int limb = 0; limb < FP51_LIMBS; limb++) {
            const uint64_t sum = words[limb][lane] + P51[limb] + carry;
            words[limb][lane] = sum & FP51_MASK;
            carry = sum >> FP51_RADIX;
        }
    }
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        value->limb[limb] = _mm512_loadu_si512(words[limb]);
    }
}

/* Check before scalar conversion, which would hide an out-of-range result. */
static int
check_fp8_range(const fp8_t *value)
{
    uint64_t words[FP51_LIMBS][8];
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        _mm512_storeu_si512(words[limb], value->limb[limb]);
        for (int lane = 0; lane < 8; lane++) {
            if (words[limb][lane] > FP51_MASK) return 0;
        }
    }
    for (int lane = 0; lane < 8; lane++) {
        int compare = 0;
        for (int limb = FP51_LIMBS - 1; limb >= 0 && compare == 0; limb--) {
            compare = (words[limb][lane] > P51_X2[limb]) -
                      (words[limb][lane] < P51_X2[limb]);
        }
        if (compare >= 0) return 0;
    }
    return 1;
}

/* Detect wrong paper formulas, WS conversion, doubling counts and aliasing. */
static int
check_doubling(const fixture_t *fixture)
{
    const unsigned counts[] = { 0, 1, 2, 3, 7, 31 };
    const double_iter_fn methods[] = {
        VectorizedBatchedDBLIter, VectorizedBatchedDBLWIter, VectorizedBatchedDoubleIter,
        gluing_dblw_iter
    };
    const char *names[] = {
        "VectorizedBatchedDBLIter", "VectorizedBatchedDBLWIter", "VectorizedBatchedDoubleIter",
        "production gluing_dblw_iter"
    };
    for (unsigned scenario = 0; scenario < 12; scenario++) {
        const unsigned scale = scenario < 3 ? scenario : 1;
        const int special = scenario >= 4;
        const int dirty = scenario == 3 || (special && (scenario & 1));
        vfp2_t curve_A, one;
        fp8_t inv3;
        jac_point_t input[LANES];
        packed_jacobian_t packed, output;
        vfp2_t xy, tz;
        init_curves(&curve_A, &inv3, &one, fixture);
        rescale_points(input, fixture, scale);
        if (special) {
            /* Rotate both infinity encodings and the rational 2-torsion
             * point through every lane to catch incorrect restore masks.
             * The remaining finite point detects leakage between lanes. */
            const unsigned first = (scenario - 4) / 2;
            jac_point_t *inf0 = &input[first];
            jac_point_t *inf1 = &input[(first + 1) % LANES];
            jac_point_t *torsion = &input[(first + 2) % LANES];
            fp2_set_zero(&inf0->x);
            fp2_set_one(&inf0->y);
            fp2_set_zero(&inf0->z);
            fp2_set_one(&inf1->x);
            fp2_set_one(&inf1->y);
            fp2_set_zero(&inf1->z);
            fp2_set_zero(&torsion->x);
            fp2_set_zero(&torsion->y);
            fp2_set_one(&torsion->z);
        }
        pack_jacobian(&packed, input);
        to_four(&xy, &tz, &packed);
        if (dirty) {
            /* Exercise both matching and mixed 0/p encodings of Fp2 zero. */
            add_modulus_representative(&xy.re);
            add_modulus_representative(&tz.im);
            if ((scenario & 2) == 0) {
                add_modulus_representative(&xy.im);
                add_modulus_representative(&tz.re);
            }
            add_modulus_representative(&curve_A.re);
            add_modulus_representative(&curve_A.im);
        }
        from_four(&output, &xy, &tz);
        if (!compare_jacobian("four-point packing roundtrip", &output, input, (int)scale)) {
            return 0;
        }
        for (size_t n_index = 0; n_index < sizeof(counts) / sizeof(counts[0]); n_index++) {
            const unsigned n = counts[n_index];
            jac_point_t want[LANES];
            memcpy(want, input, sizeof(want));
            for (unsigned j = 0; j < n; j++) {
                for (int lane = 0; lane < LANES; lane++) {
                    DBL(&want[lane], &want[lane], &fixture->curve[lane]);
                }
            }
            for (size_t method = 0; method < sizeof(methods) / sizeof(methods[0]); method++) {
                for (int alias = 0; alias < 2; alias++) {
                    vfp2_t result_xy = xy, result_tz = tz;
                    methods[method](&result_xy, &result_tz,
                                    alias ? &result_xy : &xy,
                                    alias ? &result_tz : &tz,
                                    &curve_A, &inv3, &one, n);
                    if (!check_fp8_range(&result_xy.re) || !check_fp8_range(&result_xy.im) ||
                        !check_fp8_range(&result_tz.re) || !check_fp8_range(&result_tz.im)) {
                        fprintf(stderr, "%s output range scenario=%u n=%u alias=%d\n",
                                names[method], scenario, n, alias);
                        return 0;
                    }
                    from_four(&output, &result_xy, &result_tz);
                    if (!compare_jacobian(names[method], &output, want, (int)n)) {
                        fprintf(stderr, "fixture=%s scenario=%u scale=%u alias=%d special=%d dirty=%d\n",
                                fixture->name, scenario, scale, alias, special, dirty);
                        return 0;
                    }
                }
            }
        }
    }
    return 1;
}

typedef void (*add_components_fn)(fp8_t *, fp8_t *, fp8_t *, const fp8_t *, const fp8_t *,
                                  const fp8_t *, const fp8_t *, const fp8_t *, const fp8_t *,
                                  const fp8_t *);

typedef struct {
    packed_jacobian_t P, Q;
    fp8_t A;
} add_components_input_t;

static void
prepare_add_components(add_components_input_t *packed, jac_point_t P[LANES],
                       jac_point_t Q[LANES], ec_curve_t curves[LANES],
                       const fixture_t *fixture, unsigned round, int shared_Q)
{
    fixture_t pfixture = *fixture, qfixture;
    if (shared_Q) {
        /* The paper's two curves and two repeated Q operands, with four
         * different P points. The general case uses four different curves. */
        for (int lane = 2; lane < LANES; lane++) {
            pfixture.curve[lane] = pfixture.curve[lane - 2];
            pfixture.A[lane] = pfixture.A[lane - 2];
            pfixture.affine[lane] = pfixture.affine[lane - 2];
            fp2_neg(&pfixture.affine[lane].y, &pfixture.affine[lane].y);
        }
    }
    qfixture = pfixture;
    for (int lane = 0; lane < LANES; lane++) {
        const int source = shared_Q ? lane % 2 : lane;
        curves[lane] = pfixture.curve[lane];
        DBL(&qfixture.affine[lane], &pfixture.affine[source], &curves[lane]);
    }
    rescale_points(P, &pfixture, round);
    rescale_points(Q, &qfixture, round + 4);
    if (shared_Q) {
        Q[2] = Q[0];
        Q[3] = Q[1];
    }
    pack_jacobian(&packed->P, P);
    pack_jacobian(&packed->Q, Q);
    pack4(&packed->A, pfixture.A);
    if (round & 1U) {
        add_modulus_representative(&packed->P.X);
        add_modulus_representative(&packed->P.Y);
        add_modulus_representative(&packed->P.Z);
        add_modulus_representative(&packed->Q.X);
        add_modulus_representative(&packed->Q.Y);
        add_modulus_representative(&packed->Q.Z);
        add_modulus_representative(&packed->A);
    }
}

static int
components_in_range(const fp8_t *value)
{
    uint64_t limbs[FP51_LIMBS][8];
    for (int i = 0; i < FP51_LIMBS; i++) {
        _mm512_storeu_si512(limbs[i], value->limb[i]);
        for (int lane = 0; lane < 8; lane++)
            if (limbs[i][lane] > FP51_MASK)
                return 0;
    }
    for (int lane = 0; lane < 8; lane++) {
        int cmp = 0;
        for (int i = FP51_LIMBS - 1; i >= 0 && cmp == 0; i--)
            cmp = (limbs[i][lane] > P51_X2[i]) - (limbs[i][lane] < P51_X2[i]);
        if (cmp >= 0)
            return 0;
    }
    return 1;
}

/* A swapped operand, incorrect lazy range, or missing curve term must fail
 * against both scalar components and independent full Jacobian additions. */
static int
check_add_components(const fixture_t *fixture)
{
    const add_components_fn methods[] = {
        jac_addcomponents_4x2x1w, VectorizedBatchedAddComponents
    };
    const char *names[] = { "POKE ADDComponents", "Alg11 ADDComponents" };
    for (int shared_Q = 0; shared_Q < 2; shared_Q++) {
        for (unsigned round = 0; round < 8; round++) {
            jac_point_t P[LANES], Q[LANES];
            ec_curve_t curves[LANES];
            add_components_input_t in;
            add_components_t want[LANES];
            prepare_add_components(&in, P, Q, curves, fixture, round, shared_Q);
            for (int lane = 0; lane < LANES; lane++)
                jac_to_xz_add_components(&want[lane], &P[lane], &Q[lane], &curves[lane]);
            for (unsigned method = 0; method < sizeof(methods) / sizeof(methods[0]); method++) {
                fp8_t U, V, W;
                fp2_t u[LANES], v[LANES], w[LANES];
                methods[method](&U, &V, &W, &in.P.X, &in.P.Y, &in.P.Z,
                                &in.Q.X, &in.Q.Y, &in.Q.Z, &in.A);
                if (!components_in_range(&U) || !components_in_range(&V) || !components_in_range(&W)) {
                    fprintf(stderr, "%s output outside [0,2p) fixture=%s round=%u shared_Q=%d\n",
                            names[method], fixture->name, round, shared_Q);
                    return 0;
                }
                unpack4(u, &U);
                unpack4(v, &V);
                unpack4(w, &W);
                for (int lane = 0; lane < LANES; lane++) {
                    if (!fp2_is_equal(&u[lane], &want[lane].u) ||
                        !fp2_is_equal(&v[lane], &want[lane].v) ||
                        !fp2_is_equal(&w[lane], &want[lane].w)) {
                        fprintf(stderr, "%s scalar mismatch fixture=%s round=%u shared_Q=%d lane=%d\n",
                                names[method], fixture->name, round, shared_Q, lane);
                        return 0;
                    }
                    jac_point_t sum, difference, negQ = Q[lane];
                    ec_point_t plus, minus;
                    fp2_neg(&negQ.y, &negQ.y);
                    ADD(&sum, &P[lane], &Q[lane], &curves[lane]);
                    ADD(&difference, &P[lane], &negQ, &curves[lane]);
                    fp2_sub(&plus.x, &u[lane], &v[lane]);
                    fp2_add(&minus.x, &u[lane], &v[lane]);
                    plus.z = minus.z = w[lane];
                    if (!is_jac_xz_equal(&sum, &plus) || !is_jac_xz_equal(&difference, &minus)) {
                        fprintf(stderr, "%s P+/-Q mismatch fixture=%s round=%u shared_Q=%d lane=%d\n",
                                names[method], fixture->name, round, shared_Q, lane);
                        return 0;
                    }
                }
            }
        }
    }
    return 1;
}

static void
pack_xz(fp8_t *X, fp8_t *Z, const jac_point_t points[LANES])
{
    fp2_vec_t x[LANES], z[LANES];
    for (int lane = 0; lane < LANES; lane++) {
        fp2_t z2;
        fp2_sqr(&z2, &points[lane].z);
        fp2_64to51(&x[lane], &points[lane].x);
        fp2_64to51(&z[lane], &z2);
    }
    pack4(X, x);
    pack4(Z, z);
}

static int
compare_xz(const char *label, const fp8_t *X, const fp8_t *Z,
           const jac_point_t want[LANES], int index)
{
    fp2_t x[LANES], z[LANES];
    unpack4(x, X);
    unpack4(z, Z);
    for (int lane = 0; lane < LANES; lane++) {
        ec_point_t point = { .x = x[lane], .z = z[lane] };
        if ((fp2_is_zero(&point.x) && fp2_is_zero(&point.z)) ||
            !is_jac_xz_equal(&want[lane], &point) ||
            (!!fp2_is_zero(&point.z) != !!fp2_is_zero(&want[lane].z))) {
            fprintf(stderr, "%s mismatch index=%d lane=%d\n", label, index, lane);
            return 0;
        }
    }
    return 1;
}

/* The differential point is P throughout: (P,2P) -> (2P,3P) -> (4P,5P).
 * Scalar Jacobian DBL/ADD independently check both output points, including
 * projective input scales and the full permitted a+p representative range. */
static int
check_production_doubling(const fixture_t *fixture)
{
    for (int dirty = 0; dirty < 2; dirty++) {
        jac_point_t points[LANES], next[LANES], doubled[LANES], added[LANES];
        fp8_t X, Z, Xnext, Znext, XD, ZD, A24, C24;
        rescale_points(points, fixture, 2);
        for (int lane = 0; lane < LANES; lane++) {
            DBL(&next[lane], &points[lane], &fixture->curve[lane]);
        }
        pack_xz(&X, &Z, points);
        pack_xz(&Xnext, &Znext, next);
        XD = X;
        ZD = Z;
        pack4(&A24, fixture->A24);
        pack4(&C24, fixture->C24);
        if (dirty) {
            add_modulus_representative(&X);
            add_modulus_representative(&Z);
            add_modulus_representative(&Xnext);
            add_modulus_representative(&Znext);
            add_modulus_representative(&XD);
            add_modulus_representative(&ZD);
            add_modulus_representative(&A24);
            add_modulus_representative(&C24);
        }
        for (int alias = 0; alias < 2; alias++) {
            fp8_t outX = X, outZ = Z;
            STACK_XDBL(&outX, &outZ, alias ? &outX : &X, alias ? &outZ : &Z, &A24, &C24);
            if (!compare_xz("production xDBL", &outX, &outZ, next, dirty)) {
                fprintf(stderr, "fixture=%s alias=%d dirty=%d\n", fixture->name, alias, dirty);
                return 0;
            }
        }
        for (int step = 0; step < 5; step++) {
            for (int lane = 0; lane < LANES; lane++) {
                DBL(&doubled[lane], &points[lane], &fixture->curve[lane]);
                ADD(&added[lane], &points[lane], &next[lane], &fixture->curve[lane]);
            }
            xDBLADD_4x1x2x1w(&X, &Z, &Xnext, &Znext, &XD, &ZD, &A24, &C24);
            if (!compare_xz("xDBLADD doubled", &X, &Z, doubled, step) ||
                !compare_xz("xDBLADD added", &Xnext, &Znext, added, step)) {
                fprintf(stderr, "fixture=%s dirty=%d\n", fixture->name, dirty);
                return 0;
            }
            memcpy(points, doubled, sizeof(points));
            memcpy(next, added, sizeof(next));
            if (dirty) {
                add_modulus_representative(&X);
                add_modulus_representative(&Z);
                add_modulus_representative(&Xnext);
                add_modulus_representative(&Znext);
            }
        }
    }
    return 1;
}

typedef struct {
    const fixture_t *fixture;
    const char *strategy_name;
    const int *strategy;
    unsigned segments, doublings, e;
    fp8_t A, A24, C24;
    fp8_t kernel_X, kernel_Z;
    packed_jacobian_t seed;
    vfp2_t curve_A, one;
    fp8_t inv3;
} stack_job_t;

static int
prepare_job(stack_job_t *job, const fixture_t *fixture, const char *name,
            const int *strategy, unsigned strategy_size, unsigned e)
{
    if (e == 0 || e > POWER_OF_2) {
        return 0;
    }
    job->fixture = fixture;
    job->strategy_name = name;
    job->strategy = strategy;
    job->e = e;
    job->segments = 0;
    job->doublings = 0;
    while (job->doublings != e - 1) {
        if (job->segments >= strategy_size || job->segments + 1 >= STACK_CAPACITY ||
            strategy[job->segments] <= 0 ||
            (unsigned)strategy[job->segments] > e - 1 - job->doublings) {
            fprintf(stderr, "invalid strategy=%s e=%u index=%u\n", name, e, job->segments);
            return 0;
        }
        job->doublings += (unsigned)strategy[job->segments++];
    }
    /* Fixed curve constants and common input preparation are not timed. */
    pack4(&job->A, fixture->A);
    pack4(&job->A24, fixture->A24);
    pack4(&job->C24, fixture->C24);
    pack4(&job->seed.X, fixture->x);
    pack4(&job->seed.Y, fixture->y);
    pack4(&job->seed.Z, fixture->one);
    /* gluingisogeny receives projective kernel X/Z and already-packed
     * affine xP/yP. Exercise independent non-unit kernel Z coordinates. */
    jac_point_t projective[LANES];
    rescale_points(projective, fixture, 2);
    pack_xz(&job->kernel_X, &job->kernel_Z, projective);
    init_curves(&job->curve_A, &job->inv3, &job->one, fixture);
    return 1;
}

/* Exact production x-only stack schedule, including its initial xDBL and
 * recovery of every retained slot, including the original point and the top. */
static void
run_poke_stack(packed_jacobian_t out[STACK_CAPACITY], const stack_job_t *job)
{
    fp8_t X[STACK_CAPACITY], Z[STACK_CAPACITY];
    fp8_t Xnext[STACK_CAPACITY], Znext[STACK_CAPACITY];
    fp8_t xP, yP;
    xP = job->seed.X;
    yP = job->seed.Y;
    X[0] = job->kernel_X;
    Z[0] = job->kernel_Z;
    STACK_XDBL(&Xnext[0], &Znext[0], &X[0], &Z[0], &job->A24, &job->C24);
    for (unsigned slot = 1; slot <= job->segments; slot++) {
        X[slot] = X[slot - 1];
        Z[slot] = Z[slot - 1];
        Xnext[slot] = Xnext[slot - 1];
        Znext[slot] = Znext[slot - 1];
        for (int j = 0; j < job->strategy[slot - 1]; j++) {
            xDBLADD_4x1x2x1w(&X[slot], &Z[slot], &Xnext[slot], &Znext[slot],
                              &X[0], &Z[0], &job->A24, &job->C24);
        }
    }
    for (unsigned slot = 0; slot <= job->segments; slot++) {
        lift_point_from_y_and_next_4x2x1w(&out[slot].X, &out[slot].Y, &out[slot].Z,
                                          &xP, &yP, &X[slot], &Z[slot],
                                          &Xnext[slot], &Znext[slot], &job->A);
    }
}

static void
run_poke_stack_packed(packed_jacobian_t out[STACK_CAPACITY], const stack_job_t *job)
{
    vfp2_t P[STACK_CAPACITY], Q[STACK_CAPACITY], curve;
    gluing_ladder_start(&P[0], &Q[0], &curve,
                        &job->kernel_X, &job->kernel_Z, &job->A24, &job->C24);
    for (unsigned slot = 1; slot <= job->segments; slot++) {
        P[slot] = P[slot-1]; Q[slot] = Q[slot-1];
        for (int j = 0; j < job->strategy[slot-1]; j++)
            xDBLADD_4x2x1x1w(&P[slot], &Q[slot], &P[0], &curve);
    }
    for (unsigned slot = 0; slot <= job->segments; slot++)
        gluing_ladder_lift(&out[slot].X, &out[slot].Y, &out[slot].Z,
                           &P[slot], &Q[slot], &job->seed.X, &job->seed.Y, &job->A);
}

static void
run_sqisign_stack(packed_jacobian_t out[STACK_CAPACITY], const stack_job_t *job,
                  double_iter_fn method)
{
    vfp2_t xy[STACK_CAPACITY], tz[STACK_CAPACITY];
    vfp2_t curve_A;
    const __m512i re = VSET(6,4,6,4,2,0,2,0);
    const __m512i im = VSET(7,5,7,5,3,1,3,1);
    for (int i = 0; i < FP51_LIMBS; i++) {
        curve_A.re.limb[i] = VPERMV(re, job->A.limb[i]);
        curve_A.im.limb[i] = VPERMV(im, job->A.limb[i]);
    }
    to_four(&xy[0], &tz[0], &job->seed);
    for (unsigned slot = 1; slot <= job->segments; slot++) {
        method(&xy[slot], &tz[slot], &xy[slot - 1], &tz[slot - 1],
               &curve_A, &job->inv3, &job->one,
               (unsigned)job->strategy[slot - 1]);
    }
    for (unsigned slot = 0; slot <= job->segments; slot++) {
        from_four(&out[slot], &xy[slot], &tz[slot]);
    }
}

static int
check_stack(const stack_job_t *job)
{
    const double_iter_fn methods[] = {
        NULL, NULL, VectorizedBatchedDBLIter, VectorizedBatchedDBLWIter, VectorizedBatchedDoubleIter,
        gluing_dblw_iter
    };
    const char *names[] = {
        "xDBLADD_4x2x1x1w+lift", "xDBLADD_4x1x2x1w+lift", "VectorizedBatchedDBLIter stack",
        "VectorizedBatchedDBLWIter stack", "VectorizedBatchedDoubleIter stack",
        "retained gluing_dblw_iter stack"
    };
    packed_jacobian_t output[STACK_CAPACITY];
    for (size_t method = 0; method < sizeof(methods) / sizeof(methods[0]); method++) {
        jac_point_t want[LANES];
        memcpy(want, job->fixture->affine, sizeof(want));
        if (method == 0) {
            run_poke_stack_packed(output, job);
        } else if (method == 1) {
            run_poke_stack(output, job);

        } else {
            run_sqisign_stack(output, job, methods[method]);
        }
        for (unsigned slot = 0; slot <= job->segments; slot++) {
            if (slot != 0) {
                for (int j = 0; j < job->strategy[slot - 1]; j++) {
                    for (int lane = 0; lane < LANES; lane++) {
                        DBL(&want[lane], &want[lane], &job->fixture->curve[lane]);
                    }
                }
            }
            if (!compare_jacobian(names[method], &output[slot], want, (int)slot)) {
                fprintf(stderr, "fixture=%s strategy=%s e=%u\n",
                        job->fixture->name, job->strategy_name, job->e);
                return 0;
            }
        }
    }
    return 1;
}

static int
check_strategies(const fixture_t *fixture)
{
    const int empty[] = { 0 }, one[] = { 1 }, two[] = { 2 }, multi[] = { 1, 2, 3, 1 };
    const struct {
        const char *name;
        const int *steps;
        unsigned length, e;
    } cases[] = {
        { "empty", empty, 0, 1 }, { "one", one, 1, 2 }, { "two", two, 1, 3 },
        { "multi", multi, 4, 8 },
        { "strategies[2]", strategies[2], sizeof(strategies[2]) / sizeof(int), POWER_OF_2 - 2 },
#if FP51_LIMBS == 9
        { "stragey22", stragey22, sizeof(stragey22) / sizeof(int), POWER_OF_2 - 2 },
#endif
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        stack_job_t job;
        if (!prepare_job(&job, fixture, cases[i].name, cases[i].steps, cases[i].length, cases[i].e) ||
            !check_stack(&job)) {
            return 0;
        }
    }
    return 1;
}

static int
compare_double(const void *left, const void *right)
{
    const double a = *(const double *)left;
    const double b = *(const double *)right;
    return (a > b) - (a < b);
}

static double
median(double *samples, unsigned count)
{
    qsort(samples, count, sizeof(*samples), compare_double);
    if (count & 1U) {
        return samples[count / 2];
    }
    return (samples[count / 2 - 1] + samples[count / 2]) * 0.5;
}

enum { ADD_COMPONENTS_INNER = 64 };

static uint64_t
measure_add_components(const add_components_input_t *in, add_components_fn method)
{
    fp8_t U, V, W;
    const uint64_t start = (uint64_t)cpucycles();
    for (unsigned i = 0; i < ADD_COMPONENTS_INNER; i++)
        method(&U, &V, &W, &in->P.X, &in->P.Y, &in->P.Z,
               &in->Q.X, &in->Q.Y, &in->Q.Z, &in->A);
    const uint64_t elapsed = (uint64_t)cpucycles() - start;
    bench_sink ^= (uint64_t)_mm_cvtsi128_si64(_mm512_castsi512_si128(U.limb[0]));
    bench_sink ^= (uint64_t)_mm_cvtsi128_si64(_mm512_castsi512_si128(V.limb[0]));
    bench_sink ^= (uint64_t)_mm_cvtsi128_si64(_mm512_castsi512_si128(W.limb[0]));
    return elapsed;
}

static int
benchmark_add_components(const fixture_t *fixture, unsigned pairs)
{
    jac_point_t P[LANES], Q[LANES];
    ec_curve_t curves[LANES];
    add_components_input_t in;
    prepare_add_components(&in, P, Q, curves, fixture, 2, 1);
    double *samples = malloc((size_t)pairs * 3 * sizeof(*samples));
    if (samples == NULL)
        return 0;
    double *poke = samples, *sqisign = samples + pairs, *ratio = samples + 2 * pairs;
    const add_components_fn methods[] = {
        jac_addcomponents_4x2x1w, VectorizedBatchedAddComponents
    };
    for (unsigned pair = 0; pair < pairs + 4; pair++) {
        uint64_t elapsed[2];
        for (unsigned turn = 0; turn < 2; turn++) {
            const unsigned method = (pair + turn) & 1U;
            elapsed[method] = measure_add_components(&in, methods[method]);
        }
        if (pair >= 4) {
            const unsigned index = pair - 4;
            poke[index] = (double)elapsed[0] / ADD_COMPONENTS_INNER;
            sqisign[index] = (double)elapsed[1] / ADD_COMPONENTS_INNER;
            ratio[index] = (double)elapsed[1] / (double)elapsed[0];
        }
    }
    if (getenv("POKE_BENCH_RAW") != NULL) {
        for (unsigned pair = 0; pair < pairs; pair++) {
            printf("bench_pair kind=addcomponents fixture=%s index=%u inner=%u a=%.17g b=%.17g\n",
                   fixture->name, pair, ADD_COMPONENTS_INNER, poke[pair], sqisign[pair]);
        }
    }
    printf("sqisign ADDComponents paired median backend=%s fixture=%s lanes=4 shared_Q=1 "
           "boundary=packed_Jacobian_P_Q_A->packed_U_V_W "
           "field=4x2x1w mul_calls=11 sqr_calls=5 "
           "poke=%.2f alg11=%.2f paired_alg11_over_poke=%.5f "
           "pairs=%u inner=%u units=%s order=AB/BA warmup_pairs=4 "
           "includes=kernel_reductions excludes=input_pack\n",
           BACKEND_NAME, fixture->name, median(poke, pairs), median(sqisign, pairs),
           median(ratio, pairs), pairs, ADD_COMPONENTS_INNER, BENCH_UNITS);
    free(samples);
    return 1;
}

static uint64_t
measure_stack(packed_jacobian_t out[STACK_CAPACITY], const stack_job_t *job,
              double_iter_fn method, int packed)
{
    const uint64_t start = (uint64_t)cpucycles();
    if (packed) {
        run_poke_stack_packed(out, job);
    } else if (method == NULL) {
        run_poke_stack(out, job);
    } else {
        run_sqisign_stack(out, job, method);
    }
    __asm__ volatile("" : : "m"(*(packed_jacobian_t (*)[job->segments+1])out) : "memory");
    const uint64_t elapsed = (uint64_t)cpucycles() - start;
    for (unsigned slot = 0; slot <= job->segments; slot++) {
        bench_sink ^= (uint64_t)_mm_cvtsi128_si64(_mm512_castsi512_si128(out[slot].X.limb[0]));
    }
    return elapsed;
}

static int
benchmark_pair(const stack_job_t *job, const char *name, double_iter_fn method,
               unsigned pairs)
{
    packed_jacobian_t output[STACK_CAPACITY];
    double *samples = malloc((size_t)pairs * 3 * sizeof(*samples));
    if (samples == NULL) {
        return 0;
    }
    double *poke = samples, *sqisign = samples + pairs, *ratio = samples + 2 * pairs;
    for (unsigned i = 0; i < 4; i++) {
        if (i & 1U) {
            measure_stack(output, job, method, 0);
            measure_stack(output, job, NULL, 1);
        } else {
            measure_stack(output, job, NULL, 1);
            measure_stack(output, job, method, 0);
        }
    }
    for (unsigned pair = 0; pair < pairs; pair++) {
        if (pair & 1U) {
            sqisign[pair] = (double)measure_stack(output, job, method, 0);
            poke[pair] = (double)measure_stack(output, job, NULL, 1);
        } else {
            poke[pair] = (double)measure_stack(output, job, NULL, 1);
            sqisign[pair] = (double)measure_stack(output, job, method, 0);
        }
        ratio[pair] = sqisign[pair] / poke[pair];
    }
    unsigned one_segments = 0;
    for (unsigned i = 0; i < job->segments; i++) {
        one_segments += (job->strategy[i] == 1);
    }
    if (getenv("POKE_BENCH_RAW") != NULL) {
        for (unsigned pair = 0; pair < pairs; pair++) {
            printf("bench_pair kind=stack fixture=%s strategy=%s algorithm=%s index=%u inner=1 a=%.17g b=%.17g\n",
                   job->fixture->name, job->strategy_name, name, pair, poke[pair], sqisign[pair]);
        }
    }
    printf("sqisign stack paired median backend=%s fixture=%s strategy=%s algorithm=%s baseline=xDBLADD_4x2x1x1w+recovery "
           "e=%u lanes=4 stack_len=%u doublings_per_lane=%u one_step_segments=%u "
           "multi_step_segments=%u poke_xDBLADD_lift=%.2f sqisign=%.2f "
           "paired_sqisign_over_poke=%.5f pairs=%u units=%s order=AB/BA warmup_pairs=4\n",
           BACKEND_NAME, job->fixture->name, job->strategy_name, name,
           job->e,
           job->segments + 1, job->doublings, one_segments, job->segments - one_segments,
           median(poke, pairs), median(sqisign, pairs), median(ratio, pairs), pairs, BENCH_UNITS);
    free(samples);
    return 1;
}

static int
benchmark_strategies(const fixture_t *fixture, unsigned pairs)
{
    const struct {
        const char *name;
        const int *steps;
        unsigned length;
    } cases[] = {
        { "strategies[2]", strategies[2], sizeof(strategies[2]) / sizeof(int) },
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        stack_job_t job;
        if (!prepare_job(&job, fixture, cases[i].name, cases[i].steps, cases[i].length, POWER_OF_2 - 2))
            return 0;
        printf("POKE stack workload backend=%s e=%u strategy=%s segments=", BACKEND_NAME, job.e, job.strategy_name);
        for (unsigned slot = 0; slot < job.segments; slot++)
            printf("%s%d", slot ? "," : "", job.strategy[slot]);
        printf(" initial_xDBL=1 xDBLADD=%u recoveries=%u SQ_four_point_segments=%u\n",
               job.doublings, job.segments + 1, job.segments);
        if (!benchmark_pair(&job, "xDBLADD_4x1x2x1w+recovery", NULL, pairs) ||
            !benchmark_pair(&job, "previous_DBLW", gluing_dblw_iter, pairs) ||
            !benchmark_pair(&job, "VectorizedBatchedDBL", VectorizedBatchedDBLIter, pairs) ||
            !benchmark_pair(&job, "VectorizedBatchedDBLW", VectorizedBatchedDBLWIter, pairs) ||
            !benchmark_pair(&job, "VectorizedBatchedDoubleIter", VectorizedBatchedDoubleIter, pairs)) {
            return 0;
        }
    }
    return 1;
}

int
main(int argc, char **argv)
{
    fixture_t fixtures[2];
    unsigned pairs = 0;
    int bench_components = 0;
    if (argc > 1) {
        bench_components = strcmp(argv[1], "--bench-addcomponents") == 0;
        if ((!bench_components && strcmp(argv[1], "--bench") != 0) || argc > 3) {
            fprintf(stderr, "usage: %s [--bench|--bench-addcomponents [pairs]]\n", argv[0]);
            return 2;
        }
        pairs = 31;
        if (argc == 3) {
            char *end;
            errno = 0;
            const unsigned long requested = strtoul(argv[2], &end, 10);
            if (errno || *end || argv[2][0] == '-' || requested == 0 || requested > 100000) {
                fprintf(stderr, "pairs must be between 1 and 100000\n");
                return 2;
            }
            pairs = (unsigned)requested;
        }
    }
    for (int i = 0; i < 2; i++) {
        if (!make_fixture(&fixtures[i], i) || !check_doubling(&fixtures[i]) ||
            !check_production_doubling(&fixtures[i]) || !check_add_components(&fixtures[i]) ||
            !check_strategies(&fixtures[i])) {
            return 1;
        }
    }
    /* Mixed lanes catch a curve-wide E0 decision incorrectly applied to
     * other slots. Production permits a distinct curve in each Fp2 slot. */
    fixture_t mixed = fixtures[1];
    mixed.name = "mixed_E0_nonzero_A";
    for (int lane = 0; lane < LANES; lane += 2) {
        mixed.curve[lane] = fixtures[0].curve[lane];
        mixed.affine[lane] = fixtures[0].affine[lane];
        mixed.x[lane] = fixtures[0].x[lane];
        mixed.y[lane] = fixtures[0].y[lane];
        mixed.one[lane] = fixtures[0].one[lane];
        mixed.A[lane] = fixtures[0].A[lane];
        mixed.A24[lane] = fixtures[0].A24[lane];
        mixed.C24[lane] = fixtures[0].C24[lane];
    }
    if (!check_doubling(&mixed) || !check_production_doubling(&mixed) ||
        !check_add_components(&mixed) || !check_strategies(&mixed))
        return 1;
    printf("SQIsign-on-ARM schedule correctness PASS backend=%s\n", BACKEND_NAME);
    if (pairs && bench_components) {
        for (int i = 0; i < 2; i++)
            if (!benchmark_add_components(&fixtures[i], pairs))
                return 1;
        if (!benchmark_add_components(&mixed, pairs))
            return 1;
        printf("sink=%" PRIu64 "\n", bench_sink);
        return 0;
    }
    if (pairs) {
        printf("timing baseline=xDBLADD_4x2x1x1w+recovery boundary=packed_projective_kernel+affine_seed+prepared_curve->all_Montgomery_Jacobian_stack_points "
               "includes=initial_xDBL,stack_doublings,recovery_or_per_segment_WS_conversion,point_and_curve_layout_conversion,all_stack_XYZ_writes "
               "excludes=common_affine_seed_lift,RADIX64_to_51_conversion,common_fp8_pack,constant_one_and_third "
               "official_policy=n0_copy,n1_DBL,n_ge2_DBLW "
               "nonzero_A_fixture=synthetic_curve_points_not_protocol_keys\n");
        for (int i = 0; i < 2; i++) {
            if (!benchmark_strategies(&fixtures[i], pairs)) {
                return 1;
            }
        }
        printf("sink=%" PRIu64 "\n", bench_sink);
    }
    return 0;
}
