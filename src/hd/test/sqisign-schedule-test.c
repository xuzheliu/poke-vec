#include <bench.h>
#include <curve.h>
#include <ec_params.h>
#include "sqisign_schedule.h"
#include "poke_packed_doubling.h"

#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if FP51_LIMBS == 9
#include <fp431_vec.h>
#define BACKEND_NAME "r51p431"
#define STACK_XDBL xDBL_4x1x2x1w
#elif FP51_LIMBS == 13
#include <fp648_vec.h>
#define BACKEND_NAME "r51p648"
#define STACK_XDBL xDBL_4x2x1x1w
#elif FP51_LIMBS == 17
#include <fp863_vec.h>
#define BACKEND_NAME "r51p863"
#define STACK_XDBL xDBL_4x1x2x1w
#else
#error Unsupported RADIX-51 backend
#endif

extern const ec_basis_t BASIS_EVEN;
extern const ec_curve_t CURVE_E0;

enum { LANES = 4, STACK_CAPACITY = POWER_OF_2 + 1 };

typedef struct {
    fp8_51 X, Y, Z;
} packed_jacobian_t;

typedef struct {
    const char *name;
    ec_curve_t curve[LANES];
    jac_point_t affine[LANES];
    fp2_51t x[LANES], y[LANES], one[LANES], A[LANES];
    fp2_51t A24[LANES], C24[LANES];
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
pack4(fp8_51 *out, const fp2_51t values[LANES])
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
unpack4(fp2_t out[LANES], const fp8_51 *in)
{
    fp2_51t values[LANES];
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
    fp2_51t x[LANES], y[LANES], z[LANES];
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

static void
to_pairs(sqisign_jac_pair_t out[2], const packed_jacobian_t *in)
{
    const __m512i xy0 = _mm512_set_epi64(7, 6, 15, 14, 5, 4, 13, 12);
    const __m512i xy1 = _mm512_set_epi64(3, 2, 11, 10, 1, 0, 9, 8);
    const __m512i z0 = _mm512_set_epi64(0, 0, 7, 6, 0, 0, 5, 4);
    const __m512i z1 = _mm512_set_epi64(0, 0, 3, 2, 0, 0, 1, 0);
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        out[0].xy.limb[limb] = _mm512_permutex2var_epi64(in->X.limb[limb], xy0, in->Y.limb[limb]);
        out[1].xy.limb[limb] = _mm512_permutex2var_epi64(in->X.limb[limb], xy1, in->Y.limb[limb]);
        out[0].tz.limb[limb] = _mm512_maskz_permutexvar_epi64(0x33, z0, in->Z.limb[limb]);
        out[1].tz.limb[limb] = _mm512_maskz_permutexvar_epi64(0x33, z1, in->Z.limb[limb]);
    }
}

static void
from_pairs(packed_jacobian_t *out, const sqisign_jac_pair_t in[2])
{
    const __m512i x = _mm512_set_epi64(7, 6, 3, 2, 15, 14, 11, 10);
    const __m512i yz = _mm512_set_epi64(5, 4, 1, 0, 13, 12, 9, 8);
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        out->X.limb[limb] = _mm512_permutex2var_epi64(in[0].xy.limb[limb], x, in[1].xy.limb[limb]);
        out->Y.limb[limb] = _mm512_permutex2var_epi64(in[0].xy.limb[limb], yz, in[1].xy.limb[limb]);
        out->Z.limb[limb] = _mm512_permutex2var_epi64(in[0].tz.limb[limb], yz, in[1].tz.limb[limb]);
    }
}

typedef void (*double_iter_fn)(sqisign_jac_pair_t *, const sqisign_jac_pair_t *,
                               const sqisign_curve_pair_t *, unsigned);

static void
init_curves(sqisign_curve_pair_t curves[2], const fixture_t *fixture)
{
    sqisign_schedule_curve_init(&curves[0], &fixture->curve[0].A, &fixture->curve[1].A);
    sqisign_schedule_curve_init(&curves[1], &fixture->curve[2].A, &fixture->curve[3].A);
}

/* Use a+p for each base-field value, retaining normalized limbs and [0,2p). */
static void
add_modulus_representative(fp8_51 *value)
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

/* Detect wrong paper formulas, WS conversion, doubling counts and aliasing. */
static int
check_doubling(const fixture_t *fixture)
{
    const unsigned counts[] = { 0, 1, 2, 3, 7, 31 };
    const double_iter_fn methods[] = {
        VectorizedBatchedDBLIter, VectorizedBatchedDBLWIter, VectorizedBatchedDoubleIter
    };
    const char *names[] = {
        "VectorizedBatchedDBLIter", "VectorizedBatchedDBLWIter", "VectorizedBatchedDoubleIter"
    };
    for (unsigned scenario = 0; scenario < 6; scenario++) {
        const unsigned scale = scenario < 3 ? scenario : 1;
        const int special = scenario >= 4;
        const int dirty = scenario == 3 || scenario == 5;
        sqisign_curve_pair_t curves[2];
        jac_point_t input[LANES];
        packed_jacobian_t packed, output;
        sqisign_jac_pair_t pair[2];
        init_curves(curves, fixture);
        rescale_points(input, fixture, scale);
        if (special) {
            /* Two accepted infinity encodings, the rational 2-torsion point,
             * and one finite lane test lane-wise exceptional handling. */
            fp2_set_zero(&input[0].x);
            fp2_set_one(&input[0].y);
            fp2_set_zero(&input[0].z);
            fp2_set_one(&input[1].x);
            fp2_set_one(&input[1].y);
            fp2_set_zero(&input[1].z);
            fp2_set_zero(&input[2].x);
            fp2_set_zero(&input[2].y);
            fp2_set_one(&input[2].z);
        }
        pack_jacobian(&packed, input);
        to_pairs(pair, &packed);
        if (dirty) {
            for (int p = 0; p < 2; p++) {
                add_modulus_representative(&pair[p].xy);
                add_modulus_representative(&pair[p].tz);
                add_modulus_representative(&curves[p].A);
            }
        }
        from_pairs(&output, pair);
        if (!compare_jacobian("pair packing roundtrip", &output, input, (int)scale)) {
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
                    sqisign_jac_pair_t result[2] = { pair[0], pair[1] };
                    for (int p = 0; p < 2; p++) {
                        methods[method](&result[p], alias ? &result[p] : &pair[p], &curves[p], n);
                    }
                    from_pairs(&output, result);
                    if (!compare_jacobian(names[method], &output, want, (int)n)) {
                        fprintf(stderr, "fixture=%s scale=%u alias=%d special=%d dirty=%d\n",
                                fixture->name, scale, alias, special, dirty);
                        return 0;
                    }
                }
            }
        }
    }
    return 1;
}

static void
pack_xz(fp8_51 *X, fp8_51 *Z, const jac_point_t points[LANES])
{
    fp2_51t x[LANES], z[LANES];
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
compare_xz(const char *label, const fp8_51 *X, const fp8_51 *Z,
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
check_packed_doubling(const fixture_t *fixture, int production)
{
    for (int dirty = 0; dirty < 2; dirty++) {
        jac_point_t points[LANES], next[LANES], doubled[LANES], added[LANES];
        fp8_51 X, Z, Xnext, Znext, XD, ZD, A24, C24;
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
            fp8_51 outX = X, outZ = Z;
            if (production)
                STACK_XDBL(&outX, &outZ, alias ? &outX : &X, alias ? &outZ : &Z, &A24, &C24);
            else
                PokePackedDBL(&outX, &outZ, alias ? &outX : &X, alias ? &outZ : &Z, &A24, &C24);
            if (!compare_xz(production ? "production xDBL" : "PokePackedDBL", &outX, &outZ, next, dirty)) {
                fprintf(stderr, "fixture=%s alias=%d dirty=%d\n", fixture->name, alias, dirty);
                return 0;
            }
        }
        for (int step = 0; step < 5; step++) {
            for (int lane = 0; lane < LANES; lane++) {
                DBL(&doubled[lane], &points[lane], &fixture->curve[lane]);
                ADD(&added[lane], &points[lane], &next[lane], &fixture->curve[lane]);
            }
            if (production)
                xDBLADD_4x2x1x1w(&X, &Z, &Xnext, &Znext, &XD, &ZD, &A24, &C24);
            else
                PokePackedDBLADD(&X, &Z, &Xnext, &Znext, &XD, &ZD, &A24, &C24);
            if (!compare_xz("xDBLADD doubled", &X, &Z, doubled, step) ||
                !compare_xz("xDBLADD added", &Xnext, &Znext, added, step)) {
                fprintf(stderr, "fixture=%s dirty=%d production=%d\n", fixture->name, dirty, production);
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
    fp8_51 A, A24, C24;
    fp8_51 kernel_X, kernel_Z;
    packed_jacobian_t seed;
    sqisign_curve_pair_t curves[2];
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
    init_curves(job->curves, fixture);
    return 1;
}

/* Exact production x-only stack schedule, including its initial xDBL and
 * recovery of every retained slot, including the original point and the top. */
static void
run_poke_stack(packed_jacobian_t out[STACK_CAPACITY], const stack_job_t *job)
{
    fp8_51 X[STACK_CAPACITY], Z[STACK_CAPACITY];
    fp8_51 Xnext[STACK_CAPACITY], Znext[STACK_CAPACITY];
    fp8_51 xP, yP;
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
            xDBLADD_4x2x1x1w(&X[slot], &Z[slot], &Xnext[slot], &Znext[slot],
                              &X[0], &Z[0], &job->A24, &job->C24);
        }
    }
    for (unsigned slot = 0; slot <= job->segments; slot++) {
        lift_point_from_y_and_next_4x2x1w(&out[slot].X, &out[slot].Y, &out[slot].Z,
                                          &xP, &yP, &X[slot], &Z[slot],
                                          &Xnext[slot], &Znext[slot], &job->A);
    }
}

/* Keep this schedule identical to run_poke_stack. Only the two doubling
 * kernels change, avoiding scalar E0 detection/recomputation in lvl3/lvl5.
 * Separate direct calls keep dispatch out of the per-doubling hot loop. */
static void
run_poke_packed_stack(packed_jacobian_t out[STACK_CAPACITY], const stack_job_t *job)
{
    fp8_51 X[STACK_CAPACITY], Z[STACK_CAPACITY];
    fp8_51 Xnext[STACK_CAPACITY], Znext[STACK_CAPACITY];
    fp8_51 xP, yP;
    xP = job->seed.X;
    yP = job->seed.Y;
    X[0] = job->kernel_X;
    Z[0] = job->kernel_Z;
    PokePackedDBL(&Xnext[0], &Znext[0], &X[0], &Z[0], &job->A24, &job->C24);
    for (unsigned slot = 1; slot <= job->segments; slot++) {
        X[slot] = X[slot - 1];
        Z[slot] = Z[slot - 1];
        Xnext[slot] = Xnext[slot - 1];
        Znext[slot] = Znext[slot - 1];
        for (int j = 0; j < job->strategy[slot - 1]; j++) {
            PokePackedDBLADD(&X[slot], &Z[slot], &Xnext[slot], &Znext[slot],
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
run_sqisign_stack(packed_jacobian_t out[STACK_CAPACITY], const stack_job_t *job,
                  double_iter_fn method)
{
    sqisign_jac_pair_t stack[STACK_CAPACITY][2];
    to_pairs(stack[0], &job->seed);
    for (unsigned slot = 1; slot <= job->segments; slot++) {
        for (int pair = 0; pair < 2; pair++) {
            method(&stack[slot][pair], &stack[slot - 1][pair], &job->curves[pair],
                   (unsigned)job->strategy[slot - 1]);
        }
    }
    for (unsigned slot = 0; slot <= job->segments; slot++) {
        from_pairs(&out[slot], stack[slot]);
    }
}

static int
check_stack(const stack_job_t *job)
{
    const double_iter_fn methods[] = {
        NULL, NULL, VectorizedBatchedDBLIter, VectorizedBatchedDBLWIter, VectorizedBatchedDoubleIter
    };
    const char *names[] = {
        "POKE xDBLADD+lift", "POKE packed-only xDBLADD+lift", "VectorizedBatchedDBLIter stack",
        "VectorizedBatchedDBLWIter stack", "VectorizedBatchedDoubleIter stack"
    };
    packed_jacobian_t output[STACK_CAPACITY];
    for (size_t method = 0; method < sizeof(methods) / sizeof(methods[0]); method++) {
        jac_point_t want[LANES];
        memcpy(want, job->fixture->affine, sizeof(want));
        if (method == 0) {
            run_poke_stack(output, job);
        } else if (method == 1) {
            run_poke_packed_stack(output, job);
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

static uint64_t
measure_stack(packed_jacobian_t out[STACK_CAPACITY], const stack_job_t *job,
              double_iter_fn method, int packed_only)
{
    const uint64_t start = (uint64_t)cpucycles();
    if (method == NULL) {
        if (packed_only) {
            run_poke_packed_stack(out, job);
        } else {
            run_poke_stack(out, job);
        }
    } else {
        run_sqisign_stack(out, job, method);
    }
    const uint64_t elapsed = (uint64_t)cpucycles() - start;
    for (unsigned slot = 0; slot <= job->segments; slot++) {
        bench_sink ^= (uint64_t)_mm_cvtsi128_si64(_mm512_castsi512_si128(out[slot].X.limb[0]));
    }
    return elapsed;
}

static int
benchmark_pair(const stack_job_t *job, const char *name, double_iter_fn method,
               unsigned pairs, int packed_only)
{
    packed_jacobian_t output[STACK_CAPACITY];
    double *samples = malloc((size_t)pairs * 3 * sizeof(*samples));
    if (samples == NULL) {
        return 0;
    }
    double *poke = samples, *sqisign = samples + pairs, *ratio = samples + 2 * pairs;
    for (unsigned i = 0; i < 4; i++) {
        if (i & 1U) {
            measure_stack(output, job, method, packed_only);
            measure_stack(output, job, NULL, packed_only);
        } else {
            measure_stack(output, job, NULL, packed_only);
            measure_stack(output, job, method, packed_only);
        }
    }
    for (unsigned pair = 0; pair < pairs; pair++) {
        if (pair & 1U) {
            sqisign[pair] = (double)measure_stack(output, job, method, packed_only);
            poke[pair] = (double)measure_stack(output, job, NULL, packed_only);
        } else {
            poke[pair] = (double)measure_stack(output, job, NULL, packed_only);
            sqisign[pair] = (double)measure_stack(output, job, method, packed_only);
        }
        ratio[pair] = sqisign[pair] / poke[pair];
    }
    unsigned one_segments = 0;
    for (unsigned i = 0; i < job->segments; i++) {
        one_segments += (job->strategy[i] == 1);
    }
    printf("sqisign stack paired median backend=%s fixture=%s strategy=%s algorithm=%s baseline=%s "
           "e=%u lanes=4 stack_len=%u doublings_per_lane=%u one_step_segments=%u "
           "multi_step_segments=%u poke_xDBLADD_lift=%.2f sqisign=%.2f "
           "paired_sqisign_over_poke=%.5f pairs=%u units=%s order=AB/BA warmup_pairs=4\n",
           BACKEND_NAME, job->fixture->name, job->strategy_name, name,
           packed_only ? "packed_only" : "current", job->e,
           job->segments + 1, job->doublings, one_segments, job->segments - one_segments,
           median(poke, pairs), median(sqisign, pairs), median(ratio, pairs), pairs, BENCH_UNITS);
    free(samples);
    return 1;
}

static int
benchmark_strategies(const fixture_t *fixture, unsigned pairs, int packed_only)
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
        printf(" initial_xDBL=1 xDBLADD=%u recoveries=%u SQ_pair_segments=%u\n",
               job.doublings, job.segments + 1, 2 * job.segments);
        if (!benchmark_pair(&job, "VectorizedBatchedDBL", VectorizedBatchedDBLIter, pairs, packed_only) ||
            !benchmark_pair(&job, "VectorizedBatchedDBLW", VectorizedBatchedDBLWIter, pairs, packed_only) ||
            !benchmark_pair(&job, "VectorizedBatchedDoubleIter", VectorizedBatchedDoubleIter, pairs, packed_only)) {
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
    int packed_only = 0;
    if (argc > 1) {
        packed_only = strcmp(argv[1], "--bench-packed") == 0;
        if ((!packed_only && strcmp(argv[1], "--bench") != 0) || argc > 3) {
            fprintf(stderr, "usage: %s [{--bench|--bench-packed} [pairs]]\n", argv[0]);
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
            !check_packed_doubling(&fixtures[i], 0) ||
            !check_packed_doubling(&fixtures[i], 1) ||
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
    if (!check_packed_doubling(&mixed, 1) || !check_strategies(&mixed))
        return 1;
    printf("SQIsign-on-ARM schedule correctness PASS backend=%s\n", BACKEND_NAME);
    if (pairs) {
        printf("timing baseline=%s boundary=packed_projective_kernel+affine_seed+prepared_curve->all_Montgomery_Jacobian_stack_points "
               "includes=stack_doublings,recovery_or_per_segment_WS_conversion,SQ_pair_layout_conversion "
               "excludes=common_initial_seed_lift,input_pack,curve_constant_pack "
               "official_policy=n0_copy,n1_DBL,n_ge2_DBLW "
               "nonzero_A_fixture=synthetic_curve_points_not_protocol_keys\n",
               packed_only ? "packed_only" : "current");
        for (int i = 0; i < 2; i++) {
            if (!benchmark_strategies(&fixtures[i], pairs, packed_only)) {
                return 1;
            }
        }
        printf("sink=%" PRIu64 "\n", bench_sink);
    }
    return 0;
}
