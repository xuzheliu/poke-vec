#include <bench.h>
#include <curve.h>
#include <curve_extras.h>
#include <fp431_vec_impl.h>
#include <ec_params.h>
#include <endomorphism_action.h>

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define DEFAULT_OUTER_LOOPS 30
#define DEFAULT_INNER_LOOPS 1000
#define MAX_OUTER_LOOPS 200

typedef struct lift_recovery_4x_input_t
{
    ec_curve_t curve;
    jac_point_t base[4];
    ec_point_t xS[4];
    ec_point_t xSp[4];
    fp2_52t xP52[4];
    fp2_52t yP52[4];
    fp2_52t xS52[4];
    fp2_52t zS52[4];
    fp2_52t xSp52[4];
    fp2_52t zSp52[4];
    fp2_52t A52[4];
    fp8_52 xP4;
    fp8_52 yP4;
    fp8_52 xS4;
    fp8_52 zS4;
    fp8_52 xSp4;
    fp8_52 zSp4;
    fp8_52 A4;
} lift_recovery_4x_input_t;

static int
cmp_u64(const void *a, const void *b)
{
    const uint64_t x = *(const uint64_t *)a;
    const uint64_t y = *(const uint64_t *)b;

    return (x > y) - (x < y);
}

static uint64_t
mix_u64(uint64_t acc, uint64_t x)
{
    acc ^= x + UINT64_C(0x9e3779b97f4a7c15) + (acc << 6) + (acc >> 2);
    return acc;
}

static uint64_t
checksum_fp2(const fp2_t *a)
{
    uint64_t acc = 0;

    for (int i = 0; i < NWORDS_FIELD; i++) {
        acc = mix_u64(acc, a->re[i]);
        acc = mix_u64(acc, a->im[i]);
    }

    return acc;
}

static uint64_t
checksum_jac(const jac_point_t *P)
{
    uint64_t acc = checksum_fp2(&P->x);

    acc = mix_u64(acc, checksum_fp2(&P->y));
    acc = mix_u64(acc, checksum_fp2(&P->z));
    return acc;
}

static uint64_t
checksum_fp8(const fp8_52 *a)
{
    uint64_t acc = 0;
    uint64_t lanes[8];

    for (int i = 0; i < FP52_LIMBS; i++) {
        _mm512_storeu_si512((void *)lanes, a->limb[i]);
        for (int j = 0; j < 8; j++) {
            acc = mix_u64(acc, lanes[j]);
        }
    }

    return acc;
}

static uint64_t
checksum_fp8_jac(const fp8_52 *SX, const fp8_52 *SY, const fp8_52 *SZ)
{
    uint64_t acc = checksum_fp8(SX);

    acc = mix_u64(acc, checksum_fp8(SY));
    acc = mix_u64(acc, checksum_fp8(SZ));
    return acc;
}

static void
copy_ec_point_local(ec_point_t *dst, const ec_point_t *src)
{
    fp2_copy(&dst->x, &src->x);
    fp2_copy(&dst->z, &src->z);
}

static void
fp2_64to52_local(fp2_52t *dst, const fp2_t *src)
{
    mp_64to52(&dst->re, &src->re);
    mp_64to52(&dst->im, &src->im);
}

static void
fp2_52to64_local(fp2_t *dst, const fp2_52t *src)
{
    mp_52to64(&dst->re, &src->re);
    mp_52to64(&dst->im, &src->im);
}

static void
pack_fp2_4x2x1_local(fp8_52 *packed,
                     const fp2_52t *a0,
                     const fp2_52t *a1,
                     const fp2_52t *a2,
                     const fp2_52t *a3)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        packed->limb[i] = _SET(a0->im[i], a0->re[i],
                               a1->im[i], a1->re[i],
                               a2->im[i], a2->re[i],
                               a3->im[i], a3->re[i]);
    }
}

static void
unpack_fp2_4x2x1_local(fp2_52t *a0,
                       fp2_52t *a1,
                       fp2_52t *a2,
                       fp2_52t *a3,
                       const fp8_52 *packed)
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

static int
is_jac_equal_local(const jac_point_t *a, const jac_point_t *b)
{
    fp2_t lhs_x, rhs_x, lhs_y, rhs_y;

    fp2_mul(&lhs_x, &a->x, &b->z);
    fp2_mul(&rhs_x, &b->x, &a->z);
    fp2_sub(&lhs_x, &lhs_x, &rhs_x);
    fp2_sqr(&lhs_y, &a->z);
    fp2_mul(&lhs_y, &lhs_y, &a->z);
    fp2_mul(&lhs_y, &lhs_y, &b->y);
    fp2_sqr(&rhs_y, &b->z);
    fp2_mul(&rhs_y, &rhs_y, &b->z);
    fp2_mul(&rhs_y, &rhs_y, &a->y);
    fp2_sub(&lhs_y, &lhs_y, &rhs_y);

    return fp2_is_zero(&lhs_x) && fp2_is_zero(&lhs_y);
}

static void
prepare_input(lift_recovery_4x_input_t *in)
{
    ec_point_t base_x[4];
    digit_t scalar1[NWORDS_ORDER] = { 0 };
    digit_t scalar2[NWORDS_ORDER] = { 0 };

    memset(in, 0, sizeof(*in));
    in->curve = CURVE_E0;
    scalar1[0] = 7;
    scalar2[0] = 13;

    copy_ec_point_local(&base_x[0], &BASIS_EVEN.P);
    copy_ec_point_local(&base_x[1], &BASIS_EVEN.Q);
    copy_ec_point_local(&base_x[2], &BASIS_EVEN.P);
    copy_ec_point_local(&base_x[3], &BASIS_EVEN.Q);

    for (int i = 0; i < 4; i++) {
        const digit_t *scalar = (i == 0 || i == 2) ? scalar1 : scalar2;

        lift_point(&in->base[i], &base_x[i], &in->curve);
        xMULv3(&in->xS[i], &in->xSp[i], &base_x[i], scalar, NWORDS_ORDER, &in->curve);
        fp2_64to52_local(&in->xP52[i], &in->base[i].x);
        fp2_64to52_local(&in->yP52[i], &in->base[i].y);
        fp2_64to52_local(&in->xS52[i], &in->xS[i].x);
        fp2_64to52_local(&in->zS52[i], &in->xS[i].z);
        fp2_64to52_local(&in->xSp52[i], &in->xSp[i].x);
        fp2_64to52_local(&in->zSp52[i], &in->xSp[i].z);
        fp2_64to52_local(&in->A52[i], &in->curve.A);
    }

    pack_fp2_4x2x1_local(&in->xP4, &in->xP52[0], &in->xP52[1], &in->xP52[2], &in->xP52[3]);
    pack_fp2_4x2x1_local(&in->yP4, &in->yP52[0], &in->yP52[1], &in->yP52[2], &in->yP52[3]);
    pack_fp2_4x2x1_local(&in->xS4, &in->xS52[0], &in->xS52[1], &in->xS52[2], &in->xS52[3]);
    pack_fp2_4x2x1_local(&in->zS4, &in->zS52[0], &in->zS52[1], &in->zS52[2], &in->zS52[3]);
    pack_fp2_4x2x1_local(&in->xSp4, &in->xSp52[0], &in->xSp52[1], &in->xSp52[2], &in->xSp52[3]);
    pack_fp2_4x2x1_local(&in->zSp4, &in->zSp52[0], &in->zSp52[1], &in->zSp52[2], &in->zSp52[3]);
    pack_fp2_4x2x1_local(&in->A4, &in->A52[0], &in->A52[1], &in->A52[2], &in->A52[3]);
}

static void
run_scalar_4x(const lift_recovery_4x_input_t *in, jac_point_t out[4])
{
    for (int i = 0; i < 4; i++) {
        lift_point_from_y_and_next(&out[i],
                                   &in->base[i].x,
                                   &in->base[i].y,
                                   &in->xS[i],
                                   &in->xSp[i],
                                   &in->curve);
    }
}

static void
run_vector_core(const lift_recovery_4x_input_t *in, fp8_52 *SX, fp8_52 *SY, fp8_52 *SZ)
{
    lift_point_from_y_and_next_4x2x1w(SX, SY, SZ,
                                      &in->xP4, &in->yP4,
                                      &in->xS4, &in->zS4,
                                      &in->xSp4, &in->zSp4,
                                      &in->A4);
}

static void
run_vector_pack_unpack(const lift_recovery_4x_input_t *in, jac_point_t out[4])
{
    fp8_52 xP4, yP4, xS4, zS4, xSp4, zSp4, A4;
    fp8_52 SX4, SY4, SZ4;
    fp2_52t SX52[4], SY52[4], SZ52[4];

    pack_fp2_4x2x1_local(&xP4, &in->xP52[0], &in->xP52[1], &in->xP52[2], &in->xP52[3]);
    pack_fp2_4x2x1_local(&yP4, &in->yP52[0], &in->yP52[1], &in->yP52[2], &in->yP52[3]);
    pack_fp2_4x2x1_local(&xS4, &in->xS52[0], &in->xS52[1], &in->xS52[2], &in->xS52[3]);
    pack_fp2_4x2x1_local(&zS4, &in->zS52[0], &in->zS52[1], &in->zS52[2], &in->zS52[3]);
    pack_fp2_4x2x1_local(&xSp4, &in->xSp52[0], &in->xSp52[1], &in->xSp52[2], &in->xSp52[3]);
    pack_fp2_4x2x1_local(&zSp4, &in->zSp52[0], &in->zSp52[1], &in->zSp52[2], &in->zSp52[3]);
    pack_fp2_4x2x1_local(&A4, &in->A52[0], &in->A52[1], &in->A52[2], &in->A52[3]);

    lift_point_from_y_and_next_4x2x1w(&SX4, &SY4, &SZ4,
                                      &xP4, &yP4,
                                      &xS4, &zS4,
                                      &xSp4, &zSp4,
                                      &A4);

    unpack_fp2_4x2x1_local(&SX52[0], &SX52[1], &SX52[2], &SX52[3], &SX4);
    unpack_fp2_4x2x1_local(&SY52[0], &SY52[1], &SY52[2], &SY52[3], &SY4);
    unpack_fp2_4x2x1_local(&SZ52[0], &SZ52[1], &SZ52[2], &SZ52[3], &SZ4);
    for (int i = 0; i < 4; i++) {
        fp2_52to64_local(&out[i].x, &SX52[i]);
        fp2_52to64_local(&out[i].y, &SY52[i]);
        fp2_52to64_local(&out[i].z, &SZ52[i]);
    }
}

static int
check_correctness(const lift_recovery_4x_input_t *in)
{
    jac_point_t scalar_out[4], vector_out[4];

    run_scalar_4x(in, scalar_out);
    run_vector_pack_unpack(in, vector_out);
    for (int i = 0; i < 4; i++) {
        if (!is_jac_equal_local(&scalar_out[i], &vector_out[i])) {
            printf("correctness: FAIL lane=%d\n", i);
            return 0;
        }
    }

    printf("correctness: PASS\n");
    return 1;
}

static uint64_t
bench_scalar(const lift_recovery_4x_input_t *in,
             int outer_loops,
             int inner_loops,
             uint64_t *runs)
{
    uint64_t checksum = 0;

    for (int i = 0; i < outer_loops; i++) {
        jac_point_t out[4];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            run_scalar_4x(in, out);
        }

        runs[i] = (uint64_t)cpucycles() - start;
        for (int j = 0; j < 4; j++) {
            checksum = mix_u64(checksum, checksum_jac(&out[j]));
        }
    }

    return checksum;
}

static uint64_t
bench_vector_core(const lift_recovery_4x_input_t *in,
                  int outer_loops,
                  int inner_loops,
                  uint64_t *runs)
{
    uint64_t checksum = 0;

    for (int i = 0; i < outer_loops; i++) {
        fp8_52 SX, SY, SZ;
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            run_vector_core(in, &SX, &SY, &SZ);
        }

        runs[i] = (uint64_t)cpucycles() - start;
        checksum = mix_u64(checksum, checksum_fp8_jac(&SX, &SY, &SZ));
    }

    return checksum;
}

static uint64_t
bench_vector_pack_unpack(const lift_recovery_4x_input_t *in,
                         int outer_loops,
                         int inner_loops,
                         uint64_t *runs)
{
    uint64_t checksum = 0;

    for (int i = 0; i < outer_loops; i++) {
        jac_point_t out[4];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            run_vector_pack_unpack(in, out);
        }

        runs[i] = (uint64_t)cpucycles() - start;
        for (int j = 0; j < 4; j++) {
            checksum = mix_u64(checksum, checksum_jac(&out[j]));
        }
    }

    return checksum;
}

static double
median_per_call(uint64_t *runs, int outer_loops, int inner_loops)
{
    qsort(runs, (size_t)outer_loops, sizeof(uint64_t), cmp_u64);
    return (double)runs[outer_loops / 2] / (double)inner_loops;
}

static double
average_per_call(const uint64_t *runs, int outer_loops, int inner_loops)
{
    uint64_t total = 0;

    for (int i = 0; i < outer_loops; i++) {
        total += runs[i];
    }

    return (double)total / ((double)outer_loops * (double)inner_loops);
}

int
main(int argc, char **argv)
{
    int outer_loops = DEFAULT_OUTER_LOOPS;
    int inner_loops = DEFAULT_INNER_LOOPS;
    lift_recovery_4x_input_t input;
    uint64_t scalar_runs[MAX_OUTER_LOOPS];
    uint64_t vector_core_runs[MAX_OUTER_LOOPS];
    uint64_t vector_wrapper_runs[MAX_OUTER_LOOPS];

    if (argc > 1) {
        outer_loops = atoi(argv[1]);
    }
    if (argc > 2) {
        inner_loops = atoi(argv[2]);
    }
    if (outer_loops <= 0 || outer_loops > MAX_OUTER_LOOPS || inner_loops <= 0) {
        fprintf(stderr, "usage: %s [outer<=%d] [inner]\n", argv[0], MAX_OUTER_LOOPS);
        return 2;
    }

    prepare_input(&input);
    if (!check_correctness(&input)) {
        return 1;
    }

    const uint64_t scalar_checksum = bench_scalar(&input, outer_loops, inner_loops, scalar_runs);
    const uint64_t vector_core_checksum =
        bench_vector_core(&input, outer_loops, inner_loops, vector_core_runs);
    const uint64_t vector_wrapper_checksum =
        bench_vector_pack_unpack(&input, outer_loops, inner_loops, vector_wrapper_runs);

    const double scalar_median = median_per_call(scalar_runs, outer_loops, inner_loops);
    const double scalar_average = average_per_call(scalar_runs, outer_loops, inner_loops);
    const double vector_core_median = median_per_call(vector_core_runs, outer_loops, inner_loops);
    const double vector_core_average = average_per_call(vector_core_runs, outer_loops, inner_loops);
    const double vector_wrapper_median = median_per_call(vector_wrapper_runs, outer_loops, inner_loops);
    const double vector_wrapper_average = average_per_call(vector_wrapper_runs, outer_loops, inner_loops);

    printf("lift_point_from_y_and_next 4x bench: fixture=E0 BASIS_EVEN.P/Q/P/Q\n");
    printf("outer=%d inner=%d units=%s\n", outer_loops, inner_loops, BENCH_UNITS);
    printf("timings compare 4 scalar recoveries against 1 vector 4x recovery\n");
    printf("  %-28s median=%12.2f avg=%12.2f per_lane=%12.2f checksum=%016llx\n",
           "scalar_recovery_4calls",
           scalar_median,
           scalar_average,
           scalar_median / 4.0,
           (unsigned long long)scalar_checksum);
    printf("  %-28s median=%12.2f avg=%12.2f per_lane=%12.2f speedup=%6.3fx checksum=%016llx\n",
           "vector_recovery_core",
           vector_core_median,
           vector_core_average,
           vector_core_median / 4.0,
           scalar_median / vector_core_median,
           (unsigned long long)vector_core_checksum);
    printf("  %-28s median=%12.2f avg=%12.2f per_lane=%12.2f speedup=%6.3fx checksum=%016llx\n",
           "vector_pack_kernel_unpack",
           vector_wrapper_median,
           vector_wrapper_average,
           vector_wrapper_median / 4.0,
           scalar_median / vector_wrapper_median,
           (unsigned long long)vector_wrapper_checksum);

    return 0;
}
