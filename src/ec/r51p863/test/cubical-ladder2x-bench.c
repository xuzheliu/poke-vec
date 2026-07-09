#include <bench.h>
#include <biextension.h>
#include <curve.h>
#include <curve_extras.h>
#include <endomorphism_action.h>
#include <fp2.h>
#include <torsion_constants.h>

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define DEFAULT_OUTER_LOOPS 20
#define DEFAULT_INNER_LOOPS 10
#define MAX_OUTER_LOOPS 200
#define NPAIR_BATCH 5
#define NLADDER_BATCH (2 * NPAIR_BATCH)
#define NPAIR_4X 2
#define NLADDER_4X (2 * NPAIR_4X)
#define NPAIR_8X 4
#define NLADDER_8X (2 * NPAIR_8X)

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

typedef void (*cubical_ladder2x_fn)(ec_point_51t *QnP,
                                    ec_point_51t *nP,
                                    ec_point_51t *PnQ,
                                    ec_point_51t *nQ,
                                    const ec_point_51t *P,
                                    const ec_point_51t *Q,
                                    const ec_point_51t *PQ,
                                    const fp2_51t *ixP,
                                    const fp2_51t *ixQ,
                                    const fp2_51t *ixPQ,
                                    const fp2_51t *A,
                                    const digit_t *m,
                                    size_t mbitlen);

typedef struct bench_pair_t
{
    ec_point_t P;
    ec_point_t Q;
    ec_point_t PQ;
    fp2_t ixP;
    fp2_t ixQ;
    fp2_t ixPQ;
    ec_point_51t P51;
    ec_point_51t Q51;
    ec_point_51t PQ51;
    fp2_51t ixP51;
    fp2_51t ixQ51;
    fp2_51t ixPQ51;
} bench_pair_t;

typedef struct bench_input_t
{
    bench_pair_t pair[NPAIR_BATCH];
    ec_point_t A24;
    fp2_51t A51;
    fp2_51t A2451;
} bench_input_t;

enum
{
    DLOG35_P = 0,
    DLOG35_Q,
    DLOG35_P1,
    DLOG35_P2,
    DLOG35_PMQ,
    DLOG35_PMP1,
    DLOG35_P1MQ,
    DLOG35_PMP2,
    DLOG35_P2MQ,
    DLOG35_NPOINTS
};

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
checksum_fp2_51(const fp2_51t *a)
{
    uint64_t acc = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        acc = mix_u64(acc, a->re[i]);
        acc = mix_u64(acc, a->im[i]);
    }

    return acc;
}

static uint64_t
checksum_ec51(const ec_point_51t *P)
{
    return mix_u64(checksum_fp2_51(&P->X), checksum_fp2_51(&P->Z));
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
checksum_ec(const ec_point_t *P)
{
    return mix_u64(checksum_fp2(&P->x), checksum_fp2(&P->z));
}

static void
fp2_64to51_local(fp2_51t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}

static void
set_small_scalar(digit_t *scalar, digit_t value)
{
    memset(scalar, 0, NWORDS_ORDER * sizeof(digit_t));
    scalar[0] = value;
}

static void
make_dlog35_input(ec_basis_t *PQ35, ec_basis_t *basis, ec_curve_t *curve)
{
    digit_t p1[NWORDS_ORDER];
    digit_t q1[NWORDS_ORDER];
    digit_t p2[NWORDS_ORDER];
    digit_t q2[NWORDS_ORDER];
    digit_t pmq_p[NWORDS_ORDER];
    digit_t pmq_q[NWORDS_ORDER];

    *curve = CURVE_E0;
    *PQ35 = BASIS_CHALLENGE;

    set_small_scalar(p1, 2);
    set_small_scalar(q1, 1);
    set_small_scalar(p2, 1);
    set_small_scalar(q2, 1);
    set_small_scalar(pmq_p, 1);
    set_small_scalar(pmq_q, 0);

    ec_biscalar_mul(&basis->P, curve, p1, q1, PQ35);
    ec_biscalar_mul(&basis->Q, curve, p2, q2, PQ35);
    ec_biscalar_mul(&basis->PmQ, curve, pmq_p, pmq_q, PQ35);
}

static void
normalize_points_i(ec_point_t **points, fp2_t *ix, int len)
{
    fp2_t t[2 * DLOG35_NPOINTS];

    for (int i = 0; i < len; i++) {
        fp2_copy(&t[2 * i], &points[i]->x);
        fp2_copy(&t[2 * i + 1], &points[i]->z);
    }
    fp2_batched_inv(t, 2 * len);

    for (int i = 0; i < len; i++) {
        fp2_mul(&ix[i], &points[i]->z, &t[2 * i]);
        fp2_mul(&points[i]->x, &points[i]->x, &t[2 * i + 1]);
        fp2_set_one(&points[i]->z);
    }
}

static void
prepare_pair(bench_pair_t *pair,
             const ec_point_t *P,
             const ec_point_t *Q,
             const ec_point_t *PQ,
             const fp2_t *ixP,
             const fp2_t *ixQ,
             const fp2_t *ixPQ)
{
    pair->P = *P;
    pair->Q = *Q;
    pair->PQ = *PQ;
    fp2_copy(&pair->ixP, ixP);
    fp2_copy(&pair->ixQ, ixQ);
    fp2_copy(&pair->ixPQ, ixPQ);

    ec64to51(&pair->P51, &pair->P);
    ec64to51(&pair->Q51, &pair->Q);
    ec64to51(&pair->PQ51, &pair->PQ);
    fp2_64to51_local(&pair->ixP51, &pair->ixP);
    fp2_64to51_local(&pair->ixQ51, &pair->ixQ);
    fp2_64to51_local(&pair->ixPQ51, &pair->ixPQ);
}

static void
prepare_input(bench_input_t *in)
{
    ec_basis_t PQ35;
    ec_basis_t basis;
    ec_curve_t curve;
    fp2_t ix[DLOG35_NPOINTS];
    ec_point_t AC;
    ec_point_t PmP1;
    ec_point_t P1mQ;
    ec_point_t PmP2;
    ec_point_t P2mQ;
    jac_point_t xyP;
    jac_point_t xyQ;
    jac_point_t xyP1;
    jac_point_t xyP2;
    jac_point_t temp;

    make_dlog35_input(&PQ35, &basis, &curve);

    fp2_copy(&AC.x, &curve.A);
    fp2_copy(&AC.z, &curve.C);
    A24_from_AC(&in->A24, &AC);
    fp2_64to51_local(&in->A51, &curve.A);
    fp2_64to51_local(&in->A2451, &in->A24.x);

    lift_basis(&xyP, &xyQ, &PQ35, &curve);
    lift_basis(&xyP1, &xyP2, &basis, &curve);

    jac_neg(&temp, &xyP1);
    ADD(&temp, &temp, &xyP, &curve);
    jac_to_xz(&PmP1, &temp);
    jac_neg(&temp, &xyP2);
    ADD(&temp, &temp, &xyP, &curve);
    jac_to_xz(&PmP2, &temp);
    jac_neg(&temp, &xyQ);
    ADD(&temp, &temp, &xyP1, &curve);
    jac_to_xz(&P1mQ, &temp);
    jac_neg(&temp, &xyQ);
    ADD(&temp, &temp, &xyP2, &curve);
    jac_to_xz(&P2mQ, &temp);

    ec_point_t *points[DLOG35_NPOINTS] = {
        &PQ35.P, &PQ35.Q, &basis.P, &basis.Q, &PQ35.PmQ,
        &PmP1,   &P1mQ,   &PmP2,    &P2mQ,
    };
    normalize_points_i(points, ix, DLOG35_NPOINTS);

    prepare_pair(&in->pair[0], &PQ35.P, &PQ35.Q, &PQ35.PmQ, &ix[DLOG35_P], &ix[DLOG35_Q], &ix[DLOG35_PMQ]);
    prepare_pair(&in->pair[1], &PQ35.P, &basis.P, &PmP1, &ix[DLOG35_P], &ix[DLOG35_P1], &ix[DLOG35_PMP1]);
    prepare_pair(&in->pair[2], &basis.P, &PQ35.Q, &P1mQ, &ix[DLOG35_P1], &ix[DLOG35_Q], &ix[DLOG35_P1MQ]);
    prepare_pair(&in->pair[3], &PQ35.P, &basis.Q, &PmP2, &ix[DLOG35_P], &ix[DLOG35_P2], &ix[DLOG35_PMP2]);
    prepare_pair(&in->pair[4], &basis.Q, &PQ35.Q, &P2mQ, &ix[DLOG35_P2], &ix[DLOG35_Q], &ix[DLOG35_P2MQ]);
}

static uint64_t
bench_scalar_production_pairs(const bench_input_t *in, int outer_loops, int inner_loops, uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0;
    uint64_t checksum = 0;

    for (int i = 0; i < outer_loops; i++) {
        ec_point_t QnP[NPAIR_BATCH];
        ec_point_t nP[NPAIR_BATCH];
        ec_point_t PnQ[NPAIR_BATCH];
        ec_point_t nQ[NPAIR_BATCH];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            for (int pair = 0; pair < NPAIR_BATCH; pair++) {
                const bench_pair_t *input = &in->pair[pair];

                biext_ladder(THREE_FIVE_pF,
                             THREE_FIVE_bitlen,
                             &QnP[pair],
                             &nP[pair],
                             &input->P,
                             &input->Q,
                             &input->PQ,
                             &input->ixP,
                             &input->ixQ,
                             &input->ixPQ,
                             &in->A24);
                biext_ladder(THREE_FIVE_pF,
                             THREE_FIVE_bitlen,
                             &PnQ[pair],
                             &nQ[pair],
                             &input->Q,
                             &input->P,
                             &input->PQ,
                             &input->ixQ,
                             &input->ixP,
                             &input->ixPQ,
                             &in->A24);
            }
        }

        runs[i] = (uint64_t)cpucycles() - start;
        total += runs[i];
        for (int pair = 0; pair < NPAIR_BATCH; pair++) {
            checksum ^= checksum_ec(&QnP[pair]) ^ checksum_ec(&nP[pair]);
            checksum ^= checksum_ec(&PnQ[pair]) ^ checksum_ec(&nQ[pair]);
        }
    }

    return mix_u64(total, checksum);
}

static uint64_t
bench_cladder2x_production_pairs(const bench_input_t *in,
                                 cubical_ladder2x_fn ladder,
                                 const fp2_51t *curve_param,
                                 int outer_loops,
                                 int inner_loops,
                                 uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0;
    uint64_t checksum = 0;

    for (int i = 0; i < outer_loops; i++) {
        ec_point_51t QnP[NPAIR_BATCH];
        ec_point_51t nP[NPAIR_BATCH];
        ec_point_51t PnQ[NPAIR_BATCH];
        ec_point_51t nQ[NPAIR_BATCH];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            for (int pair = 0; pair < NPAIR_BATCH; pair++) {
                const bench_pair_t *input = &in->pair[pair];

                ladder(&QnP[pair],
                       &nP[pair],
                       &PnQ[pair],
                       &nQ[pair],
                       &input->P51,
                       &input->Q51,
                       &input->PQ51,
                       &input->ixP51,
                       &input->ixQ51,
                       &input->ixPQ51,
                       curve_param,
                       THREE_FIVE_pF,
                       THREE_FIVE_bitlen);
            }
        }

        runs[i] = (uint64_t)cpucycles() - start;
        total += runs[i];
        for (int pair = 0; pair < NPAIR_BATCH; pair++) {
            checksum ^= checksum_ec51(&QnP[pair]) ^ checksum_ec51(&nP[pair]);
            checksum ^= checksum_ec51(&PnQ[pair]) ^ checksum_ec51(&nQ[pair]);
        }
    }

    return mix_u64(total, checksum);
}

static uint64_t
bench_scalar_8x_jobs(const bench_input_t *in, int outer_loops, int inner_loops, uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0;
    uint64_t checksum = 0;

    for (int i = 0; i < outer_loops; i++) {
        ec_point_t QnP[NLADDER_8X];
        ec_point_t nP[NLADDER_8X];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            for (int pair = 0; pair < NPAIR_8X; pair++) {
                const bench_pair_t *input = &in->pair[pair];
                const int lane = 2 * pair;

                biext_ladder(THREE_FIVE_pF,
                             THREE_FIVE_bitlen,
                             &QnP[lane],
                             &nP[lane],
                             &input->P,
                             &input->Q,
                             &input->PQ,
                             &input->ixP,
                             &input->ixQ,
                             &input->ixPQ,
                             &in->A24);
                biext_ladder(THREE_FIVE_pF,
                             THREE_FIVE_bitlen,
                             &QnP[lane + 1],
                             &nP[lane + 1],
                             &input->Q,
                             &input->P,
                             &input->PQ,
                             &input->ixQ,
                             &input->ixP,
                             &input->ixPQ,
                             &in->A24);
            }
        }

        runs[i] = (uint64_t)cpucycles() - start;
        total += runs[i];
        for (int lane = 0; lane < NLADDER_8X; lane++) {
            checksum ^= checksum_ec(&QnP[lane]) ^ checksum_ec(&nP[lane]);
        }
    }

    return mix_u64(total, checksum);
}

static uint64_t
bench_scalar_4x_jobs(const bench_input_t *in, int outer_loops, int inner_loops, uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0;
    uint64_t checksum = 0;

    for (int i = 0; i < outer_loops; i++) {
        ec_point_t QnP[NLADDER_4X];
        ec_point_t nP[NLADDER_4X];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            for (int pair = 0; pair < NPAIR_4X; pair++) {
                const bench_pair_t *input = &in->pair[pair];
                const int lane = 2 * pair;

                biext_ladder(THREE_FIVE_pF,
                             THREE_FIVE_bitlen,
                             &QnP[lane],
                             &nP[lane],
                             &input->P,
                             &input->Q,
                             &input->PQ,
                             &input->ixP,
                             &input->ixQ,
                             &input->ixPQ,
                             &in->A24);
                biext_ladder(THREE_FIVE_pF,
                             THREE_FIVE_bitlen,
                             &QnP[lane + 1],
                             &nP[lane + 1],
                             &input->Q,
                             &input->P,
                             &input->PQ,
                             &input->ixQ,
                             &input->ixP,
                             &input->ixPQ,
                             &in->A24);
            }
        }

        runs[i] = (uint64_t)cpucycles() - start;
        total += runs[i];
        for (int lane = 0; lane < NLADDER_4X; lane++) {
            checksum ^= checksum_ec(&QnP[lane]) ^ checksum_ec(&nP[lane]);
        }
    }

    return mix_u64(total, checksum);
}

static void
pack_4x_jobs(const bench_input_t *in,
             ec_point_51t P[NLADDER_4X],
             ec_point_51t Q[NLADDER_4X],
             ec_point_51t PQ[NLADDER_4X],
             fp2_51t ixP[NLADDER_4X],
             fp2_51t ixQ[NLADDER_4X],
             fp2_51t ixPQ[NLADDER_4X],
             fp2_51t A24[NLADDER_4X])
{
    for (int pair = 0; pair < NPAIR_4X; pair++) {
        const bench_pair_t *input = &in->pair[pair];
        const int lane = 2 * pair;

        P[lane] = input->P51;
        Q[lane] = input->Q51;
        PQ[lane] = input->PQ51;
        ixP[lane] = input->ixP51;
        ixQ[lane] = input->ixQ51;
        ixPQ[lane] = input->ixPQ51;
        A24[lane] = in->A2451;

        P[lane + 1] = input->Q51;
        Q[lane + 1] = input->P51;
        PQ[lane + 1] = input->PQ51;
        ixP[lane + 1] = input->ixQ51;
        ixQ[lane + 1] = input->ixP51;
        ixPQ[lane + 1] = input->ixPQ51;
        A24[lane + 1] = in->A2451;
    }
}

static uint64_t
bench_cladder4x_production_jobs(const bench_input_t *in, int outer_loops, int inner_loops, uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0;
    uint64_t checksum = 0;

    for (int i = 0; i < outer_loops; i++) {
        ec_point_51t P[NLADDER_4X];
        ec_point_51t Q[NLADDER_4X];
        ec_point_51t PQ[NLADDER_4X];
        ec_point_51t QnP[NLADDER_4X];
        ec_point_51t nP[NLADDER_4X];
        fp2_51t ixP[NLADDER_4X];
        fp2_51t ixQ[NLADDER_4X];
        fp2_51t ixPQ[NLADDER_4X];
        fp2_51t A24[NLADDER_4X];
        const uint64_t start = (uint64_t)cpucycles();

        pack_4x_jobs(in, P, Q, PQ, ixP, ixQ, ixPQ, A24);
        for (int j = 0; j < inner_loops; j++) {
            cladder_4x1x2x1w(QnP, nP, P, Q, PQ, ixP, ixQ, ixPQ, A24, THREE_FIVE_pF, THREE_FIVE_bitlen);
        }

        runs[i] = (uint64_t)cpucycles() - start;
        total += runs[i];
        for (int lane = 0; lane < NLADDER_4X; lane++) {
            checksum ^= checksum_ec51(&QnP[lane]) ^ checksum_ec51(&nP[lane]);
        }
    }

    return mix_u64(total, checksum);
}

static void
pack_8x_jobs(const bench_input_t *in,
             ec_point_51t P[NLADDER_8X],
             ec_point_51t Q[NLADDER_8X],
             ec_point_51t PQ[NLADDER_8X],
             fp2_51t ixP[NLADDER_8X],
             fp2_51t ixQ[NLADDER_8X],
             fp2_51t ixPQ[NLADDER_8X],
             fp2_51t A24[NLADDER_8X])
{
    for (int pair = 0; pair < NPAIR_8X; pair++) {
        const bench_pair_t *input = &in->pair[pair];
        const int lane = 2 * pair;

        P[lane] = input->P51;
        Q[lane] = input->Q51;
        PQ[lane] = input->PQ51;
        ixP[lane] = input->ixP51;
        ixQ[lane] = input->ixQ51;
        ixPQ[lane] = input->ixPQ51;
        A24[lane] = in->A2451;

        P[lane + 1] = input->Q51;
        Q[lane + 1] = input->P51;
        PQ[lane + 1] = input->PQ51;
        ixP[lane + 1] = input->ixQ51;
        ixQ[lane + 1] = input->ixP51;
        ixPQ[lane + 1] = input->ixPQ51;
        A24[lane + 1] = in->A2451;
    }
}

static uint64_t
bench_cladder8x_production_jobs(const bench_input_t *in, int outer_loops, int inner_loops, uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0;
    uint64_t checksum = 0;

    for (int i = 0; i < outer_loops; i++) {
        ec_point_51t P[NLADDER_8X];
        ec_point_51t Q[NLADDER_8X];
        ec_point_51t PQ[NLADDER_8X];
        ec_point_51t QnP[NLADDER_8X];
        ec_point_51t nP[NLADDER_8X];
        fp2_51t ixP[NLADDER_8X];
        fp2_51t ixQ[NLADDER_8X];
        fp2_51t ixPQ[NLADDER_8X];
        fp2_51t A24[NLADDER_8X];
        const uint64_t start = (uint64_t)cpucycles();

        pack_8x_jobs(in, P, Q, PQ, ixP, ixQ, ixPQ, A24);
        for (int j = 0; j < inner_loops; j++) {
            ladder_8x1x1x1w(QnP, nP, P, Q, PQ, ixP, ixQ, ixPQ, A24, THREE_FIVE_pF, THREE_FIVE_bitlen);
        }

        runs[i] = (uint64_t)cpucycles() - start;
        total += runs[i];
        for (int lane = 0; lane < NLADDER_8X; lane++) {
            checksum ^= checksum_ec51(&QnP[lane]) ^ checksum_ec51(&nP[lane]);
        }
    }

    return mix_u64(total, checksum);
}

static double
median_per_batch(uint64_t runs[MAX_OUTER_LOOPS], int outer_loops, int inner_loops)
{
    qsort(runs, (size_t)outer_loops, sizeof(runs[0]), cmp_u64);
    return (double)runs[outer_loops / 2] / inner_loops;
}

static double
average_per_batch(const uint64_t runs[MAX_OUTER_LOOPS], int outer_loops, int inner_loops)
{
    uint64_t total = 0;

    for (int i = 0; i < outer_loops; i++) {
        total += runs[i];
    }

    return (double)total / ((double)outer_loops * inner_loops);
}

static void
print_row(const char *name, double batch_median, double batch_average, double scalar_ladder_median, uint64_t checksum)
{
    const double pair_median = batch_median / NPAIR_BATCH;
    const double pair_average = batch_average / NPAIR_BATCH;
    const double ladder_median = batch_median / NLADDER_BATCH;
    const double ladder_average = batch_average / NLADDER_BATCH;
    const double pair_bit_median = pair_median / THREE_FIVE_bitlen;
    const double ladder_bit_median = ladder_median / THREE_FIVE_bitlen;

    printf("  %-18s batch_median=%12.2f per_2x=%12.2f per_2x_bit=%10.2f per_ladder=%12.2f per_ladder_bit=%10.2f avg_per_2x=%12.2f avg_per_ladder=%12.2f %s speedup=%6.3fx checksum=%016llx\n",
           name,
           batch_median,
           pair_median,
           pair_bit_median,
           ladder_median,
           ladder_bit_median,
           pair_average,
           ladder_average,
           BENCH_UNITS,
           scalar_ladder_median / ladder_median,
           (unsigned long long)checksum);
}

static void
print_4x_row(const char *name, double batch_median, double batch_average, double scalar_ladder_median, uint64_t checksum)
{
    const double ladder_median = batch_median / NLADDER_4X;
    const double ladder_average = batch_average / NLADDER_4X;
    const double ladder_bit_median = ladder_median / THREE_FIVE_bitlen;

    printf("  %-18s batch_median=%12.2f per_ladder=%12.2f per_ladder_bit=%10.2f avg_per_ladder=%12.2f %s speedup=%6.3fx checksum=%016llx\n",
           name,
           batch_median,
           ladder_median,
           ladder_bit_median,
           ladder_average,
           BENCH_UNITS,
           scalar_ladder_median / ladder_median,
           (unsigned long long)checksum);
}

static void
print_8x_row(const char *name, double batch_median, double batch_average, double scalar_ladder_median, uint64_t checksum)
{
    const double ladder_median = batch_median / NLADDER_8X;
    const double ladder_average = batch_average / NLADDER_8X;
    const double ladder_bit_median = ladder_median / THREE_FIVE_bitlen;

    printf("  %-18s batch_median=%12.2f per_ladder=%12.2f per_ladder_bit=%10.2f avg_per_ladder=%12.2f %s speedup=%6.3fx checksum=%016llx\n",
           name,
           batch_median,
           ladder_median,
           ladder_bit_median,
           ladder_average,
           BENCH_UNITS,
           scalar_ladder_median / ladder_median,
           (unsigned long long)checksum);
}

int
main(int argc, char **argv)
{
    int outer_loops = DEFAULT_OUTER_LOOPS;
    int inner_loops = DEFAULT_INNER_LOOPS;
    bench_input_t input;
    uint64_t scalar_runs[MAX_OUTER_LOOPS];
    uint64_t ladder2x_runs[MAX_OUTER_LOOPS];
    uint64_t fused_runs[MAX_OUTER_LOOPS];
    uint64_t direct_runs[MAX_OUTER_LOOPS];
    uint64_t scalar4_runs[MAX_OUTER_LOOPS];
    uint64_t ladder4_runs[MAX_OUTER_LOOPS];
    uint64_t scalar8_runs[MAX_OUTER_LOOPS];
    uint64_t ladder8_runs[MAX_OUTER_LOOPS];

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

    const uint64_t scalar_checksum = bench_scalar_production_pairs(&input, outer_loops, inner_loops, scalar_runs);
    const uint64_t ladder2x_checksum = bench_cladder2x_production_pairs(&input, cubical_ladder2x_2x4x1x1w, &input.A51, outer_loops, inner_loops, ladder2x_runs);
    const uint64_t fused_checksum = bench_cladder2x_production_pairs(&input, cubical_ladder2x_fused_2x4x1x1w, &input.A51, outer_loops, inner_loops, fused_runs);
    const uint64_t direct_checksum = bench_cladder2x_production_pairs(&input, ladder2x_direct_2x1x4x1w, &input.A2451, outer_loops, inner_loops, direct_runs);
    const uint64_t scalar4_checksum = bench_scalar_4x_jobs(&input, outer_loops, inner_loops, scalar4_runs);
    const uint64_t ladder4_checksum = bench_cladder4x_production_jobs(&input, outer_loops, inner_loops, ladder4_runs);
    const uint64_t scalar8_checksum = bench_scalar_8x_jobs(&input, outer_loops, inner_loops, scalar8_runs);
    const uint64_t ladder8_checksum = bench_cladder8x_production_jobs(&input, outer_loops, inner_loops, ladder8_runs);

    const double scalar_batch_median = median_per_batch(scalar_runs, outer_loops, inner_loops);
    const double scalar_ladder_median = scalar_batch_median / NLADDER_BATCH;
    const double ladder2x_batch_median = median_per_batch(ladder2x_runs, outer_loops, inner_loops);
    const double fused_batch_median = median_per_batch(fused_runs, outer_loops, inner_loops);
    const double direct_batch_median = median_per_batch(direct_runs, outer_loops, inner_loops);
    const double scalar4_batch_median = median_per_batch(scalar4_runs, outer_loops, inner_loops);
    const double scalar4_ladder_median = scalar4_batch_median / NLADDER_4X;
    const double ladder4_batch_median = median_per_batch(ladder4_runs, outer_loops, inner_loops);
    const double scalar8_batch_median = median_per_batch(scalar8_runs, outer_loops, inner_loops);
    const double scalar8_ladder_median = scalar8_batch_median / NLADDER_8X;
    const double ladder8_batch_median = median_per_batch(ladder8_runs, outer_loops, inner_loops);

    printf("cubical ladder bench: prod_weil_dlog35 fixture, one measured batch = %d Weil pairs = %d logical THREE_FIVE_pF ladders, bitlen=%d\n",
           NPAIR_BATCH,
           NLADDER_BATCH,
           THREE_FIVE_bitlen);
    printf("outer=%d inner=%d units=%s\n", outer_loops, inner_loops, BENCH_UNITS);
    printf("per_2x_bit is one production Weil pair per scalar bit; per_ladder_bit is one logical ladder per scalar bit\n");
    printf("cladder2x_direct uses the direct biextension_vec.c loop over fp2_*_2x4x1w and A24.x; cladder2x uses the curve.c packed-state path and curve.A\n");
    printf("cladder4x uses the first %d Weil pairs as %d directed ladder jobs and is normalized per logical ladder\n", NPAIR_4X, NLADDER_4X);
    printf("cladder8x uses the first %d Weil pairs as %d directed ladder jobs and is normalized per logical ladder\n", NPAIR_8X, NLADDER_8X);
    print_row("ref_biext_2x",
              scalar_batch_median,
              average_per_batch(scalar_runs, outer_loops, inner_loops),
              scalar_ladder_median,
              scalar_checksum);
    print_row("cladder2x",
              ladder2x_batch_median,
              average_per_batch(ladder2x_runs, outer_loops, inner_loops),
              scalar_ladder_median,
              ladder2x_checksum);
    print_row("cladder2x_fused",
              fused_batch_median,
              average_per_batch(fused_runs, outer_loops, inner_loops),
              scalar_ladder_median,
              fused_checksum);
    print_row("cladder2x_direct",
              direct_batch_median,
              average_per_batch(direct_runs, outer_loops, inner_loops),
              scalar_ladder_median,
              direct_checksum);
    print_4x_row("ref_biext_4x",
                 scalar4_batch_median,
                 average_per_batch(scalar4_runs, outer_loops, inner_loops),
                 scalar4_ladder_median,
                 scalar4_checksum);
    print_4x_row("cladder4x",
                 ladder4_batch_median,
                 average_per_batch(ladder4_runs, outer_loops, inner_loops),
                 scalar4_ladder_median,
                 ladder4_checksum);
    print_8x_row("ref_biext_8x",
                 scalar8_batch_median,
                 average_per_batch(scalar8_runs, outer_loops, inner_loops),
                 scalar8_ladder_median,
                 scalar8_checksum);
    print_8x_row("cladder8x",
                 ladder8_batch_median,
                 average_per_batch(ladder8_runs, outer_loops, inner_loops),
                 scalar8_ladder_median,
                 ladder8_checksum);

    return 0;
}
