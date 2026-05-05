#include <bench.h>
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

typedef void (*cubical_ladder2x_fn)(ec_point_52t *QnP,
                                    ec_point_52t *nP,
                                    ec_point_52t *PnQ,
                                    ec_point_52t *nQ,
                                    const ec_point_52t *P,
                                    const ec_point_52t *Q,
                                    const ec_point_52t *PQ,
                                    const fp2_52t *ixP,
                                    const fp2_52t *ixQ,
                                    const fp2_52t *ixPQ,
                                    const fp2_52t *A,
                                    const digit_t *m,
                                    size_t mbitlen);

typedef struct bench_input_t
{
    ec_point_t P;
    ec_point_t Q;
    ec_point_t PQ;
    ec_point_t A24;
    fp2_t ixP;
    fp2_t ixQ;
    fp2_t ixPQ;
    ec_point_52t P52;
    ec_point_52t Q52;
    ec_point_52t PQ52;
    fp2_52t ixP52;
    fp2_52t ixQ52;
    fp2_52t ixPQ52;
    fp2_52t A52;
} bench_input_t;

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
checksum_fp2_52(const fp2_52t *a)
{
    uint64_t acc = 0;

    for (int i = 0; i < FP52_LIMBS; i++) {
        acc = mix_u64(acc, a->re[i]);
        acc = mix_u64(acc, a->im[i]);
    }

    return acc;
}

static uint64_t
checksum_ec52(const ec_point_52t *P)
{
    return mix_u64(checksum_fp2_52(&P->X), checksum_fp2_52(&P->Z));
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
fp2_64to52_local(fp2_52t *dst, const fp2_t *src)
{
    mp_64to52(&dst->re, &src->re);
    mp_64to52(&dst->im, &src->im);
}

static void
prepare_input(bench_input_t *in)
{
    ec_curve_t curve = CURVE_E0;

    in->P = BASIS_THREE.P;
    in->Q = BASIS_THREE.Q;
    in->PQ = BASIS_THREE.PmQ;
    ec_curve_normalize_A24(&curve);
    in->A24 = curve.A24;

    to_cubical_odd_i(&in->P, &in->Q, &in->PQ, &in->ixP, &in->ixQ, &in->ixPQ);

    ec64to52(&in->P52, &in->P);
    ec64to52(&in->Q52, &in->Q);
    ec64to52(&in->PQ52, &in->PQ);
    fp2_64to52_local(&in->ixP52, &in->ixP);
    fp2_64to52_local(&in->ixQ52, &in->ixQ);
    fp2_64to52_local(&in->ixPQ52, &in->ixPQ);
    fp2_64to52_local(&in->A52, &CURVE_E0.A);
}

static uint64_t
bench_scalar_pair(const bench_input_t *in, int outer_loops, int inner_loops, uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0;
    uint64_t checksum = 0;

    for (int i = 0; i < outer_loops; i++) {
        ec_point_t QnP;
        ec_point_t nP;
        ec_point_t PnQ;
        ec_point_t nQ;
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            biext_ladder(THREEpF,
                         THREEpF_bitlen,
                         &QnP,
                         &nP,
                         &in->P,
                         &in->Q,
                         &in->PQ,
                         &in->ixP,
                         &in->ixQ,
                         &in->ixPQ,
                         &in->A24);
            biext_ladder(THREEpF,
                         THREEpF_bitlen,
                         &PnQ,
                         &nQ,
                         &in->Q,
                         &in->P,
                         &in->PQ,
                         &in->ixQ,
                         &in->ixP,
                         &in->ixPQ,
                         &in->A24);
        }

        runs[i] = (uint64_t)cpucycles() - start;
        total += runs[i];
        checksum ^= checksum_ec(&QnP) ^ checksum_ec(&nP) ^ checksum_ec(&PnQ) ^ checksum_ec(&nQ);
    }

    return mix_u64(total, checksum);
}

static uint64_t
bench_vector_pair(const bench_input_t *in,
                  cubical_ladder2x_fn ladder,
                  int outer_loops,
                  int inner_loops,
                  uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0;
    uint64_t checksum = 0;

    for (int i = 0; i < outer_loops; i++) {
        ec_point_52t QnP;
        ec_point_52t nP;
        ec_point_52t PnQ;
        ec_point_52t nQ;
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            ladder(&QnP,
                   &nP,
                   &PnQ,
                   &nQ,
                   &in->P52,
                   &in->Q52,
                   &in->PQ52,
                   &in->ixP52,
                   &in->ixQ52,
                   &in->ixPQ52,
                   &in->A52,
                   THREEpF,
                   THREEpF_bitlen);
        }

        runs[i] = (uint64_t)cpucycles() - start;
        total += runs[i];
        checksum ^= checksum_ec52(&QnP) ^ checksum_ec52(&nP) ^ checksum_ec52(&PnQ) ^ checksum_ec52(&nQ);
    }

    return mix_u64(total, checksum);
}

static double
median_per_call(uint64_t runs[MAX_OUTER_LOOPS], int outer_loops, int inner_loops)
{
    qsort(runs, (size_t)outer_loops, sizeof(runs[0]), cmp_u64);
    return (double)runs[outer_loops / 2] / inner_loops;
}

static double
average_per_call(const uint64_t runs[MAX_OUTER_LOOPS], int outer_loops, int inner_loops)
{
    uint64_t total = 0;

    for (int i = 0; i < outer_loops; i++) {
        total += runs[i];
    }

    return (double)total / ((double)outer_loops * inner_loops);
}

static void
print_row(const char *name, double median, double average, double scalar_median, uint64_t checksum)
{
    printf("  %-18s median=%12.2f avg=%12.2f %s speedup=%6.3fx checksum=%016llx\n",
           name,
           median,
           average,
           BENCH_UNITS,
           scalar_median / median,
           (unsigned long long)checksum);
}

int
main(int argc, char **argv)
{
    int outer_loops = DEFAULT_OUTER_LOOPS;
    int inner_loops = DEFAULT_INNER_LOOPS;
    bench_input_t input;
    uint64_t scalar_runs[MAX_OUTER_LOOPS];
    uint64_t svt_runs[MAX_OUTER_LOOPS];
    uint64_t m0_runs[MAX_OUTER_LOOPS];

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

    const uint64_t scalar_checksum = bench_scalar_pair(&input, outer_loops, inner_loops, scalar_runs);
    const uint64_t svt_checksum = bench_vector_pair(&input, cubical_ladder2x_svt_2x4x1x1w, outer_loops, inner_loops, svt_runs);
    const uint64_t m0_checksum = bench_vector_pair(&input, cubical_ladder2x_m0_2x4x1x1w, outer_loops, inner_loops, m0_runs);

    const double scalar_median = median_per_call(scalar_runs, outer_loops, inner_loops);
    const double svt_median = median_per_call(svt_runs, outer_loops, inner_loops);
    const double m0_median = median_per_call(m0_runs, outer_loops, inner_loops);

    printf("cubical_ladder2x bench: one call = two THREEpF cubical ladders, bitlen=%d\n", THREEpF_bitlen);
    printf("outer=%d inner=%d units=%s\n", outer_loops, inner_loops, BENCH_UNITS);
    print_row("scalar_2calls", scalar_median, average_per_call(scalar_runs, outer_loops, inner_loops), scalar_median, scalar_checksum);
    print_row("cladder2x_svt", svt_median, average_per_call(svt_runs, outer_loops, inner_loops), scalar_median, svt_checksum);
    print_row("cladder2x_m0", m0_median, average_per_call(m0_runs, outer_loops, inner_loops), scalar_median, m0_checksum);

    return 0;
}
