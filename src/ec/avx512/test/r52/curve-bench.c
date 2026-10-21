#include "curve-test.h"

#ifndef POKE_TEST_RADIX52
#define MAX_OUTER_LOOPS 1001
#else
#define MAX_OUTER_LOOPS 200
#endif

#ifdef POKE_TEST_RADIX52
#define EC_WARMUP 0
#else
#define EC_WARMUP BENCH_WARMUP
#endif

#include <ec_params.h>

/* A fixed degree-3 image supplies valid points on A != 0. Construct once,
 * outside all timers; scalar and vector layouts use the same images. */

bool fp2_dlog_5e_4x(digit_t *scal[4], const fp2_t f[4], const fp2_t *g, int e);
bool fp2_dlog_35_4x(digit_t *scal[4], const fp2_t f[4], const fp2_t *g);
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

typedef struct dlog_input_t
{
    ec_basis_t PQ, basis;
    ec_curve_t curve;
} dlog_input_t;

static uint64_t
scalar_hash(const digit_t *a)
{
    uint64_t acc = 0;

    for (int i = 0; i < NWORDS_ORDER; i++) {
        acc = hash_word(acc, a[i]);
    }

    return acc;
}

static uint64_t
dlog_hash(const digit_t *p1, const digit_t *q1, const digit_t *p2, const digit_t *q2)
{
    uint64_t acc = 0;

    acc = hash_word(acc, scalar_hash(p1));
    acc = hash_word(acc, scalar_hash(q1));
    acc = hash_word(acc, scalar_hash(p2));
    acc = hash_word(acc, scalar_hash(q2));
    return acc;
}

static void
dlog_powers5(fp2_t w[5])
{
    basis_generator(&w[0], &BASIS_C, FIVEpF, FIVEpF_bitlen);
    for (int i = 0; i < 4; i++) {
        digit_t exp[NWORDS_ORDER] = { 0 };
        static const digit_t offsets[4] = { 7, 17, 103, 409 };

        order_sub(exp, FIVEpF, offsets[i]);
        fp2_pow_vartime(&w[i + 1], &w[0], exp, NWORDS_ORDER);
    }
}

static void
dlog_powers35(fp2_t w[5])
{
    basis_generator35(&w[0]);
    for (int i = 0; i < 4; i++) {
        digit_t exp[NWORDS_ORDER] = { 0 };
        static const digit_t offsets[4] = { 7, 17, 103, 409 };

        order_sub(exp, THREE_FIVE_pF, offsets[i]);
        fp2_pow_vartime(&w[i + 1], &w[0], exp, NWORDS_ORDER);
    }
}

static void
dlog_run(dlog_fn_t fn,
         const dlog_input_t *fixture,
         digit_t *p1,
         digit_t *q1,
         digit_t *p2,
         digit_t *q2)
{
    ec_basis_t PQ = fixture->PQ, basis = fixture->basis;
    ec_curve_t curve = fixture->curve;

    memset(p1, 0, NWORDS_ORDER * sizeof(digit_t));
    memset(q1, 0, NWORDS_ORDER * sizeof(digit_t));
    memset(p2, 0, NWORDS_ORDER * sizeof(digit_t));
    memset(q2, 0, NWORDS_ORDER * sizeof(digit_t));

    fn(p1, q1, p2, q2, &PQ, &basis, &curve);
}

static uint64_t
dlog_time5(const fp2_t w[5], int outer_loops, int inner_loops, uint64_t *runs)
{
    fp2_t targets[4] = { w[1], w[2], w[3], w[4] };
    uint64_t checksum = 0;

    for (int i = -EC_WARMUP; i < outer_loops; i++) {
        digit_t q1[NWORDS_ORDER], p1[NWORDS_ORDER], q2[NWORDS_ORDER];
        digit_t p2[NWORDS_ORDER];
        digit_t *out[4] = { q1, p1, q2, p2 };
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            memset(q1, 0, NWORDS_ORDER * sizeof(digit_t));
            memset(p1, 0, NWORDS_ORDER * sizeof(digit_t));
            memset(q2, 0, NWORDS_ORDER * sizeof(digit_t));
            memset(p2, 0, NWORDS_ORDER * sizeof(digit_t));
            if (!fp2_dlog_5e_4x(out, targets, &w[0], POWER_OF_5)) {
                fprintf(stderr, "fp2_dlog_5e_4x failed during bench\n");
                exit(1);
            }
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        checksum = hash_word(checksum, dlog_hash(p1, q1, p2, q2));
    }

    return checksum;
}

static uint64_t
dlog_time35(const fp2_t w[5], int outer_loops, int inner_loops, uint64_t *runs)
{
    fp2_t targets[4] = { w[1], w[2], w[3], w[4] };
    uint64_t checksum = 0;

    for (int i = -EC_WARMUP; i < outer_loops; i++) {
        digit_t q1[NWORDS_ORDER], p1[NWORDS_ORDER], q2[NWORDS_ORDER];
        digit_t p2[NWORDS_ORDER];
        digit_t *out[4] = { q1, p1, q2, p2 };
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            memset(q1, 0, NWORDS_ORDER * sizeof(digit_t));
            memset(p1, 0, NWORDS_ORDER * sizeof(digit_t));
            memset(q2, 0, NWORDS_ORDER * sizeof(digit_t));
            memset(p2, 0, NWORDS_ORDER * sizeof(digit_t));
            if (!fp2_dlog_35_4x(out, targets, &w[0])) {
                fprintf(stderr, "fp2_dlog_35_4x failed during bench\n");
                exit(1);
            }
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        checksum = hash_word(checksum, dlog_hash(p1, q1, p2, q2));
    }

    return checksum;
}

static int
dlog_check(const char *label, const dlog_input_t *fixture, dlog_fn_t ref_fn, dlog_fn_t opt_fn)
{
    digit_t ref_p1[NWORDS_ORDER], ref_q1[NWORDS_ORDER], ref_p2[NWORDS_ORDER];
    digit_t ref_q2[NWORDS_ORDER], opt_p1[NWORDS_ORDER], opt_q1[NWORDS_ORDER];
    digit_t opt_p2[NWORDS_ORDER], opt_q2[NWORDS_ORDER];

    dlog_run(ref_fn, fixture, ref_p1, ref_q1, ref_p2, ref_q2);
    dlog_run(opt_fn, fixture, opt_p1, opt_q1, opt_p2, opt_q2);

    if (!scalar_equal(ref_p1, opt_p1) ||
        !scalar_equal(ref_q1, opt_q1) ||
        !scalar_equal(ref_p2, opt_p2) ||
        !scalar_equal(ref_q2, opt_q2)) {
        printf("%s correctness: FAIL\n", label);
        return 0;
    }

    printf("%s correctness: PASS\n", label);
    return 1;
}

static uint64_t
dlog_time(dlog_fn_t fn, const dlog_input_t *fixture, int outer_loops, int inner_loops, uint64_t *runs)
{
    uint64_t checksum = 0;

    for (int i = -EC_WARMUP; i < outer_loops; i++) {
        digit_t p1[NWORDS_ORDER], q1[NWORDS_ORDER], p2[NWORDS_ORDER];
        digit_t q2[NWORDS_ORDER];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            dlog_run(fn, fixture, p1, q1, p2, q2);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        checksum = hash_word(checksum, dlog_hash(p1, q1, p2, q2));
    }

    return checksum;
}

static void
dlog_row(const char *name,
          double median,
          double average,
          double ref_median,
          uint64_t checksum,
          int is_ref)
{
    if (is_ref) {
        printf("  %-34s median=%12.2f avg=%12.2f checksum=%016llx\n",
               name,
               median,
               average,
               (unsigned long long)checksum);
    } else {
        printf("  %-34s median=%12.2f avg=%12.2f speedup=%6.3fx checksum=%016llx\n",
               name,
               median,
               average,
               ref_median / median,
               (unsigned long long)checksum);
    }
}

static void
dlog_split(const char *name, double total, double dlog)
{
    const double front = total - dlog;

    printf("  %-34s front=%12.2f (%5.1f%%) dlog=%12.2f (%5.1f%%)\n",
           name,
           front,
           100.0 * front / total,
           dlog,
           100.0 * dlog / total);
}

static int
dlog_bench(int outer_loops, int inner_loops)
{
    dlog_input_t fixture5;
    dlog_input_t fixture35;
    fp2_t w5[5], w35[5];
    uint64_t ref5_runs[MAX_OUTER_LOOPS], opt5_runs[MAX_OUTER_LOOPS], ref35_runs[MAX_OUTER_LOOPS];
    uint64_t opt35_runs[MAX_OUTER_LOOPS], dlog5_runs[MAX_OUTER_LOOPS], dlog35_runs[MAX_OUTER_LOOPS];

    dlog_fixture(&fixture5.PQ, &fixture5.basis, &fixture5.curve, &BASIS_C, FIVEpF);
    ec_basis_t basis35;
    ec_curve_t curve = CURVE_E0;
    ec_curve_to_basis_35(&basis35, &curve);
    dlog_fixture(&fixture35.PQ, &fixture35.basis, &fixture35.curve, &basis35, THREE_FIVE_pF);
    dlog_powers5(w5);
    dlog_powers35(w35);

    if (!dlog_check("ec_dlog_weil_5", &fixture5, ec_dlog_weil_5, ec_dlog_weil_5_pairing_parallel) ||
        !dlog_check("ec_dlog_weil_35", &fixture35, ec_dlog_weil_35, ec_dlog_weil_35_pairing_parallel)) {
        return 1;
    }

    const uint64_t ref5_checksum =
        dlog_time(ec_dlog_weil_5, &fixture5, outer_loops, inner_loops, ref5_runs);
    const uint64_t opt5_checksum =
        dlog_time(ec_dlog_weil_5_pairing_parallel, &fixture5, outer_loops, inner_loops, opt5_runs);
    const uint64_t ref35_checksum =
        dlog_time(ec_dlog_weil_35, &fixture35, outer_loops, inner_loops, ref35_runs);
    const uint64_t opt35_checksum =
        dlog_time(ec_dlog_weil_35_pairing_parallel, &fixture35, outer_loops, inner_loops, opt35_runs);
    const uint64_t dlog5_checksum =
        dlog_time5(w5, outer_loops, inner_loops, dlog5_runs);
    const uint64_t dlog35_checksum =
        dlog_time35(w35, outer_loops, inner_loops, dlog35_runs);

    bench_samples_ex("ref5_runs", ref5_runs, outer_loops, inner_loops, EC_WARMUP);

    const double ref5_median = (bench_median(ref5_runs, outer_loops) / (double)inner_loops);
    bench_samples_ex("opt5_runs", opt5_runs, outer_loops, inner_loops, EC_WARMUP);
    const double opt5_median = (bench_median(opt5_runs, outer_loops) / (double)inner_loops);
    bench_samples_ex("ref35_runs", ref35_runs, outer_loops, inner_loops, EC_WARMUP);
    const double ref35_median = (bench_median(ref35_runs, outer_loops) / (double)inner_loops);
    bench_samples_ex("opt35_runs", opt35_runs, outer_loops, inner_loops, EC_WARMUP);
    const double opt35_median = (bench_median(opt35_runs, outer_loops) / (double)inner_loops);
    bench_samples_ex("dlog5_runs", dlog5_runs, outer_loops, inner_loops, EC_WARMUP);
    const double dlog5_median = (bench_median(dlog5_runs, outer_loops) / (double)inner_loops);
    bench_samples_ex("dlog35_runs", dlog35_runs, outer_loops, inner_loops, EC_WARMUP);
    const double dlog35_median = (bench_median(dlog35_runs, outer_loops) / (double)inner_loops);

    printf("dlog Weil bench: ref Oracle ec_dlog_weil_* vs pairing_parallel + fp2_dlog_4x\n");
    printf("outer=%d inner=%d units=%s\n", outer_loops, inner_loops, BENCH_UNITS);
    dlog_row("ref_ec_dlog_weil_5",
              ref5_median,
              (bench_mean(ref5_runs, outer_loops) / (double)inner_loops),
              ref5_median,
              ref5_checksum,
              1);
    dlog_row("opt_ec_dlog_weil_5_pairing_parallel",
              opt5_median,
              (bench_mean(opt5_runs, outer_loops) / (double)inner_loops),
              ref5_median,
              opt5_checksum,
              0);
    dlog_row("ref_ec_dlog_weil_35",
              ref35_median,
              (bench_mean(ref35_runs, outer_loops) / (double)inner_loops),
              ref35_median,
              ref35_checksum,
              1);
    dlog_row("opt_ec_dlog_weil_35_pairing_parallel",
              opt35_median,
              (bench_mean(opt35_runs, outer_loops) / (double)inner_loops),
              ref35_median,
              opt35_checksum,
              0);

    printf("breakdown estimate: opt total minus dlog-only, units=%s\n", BENCH_UNITS);
    dlog_row("fp2_dlog_5e_4x_only",
              dlog5_median,
              (bench_mean(dlog5_runs, outer_loops) / (double)inner_loops),
              dlog5_median,
              dlog5_checksum,
              1);
    dlog_split("opt_ec_dlog_weil_5", opt5_median, dlog5_median);
    dlog_row("fp2_dlog_35_4x_only",
              dlog35_median,
              (bench_mean(dlog35_runs, outer_loops) / (double)inner_loops),
              dlog35_median,
              dlog35_checksum,
              1);
    dlog_split("opt_ec_dlog_weil_35", opt35_median, dlog35_median);

    return 0;
}

#include <fp2.h>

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

typedef void (*cubical_fn)(ec_point_51t *QnP,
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

typedef struct cubical_pair_t
{
    ec_point_t P, Q, PQ;
    fp2_t ixP, ixQ, ixPQ;
    ec_point_51t P51, Q51, PQ51;
    fp2_vec_t ixP51, ixQ51, ixPQ51;
} cubical_pair_t;

typedef struct cubical_input_t
{
    cubical_pair_t pair[NPAIR_BATCH];
    ec_point_t A24;
    fp2_vec_t A51, A2451;
} cubical_input_t;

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

static uint64_t
point_hashv(const ec_point_51t *P)
{
    return hash_word(fp2_hashv(&P->X), fp2_hashv(&P->Z));
}

static uint64_t
point_hash(const ec_point_t *P)
{
    return hash_word(fp2_hash(&P->x), fp2_hash(&P->z));
}

static void
cubical_fixture35(ec_basis_t *PQ35, ec_basis_t *basis, ec_curve_t *curve)
{
    digit_t p1[NWORDS_ORDER], q1[NWORDS_ORDER], p2[NWORDS_ORDER];
    digit_t q2[NWORDS_ORDER], pmq_p[NWORDS_ORDER], pmq_q[NWORDS_ORDER];

    *curve = CURVE_E0;
    ec_curve_to_basis_35(PQ35, curve);

    memset(p1, 0, NWORDS_ORDER * sizeof(digit_t)); p1[0] = 2;
    memset(q1, 0, NWORDS_ORDER * sizeof(digit_t)); q1[0] = 1;
    memset(p2, 0, NWORDS_ORDER * sizeof(digit_t)); p2[0] = 1;
    memset(q2, 0, NWORDS_ORDER * sizeof(digit_t)); q2[0] = 1;
    memset(pmq_p, 0, NWORDS_ORDER * sizeof(digit_t)); pmq_p[0] = 1;
    memset(pmq_q, 0, NWORDS_ORDER * sizeof(digit_t)); pmq_q[0] = 0;

    ec_biscalar_mul(&basis->P, curve, p1, q1, PQ35);
    ec_biscalar_mul(&basis->Q, curve, p2, q2, PQ35);
    ec_biscalar_mul(&basis->PmQ, curve, pmq_p, pmq_q, PQ35);
}

static void
cubical_normalize(ec_point_t **points, fp2_t *ix, int len)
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
cubical_pair(cubical_pair_t *pair,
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
    fp2_from64(&pair->ixP51, &pair->ixP);
    fp2_from64(&pair->ixQ51, &pair->ixQ);
    fp2_from64(&pair->ixPQ51, &pair->ixPQ);
}

static void
cubical_fixture(cubical_input_t *in)
{
    ec_basis_t PQ35, basis;
    ec_curve_t curve;
    fp2_t ix[DLOG35_NPOINTS];
    ec_point_t AC, PmP1, P1mQ;
    ec_point_t PmP2, P2mQ;
    jac_point_t xyP;
    jac_point_t xyQ;
    jac_point_t xyP1;
    jac_point_t xyP2;
    jac_point_t temp;

    cubical_fixture35(&PQ35, &basis, &curve);

    fp2_copy(&AC.x, &curve.A);
    fp2_copy(&AC.z, &curve.C);
    A24_from_AC(&in->A24, &AC);
    fp2_from64(&in->A51, &curve.A);
    fp2_from64(&in->A2451, &in->A24.x);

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
    cubical_normalize(points, ix, DLOG35_NPOINTS);

    cubical_pair(&in->pair[0], &PQ35.P, &PQ35.Q, &PQ35.PmQ, &ix[DLOG35_P], &ix[DLOG35_Q], &ix[DLOG35_PMQ]);
    cubical_pair(&in->pair[1], &PQ35.P, &basis.P, &PmP1, &ix[DLOG35_P], &ix[DLOG35_P1], &ix[DLOG35_PMP1]);
    cubical_pair(&in->pair[2], &basis.P, &PQ35.Q, &P1mQ, &ix[DLOG35_P1], &ix[DLOG35_Q], &ix[DLOG35_P1MQ]);
    cubical_pair(&in->pair[3], &PQ35.P, &basis.Q, &PmP2, &ix[DLOG35_P], &ix[DLOG35_P2], &ix[DLOG35_PMP2]);
    cubical_pair(&in->pair[4], &basis.Q, &PQ35.Q, &P2mQ, &ix[DLOG35_P2], &ix[DLOG35_Q], &ix[DLOG35_P2MQ]);
}

static uint64_t
cubical_scalar2(const cubical_input_t *in, int outer_loops, int inner_loops, uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0, checksum = 0;

    for (int i = -EC_WARMUP; i < outer_loops; i++) {
        ec_point_t QnP[NPAIR_BATCH], nP[NPAIR_BATCH], PnQ[NPAIR_BATCH];
        ec_point_t nQ[NPAIR_BATCH];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            for (int pair = 0; pair < NPAIR_BATCH; pair++) {
                const cubical_pair_t *input = &in->pair[pair];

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

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        total += runs[i];
        for (int pair = 0; pair < NPAIR_BATCH; pair++) {
            checksum ^= point_hash(&QnP[pair]) ^ point_hash(&nP[pair]);
            checksum ^= point_hash(&PnQ[pair]) ^ point_hash(&nQ[pair]);
        }
    }

    return hash_word(total, checksum);
}

static uint64_t
cubical_time2(const cubical_input_t *in,
                                 cubical_fn ladder,
                                 const fp2_vec_t *curve_param,
                                 int outer_loops,
                                 int inner_loops,
                                 uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0, checksum = 0;

    for (int i = -EC_WARMUP; i < outer_loops; i++) {
        ec_point_51t QnP[NPAIR_BATCH], nP[NPAIR_BATCH], PnQ[NPAIR_BATCH];
        ec_point_51t nQ[NPAIR_BATCH];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            for (int pair = 0; pair < NPAIR_BATCH; pair++) {
                const cubical_pair_t *input = &in->pair[pair];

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

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        total += runs[i];
        for (int pair = 0; pair < NPAIR_BATCH; pair++) {
            checksum ^= point_hashv(&QnP[pair]) ^ point_hashv(&nP[pair]);
            checksum ^= point_hashv(&PnQ[pair]) ^ point_hashv(&nQ[pair]);
        }
    }

    return hash_word(total, checksum);
}

static uint64_t
cubical_scalar8(const cubical_input_t *in, int outer_loops, int inner_loops, uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0, checksum = 0;

    for (int i = -EC_WARMUP; i < outer_loops; i++) {
        ec_point_t QnP[NLADDER_8X], nP[NLADDER_8X];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            for (int pair = 0; pair < NPAIR_8X; pair++) {
                const cubical_pair_t *input = &in->pair[pair];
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

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        total += runs[i];
        for (int lane = 0; lane < NLADDER_8X; lane++) {
            checksum ^= point_hash(&QnP[lane]) ^ point_hash(&nP[lane]);
        }
    }

    return hash_word(total, checksum);
}

static uint64_t
cubical_scalar4(const cubical_input_t *in, int outer_loops, int inner_loops, uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0, checksum = 0;

    for (int i = -EC_WARMUP; i < outer_loops; i++) {
        ec_point_t QnP[NLADDER_4X], nP[NLADDER_4X];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            for (int pair = 0; pair < NPAIR_4X; pair++) {
                const cubical_pair_t *input = &in->pair[pair];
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

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        total += runs[i];
        for (int lane = 0; lane < NLADDER_4X; lane++) {
            checksum ^= point_hash(&QnP[lane]) ^ point_hash(&nP[lane]);
        }
    }

    return hash_word(total, checksum);
}

static uint64_t
cubical_time4(const cubical_input_t *in, int outer_loops, int inner_loops, uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0, checksum = 0;

    for (int i = -EC_WARMUP; i < outer_loops; i++) {
        ec_point_51t P[NLADDER_4X], Q[NLADDER_4X], PQ[NLADDER_4X];
        ec_point_51t QnP[NLADDER_4X], nP[NLADDER_4X];
        fp2_vec_t ixP[NLADDER_4X], ixQ[NLADDER_4X], ixPQ[NLADDER_4X];
        fp2_vec_t A24[NLADDER_4X];
        const uint64_t start = (uint64_t)cpucycles();

        {
            /* Preserve the kernel lane order at this boundary. */
            for (int pair = 0; pair < NPAIR_4X; pair++) {
                const cubical_pair_t *input = &in->pair[pair];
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
        for (int j = 0; j < inner_loops; j++) {
            cladder_4x1x2x1w(QnP, nP, P, Q, PQ, ixP, ixQ, ixPQ, A24, THREE_FIVE_pF, THREE_FIVE_bitlen);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        total += runs[i];
        for (int lane = 0; lane < NLADDER_4X; lane++) {
            checksum ^= point_hashv(&QnP[lane]) ^ point_hashv(&nP[lane]);
        }
    }

    return hash_word(total, checksum);
}

static uint64_t
cubical_time8(const cubical_input_t *in, int outer_loops, int inner_loops, uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0, checksum = 0;

    for (int i = -EC_WARMUP; i < outer_loops; i++) {
        ec_point_51t P[NLADDER_8X], Q[NLADDER_8X], PQ[NLADDER_8X];
        ec_point_51t QnP[NLADDER_8X], nP[NLADDER_8X];
        fp2_vec_t ixP[NLADDER_8X], ixQ[NLADDER_8X], ixPQ[NLADDER_8X];
        fp2_vec_t A24[NLADDER_8X];
        const uint64_t start = (uint64_t)cpucycles();

        {
            /* Preserve the kernel lane order at this boundary. */
            for (int pair = 0; pair < NPAIR_8X; pair++) {
                const cubical_pair_t *input = &in->pair[pair];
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
        for (int j = 0; j < inner_loops; j++) {
            ladder_8x1x1x1w(QnP, nP, P, Q, PQ, ixP, ixQ, ixPQ, A24, THREE_FIVE_pF, THREE_FIVE_bitlen);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        total += runs[i];
        for (int lane = 0; lane < NLADDER_8X; lane++) {
            checksum ^= point_hashv(&QnP[lane]) ^ point_hashv(&nP[lane]);
        }
    }

    return hash_word(total, checksum);
}

static void
cubical_row2(const char *name, double batch_median, double batch_average, double scalar_ladder_median, uint64_t checksum)
{
    const double pair_median = batch_median / NPAIR_BATCH, pair_average = batch_average / NPAIR_BATCH;
    const double ladder_median = batch_median / NLADDER_BATCH, ladder_average = batch_average / NLADDER_BATCH;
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
cubical_row4(const char *name, double batch_median, double batch_average, double scalar_ladder_median, uint64_t checksum)
{
    const double ladder_median = batch_median / NLADDER_4X, ladder_average = batch_average / NLADDER_4X;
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
cubical_row8(const char *name, double batch_median, double batch_average, double scalar_ladder_median, uint64_t checksum)
{
    const double ladder_median = batch_median / NLADDER_8X, ladder_average = batch_average / NLADDER_8X;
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

static int
cubical_bench(int outer_loops, int inner_loops)
{
    cubical_input_t input;
#ifndef POKE_TEST_RADIX52
    uint64_t scalar_runs[MAX_OUTER_LOOPS], ladder2x_runs[MAX_OUTER_LOOPS];
#if POKE_TEST_LEVEL == 1
    uint64_t mixed_runs[MAX_OUTER_LOOPS];
#endif
#else
    uint64_t scalar_runs[MAX_OUTER_LOOPS], ladder2x_runs[MAX_OUTER_LOOPS], fused_runs[MAX_OUTER_LOOPS];
#endif
    uint64_t direct_runs[MAX_OUTER_LOOPS], scalar4_runs[MAX_OUTER_LOOPS], ladder4_runs[MAX_OUTER_LOOPS];
    uint64_t scalar8_runs[MAX_OUTER_LOOPS], ladder8_runs[MAX_OUTER_LOOPS];

    cubical_fixture(&input);

    const uint64_t scalar_checksum = cubical_scalar2(&input, outer_loops, inner_loops, scalar_runs);
#ifndef POKE_TEST_RADIX52
    const uint64_t ladder2x_checksum = cubical_time2(&input, cubical_ladder2x4x1x1w, &input.A51, outer_loops, inner_loops, ladder2x_runs);
#if POKE_TEST_LEVEL == 1
    const uint64_t mixed_checksum = cubical_time2(&input, cubical_ladder2x_mixed_2x4x1x1w, &input.A51, outer_loops, inner_loops, mixed_runs);
#endif
#else
    const uint64_t ladder2x_checksum = cubical_time2(&input, cubical_ladder2x_2x4x1x1w, &input.A51, outer_loops, inner_loops, ladder2x_runs);
    const uint64_t fused_checksum = cubical_time2(&input, cubical_ladder2x_fused_2x4x1x1w, &input.A51, outer_loops, inner_loops, fused_runs);
#endif
    const uint64_t direct_checksum = cubical_time2(&input, ladder2x_direct_2x1x4x1w, &input.A2451, outer_loops, inner_loops, direct_runs);
    const uint64_t scalar4_checksum = cubical_scalar4(&input, outer_loops, inner_loops, scalar4_runs);
    const uint64_t ladder4_checksum = cubical_time4(&input, outer_loops, inner_loops, ladder4_runs);
    const uint64_t scalar8_checksum = cubical_scalar8(&input, outer_loops, inner_loops, scalar8_runs);
    const uint64_t ladder8_checksum = cubical_time8(&input, outer_loops, inner_loops, ladder8_runs);

    bench_samples_ex("scalar_runs", scalar_runs, outer_loops, inner_loops, EC_WARMUP);

    const double scalar_batch_median = (bench_median(scalar_runs, outer_loops) / (double)inner_loops);
    const double scalar_ladder_median = scalar_batch_median / NLADDER_BATCH;
    bench_samples_ex("ladder2x_runs", ladder2x_runs, outer_loops, inner_loops, EC_WARMUP);
    const double ladder2x_batch_median = (bench_median(ladder2x_runs, outer_loops) / (double)inner_loops);
#ifndef POKE_TEST_RADIX52
#if POKE_TEST_LEVEL == 1
    bench_samples_ex("mixed_runs", mixed_runs, outer_loops, inner_loops, EC_WARMUP);
    const double mixed_batch_median = (bench_median(mixed_runs, outer_loops) / (double)inner_loops);
#endif
#else
    bench_samples_ex("fused_runs", fused_runs, outer_loops, inner_loops, EC_WARMUP);
    const double fused_batch_median = (bench_median(fused_runs, outer_loops) / (double)inner_loops);
#endif
    bench_samples_ex("direct_runs", direct_runs, outer_loops, inner_loops, EC_WARMUP);
    const double direct_batch_median = (bench_median(direct_runs, outer_loops) / (double)inner_loops);
    bench_samples_ex("scalar4_runs", scalar4_runs, outer_loops, inner_loops, EC_WARMUP);
    const double scalar4_batch_median = (bench_median(scalar4_runs, outer_loops) / (double)inner_loops);
    const double scalar4_ladder_median = scalar4_batch_median / NLADDER_4X;
    bench_samples_ex("ladder4_runs", ladder4_runs, outer_loops, inner_loops, EC_WARMUP);
    const double ladder4_batch_median = (bench_median(ladder4_runs, outer_loops) / (double)inner_loops);
    bench_samples_ex("scalar8_runs", scalar8_runs, outer_loops, inner_loops, EC_WARMUP);
    const double scalar8_batch_median = (bench_median(scalar8_runs, outer_loops) / (double)inner_loops);
    const double scalar8_ladder_median = scalar8_batch_median / NLADDER_8X;
    bench_samples_ex("ladder8_runs", ladder8_runs, outer_loops, inner_loops, EC_WARMUP);
    const double ladder8_batch_median = (bench_median(ladder8_runs, outer_loops) / (double)inner_loops);

    printf("cubical ladder bench: prod_weil_dlog35 fixture, one measured batch = %d Weil pairs = %d logical THREE_FIVE_pF ladders, bitlen=%d\n",
           NPAIR_BATCH,
           NLADDER_BATCH,
           THREE_FIVE_bitlen);
    printf("outer=%d inner=%d units=%s\n", outer_loops, inner_loops, BENCH_UNITS);
    printf("per_2x_bit is one production Weil pair per scalar bit; per_ladder_bit is one logical ladder per scalar bit\n");
    printf("cladder2x_direct uses the direct biextension_vec.c loop over fp2_*_2x4x1w and A24.x; cladder2x uses the curve.c packed-state path and curve.A\n");
    printf("cladder4x uses the first %d Weil pairs as %d directed ladder jobs and is normalized per logical ladder\n", NPAIR_4X, NLADDER_4X);
    printf("cladder8x uses the first %d Weil pairs as %d directed ladder jobs and is normalized per logical ladder\n", NPAIR_8X, NLADDER_8X);
    cubical_row2("ref_biext_2x",
              scalar_batch_median,
              (bench_mean(scalar_runs, outer_loops) / (double)inner_loops),
              scalar_ladder_median,
              scalar_checksum);
    cubical_row2("cladder2x",
              ladder2x_batch_median,
              (bench_mean(ladder2x_runs, outer_loops) / (double)inner_loops),
              scalar_ladder_median,
              ladder2x_checksum);
#ifndef POKE_TEST_RADIX52
#if POKE_TEST_LEVEL == 1
    cubical_row2("cladder2x_mixed",
              mixed_batch_median,
              (bench_mean(mixed_runs, outer_loops) / (double)inner_loops),
              scalar_ladder_median,
              mixed_checksum);
#endif
#else
    cubical_row2("cladder2x_fused",
              fused_batch_median,
              (bench_mean(fused_runs, outer_loops) / (double)inner_loops),
              scalar_ladder_median,
              fused_checksum);
#endif
    cubical_row2("cladder2x_direct",
              direct_batch_median,
              (bench_mean(direct_runs, outer_loops) / (double)inner_loops),
              scalar_ladder_median,
              direct_checksum);
    cubical_row4("ref_biext_4x",
                 scalar4_batch_median,
                 (bench_mean(scalar4_runs, outer_loops) / (double)inner_loops),
                 scalar4_ladder_median,
                 scalar4_checksum);
    cubical_row4("cladder4x",
                 ladder4_batch_median,
                 (bench_mean(ladder4_runs, outer_loops) / (double)inner_loops),
                 scalar4_ladder_median,
                 ladder4_checksum);
    cubical_row8("ref_biext_8x",
                 scalar8_batch_median,
                 (bench_mean(scalar8_runs, outer_loops) / (double)inner_loops),
                 scalar8_ladder_median,
                 scalar8_checksum);
    cubical_row8("cladder8x",
                 ladder8_batch_median,
                 (bench_mean(ladder8_runs, outer_loops) / (double)inner_loops),
                 scalar8_ladder_median,
                 ladder8_checksum);

    return 0;
}

#undef NLADDER_4X
#undef NLADDER_8X
#undef NLADDER_BATCH
#undef NPAIR_4X
#undef NPAIR_8X
#undef NPAIR_BATCH

#define EVAL_POINTS 6

#ifndef POKE_TEST_RADIX52
typedef void (*isog_fn)(ec_point_51t *R,
                            ec_point_51t *A24,
                            ec_point_51t *pts,
#if POKE_TEST_LEVEL == 1
                            uint8_t e);
#else
                            unsigned e);
#endif
#else
typedef void (*isog_fn)(ec_point_51t *R,
                            ec_point_51t *A24,
                            ec_point_51t *pts,
                            uint8_t e);
#endif

typedef struct isog_input_t
{
    ec_isog_odd_t isog;
    ec_point_t scalar_pts[EVAL_POINTS];
    ec_point_51t kernel51, a2451, vec_pts[EVAL_POINTS];
} isog_input_t;

#ifndef POKE_TEST_RADIX52
static void
isog_strategy(ec_point_51t *R,
                         ec_point_51t *A24,
                         ec_point_51t *pts,
#if POKE_TEST_LEVEL == 1
                         uint8_t e)
#else
                         unsigned e)
#endif
{
    vec_3isog_strategy(R, A24, pts, EVAL_POINTS, e);
}
#else
static void
isog_strategy(ec_point_51t *R,
                         ec_point_51t *A24,
                         ec_point_51t *pts,
                         uint8_t e)
{
    vec_3isog_strategy(R, A24, pts, EVAL_POINTS, e);
}
#endif

static void
isog_copy(ec_point_t *dst, const ec_point_t *src, int len)
{
    for (int i = 0; i < len; i++) {
        copy_point(&dst[i], &src[i]);
    }
}

static void
isog3_copy_vec_points(ec_point_51t *dst, const ec_point_51t *src, int len)
{
    for (int i = 0; i < len; i++) {
        dst[i] = src[i];
    }
}

static void
isog_fixture(isog_input_t *in)
{
    digit_t beta_scalar[NWORDS_ORDER] = { 0 }, one_scalar[NWORDS_ORDER] = { 0 };
    ec_point_t a24;

    memset(in, 0, sizeof(*in));
    one_scalar[0] = 1;
    scalar_seed(beta_scalar,
                                  NWORDS_ORDER,
                                  UINT64_C(0x3451a22f5f0d19c3));

    in->isog.curve = CURVE_E0;
    in->isog.degree[0] = POWER_OF_3;
    ec_set_zero(&in->isog.ker_minus);
    xDBLMUL(&in->isog.ker_plus,
            &BASIS_THREE.P,
            one_scalar,
            &BASIS_THREE.Q,
            beta_scalar,
            &BASIS_THREE.PmQ,
            &in->isog.curve);

    copy_point(&in->scalar_pts[0], &BASIS_EVEN.P);
    copy_point(&in->scalar_pts[1], &BASIS_EVEN.Q);
    copy_point(&in->scalar_pts[2], &BASIS_EVEN.PmQ);
    copy_point(&in->scalar_pts[3], &BASIS_C.P);
    copy_point(&in->scalar_pts[4], &BASIS_C.Q);
    copy_point(&in->scalar_pts[5], &BASIS_C.PmQ);

    AC_to_A24(&a24, &in->isog.curve);
    ec64to51(&in->kernel51, &in->isog.ker_plus);
    ec64to51(&in->a2451, &a24);
    for (int i = 0; i < EVAL_POINTS; i++) {
        ec64to51(&in->vec_pts[i], &in->scalar_pts[i]);
    }
}

static int
isog3_check_vec3isog_correctness(const isog_input_t *in,
                           isog_fn fn,
                           const char *name)
{
    ec_isog_odd_t isog = in->isog;
    ec_curve_t scalar_image;
    ec_point_t scalar_pts[EVAL_POINTS], scalar_a24;
    ec_point_51t vec_kernel = in->kernel51, vec_a24 = in->a2451, vec_pts[EVAL_POINTS];

    isog_copy(scalar_pts, in->scalar_pts, EVAL_POINTS);
    isog3_copy_vec_points(vec_pts, in->vec_pts, EVAL_POINTS);

    ec_eval_three(&scalar_image, &isog, scalar_pts, EVAL_POINTS);
    fn(&vec_kernel, &vec_a24, vec_pts, POWER_OF_3);
    AC_to_A24(&scalar_a24, &scalar_image);

    for (int i = 0; i < EVAL_POINTS; i++) {
        ec_point_t got;

        ec51to64(&got, &vec_pts[i]);
        if (!point_equal(&scalar_pts[i], &got)) {
            fprintf(stderr, "%s correctness mismatch at eval point %d\n", name, i);
            return 0;
        }
    }

    ec_point_t got_a24;
    ec51to64(&got_a24, &vec_a24);
    if (!point_equal(&scalar_a24, &got_a24)) {
        fprintf(stderr, "%s correctness mismatch at output A24\n", name);
        return 0;
    }

    return 1;
}

static uint64_t
isog_time_scalar(const isog_input_t *in,
             int outer_loops,
             int inner_loops,
             uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0, checksum = 0;

    for (int i = -EC_WARMUP; i < outer_loops; i++) {
        ec_curve_t image;
        ec_point_t pts[EVAL_POINTS];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            ec_isog_odd_t isog = in->isog;

            isog_copy(pts, in->scalar_pts, EVAL_POINTS);
            ec_eval_three(&image, &isog, pts, EVAL_POINTS);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        total += runs[i];
        for (int k = 0; k < EVAL_POINTS; k++) {
            checksum ^= point_hash(&pts[k]);
        }
        checksum ^= fp2_hash(&image.A);
        checksum ^= fp2_hash(&image.C);
    }

    return hash_word(total, checksum);
}

static uint64_t
isog_time_vector(const isog_input_t *in,
             isog_fn fn,
             int outer_loops,
             int inner_loops,
             uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0, checksum = 0;

    for (int i = -EC_WARMUP; i < outer_loops; i++) {
        ec_point_51t kernel, a24, pts[EVAL_POINTS];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            kernel = in->kernel51;
            a24 = in->a2451;
            isog3_copy_vec_points(pts, in->vec_pts, EVAL_POINTS);
            fn(&kernel, &a24, pts, POWER_OF_3);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        total += runs[i];
        for (int k = 0; k < EVAL_POINTS; k++) {
            checksum ^= point_hashv(&pts[k]);
        }
        checksum ^= point_hashv(&kernel);
        checksum ^= point_hashv(&a24);
    }

    return hash_word(total, checksum);
}

static void
vec3isog_bench_print_row(const char *name,
          double median,
          double average,
          double scalar_median,
          uint64_t checksum)
{
    printf("  %-20s median=%12.2f avg=%12.2f per_point=%12.2f %s speedup=%6.3fx checksum=%016llx\n",
           name,
           median,
           average,
           median / EVAL_POINTS,
           BENCH_UNITS,
           scalar_median / median,
           (unsigned long long)checksum);
}

static int
vec3isog_bench(int outer_loops, int inner_loops)
{
    isog_input_t input;
    uint64_t scalar_runs[MAX_OUTER_LOOPS], vec_runs[MAX_OUTER_LOOPS], strategy_runs[MAX_OUTER_LOOPS];

    isog_fixture(&input);
    if (!isog3_check_vec3isog_correctness(&input, vec_3isog, "vec_3isog") ||
        !isog3_check_vec3isog_correctness(&input, isog_strategy, "vec_3isog_strategy")) {
        return 1;
    }

    const uint64_t scalar_checksum = isog_time_scalar(&input, outer_loops, inner_loops, scalar_runs);
    const uint64_t vec_checksum = isog_time_vector(&input, vec_3isog, outer_loops, inner_loops, vec_runs);
    const uint64_t strategy_checksum = isog_time_vector(&input, isog_strategy, outer_loops, inner_loops, strategy_runs);

    bench_samples_ex("scalar_runs", scalar_runs, outer_loops, inner_loops, EC_WARMUP);

    const double scalar_median = (bench_median(scalar_runs, outer_loops) / (double)inner_loops);
    bench_samples_ex("vec_runs", vec_runs, outer_loops, inner_loops, EC_WARMUP);
    const double vec_median = (bench_median(vec_runs, outer_loops) / (double)inner_loops);
    bench_samples_ex("strategy_runs", strategy_runs, outer_loops, inner_loops, EC_WARMUP);
    const double strategy_median = (bench_median(strategy_runs, outer_loops) / (double)inner_loops);

    printf("vec3isog bench: fixture=E0 3^e chain, eval_points=%d, e=%d\n",
           EVAL_POINTS,
           POWER_OF_3);
    printf("outer=%d inner=%d units=%s\n", outer_loops, inner_loops, BENCH_UNITS);
    printf("timings include per-iteration input copies so each call starts from the same fixture\n");
    vec3isog_bench_print_row("ec_eval_three",
              scalar_median,
              (bench_mean(scalar_runs, outer_loops) / (double)inner_loops),
              scalar_median,
              scalar_checksum);
    vec3isog_bench_print_row("vec_3isog",
              vec_median,
              (bench_mean(vec_runs, outer_loops) / (double)inner_loops),
              scalar_median,
              vec_checksum);
    vec3isog_bench_print_row("vec_3isog_strategy",
              strategy_median,
              (bench_mean(strategy_runs, outer_loops) / (double)inner_loops),
              scalar_median,
              strategy_checksum);

    return 0;
}

#undef EVAL_POINTS

#define XMUL_BENCH_BITS POWER_OF_2

typedef struct {
    ec_curve_t curve;
    ec_point_t A24, scalar_in[8];
    ec_point_51t vec_in[8];
    fp2_vec_t curve_A[8], A24plus[8], C24[8];
    digit_t scalar[8][NWORDS_ORDER];
} xmul_input_t;

typedef struct xmul_case_t
{
    const char *name;
    unsigned lanes;
    void (*run)(const xmul_input_t *in, ec_point_51t out[8]);
} xmul_case_t;

static void
xmul_scalar_bits(digit_t *scalar, unsigned bits, uint64_t seed)
{
    uint64_t state = seed;

    memset(scalar, 0, NWORDS_ORDER * sizeof(digit_t));
    for (unsigned i = 0; i < (bits >> 6); i++) {
        scalar[i] = (digit_t)rng_next(&state);
    }
    if (bits & 63u) {
        const unsigned rem = bits & 63u;
        scalar[bits >> 6] = (digit_t)rng_next(&state);
        scalar[bits >> 6] &= (((digit_t)1u << rem) - 1u);
    }
}

static uint64_t
xmul_hash(const ec_point_51t *points, unsigned count)
{
    uint64_t hash = 0;
    for (unsigned i = 0; i < count; i++) {
        hash = hash_word(hash, fp2_hashv(&points[i].X));
        hash = hash_word(hash, fp2_hashv(&points[i].Z));
    }
    return hash;
}

static void
xmul_bench_prepare_input(xmul_input_t *in)
{
    static const uint64_t seeds[4] = {
        UINT64_C(0x77e9e1be2f7b4a63),
        UINT64_C(0x33cb95d42da0ef89),
        UINT64_C(0xcac7f4d3055c96a5),
        UINT64_C(0x62df76d83c498b13),
    };

    memset(in, 0, sizeof(*in));
    ec_basis_t basis[3];
    curve_fixture(&in->curve, basis);
    AC_to_A24(&in->A24, &in->curve);

    in->scalar_in[0] = basis[0].P;
    in->scalar_in[1] = basis[0].Q;
    in->scalar_in[2] = basis[0].PmQ;
    in->scalar_in[3] = basis[1].P;
    in->scalar_in[4] = basis[1].Q;
    in->scalar_in[5] = basis[1].PmQ;
    in->scalar_in[6] = basis[0].P;
    in->scalar_in[7] = basis[1].Q;

    xmul_scalar_bits(in->scalar[0], XMUL_BENCH_BITS, seeds[0]);
    xmul_scalar_bits(in->scalar[1], XMUL_BENCH_BITS, seeds[1]);
    memcpy(in->scalar[2], in->scalar[0], sizeof(in->scalar[2]));
    memcpy(in->scalar[3], in->scalar[1], sizeof(in->scalar[3]));
    xmul_scalar_bits(in->scalar[4], XMUL_BENCH_BITS, seeds[2]);
    xmul_scalar_bits(in->scalar[5], XMUL_BENCH_BITS, seeds[3]);
    memcpy(in->scalar[6], in->scalar[4], sizeof(in->scalar[6]));
    memcpy(in->scalar[7], in->scalar[5], sizeof(in->scalar[7]));

    for (int i = 0; i < 8; i++) {
        ec64to51(&in->vec_in[i], &in->scalar_in[i]);
        fp2_from64(&in->curve_A[i], &in->curve.A);
        fp2_from64(&in->A24plus[i], &in->A24.x);
        fp2_from64(&in->C24[i], &in->A24.z);
    }
}

static void
xmul_run_scalar_1x(const xmul_input_t *in, ec_point_51t out[8])
{
    ec_point_t scalar_out;

    xMULv2(&scalar_out, &in->scalar_in[0], in->scalar[0], XMUL_BENCH_BITS, &in->A24);
    ec64to51(&out[0], &scalar_out);
}

static void
xmul_run_xmul_2x(const xmul_input_t *in, ec_point_51t out[8])
{
    xMUL_2x4x1x1w(&out[0], &out[1],
                  &in->vec_in[0], &in->vec_in[1],
                  in->scalar[0], in->scalar[1],
                  XMUL_BENCH_BITS,
                  &in->curve_A[0], &in->curve_A[1]);
}

static void
xmul_run_xmul_4x1x2x1(const xmul_input_t *in, ec_point_51t out[8])
{
    ec_point_51t tmp[4];

    memcpy(tmp, in->vec_in, sizeof(tmp));
    xMUL_4x1x2x1w(&tmp[0], &tmp[1], &tmp[2], &tmp[3],
        (const digit_t *const[]){in->scalar[0], in->scalar[1], in->scalar[0], in->scalar[1]}, XMUL_BENCH_BITS,
        (const fp2_vec_t *const[]){&in->A24plus[0], &in->A24plus[0], &in->A24plus[2], &in->A24plus[2]},
        (const fp2_vec_t *const[]){&in->C24[0], &in->C24[0], &in->C24[2], &in->C24[2]});
    memcpy(out, tmp, sizeof(tmp));
}

#ifndef POKE_TEST_RADIX52
static void
run_xmul_4x2x1x1(const xmul_input_t *in, ec_point_51t out[8])
{
    ec_point_51t tmp[4];

    memcpy(tmp, in->vec_in, sizeof(tmp));
    xMUL_4x2x1x1w(&tmp[0], &tmp[1], &tmp[2], &tmp[3],
        (const digit_t *const[]){in->scalar[0], in->scalar[1], in->scalar[0], in->scalar[1]}, XMUL_BENCH_BITS,
        (const fp2_vec_t *const[]){&in->A24plus[0], &in->A24plus[0], &in->A24plus[2], &in->A24plus[2]},
        (const fp2_vec_t *const[]){&in->C24[0], &in->C24[0], &in->C24[2], &in->C24[2]});
    memcpy(out, tmp, sizeof(tmp));
}

static void
run_xmul_2x_twice(const xmul_input_t *in, ec_point_51t out[8])
{
    for (int lane = 0; lane < 4; lane += 2)
        xMUL_2x4x1x1w(&out[lane], &out[lane+1],
                       &in->vec_in[lane], &in->vec_in[lane+1],
                       in->scalar[lane], in->scalar[lane+1], XMUL_BENCH_BITS,
                       &in->curve_A[lane], &in->curve_A[lane+1]);
}

#endif
static void
xmul_run_xmul_8x(const xmul_input_t *in, ec_point_51t out[8])
{
    xMUL_8x1x1x1w(out, in->vec_in, in->scalar, XMUL_BENCH_BITS, in->A24plus, in->C24);
}

static void
xmul_run_xmulv3_4x1x2x1(const xmul_input_t *in, ec_point_51t out[8])
{
    xMULv3_4x1x2x1w(&out[0], &out[1], &out[2], &out[3],
                    &out[4], &out[5], &out[6], &out[7],
                    &in->vec_in[0], &in->vec_in[1], &in->vec_in[2], &in->vec_in[3],
                    in->scalar[0], in->scalar[1],
                    XMUL_BENCH_BITS,
                    &in->A24plus[0], &in->A24plus[2],
                    &in->C24[0], &in->C24[2]);
}

static void
xmul_scalar_v3(const xmul_input_t *in, ec_point_51t out[8])
{
    ec_point_t point, next;
    for (int lane = 0; lane < 4; lane++) {
        xMULv3(&point, &next, &in->scalar_in[lane], in->scalar[lane],
                (XMUL_BENCH_BITS + 63) / 64, &in->curve);
        ec64to51(&out[lane], &point); ec64to51(&out[lane + 4], &next);
    }
}

static int
xmul_check(const xmul_input_t *in, const xmul_case_t *job)
{
    ec_point_51t output[8] = {{0}};
    job->run(in, output);
    const int paired = job->run == xmul_scalar_v3 || job->run == xmul_run_xmulv3_4x1x2x1;
    for (unsigned lane = 0; lane < job->lanes; lane++) {
        ec_point_t expected, next, actual;
        xMULv2(&expected, &in->scalar_in[lane], in->scalar[lane], XMUL_BENCH_BITS, &in->A24);
        ec51to64(&actual, &output[lane]);
        if (!point_equal(&expected, &actual)) {
            printf("xmul case=%s lane=%u primary: FAIL\n", job->name, lane);
            return 0;
        }
        if (paired) {
            xMULv3(&expected, &next, &in->scalar_in[lane], in->scalar[lane],
                    (XMUL_BENCH_BITS + 63) / 64, &in->curve);
            ec51to64(&actual, &output[lane + 4]);
            if (!point_equal(&next, &actual)) {
                printf("xmul case=%s lane=%u successor: FAIL\n", job->name, lane);
                return 0;
            }
        }
    }
    return 1;
}

static uint64_t
xmul_time(const xmul_input_t *in, const xmul_case_t *job,
          int outer_loops, int inner_loops, uint64_t *runs)
{
    uint64_t checksum = 0;
    const int scalar = job->run == xmul_run_scalar_1x || job->run == xmul_scalar_v3;
    const int paired = job->run == xmul_scalar_v3 || job->run == xmul_run_xmulv3_4x1x2x1;
    const unsigned outputs = paired ? 8 : job->lanes;

    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        ec_point_51t output[8] = {{0}};
        ec_point_t native[8];
        uint64_t elapsed;
        if (scalar) {
            const uint64_t start = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                if (paired) {
                    for (int lane = 0; lane < 4; lane++)
                        xMULv3(&native[lane], &native[lane + 4], &in->scalar_in[lane],
                                in->scalar[lane], (XMUL_BENCH_BITS + 63) / 64, &in->curve);
                } else {
                    xMULv2(&native[0], &in->scalar_in[0], in->scalar[0], XMUL_BENCH_BITS, &in->A24);
                }
            }
            __asm__ volatile("" : : "m"(native) : "memory");
            elapsed = (uint64_t)cpucycles() - start;
            if (i < 0) continue;
            for (unsigned lane = 0; lane < outputs; lane++) ec64to51(&output[lane], &native[lane]);
        } else {
            const uint64_t start = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) job->run(in, output);
            __asm__ volatile("" : : "m"(output) : "memory");
            elapsed = (uint64_t)cpucycles() - start;
            if (i < 0) continue;
        }
        runs[i] = elapsed;
        checksum = hash_word(checksum, xmul_hash(output, outputs));
    }
    return checksum;
}

static int
xmul_bench(int outer_loops, int inner_loops)
{
    static const xmul_case_t bench_cases[] = {
        { "scalar_xMULv2_1x", 1, xmul_run_scalar_1x },
        { "scalar_xMULv3_4x+succ", 4, xmul_scalar_v3 },
        { "xMUL_2x4x1x1w", 2, xmul_run_xmul_2x },
        { "xMUL_4x1x2x1w", 4, xmul_run_xmul_4x1x2x1 },
#ifndef POKE_TEST_RADIX52
        { "xMUL_4x2x1x1w", 4, run_xmul_4x2x1x1 },
        { "2*xMUL_2x4x1x1w", 4, run_xmul_2x_twice },
#endif
        { "xMUL_8x1x1x1w", 8, xmul_run_xmul_8x },
        { "xMULv3_4x1x2x1w+succ", 4, xmul_run_xmulv3_4x1x2x1 },
    };
    enum { NUM_CASES = sizeof(bench_cases) / sizeof(bench_cases[0]) };

    xmul_input_t input;
    uint64_t runs[MAX_OUTER_LOOPS];

    xmul_bench_prepare_input(&input);

    for (unsigned i = 0; i < NUM_CASES; i++) {
        if (!xmul_check(&input, &bench_cases[i])) {
            return 1;
        }
    }

    printf("xMUL vector bench: fixture=general-A-nonzero, bits=%d\n", XMUL_BENCH_BITS);
    printf("timing: native outputs; conversions and hashes excluded; v3 includes both outputs\n");
    printf("outer=%d inner=%d units=%s\n", outer_loops, inner_loops, BENCH_UNITS);
    printf("  %-22s %5s %14s %14s %14s %14s %18s\n",
           "case", "lanes", "median_total", "avg_total", "median/pt", "avg/pt", "checksum");

    for (unsigned i = 0; i < NUM_CASES; i++) {
        const uint64_t checksum = xmul_time(&input, &bench_cases[i],
                                             outer_loops, inner_loops, runs);
        bench_samples_ex(bench_cases[i].name, runs, outer_loops, inner_loops, BENCH_WARMUP);
        const double median = (bench_median(runs, outer_loops) / (double)inner_loops);
        const double average = (bench_mean(runs, outer_loops) / (double)inner_loops);

        printf("  %-22s %5u %14.2f %14.2f %14.2f %14.2f   %016llx\n",
               bench_cases[i].name,
               bench_cases[i].lanes,
               median,
               average,
               median / (double)bench_cases[i].lanes,
               average / (double)bench_cases[i].lanes,
               (unsigned long long)checksum);
    }

    return 0;
}

#undef XMUL_BENCH_BITS

#ifndef POKE_TEST_RADIX52
#include <assert.h>

static void
xdbmul_cswap(ec_point_t *P, ec_point_t *Q, const digit_t option)
{ // Swap points in constant time
  // If option = 0 then P <- P and Q <- Q, else if option = 0xFF...FF then P <- Q and Q <- P
    digit_t temp;

    for (int i = 0; i < NWORDS_FIELD; i++) {
        temp = option & (P->x.re[i] ^ Q->x.re[i]);
        P->x.re[i] = temp ^ P->x.re[i];
        Q->x.re[i] = temp ^ Q->x.re[i];
        temp = option & (P->x.im[i] ^ Q->x.im[i]);
        P->x.im[i] = temp ^ P->x.im[i];
        Q->x.im[i] = temp ^ Q->x.im[i];
        temp = option & (P->z.re[i] ^ Q->z.re[i]);
        P->z.re[i] = temp ^ P->z.re[i];
        Q->z.re[i] = temp ^ Q->z.re[i];
        temp = option & (P->z.im[i] ^ Q->z.im[i]);
        P->z.im[i] = temp ^ P->z.im[i];
        Q->z.im[i] = temp ^ Q->z.im[i];
    }
}

/* Benchmark-only copy of xDBLMUL_bounded: replace the initial xADD by the
 * supplied P+Q. Keep recoding, initialization, the bit loop and output intact.
 * Point select/copy/init/zero checks and xDBL_E0 are expanded as the compiler
 * does in the reference translation unit.
 * Update this copy when the reference biladder changes. */
static int
xdbmul_precomputed(ec_point_t *S,
        const ec_point_t *P,
        const digit_t *k,
        const ec_point_t *Q,
        const digit_t *l,
        const ec_point_t *PQ,
        const ec_point_t *PpQ,
        const ec_curve_t *curve,
        const int kbits)
{ // The Montgomery biladder
  // Input:  projective Montgomery points P=(XP:ZP) and Q=(XQ:ZQ) such that xP=XP/ZP and xQ=XQ/ZQ, scalars k and l of
  //         bitlength kbits, the difference PQ=P-Q=(XPQ:ZPQ), and the Montgomery curve constants (A:C).
  // Output: projective Montgomery point S <- k*P + l*Q = (XS:ZS) such that x(k*P + l*Q)=XS/ZS.

    int i, A_is_zero;
    digit_t evens, mevens, bitk0, bitl0, maskk, maskl, temp, bs1_ip1, bs2_ip1, bs1_i, bs2_i, h;
    digit_t sigma[2] = { 0 }, pre_sigma = 0;
    digit_t k_t[NWORDS_ORDER], l_t[NWORDS_ORDER], one[NWORDS_ORDER] = { 0 }, r[2 * BITS] = { 0 };
    ec_point_t DIFF1a, DIFF1b, DIFF2a, DIFF2b, R[3] = { 0 }, T[3];

    // differential additions formulas are invalid in this case
    if ((fp2_is_zero(&P->x) | fp2_is_zero(&P->z)) | (fp2_is_zero(&Q->x) | fp2_is_zero(&Q->z)) | (fp2_is_zero(&PQ->x) | fp2_is_zero(&PQ->z)))
        return 0;

    // Derive sigma according to parity
    bitk0 = (k[0] & 1);
    bitl0 = (l[0] & 1);
    maskk = 0 - bitk0; // Parity masks: 0 if even, otherwise 1...1
    maskl = 0 - bitl0;
    sigma[0] = (bitk0 ^ 1);
    sigma[1] = (bitl0 ^ 1);
    evens = sigma[0] + sigma[1]; // Count number of even scalars
    mevens = 0 - (evens & 1);    // Mask mevens <- 0 if # even of scalars = 0 or 2, otherwise mevens = 1...1

    // If k and l are both even or both odd, pick sigma = (0,1)
    sigma[0] = (sigma[0] & mevens);
    sigma[1] = (sigma[1] & mevens) | (1 & ~mevens);

    // Convert even scalars to odd
    one[0] = 1;
    mp_sub(k_t, k, one, NWORDS_ORDER);
    mp_sub(l_t, l, one, NWORDS_ORDER);
    select_ct(k_t, k_t, k, maskk, NWORDS_ORDER);
    select_ct(l_t, l_t, l, maskl, NWORDS_ORDER);

    // Scalar recoding
    for (i = 0; i < kbits; i++) {
        // If sigma[0] = 1 swap k_t and l_t
        maskk = 0 - (sigma[0] ^ pre_sigma);
        swap_ct(k_t, l_t, maskk, NWORDS_ORDER);

        if (i == kbits - 1) {
            bs1_ip1 = 0;
            bs2_ip1 = 0;
        } else {
            bs1_ip1 = mp_shiftr(k_t, 1, NWORDS_ORDER);
            bs2_ip1 = mp_shiftr(l_t, 1, NWORDS_ORDER);
        }
        bs1_i = k_t[0] & 1;
        bs2_i = l_t[0] & 1;

        r[2 * i] = bs1_i ^ bs1_ip1;
        r[2 * i + 1] = bs2_i ^ bs2_ip1;

        // Revert sigma if second bit, r_(2i+1), is 1
        pre_sigma = sigma[0];
        maskk = 0 - r[2 * i + 1];
        select_ct(&temp, &sigma[0], &sigma[1], maskk, 1);
        select_ct(&sigma[1], &sigma[1], &sigma[0], maskk, 1);
        sigma[0] = temp;
    }

    // Point initialization
    fp2_set_one(&R[0].x);
    fp2_set_zero(&R[0].z);
    maskk = 0 - sigma[0];
    fp2_select(&R[1].x, &P->x, &Q->x, maskk);
    fp2_select(&R[1].z, &P->z, &Q->z, maskk);
    fp2_select(&R[2].x, &Q->x, &P->x, maskk);
    fp2_select(&R[2].z, &Q->z, &P->z, maskk);
    fp2_copy(&DIFF1a.x, &R[1].x);
    fp2_copy(&DIFF1a.z, &R[1].z);
    fp2_copy(&DIFF1b.x, &R[2].x);
    fp2_copy(&DIFF1b.z, &R[2].z);

    // Initialize DIFF2a <- P+Q, DIFF2b <- P-Q
    fp2_copy(&R[2].x, &PpQ->x);
    fp2_copy(&R[2].z, &PpQ->z);
    if ((fp2_is_zero(&R[2].x) | fp2_is_zero(&R[2].z)))
        return 0; // non valid formulas
    fp2_copy(&DIFF2a.x, &R[2].x);
    fp2_copy(&DIFF2a.z, &R[2].z);
    fp2_copy(&DIFF2b.x, &PQ->x);
    fp2_copy(&DIFF2b.z, &PQ->z);

    A_is_zero = fp2_is_zero(&curve->A);

    // Main loop
    for (i = kbits - 1; i >= 0; i--) {
        h = r[2 * i] + r[2 * i + 1]; // in {0, 1, 2}
        maskk = 0 - (h & 1);
        fp2_select(&T[0].x, &R[0].x, &R[1].x, maskk);
        fp2_select(&T[0].z, &R[0].z, &R[1].z, maskk);
        maskk = 0 - (h >> 1);
        fp2_select(&T[0].x, &T[0].x, &R[2].x, maskk);
        fp2_select(&T[0].z, &T[0].z, &R[2].z, maskk);
        if (A_is_zero) {
            fp2_t t0, t1, t2;

            fp2_add(&t0, &T[0].x, &T[0].z);
            fp2_sqr(&t0, &t0);
            fp2_sub(&t1, &T[0].x, &T[0].z);
            fp2_sqr(&t1, &t1);
            fp2_sub(&t2, &t0, &t1);
            fp2_add(&t1, &t1, &t1);
            fp2_mul(&T[0].x, &t0, &t1);
            fp2_add(&T[0].z, &t1, &t2);
            fp2_mul(&T[0].z, &T[0].z, &t2);
        } else {
            assert(fp2_is_one(&curve->A24.z));
            xDBL_A24(&T[0], &T[0], &curve->A24);
        }

        maskk = 0 - r[2 * i + 1]; // in {0, 1}
        fp2_select(&T[1].x, &R[0].x, &R[1].x, maskk);
        fp2_select(&T[1].z, &R[0].z, &R[1].z, maskk);
        fp2_select(&T[2].x, &R[1].x, &R[2].x, maskk);
        fp2_select(&T[2].z, &R[1].z, &R[2].z, maskk);

        xdbmul_cswap(&DIFF1a, &DIFF1b, maskk);
        xADD(&T[1], &T[1], &T[2], &DIFF1a);
        xADD(&T[2], &R[0], &R[2], &DIFF2a);

        // If hw (mod 2) = 1 then swap DIFF2a and DIFF2b
        maskk = 0 - (h & 1);
        xdbmul_cswap(&DIFF2a, &DIFF2b, maskk);

        // R <- T
        fp2_copy(&R[0].x, &T[0].x);
        fp2_copy(&R[0].z, &T[0].z);
        fp2_copy(&R[1].x, &T[1].x);
        fp2_copy(&R[1].z, &T[1].z);
        fp2_copy(&R[2].x, &T[2].x);
        fp2_copy(&R[2].z, &T[2].z);
    }

    // Output R[evens]
    fp2_select(&S->x, &R[0].x, &R[1].x, mevens);
    fp2_select(&S->z, &R[0].z, &R[1].z, mevens);

    maskk = 0 - (bitk0 & bitl0);
    fp2_select(&S->x, &S->x, &R[2].x, maskk);
    fp2_select(&S->z, &S->z, &R[2].z, maskk);
    return 1;
}

#endif

#define XDBLMUL_BENCH_BITS POWER_OF_2

#ifndef POKE_TEST_RADIX52
typedef struct xdbmul_input_t
{
    ec_curve_t curve;
    ec_point_t A24, P[8], Q[8];
    ec_point_t PmQ[8], PpQ[8];
    ec_point_51t PpQ51[8], P51[8], Q51[8];
    ec_point_51t PmQ51[8];
    fp2_vec_t A24plus[8], C24[8];
    ec_point_51t P_norm[8], Q_norm[8], PpQ_norm[8];
    ec_point_51t PmQ_norm[8];
    fp2_vec_t A_affine[8];
    vfp2_t P4, Q4, PmQ4;
    vfp2_t A24plus_C24_4;
#if POKE_TEST_LEVEL == 1
    digit_t k[8][7], l[8][7];
#else
    digit_t k[8][NWORDS_ORDER], l[8][NWORDS_ORDER];
#endif
} xdbmul_input_t;
#else
typedef struct xdbmul_input_t
{
    ec_curve_t curve;
    ec_point_t A24, P[8], Q[8];
    ec_point_t PmQ[8];
    ec_point_51t P51[8], Q51[8], PmQ51[8];
    fp2_vec_t A24plus[8], C24[8];
    ec_point_51t P_norm2[2], Q_norm2[2], PpQ_norm2[2];
    ec_point_51t PmQ_norm2[2];
    fp2_vec_t A_affine2[2];
    xdbmul_1x4x2x1w_package_t pack1x4;
    digit_t k[8][7], l[8][7];
} xdbmul_input_t;
#endif

typedef struct xdbmul_case_t
{
    const char *name;
    unsigned lanes;
    void (*run)(const xdbmul_input_t *in, ec_point_51t out[8]);
} xdbmul_case_t;

static void
xdbmul_scalar_bits(digit_t *scalar, unsigned bits, uint64_t seed)
{
    uint64_t state = seed;

    memset(scalar, 0, 7 * sizeof(digit_t));
    for (unsigned i = 0; i < (bits >> 6); i++) {
        scalar[i] = (digit_t)rng_next(&state);
    }
    if (bits & 63u) {
        const unsigned rem = bits & 63u;

        scalar[bits >> 6] = (digit_t)rng_next(&state);
        scalar[bits >> 6] &= (((digit_t)1u << rem) - 1u);
    }
    scalar[0] |= 2u;
}

static uint64_t
xdbmul_fp2_hash51(const fp2_vec_t *a)
{
    return hash_word(fp_hashv(a->re), fp_hashv(a->im));
}

static uint64_t
xdbmul_points_hash51(const ec_point_51t *P, unsigned len)
{
    uint64_t acc = 0;

    for (unsigned i = 0; i < len; i++) {
        acc = hash_word(acc, xdbmul_fp2_hash51(&P[i].X));
        acc = hash_word(acc, xdbmul_fp2_hash51(&P[i].Z));
    }

    return acc;
}

#ifndef POKE_TEST_RADIX52

#else
static void
xdbmul_bench_prepare_input(xdbmul_input_t *in)
{
    static const uint64_t seeds[16] = {
        UINT64_C(0x77e9e1be2f7b4a63),
        UINT64_C(0x33cb95d42da0ef89),
        UINT64_C(0xcac7f4d3055c96a5),
        UINT64_C(0x62df76d83c498b13),
        UINT64_C(0x34f6d8e526a1f13d),
        UINT64_C(0xb78d83ef17c8279b),
        UINT64_C(0x047c70ce9aa64b69),
        UINT64_C(0xd1b54a32d192ed03),
        UINT64_C(0x9c2e5c01ef16b19d),
        UINT64_C(0x6a09e667f3bcc909),
        UINT64_C(0xbb67ae8584caa73b),
        UINT64_C(0x3c6ef372fe94f82b),
        UINT64_C(0xa54ff53a5f1d36f1),
        UINT64_C(0x510e527fade682d1),
        UINT64_C(0x9b05688c2b3e6c1f),
        UINT64_C(0x1f83d9abfb41bd6b),
    };

    memset(in, 0, sizeof(*in));
    ec_basis_t basis[3];
    curve_fixture(&in->curve, basis);
    AC_to_A24(&in->A24, &in->curve);

    in->P[0] = basis[0].P;
    in->Q[0] = basis[0].Q;
    in->PmQ[0] = basis[0].PmQ;
    in->P[1] = basis[0].Q;
    in->Q[1] = basis[0].P;
    in->PmQ[1] = basis[0].PmQ;
    in->P[2] = basis[1].P;
    in->Q[2] = basis[1].Q;
    in->PmQ[2] = basis[1].PmQ;
    in->P[3] = basis[1].Q;
    in->Q[3] = basis[1].P;
    in->PmQ[3] = basis[1].PmQ;

    in->P[4] = basis[0].P;
    in->Q[4] = basis[0].Q;
    in->PmQ[4] = basis[0].PmQ;
    in->P[5] = basis[0].Q;
    in->Q[5] = basis[0].P;
    in->PmQ[5] = basis[0].PmQ;
    in->P[6] = basis[0].Q;
    in->Q[6] = basis[0].P;
    in->PmQ[6] = basis[0].PmQ;
    in->P[7] = basis[1].Q;
    in->Q[7] = basis[1].P;
    in->PmQ[7] = basis[1].PmQ;

    for (int lane = 0; lane < 8; lane++) {
        ec64to51(&in->P51[lane], &in->P[lane]);
        ec64to51(&in->Q51[lane], &in->Q[lane]);
        ec64to51(&in->PmQ51[lane], &in->PmQ[lane]);
        fp2_from64(&in->A24plus[lane], &in->A24.x);
        fp2_from64(&in->C24[lane], &in->A24.z);
        xdbmul_scalar_bits(in->k[lane], XDBLMUL_BENCH_BITS, seeds[lane]);
        xdbmul_scalar_bits(in->l[lane], XDBLMUL_BENCH_BITS, seeds[lane + 8]);
    }

    if (!xDBLMUL_2x4x1x1w_prepare(in->P_norm2, in->Q_norm2, in->PpQ_norm2,
                                  in->PmQ_norm2, in->A_affine2, in->P51,
                                  in->Q51, in->PmQ51, in->A24plus, in->C24)) {
        fprintf(stderr, "xDBLMUL_2x4x1x1w_prepare rejected benchmark input\n");
        abort();
    }
    if (!xDBLMUL_1x4x2x1w_prepare(&in->pack1x4, &in->P51[0], in->k[0],
                                  &in->Q51[0], in->l[0], &in->PmQ51[0],
                                  XDBLMUL_BENCH_BITS, &in->A24plus[0],
                                  &in->C24[0])) {
        fprintf(stderr, "xDBLMUL_1x4x2x1w_prepare rejected benchmark input\n");
        abort();
    }
}
#endif

#ifndef POKE_TEST_RADIX52

#else
static void
xdbmul_run_scalar_1x(const xdbmul_input_t *in, ec_point_51t out[8])
{
    ec_point_t scalar_out;

    xDBLMUL_bounded(&scalar_out, &in->P[0], in->k[0], &in->Q[0], in->l[0],
                    &in->PmQ[0], &in->curve, XDBLMUL_BENCH_BITS);
    ec64to51(&out[0], &scalar_out);
}
#endif

#ifndef POKE_TEST_RADIX52
static void
xdbmul_bench_prepare_input(xdbmul_input_t *in)
{
    static const uint64_t seeds[16] = {
        UINT64_C(0x77e9e1be2f7b4a63),
        UINT64_C(0x33cb95d42da0ef89),
        UINT64_C(0xcac7f4d3055c96a5),
        UINT64_C(0x62df76d83c498b13),
        UINT64_C(0x34f6d8e526a1f13d),
        UINT64_C(0xb78d83ef17c8279b),
        UINT64_C(0x047c70ce9aa64b69),
        UINT64_C(0xd1b54a32d192ed03),
        UINT64_C(0x9c2e5c01ef16b19d),
        UINT64_C(0x6a09e667f3bcc909),
        UINT64_C(0xbb67ae8584caa73b),
        UINT64_C(0x3c6ef372fe94f82b),
        UINT64_C(0xa54ff53a5f1d36f1),
        UINT64_C(0x510e527fade682d1),
        UINT64_C(0x9b05688c2b3e6c1f),
        UINT64_C(0x1f83d9abfb41bd6b),
    };

    memset(in, 0, sizeof(*in));
    ec_basis_t basis[3];
    curve_fixture(&in->curve, basis);
    AC_to_A24(&in->A24, &in->curve);

    in->P[0] = basis[0].P;
    in->Q[0] = basis[0].Q;
    in->PmQ[0] = basis[0].PmQ;
    in->P[1] = basis[0].Q;
    in->Q[1] = basis[0].P;
    in->PmQ[1] = basis[0].PmQ;
    in->P[2] = basis[1].P;
    in->Q[2] = basis[1].Q;
    in->PmQ[2] = basis[1].PmQ;
    in->P[3] = basis[1].Q;
    in->Q[3] = basis[1].P;
    in->PmQ[3] = basis[1].PmQ;

    in->P[4] = basis[0].P;
    in->Q[4] = basis[0].Q;
    in->PmQ[4] = basis[0].PmQ;
    in->P[5] = basis[0].Q;
    in->Q[5] = basis[0].P;
    in->PmQ[5] = basis[0].PmQ;
    in->P[6] = basis[0].Q;
    in->Q[6] = basis[0].P;
    in->PmQ[6] = basis[0].PmQ;
    in->P[7] = basis[1].Q;
    in->Q[7] = basis[1].P;
    in->PmQ[7] = basis[1].PmQ;

    /* The scalar and vector timed paths both receive P+Q precomputed. */
    for (int lane = 0; lane < 8; lane++) {
        xADD(&in->PpQ[lane], &in->P[lane], &in->Q[lane], &in->PmQ[lane]);
    }

    for (int lane = 0; lane < 8; lane++) {
        ec64to51(&in->P51[lane], &in->P[lane]);
        ec64to51(&in->Q51[lane], &in->Q[lane]);
        ec64to51(&in->PmQ51[lane], &in->PmQ[lane]);
        ec64to51(&in->PpQ51[lane], &in->PpQ[lane]);
        fp2_from64(&in->A24plus[lane], &in->A24.x);
        fp2_from64(&in->C24[lane], &in->A24.z);
        xdbmul_scalar_bits(in->k[lane], XDBLMUL_BENCH_BITS, seeds[lane]);
        xdbmul_scalar_bits(in->l[lane], XDBLMUL_BENCH_BITS, seeds[lane + 8]);
    }

    {
        ec_point_51t A24plus_C24[4];

        for (int lane = 0; lane < 4; lane++) {
            A24plus_C24[lane].X = in->A24plus[lane];
            A24plus_C24[lane].Z = in->C24[lane];
        }
        point_pack4(&in->P4, in->P51);
        point_pack4(&in->Q4, in->Q51);
        point_pack4(&in->PmQ4, in->PmQ51);
        point_pack4(&in->A24plus_C24_4, A24plus_C24);
    }

    for (int lane = 0; lane < 8; lane += 2) {
        if (!xDBLMUL_2x4x1x1w_prepare(&in->P_norm[lane], &in->Q_norm[lane],
                                      &in->PpQ_norm[lane], &in->PmQ_norm[lane],
                                      &in->A_affine[lane], &in->P51[lane],
                                      &in->Q51[lane], &in->PmQ51[lane],
                                      &in->A24plus[lane], &in->C24[lane])) {
            fprintf(stderr, "xDBLMUL_2x4x1x1w_prepare rejected benchmark pair %d\n",
                    lane / 2);
            abort();
        }
    }

}

static void
xdbmul_run_scalar_1x(const xdbmul_input_t *in, ec_point_51t out[8])
{
    ec_point_t scalar_out;

    xdbmul_precomputed(&scalar_out, &in->P[0], in->k[0], &in->Q[0], in->l[0],
                    &in->PmQ[0], &in->PpQ[0], &in->curve, XDBLMUL_BENCH_BITS);
    ec64to51(&out[0], &scalar_out);
}

static void
xdbmul_run_scalar_2x(const xdbmul_input_t *in, ec_point_51t out[8])
{
    for (int lane = 0; lane < 2; lane++) {
        ec_point_t scalar_out;

        xdbmul_precomputed(&scalar_out, &in->P[lane], in->k[lane], &in->Q[lane], in->l[lane],
                        &in->PmQ[lane], &in->PpQ[lane], &in->curve, XDBLMUL_BENCH_BITS);
        ec64to51(&out[lane], &scalar_out);
    }
}
#else
static void
xdbmul_run_scalar_2x(const xdbmul_input_t *in, ec_point_51t out[8])
{
    for (int lane = 0; lane < 2; lane++) {
        ec_point_t scalar_out;

        xDBLMUL_bounded(&scalar_out, &in->P[lane], in->k[lane], &in->Q[lane], in->l[lane],
                        &in->PmQ[lane], &in->curve, XDBLMUL_BENCH_BITS);
        ec64to51(&out[lane], &scalar_out);
    }
}
#endif

#ifndef POKE_TEST_RADIX52
static void
xdbmul_run_xdbmul1_1x4(const xdbmul_input_t *in, ec_point_51t out[8])
{
    xdbmul_1x4x2x1w_package_t pack;

    /* Normalization is precomputed; scalar recoding and initial packing are timed. */
    if (!xDBLMUL_1x4x2x1w_package(&pack, &in->P_norm[0], in->k[0],
                                  &in->Q_norm[0], in->l[0], &in->PpQ_norm[0],
                                  &in->PmQ_norm[0], XDBLMUL_BENCH_BITS,
                                  &in->A_affine[0]) ||
        !xDBLMUL_1x4x2x1w(&out[0], &pack)) {
        abort();
    }
}
#else
static void
xdbmul_run_xdbmul1_1x4(const xdbmul_input_t *in, ec_point_51t out[8])
{
    xDBLMUL_1x4x2x1w(&out[0], &in->pack1x4);
}
#endif

#ifndef POKE_TEST_RADIX52
static void
xdbmul_run_xdbmul2_2x4(const xdbmul_input_t *in, ec_point_51t out[8])
{
    const unsigned kbits[2] = { XDBLMUL_BENCH_BITS, XDBLMUL_BENCH_BITS };

    xDBLMUL_2x4x1x1w(out, in->P_norm, in->k, in->Q_norm, in->l,
                     in->PpQ_norm, in->PmQ_norm, kbits, in->A_affine);
}
#else
static void
xdbmul_run_xdbmul2_2x4(const xdbmul_input_t *in, ec_point_51t out[8])
{
    const unsigned kbits[2] = { XDBLMUL_BENCH_BITS, XDBLMUL_BENCH_BITS };

    xDBLMUL_2x4x1x1w(out, in->P_norm2, in->k, in->Q_norm2, in->l,
                     in->PpQ_norm2, in->PmQ_norm2, kbits, in->A_affine2);
}
#endif

static void
xdbmul_bench_run_xdbmul4(const xdbmul_input_t *in, ec_point_51t out[8])
{
    xDBLMUL_4x1x2x1w(out, in->P51, in->k, in->Q51, in->l, in->PmQ51,
                      XDBLMUL_BENCH_BITS, in->A24plus, in->C24);
}

#ifndef POKE_TEST_RADIX52
static void
xdbmul_run_xdbmul4_4x2(const xdbmul_input_t *in, ec_point_51t out[8])
{
    vfp2_t packed_out;

    xDBLMUL_4x2x1x1w(&packed_out, &in->P4, in->k, &in->Q4, in->l,
                      &in->PmQ4, XDBLMUL_BENCH_BITS, &in->A24plus_C24_4);
    {
        /* Preserve the kernel lane order at this boundary. */
        for (int i = 0; i < 4; i++) {
            const int x_lane = 7 - 2 * i, z_lane = x_lane - 1;

            get_channel_8x1w(out[i].X.re, &packed_out.re, x_lane);
            get_channel_8x1w(out[i].X.im, &packed_out.im, x_lane);
            get_channel_8x1w(out[i].Z.re, &packed_out.re, z_lane);
            get_channel_8x1w(out[i].Z.im, &packed_out.im, z_lane);
        }
    }
}
#else
static void
xdbmul_biscalar(const xdbmul_input_t *in, ec_point_51t out[8])
{
    vec_biscalar_8x1w(out, in->P51, in->Q51, in->PmQ51,
                      (const uint64_t *)in->k,
                      (const uint64_t *)in->l,
                      &in->A24plus[0], &in->C24[0],
                      XDBLMUL_BENCH_BITS,
                      &in->A24plus[4], &in->C24[4]);
}
#endif

#ifndef POKE_TEST_RADIX52
static void
xdbmul_biscalar(const xdbmul_input_t *in, ec_point_51t out[8])
{
    vec_biscalar_8x1w_precomputed(out, in->P51, in->Q51, in->PmQ51, in->PpQ51,
                      (const uint64_t *)in->k,
                      (const uint64_t *)in->l,
                      &in->A24plus[0], &in->C24[0],
                      XDBLMUL_BENCH_BITS,
                      &in->A24plus[4], &in->C24[4]);
}
#else
static int
xdbmul_bench_check_case(const xdbmul_input_t *in, const xdbmul_case_t *job)
{
    ec_point_51t vec_out[8] = { 0 };

    job->run(in, vec_out);
    for (unsigned lane = 0; lane < job->lanes; lane++) {
        ec_point_t scalar_out, vec_result;

        if (!xDBLMUL_bounded(&scalar_out, &in->P[lane], in->k[lane], &in->Q[lane], in->l[lane],
                             &in->PmQ[lane], &in->curve, XDBLMUL_BENCH_BITS)) {
            printf("correctness: scalar oracle rejected case=%s lane=%u\n", job->name, lane);
            return 0;
        }
        ec51to64(&vec_result, &vec_out[lane]);
        if (!ec_is_equal(&scalar_out, &vec_result)) {
            printf("correctness: FAIL case=%s lane=%u\n", job->name, lane);
            return 0;
        }
    }

    return 1;
}
#endif

#ifndef POKE_TEST_RADIX52
static void
xdbmul_run_init8(const xdbmul_input_t *in, ec_point_51t out[8])
{
    vec_biscalar_8x1w(out, in->P51, in->Q51, in->PmQ51,
                      (const uint64_t *)in->k, (const uint64_t *)in->l,
                      &in->A24plus[0], &in->C24[0], XDBLMUL_BENCH_BITS,
                      &in->A24plus[4], &in->C24[4]);
}
#else
static uint64_t
xdbmul_time(const xdbmul_input_t *in,
           const xdbmul_case_t *job,
           int outer_loops,
           int inner_loops,
           uint64_t *runs)
{
    uint64_t checksum = 0;

    for (int i = 0; i < outer_loops; i++) {
        ec_point_51t out[8] = { 0 };
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            job->run(in, out);
        }

        runs[i] = (uint64_t)cpucycles() - start;
        checksum = hash_word(checksum, xdbmul_points_hash51(out, job->lanes));
    }

    return checksum;
}
#endif

#ifndef POKE_TEST_RADIX52
static void
xdbmul_run_8x2222(const xdbmul_input_t *in, ec_point_51t out[8])
{
    const unsigned bits[2] = { XDBLMUL_BENCH_BITS, XDBLMUL_BENCH_BITS };
    for (int lane = 0; lane < 8; lane += 2) {
        xDBLMUL_2x4x1x1w(&out[lane], &in->P_norm[lane], &in->k[lane],
                          &in->Q_norm[lane], &in->l[lane], &in->PpQ_norm[lane],
                          &in->PmQ_norm[lane], bits, &in->A_affine[lane]);
    }
}

// Six independent instances with all input normalization/packing outside timing.
static void
xdbmul_run_xdbmul6_222(const xdbmul_input_t *in, ec_point_51t out[8])
{
    const unsigned kbits[2] = { XDBLMUL_BENCH_BITS, XDBLMUL_BENCH_BITS };

    xDBLMUL_2x4x1x1w(&out[0], &in->P_norm[0], &in->k[0],
                     &in->Q_norm[0], &in->l[0], &in->PpQ_norm[0],
                     &in->PmQ_norm[0], kbits, &in->A_affine[0]);
    xDBLMUL_2x4x1x1w(&out[2], &in->P_norm[2], &in->k[2],
                     &in->Q_norm[2], &in->l[2], &in->PpQ_norm[2],
                     &in->PmQ_norm[2], kbits, &in->A_affine[2]);
    xDBLMUL_2x4x1x1w(&out[4], &in->P_norm[4], &in->k[4],
                     &in->Q_norm[4], &in->l[4], &in->PpQ_norm[4],
                     &in->PmQ_norm[4], kbits, &in->A_affine[4]);
}

static void
xdbmul_run_xdbmul6_42(const xdbmul_input_t *in, ec_point_51t out[8])
{
    const unsigned kbits[2] = { XDBLMUL_BENCH_BITS, XDBLMUL_BENCH_BITS };
    vfp2_t packed_out;

    xDBLMUL_4x2x1x1w(&packed_out, &in->P4, in->k, &in->Q4, in->l,
                      &in->PmQ4, XDBLMUL_BENCH_BITS, &in->A24plus_C24_4);
    {
        /* Preserve the kernel lane order at this boundary. */
        for (int i = 0; i < 4; i++) {
            const int x_lane = 7 - 2 * i, z_lane = x_lane - 1;

            get_channel_8x1w(out[i].X.re, &packed_out.re, x_lane);
            get_channel_8x1w(out[i].X.im, &packed_out.im, x_lane);
            get_channel_8x1w(out[i].Z.re, &packed_out.re, z_lane);
            get_channel_8x1w(out[i].Z.im, &packed_out.im, z_lane);
        }
    }
    xDBLMUL_2x4x1x1w(&out[4], &in->P_norm[4], &in->k[4],
                     &in->Q_norm[4], &in->l[4], &in->PpQ_norm[4],
                     &in->PmQ_norm[4], kbits, &in->A_affine[4]);
}

static int
xdbmul_bench_check_case(const xdbmul_input_t *in, const xdbmul_case_t *job)
{
    ec_point_51t vec_out[8] = { 0 };

    job->run(in, vec_out);
    for (unsigned lane = 0; lane < job->lanes; lane++) {
        ec_point_t scalar_out, vec_result;

        if (!xDBLMUL_bounded(&scalar_out, &in->P[lane], in->k[lane], &in->Q[lane], in->l[lane],
                             &in->PmQ[lane], &in->curve, XDBLMUL_BENCH_BITS)) {
            printf("correctness: scalar oracle rejected case=%s lane=%u\n", job->name, lane);
            return 0;
        }
        ec51to64(&vec_result, &vec_out[lane]);
        if (!ec_is_equal(&scalar_out, &vec_result)) {
            printf("correctness: FAIL case=%s lane=%u\n", job->name, lane);
            return 0;
        }
    }

    if (job->run == xdbmul_biscalar) {
        for (int alias = 0; alias < 2; alias++) {
            xdbmul_input_t lifted = *in;
            ec_point_51t output[8];
            ec_point_51t *result = alias ? lifted.P51 : output;
            for (int lane = 0; lane < 8; lane++) {
                uint64_t *parts[] = {
                    lifted.P51[lane].X.re, lifted.P51[lane].X.im,
                    lifted.P51[lane].Z.re, lifted.P51[lane].Z.im,
                    lifted.Q51[lane].X.re, lifted.Q51[lane].X.im,
                    lifted.Q51[lane].Z.re, lifted.Q51[lane].Z.im,
                    lifted.PmQ51[lane].X.re, lifted.PmQ51[lane].X.im,
                    lifted.PmQ51[lane].Z.re, lifted.PmQ51[lane].Z.im,
                    lifted.PpQ51[lane].X.re, lifted.PpQ51[lane].X.im,
                    lifted.PpQ51[lane].Z.re, lifted.PpQ51[lane].Z.im
                };
                for (unsigned part = 0; part < sizeof(parts)/sizeof(parts[0]); part++) {
                    uint64_t carry = 0;
                    for (int limb = 0; limb < FP51_LIMBS; limb++) {
                        uint64_t sum = parts[part][limb] + P51[limb] + carry;
                        parts[part][limb] = sum & FP51_MASK;
                        carry = sum >> FP51_RADIX;
                    }
                }
            }
            job->run(&lifted, result);
            for (unsigned lane = 0; lane < 8; lane++) {
                ec_point_t got, want;
                ec51to64(&got, &result[lane]); ec51to64(&want, &vec_out[lane]);
                if (!ec_is_equal(&got, &want)) {
                    printf("correctness: prepared lifted/alias FAIL lane=%u alias=%d\n", lane, alias);
                    return 0;
                }
            }
        }
    }

    return 1;
}

static uint64_t
xdbmul_time(const xdbmul_input_t *in,
           const xdbmul_case_t *job,
           int outer_loops,
           int inner_loops,
           uint64_t *runs)
{
    uint64_t checksum = 0;

    /* Retain native scalar outputs; convert only after stopping the timer. */
    if (job->run == xdbmul_run_scalar_1x || job->run == xdbmul_run_scalar_2x) {
        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            ec_point_t out[2];
            ec_point_51t converted[2];
            const uint64_t start = (uint64_t)cpucycles();

            for (int j = 0; j < inner_loops; j++) {
                for (unsigned lane = 0; lane < job->lanes; lane++) {
                    xdbmul_precomputed(&out[lane], &in->P[lane], in->k[lane],
                                      &in->Q[lane], in->l[lane], &in->PmQ[lane],
                                      &in->PpQ[lane], &in->curve, XDBLMUL_BENCH_BITS);
                }
            }
            __asm__ volatile("" : : "m"(out) : "memory");
            const uint64_t elapsed = (uint64_t)cpucycles() - start;
            if (i < 0) {
                continue;
            }
            runs[i] = elapsed;
            for (unsigned lane = 0; lane < job->lanes; lane++) {
                ec64to51(&converted[lane], &out[lane]);
            }
            checksum = hash_word(checksum, xdbmul_points_hash51(converted, job->lanes));
        }
        return checksum;
    }

    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        ec_point_51t out[8] = { 0 };
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            job->run(in, out);
        }

        __asm__ volatile("" : : "m"(out) : "memory");
        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        checksum = hash_word(checksum, xdbmul_points_hash51(out, job->lanes));
    }

    return checksum;
}

#endif

static int
xdbmul_bench(int outer_loops, int inner_loops)
{
    static const xdbmul_case_t bench_cases[] = {
        { "scalar_xDBLMUL_1x", 1, xdbmul_run_scalar_1x },
        { "scalar_xDBLMUL_2x", 2, xdbmul_run_scalar_2x },
        { "xDBLMUL_1x4x2x1w", 1, xdbmul_run_xdbmul1_1x4 },
        { "xDBLMUL_2x4x1x1w", 2, xdbmul_run_xdbmul2_2x4 },
        { "xDBLMUL_4x_active1", 1, xdbmul_bench_run_xdbmul4 },
        { "xDBLMUL_4x_active2", 2, xdbmul_bench_run_xdbmul4 },
#ifndef POKE_TEST_RADIX52
        { "xDBLMUL_4x1x2x1w", 4, xdbmul_bench_run_xdbmul4 },
        { "xDBLMUL_4x2x1x1w", 4, xdbmul_run_xdbmul4_4x2 },
        { "xDBLMUL_6x_2+2+2", 6, xdbmul_run_xdbmul6_222 },
        { "xDBLMUL_6x_4+2", 6, xdbmul_run_xdbmul6_42 },
#else
        { "xDBLMUL_4x", 4, xdbmul_bench_run_xdbmul4 },
#endif
        { "vec_biscalar_7of8", 7, xdbmul_biscalar },
        { "vec_biscalar_8x1w", 8, xdbmul_biscalar },
#ifndef POKE_TEST_RADIX52
        { "vec_biscalar_init8", 8, xdbmul_run_init8 },
        { "xDBLMUL_8x_2+2+2+2", 8, xdbmul_run_8x2222 },
#endif
    };
    enum { NUM_CASES = sizeof(bench_cases) / sizeof(bench_cases[0]) };

    xdbmul_input_t input;
    uint64_t runs[MAX_OUTER_LOOPS];

    xdbmul_bench_prepare_input(&input);
    for (unsigned i = 0; i < NUM_CASES; i++) {
        if (!xdbmul_bench_check_case(&input, &bench_cases[i])) {
            return 1;
        }
    }

    printf("xDBLMUL vector bench: fixture=general-A-nonzero, bits=%d\n", XDBLMUL_BENCH_BITS);
#ifndef POKE_TEST_RADIX52
    printf("xDBLMUL_1x4x2x1w / xDBLMUL_2x4x1x1w: normalized inputs; "
           "recoding, packing and output included\n");
    printf("vec_biscalar_8x1w: projective P+Q precomputed; recoding/packing/loop/output included\n");
    printf("scalar_xDBLMUL: P+Q precomputed; recoding/init/loop/output included; conversion excluded\n");
#endif
    printf("outer=%d inner=%d units=%s\n", outer_loops, inner_loops, BENCH_UNITS);
    printf("  %-22s %5s %14s %14s %14s %14s %18s\n",
           "case", "lanes", "median_total", "avg_total", "median/pt", "avg/pt", "checksum");

    uint64_t checksums[NUM_CASES];
    double medians[NUM_CASES], means[NUM_CASES];
    for (unsigned i = 0; i < NUM_CASES; i++) {
        unsigned prior = 0;
        while (prior < i && bench_cases[prior].run != bench_cases[i].run) prior++;
        if (prior == i) {
            /* Active-lane rows share a full kernel call and its observations. */
            xdbmul_case_t measured = bench_cases[i];
            if (measured.run == xdbmul_bench_run_xdbmul4) measured.lanes = 4;
            if (measured.run == xdbmul_biscalar) measured.lanes = 8;
            checksums[i] = xdbmul_time(&input, &measured,
                                                outer_loops, inner_loops, runs);
            bench_samples_ex(bench_cases[i].name, runs, outer_loops, inner_loops, EC_WARMUP);
            means[i] = bench_mean(runs, outer_loops) / (double)inner_loops;
            medians[i] = bench_median(runs, outer_loops) / (double)inner_loops;
        } else {
            checksums[i] = checksums[prior];
            means[i] = means[prior];
            medians[i] = medians[prior];
        }
        const uint64_t checksum = checksums[i];
        const double median = medians[i], average = means[i];

        printf("  %-22s %5u %14.2f %14.2f %14.2f %14.2f   %016llx\n",
               bench_cases[i].name,
               bench_cases[i].lanes,
               median,
               average,
               median / (double)bench_cases[i].lanes,
               average / (double)bench_cases[i].lanes,
               (unsigned long long)checksum);
    }

    return 0;
}

#ifdef POKE_TEST_RADIX52
#include <fp2_vec.h>
#endif

#undef XDBLMUL_BENCH_BITS

#include <ec.h>

#define SCALAR_WORDS NWORDS_FIELD
#define LADDER3PT_BENCH_BITS ((size_t)SCALAR_WORDS * RADIX)

typedef struct {
    ec_curve_t curve;
    ec_point_t p, q, pmq;
    ec_point_51t p51, q51, pmq51;
    fp2_vec_t a51;
    digit_t scalar[SCALAR_WORDS];
} ladder_input_t;

typedef struct {
    double median_call, average_call, median_output;
    double average_output;
    uint64_t checksum;
} ladder_bench_stats_t;

static void
ladder_scalar_seed(digit_t scalar[SCALAR_WORDS], uint64_t seed)
{
    uint64_t state = seed;

    for (int i = 0; i < SCALAR_WORDS; i++) {
        scalar[i] = (digit_t)rng_next(&state);
    }
}

static uint64_t
ladder_fp2_hash51(const fp2_vec_t *a)
{
    return hash_word(fp_hashv(a->re), fp_hashv(a->im));
}

static uint64_t
ladder_points_hash51(const ec_point_51t *p, unsigned len)
{
    uint64_t acc = 0;

    for (unsigned i = 0; i < len; i++) {
        acc = hash_word(acc, ladder_fp2_hash51(&p[i].X));
        acc = hash_word(acc, ladder_fp2_hash51(&p[i].Z));
    }

    return acc;
}

static void
ladder_prepare_input(ladder_input_t *in)
{
    memset(in, 0, sizeof(*in));
    ec_basis_t basis[3];
    curve_fixture(&in->curve, basis);
    ec_curve_normalize_A24(&in->curve);

    in->p = basis[2].P;
    in->q = basis[2].Q;
    in->pmq = basis[2].PmQ;
    ec64to51(&in->p51, &in->p);
    ec64to51(&in->q51, &in->q);
    ec64to51(&in->pmq51, &in->pmq);
    fp2_from64(&in->a51, &in->curve.A);
    ladder_scalar_seed(in->scalar, UINT64_C(0x6a09e667f3bcc909));
}

static int
ladder_check(const ladder_input_t *in)
{
    ec_point_t ref[2], got[2];
    ec_point_51t got51[2];

    ec_ladder3pt(&ref[0], (digit_t *)in->scalar, &in->p, &in->q, &in->pmq, &in->curve);
    ec_ladder3pt(&ref[1], (digit_t *)in->scalar, &in->q, &in->p, &in->pmq, &in->curve);
    ladder3pt_2x4x1x1w(&got51[0], &got51[1],
                       &in->p51, &in->q51, &in->pmq51,
                       &in->q51, &in->p51, &in->pmq51,
                       (fp2_vec_t *)&in->a51, (fp2_vec_t *)&in->a51,
                       in->scalar, LADDER3PT_BENCH_BITS);
    ec51to64(&got[0], &got51[0]);
    ec51to64(&got[1], &got51[1]);

    return point_equal(&got[0], &ref[0]) &&
           point_equal(&got[1], &ref[1]);
}

static ladder_bench_stats_t
ladder_stats(const char *name, uint64_t runs[MAX_OUTER_LOOPS],
             int outer_loops, int inner_loops, unsigned outputs, uint64_t checksum)
{
    ladder_bench_stats_t stats;

    bench_samples_ex(name, runs, outer_loops, inner_loops, EC_WARMUP);
    stats.average_call = bench_mean(runs, outer_loops) / (double)inner_loops;
    stats.median_call = bench_median(runs, outer_loops) / (double)inner_loops;
    stats.median_output = stats.median_call / (double)outputs;
    stats.average_output = stats.average_call / (double)outputs;
    stats.checksum = checksum;
    return stats;
}

static ladder_bench_stats_t
ladder_bench_ref_1x(const ladder_input_t *in, int outer_loops, int inner_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS], checksum = 0;

    for (int i = -EC_WARMUP; i < outer_loops; i++) {
        ec_point_t out;
        ec_point_51t out51;
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            ec_ladder3pt(&out, (digit_t *)in->scalar, &in->p, &in->q, &in->pmq, &in->curve);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        ec64to51(&out51, &out);
        checksum = hash_word(checksum, ladder_points_hash51(&out51, 1));
    }

    return ladder_stats(__func__, runs, outer_loops, inner_loops, 1, checksum);
}

static ladder_bench_stats_t
ladder_bench_ref_2calls(const ladder_input_t *in, int outer_loops, int inner_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS], checksum = 0;

    for (int i = -EC_WARMUP; i < outer_loops; i++) {
        ec_point_t out[2];
        ec_point_51t out51[2];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            ec_ladder3pt(&out[0], (digit_t *)in->scalar, &in->p, &in->q, &in->pmq, &in->curve);
            ec_ladder3pt(&out[1], (digit_t *)in->scalar, &in->q, &in->p, &in->pmq, &in->curve);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        ec64to51(&out51[0], &out[0]);
        ec64to51(&out51[1], &out[1]);
        checksum = hash_word(checksum, ladder_points_hash51(out51, 2));
    }

    return ladder_stats(__func__, runs, outer_loops, inner_loops, 2, checksum);
}

static ladder_bench_stats_t
ladder_bench_vec_2x(const ladder_input_t *in, int outer_loops, int inner_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS], checksum = 0;

    for (int i = -EC_WARMUP; i < outer_loops; i++) {
        ec_point_51t out[2];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            ladder3pt_2x4x1x1w(&out[0], &out[1],
                               &in->p51, &in->q51, &in->pmq51,
                               &in->q51, &in->p51, &in->pmq51,
                               (fp2_vec_t *)&in->a51, (fp2_vec_t *)&in->a51,
                               in->scalar, LADDER3PT_BENCH_BITS);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        checksum = hash_word(checksum, ladder_points_hash51(out, 2));
    }

    return ladder_stats(__func__, runs, outer_loops, inner_loops, 2, checksum);
}

static void
ladder3pt_bench_print_row(const char *name,
          unsigned outputs,
          const ladder_bench_stats_t *stats,
          double ref_output)
{
    printf("  %-22s %5u %14.2f %14.2f %14.2f %14.2f %12.2fx   %016llx\n",
           name,
           outputs,
           stats->median_call,
           stats->average_call,
           stats->median_output,
           stats->average_output,
           ref_output / stats->median_output,
           (unsigned long long)stats->checksum);
}

static int
ladder3pt_bench(int outer_loops, int inner_loops)
{
    ladder_input_t input;

    ladder_prepare_input(&input);
    if (!ladder_check(&input)) {
        fprintf(stderr, "correctness: FAIL ladder3pt_2x4x1x1w vs ec_ladder3pt\n");
        return 1;
    }

    ladder_bench_stats_t ref1 = ladder_bench_ref_1x(&input, outer_loops, inner_loops);
    ladder_bench_stats_t ref2 = ladder_bench_ref_2calls(&input, outer_loops, inner_loops);
    ladder_bench_stats_t vec2 = ladder_bench_vec_2x(&input, outer_loops, inner_loops);

    printf("ladder3pt vector bench: fixture=general-A-nonzero, bits=%zu\n",
           LADDER3PT_BENCH_BITS);
    printf("outer=%d inner=%d units=%s\n", outer_loops, inner_loops, BENCH_UNITS);
    printf("  %-22s %5s %14s %14s %14s %14s %12s %18s\n",
           "case", "outs", "median_total", "avg_total", "median/out",
           "avg/out", "vs_ref", "checksum");
    ladder3pt_bench_print_row("ec_ladder3pt_1x", 1, &ref1, ref1.median_output);
    ladder3pt_bench_print_row("ec_ladder3pt_2calls", 2, &ref2, ref1.median_output);
    ladder3pt_bench_print_row("ladder3pt_2x4x1x1w", 2, &vec2, ref1.median_output);

    return 0;
}

#undef LADDER3PT_BENCH_BITS
#undef SCALAR_WORDS

typedef struct {
    const char *name;
    int (*run)(int, int);
    int outer, inner;
} curve_bench_case_t;

static const curve_bench_case_t curve_bench_cases[] = {
    { "dlog", dlog_bench, 10, 1 },
    { "cubical", cubical_bench, 20, 10 },
    { "vec3isog", vec3isog_bench, 20, 1 },
    { "xmul", xmul_bench, 20, 10 },
    { "xdbmul", xdbmul_bench, 20, 5 },
    { "ladder3pt", ladder3pt_bench, 20, 10 },
};

int
main(int argc, char **argv)
{
    const char *selected = NULL;
    int argi = 1, found = 0, failed = 0;
    if (argi < argc && !strcmp(argv[argi], "--all")) argi++;
    else if (argi < argc && !strcmp(argv[argi], "--case")) {
        if (++argi >= argc) goto usage;
        selected = argv[argi++];
    }
    if (argc - argi > 2) goto usage;
    for (size_t i = 0; i < sizeof(curve_bench_cases) / sizeof(*curve_bench_cases); i++) {
        const curve_bench_case_t *bench = &curve_bench_cases[i];
        if (selected && strcmp(selected, bench->name)) continue;
        int outer = argi < argc ? atoi(argv[argi]) : bench->outer;
        int inner = argi + 1 < argc ? atoi(argv[argi + 1]) : bench->inner;
        int maximum = MAX_OUTER_LOOPS;
        if (outer <= 0 || outer > maximum || inner <= 0) goto usage;
        found = 1;
        printf("\n=== curve benchmark: %s ===\n", bench->name);
        failed |= bench->run(outer, inner) != 0;
    }
    if (!found) goto usage;
    printf("\nCURVE_BENCH_STATUS=%s\n", failed ? "FAIL" : "PASS");
    return failed;
usage:
    fprintf(stderr, "usage: %s [--all|--case NAME] [outer] [inner]\n", argv[0]);
    return 2;
}
