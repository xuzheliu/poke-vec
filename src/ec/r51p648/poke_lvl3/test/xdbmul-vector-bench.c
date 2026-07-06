#include <bench.h>
#include <curve.h>
#include <curve_extras.h>
#include <ec_params.h>
#include <endomorphism_action.h>
#include <mp.h>

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define DEFAULT_OUTER_LOOPS 20
#define DEFAULT_INNER_LOOPS 5
#define MAX_OUTER_LOOPS 200
#define XDBLMUL_BENCH_BITS POWER_OF_2

typedef struct xdbmul_vector_input_t
{
    ec_curve_t curve;
    ec_point_t A24;
    ec_point_t P[8];
    ec_point_t Q[8];
    ec_point_t PmQ[8];
    ec_point_51t P51[8];
    ec_point_51t Q51[8];
    ec_point_51t PmQ51[8];
    fp2_51t A24plus[8];
    fp2_51t C24[8];
    ec_point_51t P_norm2[2];
    ec_point_51t Q_norm2[2];
    ec_point_51t PpQ_norm2[2];
    ec_point_51t PmQ_norm2[2];
    fp2_51t A_affine2[2];
    xdbmul_1x4x2x1w_package_t pack1x4;
    digit_t k[8][NWORDS_ORDER];
    digit_t l[8][NWORDS_ORDER];
} xdbmul_vector_input_t;

typedef struct xdbmul_bench_case_t
{
    const char *name;
    unsigned lanes;
    void (*run)(const xdbmul_vector_input_t *in, ec_point_51t out[8]);
} xdbmul_bench_case_t;

int xdbmul_bench_1x_4x2x1w(ec_point_51t *S,
                           const ec_point_51t *P,
                           const digit_t k[NWORDS_ORDER],
                           const ec_point_51t *Q,
                           const digit_t l[NWORDS_ORDER],
                           const ec_point_51t *PmQ,
                           unsigned kbits,
                           const fp2_51t *A24plus,
                           const fp2_51t *C24);
int xdbmul_bench_2x_4x2x1w(ec_point_51t S[2],
                           const ec_point_51t P[2],
                           const digit_t k[2][NWORDS_ORDER],
                           const ec_point_51t Q[2],
                           const digit_t l[2][NWORDS_ORDER],
                           const ec_point_51t PmQ[2],
                           const unsigned kbits[2],
                           const fp2_51t A24plus[2],
                           const fp2_51t C24[2]);

static int
cmp_u64(const void *a, const void *b)
{
    const uint64_t x = *(const uint64_t *)a;
    const uint64_t y = *(const uint64_t *)b;

    return (x > y) - (x < y);
}

static uint64_t
xorshift64(uint64_t *state)
{
    uint64_t x = *state;

    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    return x;
}

static uint64_t
mix_u64(uint64_t acc, uint64_t x)
{
    acc ^= x + UINT64_C(0x9e3779b97f4a7c15) + (acc << 6) + (acc >> 2);
    return acc;
}

static void
generate_deterministic_scalar_with_bits(digit_t *scalar, unsigned bits, uint64_t seed)
{
    uint64_t state = seed;

    memset(scalar, 0, 7 * sizeof(digit_t));
    for (unsigned i = 0; i < (bits >> 6); i++) {
        scalar[i] = (digit_t)xorshift64(&state);
    }
    if (bits & 63u) {
        const unsigned rem = bits & 63u;

        scalar[bits >> 6] = (digit_t)xorshift64(&state);
        scalar[bits >> 6] &= (((digit_t)1u << rem) - 1u);
    }
    scalar[0] |= 2u;
}

static uint64_t
checksum_fp51(const fp51_t a)
{
    uint64_t acc = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        acc = mix_u64(acc, a[i]);
    }

    return acc;
}

static uint64_t
checksum_fp2_51(const fp2_51t *a)
{
    return mix_u64(checksum_fp51(a->re), checksum_fp51(a->im));
}

static uint64_t
checksum_ec51_array(const ec_point_51t *P, unsigned len)
{
    uint64_t acc = 0;

    for (unsigned i = 0; i < len; i++) {
        acc = mix_u64(acc, checksum_fp2_51(&P[i].X));
        acc = mix_u64(acc, checksum_fp2_51(&P[i].Z));
    }

    return acc;
}

static int
cmp_point(const ec_point_t *a, const ec_point_t *b)
{
    return ec_is_equal(a, b);
}

static void
copy_ec_point_local(ec_point_t *dst, const ec_point_t *src)
{
    fp2_copy(&dst->x, &src->x);
    fp2_copy(&dst->z, &src->z);
}

static void
fp2_64to51_local(fp2_51t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}

static void
prepare_input(xdbmul_vector_input_t *in)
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
    in->curve = CURVE_E0;
    AC_to_A24(&in->A24, &in->curve);

    copy_ec_point_local(&in->P[0], &BASIS_EVEN.P);
    copy_ec_point_local(&in->Q[0], &BASIS_EVEN.Q);
    copy_ec_point_local(&in->PmQ[0], &BASIS_EVEN.PmQ);
    copy_ec_point_local(&in->P[1], &BASIS_EVEN.Q);
    copy_ec_point_local(&in->Q[1], &BASIS_EVEN.P);
    copy_ec_point_local(&in->PmQ[1], &BASIS_EVEN.PmQ);
    copy_ec_point_local(&in->P[2], &BASIS_C.P);
    copy_ec_point_local(&in->Q[2], &BASIS_C.Q);
    copy_ec_point_local(&in->PmQ[2], &BASIS_C.PmQ);
    copy_ec_point_local(&in->P[3], &BASIS_C.Q);
    copy_ec_point_local(&in->Q[3], &BASIS_C.P);
    copy_ec_point_local(&in->PmQ[3], &BASIS_C.PmQ);

    copy_ec_point_local(&in->P[4], &BASIS_EVEN.P);
    copy_ec_point_local(&in->Q[4], &BASIS_EVEN.Q);
    copy_ec_point_local(&in->PmQ[4], &BASIS_EVEN.PmQ);
    copy_ec_point_local(&in->P[5], &BASIS_EVEN.Q);
    copy_ec_point_local(&in->Q[5], &BASIS_EVEN.P);
    copy_ec_point_local(&in->PmQ[5], &BASIS_EVEN.PmQ);
    copy_ec_point_local(&in->P[6], &BASIS_EVEN.Q);
    copy_ec_point_local(&in->Q[6], &BASIS_EVEN.P);
    copy_ec_point_local(&in->PmQ[6], &BASIS_EVEN.PmQ);
    copy_ec_point_local(&in->P[7], &BASIS_C.Q);
    copy_ec_point_local(&in->Q[7], &BASIS_C.P);
    copy_ec_point_local(&in->PmQ[7], &BASIS_C.PmQ);

    for (int lane = 0; lane < 8; lane++) {
        ec64to51(&in->P51[lane], &in->P[lane]);
        ec64to51(&in->Q51[lane], &in->Q[lane]);
        ec64to51(&in->PmQ51[lane], &in->PmQ[lane]);
        fp2_64to51_local(&in->A24plus[lane], &in->A24.x);
        fp2_64to51_local(&in->C24[lane], &in->A24.z);
        generate_deterministic_scalar_with_bits(in->k[lane], XDBLMUL_BENCH_BITS, seeds[lane]);
        generate_deterministic_scalar_with_bits(in->l[lane], XDBLMUL_BENCH_BITS, seeds[lane + 8]);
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

static void
run_scalar_1x(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    ec_point_t scalar_out;

    xDBLMUL_bounded(&scalar_out, &in->P[0], in->k[0], &in->Q[0], in->l[0],
                    &in->PmQ[0], &in->curve, XDBLMUL_BENCH_BITS);
    ec64to51(&out[0], &scalar_out);
}

static void
run_scalar_2x(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    for (int lane = 0; lane < 2; lane++) {
        ec_point_t scalar_out;

        xDBLMUL_bounded(&scalar_out, &in->P[lane], in->k[lane], &in->Q[lane], in->l[lane],
                        &in->PmQ[lane], &in->curve, XDBLMUL_BENCH_BITS);
        ec64to51(&out[lane], &scalar_out);
    }
}

static void
run_xdbmul1(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    xdbmul_bench_1x_4x2x1w(&out[0], &in->P51[0], in->k[0], &in->Q51[0], in->l[0],
                           &in->PmQ51[0], XDBLMUL_BENCH_BITS, &in->A24plus[0],
                           &in->C24[0]);
}

static void
run_xdbmul1_1x4(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    xDBLMUL_1x4x2x1w(&out[0], &in->pack1x4);
}

static void
run_xdbmul2(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    const unsigned kbits[2] = { XDBLMUL_BENCH_BITS, XDBLMUL_BENCH_BITS };

    xdbmul_bench_2x_4x2x1w(out, in->P51, in->k, in->Q51, in->l, in->PmQ51,
                           kbits, in->A24plus, in->C24);
}

static void
run_xdbmul2_2x4(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    const unsigned kbits[2] = { XDBLMUL_BENCH_BITS, XDBLMUL_BENCH_BITS };

    xDBLMUL_2x4x1x1w(out, in->P_norm2, in->k, in->Q_norm2, in->l,
                     in->PpQ_norm2, in->PmQ_norm2, kbits, in->A_affine2);
}

static void
run_xdbmul4(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    xDBLMUL_4x_4x2x1w(out, in->P51, in->k, in->Q51, in->l, in->PmQ51,
                      XDBLMUL_BENCH_BITS, in->A24plus, in->C24);
}

static void
run_vec_biscalar_8x(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    vec_biscalar_8x1w(out, in->P51, in->Q51, in->PmQ51,
                      (const uint64_t *)in->k,
                      (const uint64_t *)in->l,
                      &in->A24plus[0], &in->C24[0],
                      XDBLMUL_BENCH_BITS,
                      &in->A24plus[4], &in->C24[4]);
}

static int
check_case(const xdbmul_vector_input_t *in, const xdbmul_bench_case_t *bench_case)
{
    ec_point_51t vec_out[8] = { 0 };

    bench_case->run(in, vec_out);
    for (unsigned lane = 0; lane < bench_case->lanes; lane++) {
        ec_point_t scalar_out;
        ec_point_t vec_result;

        if (!xDBLMUL_bounded(&scalar_out, &in->P[lane], in->k[lane], &in->Q[lane], in->l[lane],
                             &in->PmQ[lane], &in->curve, XDBLMUL_BENCH_BITS)) {
            printf("correctness: scalar oracle rejected case=%s lane=%u\n", bench_case->name, lane);
            return 0;
        }
        ec51to64(&vec_result, &vec_out[lane]);
        if (!cmp_point(&scalar_out, &vec_result)) {
            printf("correctness: FAIL case=%s lane=%u\n", bench_case->name, lane);
            return 0;
        }
    }

    return 1;
}

static uint64_t
bench_case(const xdbmul_vector_input_t *in,
           const xdbmul_bench_case_t *bench_case,
           int outer_loops,
           int inner_loops,
           uint64_t *runs)
{
    uint64_t checksum = 0;

    for (int i = 0; i < outer_loops; i++) {
        ec_point_51t out[8] = { 0 };
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            bench_case->run(in, out);
        }

        runs[i] = (uint64_t)cpucycles() - start;
        checksum = mix_u64(checksum, checksum_ec51_array(out, bench_case->lanes));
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
    static const xdbmul_bench_case_t bench_cases[] = {
        { "scalar_xDBLMUL_1x", 1, run_scalar_1x },
        { "scalar_xDBLMUL_2x", 2, run_scalar_2x },
        { "xDBLMUL_1x_4x2x1w", 1, run_xdbmul1 },
        { "xDBLMUL_1x4x2x1w", 1, run_xdbmul1_1x4 },
        { "xDBLMUL_2x_4x2x1w", 2, run_xdbmul2 },
        { "xDBLMUL_2x4x1x1w", 2, run_xdbmul2_2x4 },
        { "xDBLMUL_4x_active1", 1, run_xdbmul4 },
        { "xDBLMUL_4x_active2", 2, run_xdbmul4 },
        { "xDBLMUL_4x", 4, run_xdbmul4 },
        { "vec_biscalar_8x1w", 8, run_vec_biscalar_8x },
    };
    enum { NUM_CASES = sizeof(bench_cases) / sizeof(bench_cases[0]) };

    int outer_loops = DEFAULT_OUTER_LOOPS;
    int inner_loops = DEFAULT_INNER_LOOPS;
    xdbmul_vector_input_t input;
    uint64_t runs[MAX_OUTER_LOOPS];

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
    for (unsigned i = 0; i < NUM_CASES; i++) {
        if (!check_case(&input, &bench_cases[i])) {
            return 1;
        }
    }

    printf("xDBLMUL vector bench: fixture=E0, bits=%d\n", XDBLMUL_BENCH_BITS);
    printf("outer=%d inner=%d units=%s\n", outer_loops, inner_loops, BENCH_UNITS);
    printf("  %-22s %5s %14s %14s %14s %14s %18s\n",
           "case", "lanes", "median_total", "avg_total", "median/pt", "avg/pt", "checksum");

    for (unsigned i = 0; i < NUM_CASES; i++) {
        const uint64_t checksum = bench_case(&input, &bench_cases[i],
                                             outer_loops, inner_loops, runs);
        const double median = median_per_call(runs, outer_loops, inner_loops);
        const double average = average_per_call(runs, outer_loops, inner_loops);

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
