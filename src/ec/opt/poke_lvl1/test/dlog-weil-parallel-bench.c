#include "curve.h"

#include <bench.h>
#include <biextension.h>
#include <ec_params.h>
#include <endomorphism_action.h>
#include <mp.h>
#include <torsion_constants.h>

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define DEFAULT_OUTER_LOOPS 10
#define DEFAULT_INNER_LOOPS 1
#define MAX_OUTER_LOOPS 200

bool fp2_dlog_5e_4x(digit_t *scal[4], const fp2_t f[4], const fp2_t *g, int e);
bool fp2_dlog_35_4x(digit_t *scal[4], const fp2_t f[4], const fp2_t *g);
void dlog_pairing_parallel_profile(fp2_t w[5],
                                   ec_basis_t *PQ,
                                   ec_basis_t *basis,
                                   ec_curve_t *curve,
                                   const digit_t *n,
                                   int n_bitlen,
                                   uint64_t cycles[3]);
void dlog_prepare_pairing_input_profile(ec_basis_t *PQ,
                                        ec_basis_t *basis,
                                        ec_curve_t *curve,
                                        uint64_t cycles[5]);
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

typedef struct dlog_bench_fixture_t
{
    ec_basis_t PQ;
    ec_basis_t basis;
    ec_curve_t curve;
} dlog_bench_fixture_t;

typedef struct mp4_64_bench_t
{
    __m512i limb[NWORDS_ORDER];
} mp4_64_bench_t;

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

static void
set_small_scalar(digit_t *scalar, digit_t value)
{
    memset(scalar, 0, NWORDS_ORDER * sizeof(digit_t));
    scalar[0] = value;
}

static void
set_order_minus_small(digit_t *scalar, const digit_t *order, digit_t value)
{
    digit_t small[NWORDS_ORDER];

    set_small_scalar(small, value);
    mp_sub(scalar, order, small, NWORDS_ORDER);
}

static void
scalar_mod_sub(digit_t *out, const digit_t *a, const digit_t *b, const digit_t *order)
{
    digit_t a_tmp[NWORDS_ORDER];
    digit_t b_tmp[NWORDS_ORDER];
    digit_t tmp[NWORDS_ORDER];

    memcpy(a_tmp, a, sizeof(a_tmp));
    memcpy(b_tmp, b, sizeof(b_tmp));
    if (mp_compare(a_tmp, b_tmp, NWORDS_ORDER) >= 0) {
        mp_sub(out, a, b, NWORDS_ORDER);
        return;
    }

    mp_add(tmp, a, order, NWORDS_ORDER);
    mp_sub(out, tmp, b, NWORDS_ORDER);
}

static int
scalars_equal(const digit_t *a, const digit_t *b)
{
    return memcmp(a, b, NWORDS_ORDER * sizeof(digit_t)) == 0;
}

static uint64_t
checksum_scalar(const digit_t *a)
{
    uint64_t acc = 0;

    for (int i = 0; i < NWORDS_ORDER; i++) {
        acc = mix_u64(acc, a[i]);
    }

    return acc;
}

static uint64_t
checksum_scalars(const digit_t *p1, const digit_t *q1, const digit_t *p2, const digit_t *q2)
{
    uint64_t acc = 0;

    acc = mix_u64(acc, checksum_scalar(p1));
    acc = mix_u64(acc, checksum_scalar(q1));
    acc = mix_u64(acc, checksum_scalar(p2));
    acc = mix_u64(acc, checksum_scalar(q2));
    return acc;
}

static uint64_t
checksum_fp2s(const fp2_t w[5])
{
    uint64_t acc = 0;

    for (int i = 0; i < 5; i++) {
        for (int j = 0; j < FP_LIMBS; j++) {
            acc = mix_u64(acc, w[i].re[j]);
            acc = mix_u64(acc, w[i].im[j]);
        }
    }

    return acc;
}

static void
make_dlog_input(dlog_bench_fixture_t *in, const ec_basis_t *source, const digit_t *order)
{
    digit_t p1[NWORDS_ORDER];
    digit_t q1[NWORDS_ORDER];
    digit_t p2[NWORDS_ORDER];
    digit_t q2[NWORDS_ORDER];
    digit_t pmq_p[NWORDS_ORDER];
    digit_t pmq_q[NWORDS_ORDER];

    in->curve = CURVE_E0;
    in->PQ = *source;

    set_order_minus_small(p1, order, 7);
    set_order_minus_small(q1, order, 17);
    set_order_minus_small(p2, order, 103);
    set_order_minus_small(q2, order, 409);
    scalar_mod_sub(pmq_p, p1, p2, order);
    scalar_mod_sub(pmq_q, q1, q2, order);

    ec_biscalar_mul(&in->basis.P, &in->curve, p1, q1, &in->PQ);
    ec_biscalar_mul(&in->basis.Q, &in->curve, p2, q2, &in->PQ);
    ec_biscalar_mul(&in->basis.PmQ, &in->curve, pmq_p, pmq_q, &in->PQ);
}

static void
make_weil_generator(fp2_t *g, const ec_basis_t *source, const digit_t *n, int n_bitlen)
{
    ec_basis_t PQ = *source;
    ec_curve_t curve = CURVE_E0;
    ec_point_t AC;
    ec_point_t A24;

    fp2_copy(&AC.x, &curve.A);
    fp2_copy(&AC.z, &curve.C);
    A24_from_AC(&A24, &AC);
    weil_odd(g, n, n_bitlen, &PQ.P, &PQ.Q, &PQ.PmQ, &A24);
}

static void
make_composite_35_generator(fp2_t *g)
{
    fp2_t g3;
    fp2_t g5;

    make_weil_generator(&g3, &BASIS_THREE, THREEpF, THREEpF_bitlen);
    make_weil_generator(&g5, &BASIS_C, FIVEpF, FIVEpF_bitlen);
    fp2_mul(g, &g3, &g5);
}

static void
make_power_dlog_outputs_5(fp2_t w[5])
{
    make_weil_generator(&w[0], &BASIS_C, FIVEpF, FIVEpF_bitlen);
    for (int i = 0; i < 4; i++) {
        digit_t exp[NWORDS_ORDER] = { 0 };
        static const digit_t offsets[4] = { 7, 17, 103, 409 };

        set_order_minus_small(exp, FIVEpF, offsets[i]);
        fp2_pow_vartime(&w[i + 1], &w[0], exp, NWORDS_ORDER);
    }
}

static void
make_power_dlog_outputs_35(fp2_t w[5])
{
    make_composite_35_generator(&w[0]);
    for (int i = 0; i < 4; i++) {
        digit_t exp[NWORDS_ORDER] = { 0 };
        static const digit_t offsets[4] = { 7, 17, 103, 409 };

        set_order_minus_small(exp, THREE_FIVE_pF, offsets[i]);
        fp2_pow_vartime(&w[i + 1], &w[0], exp, NWORDS_ORDER);
    }
}

static void
run_dlog(dlog_fn_t fn,
         const dlog_bench_fixture_t *fixture,
         digit_t *p1,
         digit_t *q1,
         digit_t *p2,
         digit_t *q2)
{
    ec_basis_t PQ = fixture->PQ;
    ec_basis_t basis = fixture->basis;
    ec_curve_t curve = fixture->curve;

    memset(p1, 0, NWORDS_ORDER * sizeof(digit_t));
    memset(q1, 0, NWORDS_ORDER * sizeof(digit_t));
    memset(p2, 0, NWORDS_ORDER * sizeof(digit_t));
    memset(q2, 0, NWORDS_ORDER * sizeof(digit_t));

    fn(p1, q1, p2, q2, &PQ, &basis, &curve);
}

static uint64_t
bench_fp2_dlog_5e_4x_only(const fp2_t w[5], int outer_loops, int inner_loops, uint64_t *runs)
{
    fp2_t targets[4] = { w[1], w[2], w[3], w[4] };
    uint64_t checksum = 0;

    for (int i = 0; i < outer_loops; i++) {
        digit_t q1[NWORDS_ORDER];
        digit_t p1[NWORDS_ORDER];
        digit_t q2[NWORDS_ORDER];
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

        runs[i] = (uint64_t)cpucycles() - start;
        checksum = mix_u64(checksum, checksum_scalars(p1, q1, p2, q2));
    }

    return checksum;
}

static uint64_t
bench_fp2_dlog_35_4x_only(const fp2_t w[5], int outer_loops, int inner_loops, uint64_t *runs)
{
    fp2_t targets[4] = { w[1], w[2], w[3], w[4] };
    uint64_t checksum = 0;

    for (int i = 0; i < outer_loops; i++) {
        digit_t q1[NWORDS_ORDER];
        digit_t p1[NWORDS_ORDER];
        digit_t q2[NWORDS_ORDER];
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

        runs[i] = (uint64_t)cpucycles() - start;
        checksum = mix_u64(checksum, checksum_scalars(p1, q1, p2, q2));
    }

    return checksum;
}

static uint64_t
bench_pairing_front_profile(const dlog_bench_fixture_t *fixture,
                            const digit_t *n,
                            int n_bitlen,
                            int outer_loops,
                            int inner_loops,
                            uint64_t *prepare_runs,
                            uint64_t *ladder_runs,
                            uint64_t *assemble_runs)
{
    uint64_t checksum = 0;

    for (int i = 0; i < outer_loops; i++) {
        uint64_t prepare = 0;
        uint64_t ladder = 0;
        uint64_t assemble = 0;
        fp2_t w[5];

        for (int j = 0; j < inner_loops; j++) {
            ec_basis_t PQ = fixture->PQ;
            ec_basis_t basis = fixture->basis;
            ec_curve_t curve = fixture->curve;
            uint64_t cycles[3];

            dlog_pairing_parallel_profile(w, &PQ, &basis, &curve, n, n_bitlen, cycles);
            prepare += cycles[0];
            ladder += cycles[1];
            assemble += cycles[2];
        }

        prepare_runs[i] = prepare;
        ladder_runs[i] = ladder;
        assemble_runs[i] = assemble;
        checksum = mix_u64(checksum, checksum_fp2s(w));
    }

    return checksum;
}

static uint64_t
bench_prepare_profile(const dlog_bench_fixture_t *fixture,
                      int outer_loops,
                      int inner_loops,
                      uint64_t *curve_runs,
                      uint64_t *lift_runs,
                      uint64_t *diff_runs,
                      uint64_t *normalize_runs,
                      uint64_t *pack_runs)
{
    uint64_t checksum = 0;

    for (int i = 0; i < outer_loops; i++) {
        uint64_t curve_cycles = 0;
        uint64_t lift_cycles = 0;
        uint64_t diff_cycles = 0;
        uint64_t normalize_cycles = 0;
        uint64_t pack_cycles = 0;

        for (int j = 0; j < inner_loops; j++) {
            ec_basis_t PQ = fixture->PQ;
            ec_basis_t basis = fixture->basis;
            ec_curve_t curve = fixture->curve;
            uint64_t cycles[5];

            dlog_prepare_pairing_input_profile(&PQ, &basis, &curve, cycles);
            curve_cycles += cycles[0];
            lift_cycles += cycles[1];
            diff_cycles += cycles[2];
            normalize_cycles += cycles[3];
            pack_cycles += cycles[4];
        }

        curve_runs[i] = curve_cycles;
        lift_runs[i] = lift_cycles;
        diff_runs[i] = diff_cycles;
        normalize_runs[i] = normalize_cycles;
        pack_runs[i] = pack_cycles;
        checksum = mix_u64(checksum, curve_cycles ^ lift_cycles ^ diff_cycles ^ normalize_cycles ^ pack_cycles);
    }

    return checksum;
}

static unsigned
bench_ct_eq_u8(uint8_t a, unsigned b)
{
    unsigned x = (unsigned)a ^ b;

    x |= 0u - x;
    return 1u ^ (x >> 31);
}

static unsigned
bench_digit_mask_4x(const uint8_t digit[4], unsigned value)
{
    unsigned mask = 0;

    for (int i = 0; i < 4; i++) {
        mask |= bench_ct_eq_u8(digit[i], value) << i;
    }

    return mask;
}

static void
bench_mp4_zero(mp4_64_bench_t *r)
{
    for (int i = 0; i < NWORDS_ORDER; i++) {
        r->limb[i] = VZERO;
    }
}

static void
bench_mp4_add(mp4_64_bench_t *r, const mp4_64_bench_t *a, const mp4_64_bench_t *b)
{
    const __m512i one = VSET1(1);
    __m512i carry = VZERO;

    for (int i = 0; i < NWORDS_ORDER; i++) {
        __m512i sum_ab = VADD(a->limb[i], b->limb[i]);
        __mmask8 carry_ab = _mm512_cmplt_epu64_mask(sum_ab, a->limb[i]);
        __m512i sum = VADD(sum_ab, carry);
        __mmask8 carry_c = _mm512_cmplt_epu64_mask(sum, sum_ab);
        __mmask8 carry_mask = (carry_ab | carry_c) & 0x0f;

        r->limb[i] = sum;
        carry = _mm512_maskz_mov_epi64(carry_mask, one);
    }
}

static void
bench_mp4_term_from_digit_multiples(mp4_64_bench_t *term,
                                    const digit_t multiples[5][NWORDS_ORDER],
                                    const uint8_t digit[4],
                                    int radix)
{
    for (int i = 0; i < NWORDS_ORDER; i++) {
        term->limb[i] = VZERO;
        for (int d = 0; d < radix; d++) {
            const __m512i candidate = VSET(0,
                                           0,
                                           0,
                                           0,
                                           multiples[d][i],
                                           multiples[d][i],
                                           multiples[d][i],
                                           multiples[d][i]);
            const __mmask8 mask = (__mmask8)(bench_digit_mask_4x(digit, (unsigned)d) & 0x0f);

            term->limb[i] = VMBLEND(mask, term->limb[i], candidate);
        }
    }
}

static void
bench_mp_multiples_for_weight(digit_t multiples[5][NWORDS_ORDER], const digit_t weight[NWORDS_ORDER], int radix)
{
    memset(multiples, 0, 5 * NWORDS_ORDER * sizeof(digit_t));
    for (int i = 1; i < radix; i++) {
        mp_add(multiples[i], multiples[i - 1], weight, NWORDS_ORDER);
    }
}

static void
bench_mp4_add_weighted_digits(mp4_64_bench_t *acc,
                              uint8_t digits[][4],
                              int len,
                              int radix,
                              const digit_t start_weight[NWORDS_ORDER])
{
    digit_t weight[NWORDS_ORDER];

    memcpy(weight, start_weight, NWORDS_ORDER * sizeof(digit_t));
    for (int i = 0; i < len; i++) {
        digit_t multiples[5][NWORDS_ORDER];
        mp4_64_bench_t term;

        bench_mp_multiples_for_weight(multiples, weight, radix);
        bench_mp4_term_from_digit_multiples(&term, multiples, digits[i], radix);
        bench_mp4_add(acc, acc, &term);

        if (i + 1 < len) {
            if (radix == 3) {
                mp_mul3(weight, weight, NWORDS_ORDER);
            } else {
                mp_mul5(weight, weight, NWORDS_ORDER);
            }
        }
    }
}

static uint64_t
bench_mp4_checksum(const mp4_64_bench_t *a)
{
    uint64_t acc = 0;

    for (int i = 0; i < NWORDS_ORDER; i++) {
        uint64_t lane[8];

        _mm512_storeu_si512((__m512i *)lane, a->limb[i]);
        for (int j = 0; j < 4; j++) {
            acc = mix_u64(acc, lane[j]);
        }
    }

    return acc;
}

static void
fill_mp_digits(uint8_t digits[][4], int len, int radix)
{
    for (int i = 0; i < len; i++) {
        for (int lane = 0; lane < 4; lane++) {
            digits[i][lane] = (uint8_t)((i + 2 * lane) % radix);
        }
    }
}

static uint64_t
bench_mp4_reconstruct_5(int outer_loops, int inner_loops, uint64_t *runs)
{
    static const digit_t one[NWORDS_ORDER] = { 1 };
    uint8_t digits5[POWER_OF_5][4];
    uint64_t checksum = 0;

    fill_mp_digits(digits5, POWER_OF_5, 5);
    for (int i = 0; i < outer_loops; i++) {
        mp4_64_bench_t acc;
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            bench_mp4_zero(&acc);
            bench_mp4_add_weighted_digits(&acc, digits5, POWER_OF_5, 5, one);
        }

        runs[i] = (uint64_t)cpucycles() - start;
        checksum = mix_u64(checksum, bench_mp4_checksum(&acc));
    }

    return checksum;
}

static uint64_t
bench_mp4_reconstruct_35(int outer_loops, int inner_loops, uint64_t *runs)
{
    static const digit_t one[NWORDS_ORDER] = { 1 };
    uint8_t digits3[POWER_OF_3][4];
    uint8_t digits5[POWER_OF_5][4];
    uint64_t checksum = 0;

    fill_mp_digits(digits3, POWER_OF_3, 3);
    fill_mp_digits(digits5, POWER_OF_5, 5);
    for (int i = 0; i < outer_loops; i++) {
        mp4_64_bench_t acc;
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            bench_mp4_zero(&acc);
            bench_mp4_add_weighted_digits(&acc, digits3, POWER_OF_3, 3, one);
            bench_mp4_add_weighted_digits(&acc, digits5, POWER_OF_5, 5, THREEpF);
        }

        runs[i] = (uint64_t)cpucycles() - start;
        checksum = mix_u64(checksum, bench_mp4_checksum(&acc));
    }

    return checksum;
}

static int
check_correctness(const char *label, const dlog_bench_fixture_t *fixture, dlog_fn_t ref_fn, dlog_fn_t opt_fn)
{
    digit_t ref_p1[NWORDS_ORDER];
    digit_t ref_q1[NWORDS_ORDER];
    digit_t ref_p2[NWORDS_ORDER];
    digit_t ref_q2[NWORDS_ORDER];
    digit_t opt_p1[NWORDS_ORDER];
    digit_t opt_q1[NWORDS_ORDER];
    digit_t opt_p2[NWORDS_ORDER];
    digit_t opt_q2[NWORDS_ORDER];

    run_dlog(ref_fn, fixture, ref_p1, ref_q1, ref_p2, ref_q2);
    run_dlog(opt_fn, fixture, opt_p1, opt_q1, opt_p2, opt_q2);

    if (!scalars_equal(ref_p1, opt_p1) ||
        !scalars_equal(ref_q1, opt_q1) ||
        !scalars_equal(ref_p2, opt_p2) ||
        !scalars_equal(ref_q2, opt_q2)) {
        printf("%s correctness: FAIL\n", label);
        return 0;
    }

    printf("%s correctness: PASS\n", label);
    return 1;
}

static uint64_t
bench_dlog(dlog_fn_t fn, const dlog_bench_fixture_t *fixture, int outer_loops, int inner_loops, uint64_t *runs)
{
    uint64_t checksum = 0;

    for (int i = 0; i < outer_loops; i++) {
        digit_t p1[NWORDS_ORDER];
        digit_t q1[NWORDS_ORDER];
        digit_t p2[NWORDS_ORDER];
        digit_t q2[NWORDS_ORDER];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            run_dlog(fn, fixture, p1, q1, p2, q2);
        }

        runs[i] = (uint64_t)cpucycles() - start;
        checksum = mix_u64(checksum, checksum_scalars(p1, q1, p2, q2));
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

static void
print_row(const char *name,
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
print_split_row(const char *name, double total, double dlog)
{
    const double front = total - dlog;

    printf("  %-34s front=%12.2f (%5.1f%%) dlog=%12.2f (%5.1f%%)\n",
           name,
           front,
           100.0 * front / total,
           dlog,
           100.0 * dlog / total);
}

static void
print_front_profile_row(const char *name, double prepare, double ladder, double assemble, uint64_t checksum)
{
    const double total = prepare + ladder + assemble;

    printf("  %-34s total=%12.2f checksum=%016llx\n",
           name,
           total,
           (unsigned long long)checksum);
    printf("    prepare=%12.2f (%5.1f%%) ladder=%12.2f (%5.1f%%) assemble=%12.2f (%5.1f%%)\n",
           prepare,
           100.0 * prepare / total,
           ladder,
           100.0 * ladder / total,
           assemble,
           100.0 * assemble / total);
}

static void
print_prepare_profile_row(const char *name,
                          double curve,
                          double lift,
                          double diff,
                          double normalize,
                          double pack,
                          uint64_t checksum)
{
    const double total = curve + lift + diff + normalize + pack;

    printf("  %-34s total=%12.2f checksum=%016llx\n",
           name,
           total,
           (unsigned long long)checksum);
    printf("    curve=%12.2f (%5.1f%%) lift=%12.2f (%5.1f%%) diff=%12.2f (%5.1f%%)\n",
           curve,
           100.0 * curve / total,
           lift,
           100.0 * lift / total,
           diff,
           100.0 * diff / total);
    printf("    normalize=%8.2f (%5.1f%%) pack=%12.2f (%5.1f%%)\n",
           normalize,
           100.0 * normalize / total,
           pack,
           100.0 * pack / total);
}

int
main(int argc, char **argv)
{
    int outer_loops = DEFAULT_OUTER_LOOPS;
    int inner_loops = DEFAULT_INNER_LOOPS;
    dlog_bench_fixture_t fixture5;
    dlog_bench_fixture_t fixture35;
    fp2_t w5[5];
    fp2_t w35[5];
    uint64_t ref5_runs[MAX_OUTER_LOOPS];
    uint64_t opt5_runs[MAX_OUTER_LOOPS];
    uint64_t ref35_runs[MAX_OUTER_LOOPS];
    uint64_t opt35_runs[MAX_OUTER_LOOPS];
    uint64_t dlog5_runs[MAX_OUTER_LOOPS];
    uint64_t dlog35_runs[MAX_OUTER_LOOPS];
    uint64_t mp5_runs[MAX_OUTER_LOOPS];
    uint64_t mp35_runs[MAX_OUTER_LOOPS];
    uint64_t prep5_runs[MAX_OUTER_LOOPS];
    uint64_t ladder5_runs[MAX_OUTER_LOOPS];
    uint64_t assemble5_runs[MAX_OUTER_LOOPS];
    uint64_t prep35_runs[MAX_OUTER_LOOPS];
    uint64_t ladder35_runs[MAX_OUTER_LOOPS];
    uint64_t assemble35_runs[MAX_OUTER_LOOPS];
    uint64_t prep_curve_runs[MAX_OUTER_LOOPS];
    uint64_t prep_lift_runs[MAX_OUTER_LOOPS];
    uint64_t prep_diff_runs[MAX_OUTER_LOOPS];
    uint64_t prep_normalize_runs[MAX_OUTER_LOOPS];
    uint64_t prep_pack_runs[MAX_OUTER_LOOPS];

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

    make_dlog_input(&fixture5, &BASIS_C, FIVEpF);
    make_dlog_input(&fixture35, &BASIS_CHALLENGE, THREE_FIVE_pF);
    make_power_dlog_outputs_5(w5);
    make_power_dlog_outputs_35(w35);

    if (!check_correctness("ec_dlog_weil_5", &fixture5, ec_dlog_weil_5, ec_dlog_weil_5_pairing_parallel) ||
        !check_correctness("ec_dlog_weil_35", &fixture35, ec_dlog_weil_35, ec_dlog_weil_35_pairing_parallel)) {
        return 1;
    }

    const uint64_t ref5_checksum =
        bench_dlog(ec_dlog_weil_5, &fixture5, outer_loops, inner_loops, ref5_runs);
    const uint64_t opt5_checksum =
        bench_dlog(ec_dlog_weil_5_pairing_parallel, &fixture5, outer_loops, inner_loops, opt5_runs);
    const uint64_t ref35_checksum =
        bench_dlog(ec_dlog_weil_35, &fixture35, outer_loops, inner_loops, ref35_runs);
    const uint64_t opt35_checksum =
        bench_dlog(ec_dlog_weil_35_pairing_parallel, &fixture35, outer_loops, inner_loops, opt35_runs);
    const uint64_t dlog5_checksum =
        bench_fp2_dlog_5e_4x_only(w5, outer_loops, inner_loops, dlog5_runs);
    const uint64_t dlog35_checksum =
        bench_fp2_dlog_35_4x_only(w35, outer_loops, inner_loops, dlog35_runs);
    const uint64_t front5_checksum =
        bench_pairing_front_profile(&fixture5,
                                    FIVEpF,
                                    FIVEpF_bitlen,
                                    outer_loops,
                                    inner_loops,
                                    prep5_runs,
                                    ladder5_runs,
                                    assemble5_runs);
    const uint64_t front35_checksum =
        bench_pairing_front_profile(&fixture35,
                                    THREE_FIVE_pF,
                                    THREE_FIVE_bitlen,
                                    outer_loops,
                                    inner_loops,
                                    prep35_runs,
                                    ladder35_runs,
                                    assemble35_runs);
    const uint64_t prepare_checksum =
        bench_prepare_profile(&fixture5,
                              outer_loops,
                              inner_loops,
                              prep_curve_runs,
                              prep_lift_runs,
                              prep_diff_runs,
                              prep_normalize_runs,
                              prep_pack_runs);

    const int mp_inner_loops = inner_loops < 1000 ? inner_loops * 1000 : inner_loops;
    const uint64_t mp5_checksum =
        bench_mp4_reconstruct_5(outer_loops, mp_inner_loops, mp5_runs);
    const uint64_t mp35_checksum =
        bench_mp4_reconstruct_35(outer_loops, mp_inner_loops, mp35_runs);

    const double ref5_median = median_per_call(ref5_runs, outer_loops, inner_loops);
    const double opt5_median = median_per_call(opt5_runs, outer_loops, inner_loops);
    const double ref35_median = median_per_call(ref35_runs, outer_loops, inner_loops);
    const double opt35_median = median_per_call(opt35_runs, outer_loops, inner_loops);
    const double dlog5_median = median_per_call(dlog5_runs, outer_loops, inner_loops);
    const double dlog35_median = median_per_call(dlog35_runs, outer_loops, inner_loops);
    const double prep5_median = median_per_call(prep5_runs, outer_loops, inner_loops);
    const double ladder5_median = median_per_call(ladder5_runs, outer_loops, inner_loops);
    const double assemble5_median = median_per_call(assemble5_runs, outer_loops, inner_loops);
    const double prep35_median = median_per_call(prep35_runs, outer_loops, inner_loops);
    const double ladder35_median = median_per_call(ladder35_runs, outer_loops, inner_loops);
    const double assemble35_median = median_per_call(assemble35_runs, outer_loops, inner_loops);
    const double prep_curve_median = median_per_call(prep_curve_runs, outer_loops, inner_loops);
    const double prep_lift_median = median_per_call(prep_lift_runs, outer_loops, inner_loops);
    const double prep_diff_median = median_per_call(prep_diff_runs, outer_loops, inner_loops);
    const double prep_normalize_median = median_per_call(prep_normalize_runs, outer_loops, inner_loops);
    const double prep_pack_median = median_per_call(prep_pack_runs, outer_loops, inner_loops);
    const double mp5_median = median_per_call(mp5_runs, outer_loops, mp_inner_loops);
    const double mp35_median = median_per_call(mp35_runs, outer_loops, mp_inner_loops);

    printf("dlog Weil bench: ref Oracle ec_dlog_weil_* vs pairing_parallel + fp2_dlog_4x\n");
    printf("outer=%d inner=%d units=%s\n", outer_loops, inner_loops, BENCH_UNITS);
    print_row("ref_ec_dlog_weil_5",
              ref5_median,
              average_per_call(ref5_runs, outer_loops, inner_loops),
              ref5_median,
              ref5_checksum,
              1);
    print_row("opt_ec_dlog_weil_5_pairing_parallel",
              opt5_median,
              average_per_call(opt5_runs, outer_loops, inner_loops),
              ref5_median,
              opt5_checksum,
              0);
    print_row("ref_ec_dlog_weil_35",
              ref35_median,
              average_per_call(ref35_runs, outer_loops, inner_loops),
              ref35_median,
              ref35_checksum,
              1);
    print_row("opt_ec_dlog_weil_35_pairing_parallel",
              opt35_median,
              average_per_call(opt35_runs, outer_loops, inner_loops),
              ref35_median,
              opt35_checksum,
              0);

    printf("breakdown estimate: opt total minus dlog-only, units=%s\n", BENCH_UNITS);
    print_row("fp2_dlog_5e_4x_only",
              dlog5_median,
              average_per_call(dlog5_runs, outer_loops, inner_loops),
              dlog5_median,
              dlog5_checksum,
              1);
    print_split_row("opt_ec_dlog_weil_5", opt5_median, dlog5_median);
    print_row("fp2_dlog_35_4x_only",
              dlog35_median,
              average_per_call(dlog35_runs, outer_loops, inner_loops),
              dlog35_median,
              dlog35_checksum,
              1);
    print_split_row("opt_ec_dlog_weil_35", opt35_median, dlog35_median);

    printf("front-end profile: prepare includes input normalization/batch-inv; assemble includes final batch-inv\n");
    print_front_profile_row("front_ec_dlog_weil_5",
                            prep5_median,
                            ladder5_median,
                            assemble5_median,
                            front5_checksum);
    print_front_profile_row("front_ec_dlog_weil_35",
                            prep35_median,
                            ladder35_median,
                            assemble35_median,
                            front35_checksum);
    printf("prepare profile: curve/A24, lift_two_bases, four difference ADDs, 9-point normalize, radix pack\n");
    print_prepare_profile_row("prepare_pairing_input",
                              prep_curve_median,
                              prep_lift_median,
                              prep_diff_median,
                              prep_normalize_median,
                              prep_pack_median,
                              prepare_checksum);

    printf("mp4 reconstruction microbench: inner=%d units=%s\n", mp_inner_loops, BENCH_UNITS);
    print_row("mp4_reconstruct_5_digits",
              mp5_median,
              average_per_call(mp5_runs, outer_loops, mp_inner_loops),
              mp5_median,
              mp5_checksum,
              1);
    print_row("mp4_reconstruct_35_digits",
              mp35_median,
              average_per_call(mp35_runs, outer_loops, mp_inner_loops),
              mp35_median,
              mp35_checksum,
              1);

    return 0;
}
