#include <bench.h>
#include <biextension.h>
#include <curve_extras.h>
#include <ec_params.h>
#include <endomorphism_action.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void
set_small_scalar(digit_t *scalar, digit_t value)
{
    memset(scalar, 0, NWORDS_ORDER * sizeof(digit_t));
    scalar[0] = value;
}

static int
scalars_equal(const digit_t *a, const digit_t *b)
{
    return memcmp(a, b, NWORDS_ORDER * sizeof(digit_t)) == 0;
}

static void
make_dlog_input(ec_basis_t *PQ35, ec_basis_t *basis, ec_curve_t *curve)
{
    digit_t p1[NWORDS_ORDER], q1[NWORDS_ORDER];
    digit_t p2[NWORDS_ORDER], q2[NWORDS_ORDER];
    digit_t pmq_p[NWORDS_ORDER], pmq_q[NWORDS_ORDER];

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

static int
run_once(uint64_t *old_cycles, uint64_t *batched_cycles)
{
    digit_t old_p1[NWORDS_ORDER] = {0};
    digit_t old_q1[NWORDS_ORDER] = {0};
    digit_t old_p2[NWORDS_ORDER] = {0};
    digit_t old_q2[NWORDS_ORDER] = {0};
    digit_t batched_p1[NWORDS_ORDER] = {0};
    digit_t batched_q1[NWORDS_ORDER] = {0};
    digit_t batched_p2[NWORDS_ORDER] = {0};
    digit_t batched_q2[NWORDS_ORDER] = {0};
    ec_basis_t old_pq35, old_basis, batched_pq35, batched_basis;
    ec_curve_t old_curve, batched_curve;
    uint64_t start;

    make_dlog_input(&old_pq35, &old_basis, &old_curve);
    batched_pq35 = old_pq35;
    batched_basis = old_basis;
    batched_curve = old_curve;

    start = (uint64_t)cpucycles();
    ec_dlog_weil_35(old_p1, old_q1, old_p2, old_q2, &old_pq35, &old_basis, &old_curve);
    *old_cycles = (uint64_t)cpucycles() - start;

    start = (uint64_t)cpucycles();
    ec_dlog_weil_35_batched(batched_p1,
                            batched_q1,
                            batched_p2,
                            batched_q2,
                            &batched_pq35,
                            &batched_basis,
                            &batched_curve);
    *batched_cycles = (uint64_t)cpucycles() - start;

    if (!scalars_equal(old_p1, batched_p1) || !scalars_equal(old_q1, batched_q1) ||
        !scalars_equal(old_p2, batched_p2) || !scalars_equal(old_q2, batched_q2)) {
        printf("ec_dlog_weil_35_batched mismatch\n");
        return 1;
    }

    return 0;
}

int
main(int argc, char **argv)
{
    int loops = 1;
    uint64_t old_total = 0;
    uint64_t batched_total = 0;

    if (argc > 1) {
        loops = atoi(argv[1]);
    }
    if (loops <= 0) {
        loops = 1;
    }

    for (int i = 0; i < loops; i++) {
        uint64_t old_cycles = 0;
        uint64_t batched_cycles = 0;
        if (run_once(&old_cycles, &batched_cycles)) {
            return 1;
        }
        old_total += old_cycles;
        batched_total += batched_cycles;
    }

    printf("ec_dlog_weil_35 comparison loops: %d\n", loops);
    printf("  original takes %.2f %s\n", (double)old_total / loops, BENCH_UNITS);
    printf("  batched  takes %.2f %s\n", (double)batched_total / loops, BENCH_UNITS);

    return 0;
}
