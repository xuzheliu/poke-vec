#include <biextension.h>
#include <ec.h>
#include <ec_params.h>
#include <endomorphism_action.h>
#include <torsion_constants.h>

#include <stdio.h>
#include <string.h>


typedef void (*dlog_fn_t)(digit_t *scalarP1,
                          digit_t *scalarQ1,
                          digit_t *scalarP2,
                          digit_t *scalarQ2,
                          ec_basis_t *PQ,
                          ec_basis_t *basis,
                          ec_curve_t *curve);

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
make_dlog_input(ec_basis_t *PQ, ec_basis_t *basis, ec_curve_t *curve, const ec_basis_t *source)
{
    digit_t p1[NWORDS_ORDER];
    digit_t q1[NWORDS_ORDER];
    digit_t p2[NWORDS_ORDER];
    digit_t q2[NWORDS_ORDER];
    digit_t pmq_p[NWORDS_ORDER];
    digit_t pmq_q[NWORDS_ORDER];

    *curve = CURVE_E0;
    *PQ = *source;

    set_small_scalar(p1, 2);
    set_small_scalar(q1, 1);
    set_small_scalar(p2, 1);
    set_small_scalar(q2, 1);
    set_small_scalar(pmq_p, 1);
    set_small_scalar(pmq_q, 0);

    ec_biscalar_mul(&basis->P, curve, p1, q1, PQ);
    ec_biscalar_mul(&basis->Q, curve, p2, q2, PQ);
    ec_biscalar_mul(&basis->PmQ, curve, pmq_p, pmq_q, PQ);
}

static int
run_case(const char *label, const ec_basis_t *source, dlog_fn_t scalar_fn, dlog_fn_t parallel_fn)
{
    digit_t scalar_p1[NWORDS_ORDER] = { 0 };
    digit_t scalar_q1[NWORDS_ORDER] = { 0 };
    digit_t scalar_p2[NWORDS_ORDER] = { 0 };
    digit_t scalar_q2[NWORDS_ORDER] = { 0 };
    digit_t parallel_p1[NWORDS_ORDER] = { 0 };
    digit_t parallel_q1[NWORDS_ORDER] = { 0 };
    digit_t parallel_p2[NWORDS_ORDER] = { 0 };
    digit_t parallel_q2[NWORDS_ORDER] = { 0 };
    ec_basis_t scalar_pq;
    ec_basis_t scalar_basis;
    ec_curve_t scalar_curve;
    ec_basis_t parallel_pq;
    ec_basis_t parallel_basis;
    ec_curve_t parallel_curve;

    make_dlog_input(&scalar_pq, &scalar_basis, &scalar_curve, source);
    parallel_pq = scalar_pq;
    parallel_basis = scalar_basis;
    parallel_curve = scalar_curve;

    scalar_fn(scalar_p1, scalar_q1, scalar_p2, scalar_q2, &scalar_pq, &scalar_basis, &scalar_curve);
    parallel_fn(parallel_p1, parallel_q1, parallel_p2, parallel_q2, &parallel_pq, &parallel_basis, &parallel_curve);

    if (!scalars_equal(scalar_p1, parallel_p1) ||
        !scalars_equal(scalar_q1, parallel_q1) ||
        !scalars_equal(scalar_p2, parallel_p2) ||
        !scalars_equal(scalar_q2, parallel_q2)) {
        printf("%s result=FAIL\n", label);
        return 0;
    }

    printf("%s result=PASS\n", label);
    return 1;
}

int
main(void)
{
    int ok = 1;

    ok &= run_case("ec_dlog_weil_5_pairing_parallel",
                   &BASIS_C,
                   ec_dlog_weil_5,
                   ec_dlog_weil_5_pairing_parallel);
    ok &= run_case("ec_dlog_weil_35_pairing_parallel",
                   &BASIS_CHALLENGE,
                   ec_dlog_weil_35,
                   ec_dlog_weil_35_pairing_parallel);

    return ok ? 0 : 1;
}
