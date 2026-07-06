#include "curve.h"
#include "fp648_vec.h"

#include <biextension.h>
#include <ec.h>
#include <ec_params.h>
#include <endomorphism_action.h>
#include <mp.h>
#include <torsion_constants.h>

#include <stdbool.h>
#include <stdio.h>
#include <string.h>

bool fp2_dlog_5e(digit_t *scal, const fp2_t *f, const fp2_t *g, int e);
bool fp2_dlog_3e(digit_t *scal, const fp2_t *f, const fp2_t *g, int e);
bool fp2_dlog_35(digit_t *scal, const fp2_t *f, const fp2_t *g);
bool fp2_dlog_5e_4x(digit_t *scal[4], const fp2_t f[4], const fp2_t *g, int e);
bool fp2_dlog_35_4x(digit_t *scal[4], const fp2_t f[4], const fp2_t *g);
bool fp2_dlog_5e_4x51(digit_t *scal[4], const fp2_51t f[4], const fp2_51t *g, int e);
bool fp2_dlog_35_4x51(digit_t *scal[4], const fp2_51t f[4], const fp2_51t *g);
unsigned fp2_is_one_mask_4x_packed(const fp8_51 *a);
unsigned fp2_is_one_mask_4x_packed_2p(const fp8_51 *a);
void fp2_pow3(fp2_t *a, const fp2_t *b);
void fp2_pow5(fp2_t *a, const fp2_t *b);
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
typedef void (*dlog_51_fn_t)(digit_t *scalarP1,
                             digit_t *scalarQ1,
                             digit_t *scalarP2,
                             digit_t *scalarQ2,
                             ec_basis_51t *PQ,
                             ec_basis_51t *basis,
                             ec_point_51t *curve);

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

static void
print_scalar_hex(const char *label, const digit_t *a)
{
    printf("%s=0x", label);
    for (int i = NWORDS_ORDER - 1; i >= 0; i--) {
        printf("%016lx", a[i]);
    }
    printf("\n");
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
pack_fp2_4x_local(fp8_51 *packed, const fp2_t a[4])
{
    fp2_51t a51[4];

    for (int i = 0; i < 4; i++) {
        mp_64to51(&a51[i].re, &a[i].re);
        mp_64to51(&a51[i].im, &a[i].im);
    }

    for (int i = 0; i < FP51_LIMBS; i++) {
        packed->limb[i] = _SET(a51[0].im[i], a51[0].re[i],
                               a51[1].im[i], a51[1].re[i],
                               a51[2].im[i], a51[2].re[i],
                               a51[3].im[i], a51[3].re[i]);
    }
}

static void
unpack_fp2_4x_local(fp2_t out[4], const fp8_51 *packed)
{
    fp2_51t out51[4];

    get_channel_8x1w(out51[0].re, packed, 6);
    get_channel_8x1w(out51[0].im, packed, 7);
    get_channel_8x1w(out51[1].re, packed, 4);
    get_channel_8x1w(out51[1].im, packed, 5);
    get_channel_8x1w(out51[2].re, packed, 2);
    get_channel_8x1w(out51[2].im, packed, 3);
    get_channel_8x1w(out51[3].re, packed, 0);
    get_channel_8x1w(out51[3].im, packed, 1);

    for (int i = 0; i < 4; i++) {
        mp_51to64(&out[i].re, &out51[i].re);
        mp_51to64(&out[i].im, &out51[i].im);
    }
}

static void
fp2_mul_red_4x_local(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    fp2_mul_4x2x1w(r, a, b);
    fp8_cond_sub_p(r, r);
}

static void
fp2_sqr_red_4x_local(fp8_51 *r, const fp8_51 *a)
{
    fp2_sqr_4x2x1w(r, a);
    fp8_cond_sub_p(r, r);
}

static void
fp2_pow3_4x_local(fp8_51 *r, const fp8_51 *a)
{
    fp8_51 tmp;

    fp2_sqr_red_4x_local(&tmp, a);
    fp2_mul_red_4x_local(r, &tmp, a);
}

static void
fp2_pow5_4x_local(fp8_51 *r, const fp8_51 *a)
{
    fp8_51 tmp;

    fp2_sqr_red_4x_local(&tmp, a);
    fp2_sqr_red_4x_local(&tmp, &tmp);
    fp2_mul_red_4x_local(r, &tmp, a);
}

static int
run_is_one_mask_4x_case(void)
{
    fp2_t values[4];
    fp8_51 packed;
    fp8_51 p_all;
    unsigned mask;

    fp2_set_one(&values[0]);
    fp2_copy(&values[1], &BASIS_C.P.x);
    fp2_set_one(&values[2]);
    fp2_copy(&values[3], &BASIS_C.Q.x);

    pack_fp2_4x_local(&packed, values);
    mask = fp2_is_one_mask_4x_packed(&packed);
    if (mask != 0x5) {
        printf("fp2_is_one_mask_4x result=FAIL canonical mask=0x%x\n", mask);
        return 0;
    }

    for (int i = 0; i < FP51_LIMBS; i++) {
        p_all.limb[i] = _SET(P51[i], P51[i],
                             P51[i], P51[i],
                             P51[i], P51[i],
                             P51[i], P51[i]);
    }
    mp8_add(&packed, &packed, &p_all);

    mask = fp2_is_one_mask_4x_packed(&packed);
    if (mask != 0x5) {
        printf("fp2_is_one_mask_4x result=FAIL noncanonical mask=0x%x\n", mask);
        return 0;
    }

    mask = fp2_is_one_mask_4x_packed_2p(&packed);
    if (mask != 0x5) {
        printf("fp2_is_one_mask_4x_2p result=FAIL noncanonical mask=0x%x\n", mask);
        return 0;
    }

    printf("fp2_is_one_mask_4x result=PASS\n");
    printf("fp2_is_one_mask_4x_2p result=PASS\n");
    return 1;
}

static int
run_direct_pow_chains_4x_case(void)
{
    static const digit_t exponents[4] = { 0, 1, 0, 1 };
    fp2_t g;
    fp2_t scalar3[4];
    fp2_t scalar5[4];
    fp8_51 vec3;
    fp8_51 vec5;

    make_composite_35_generator(&g);

    for (int i = 0; i < 4; i++) {
        digit_t exp[NWORDS_ORDER] = { 0 };

        exp[0] = exponents[i];
        fp2_pow_vartime(&scalar3[i], &g, exp, NWORDS_ORDER);
        fp2_copy(&scalar5[i], &scalar3[i]);
    }

    pack_fp2_4x_local(&vec3, scalar3);
    vec5 = vec3;

    for (int step = 0; step < POWER_OF_3; step++) {
        fp2_t got[4];

        for (int i = 0; i < 4; i++) {
            fp2_pow3(&scalar3[i], &scalar3[i]);
        }
        fp2_pow3_4x_local(&vec3, &vec3);
        unpack_fp2_4x_local(got, &vec3);

        for (int i = 0; i < 4; i++) {
            if (!fp2_is_equal(&got[i], &scalar3[i])) {
                printf("fp2_pow3_4x chain result=FAIL step=%d lane=%d\n", step + 1, i);
                return 0;
            }
        }
    }

    for (int step = 0; step < POWER_OF_5; step++) {
        fp2_t got[4];

        for (int i = 0; i < 4; i++) {
            fp2_pow5(&scalar5[i], &scalar5[i]);
        }
        fp2_pow5_4x_local(&vec5, &vec5);
        unpack_fp2_4x_local(got, &vec5);

        for (int i = 0; i < 4; i++) {
            if (!fp2_is_equal(&got[i], &scalar5[i])) {
                printf("fp2_pow5_4x chain result=FAIL step=%d lane=%d\n", step + 1, i);
                return 0;
            }
        }
    }

    printf("fp2_pow3_4x chain result=PASS\n");
    printf("fp2_pow5_4x chain result=PASS\n");
    return 1;
}

static int
run_root_inverse_case(void)
{
    fp2_t g;
    fp2_t inv;
    fp2_t conj;

    make_composite_35_generator(&g);
    fp2_copy(&inv, &g);
    fp2_inv(&inv);
    fp2_conj(&conj, &g);
    if (!fp2_is_equal(&inv, &conj)) {
        printf("fp2 root inverse result=FAIL\n");
        return 0;
    }

    for (int i = 0; i < POWER_OF_5; i++) {
        fp2_pow5(&g, &g);
    }
    fp2_copy(&inv, &g);
    fp2_inv(&inv);
    fp2_conj(&conj, &g);
    if (!fp2_is_equal(&inv, &conj)) {
        printf("fp2 root inverse after pow5 result=FAIL\n");
        return 0;
    }

    printf("fp2 root inverse result=PASS\n");
    return 1;
}

static int
run_direct_5e_4x_case(void)
{
    static const digit_t offsets[4] = { 7, 17, 103, 409 };
    fp2_t g;
    fp2_t f[4];
    digit_t expected[4][NWORDS_ORDER] = { 0 };
    digit_t got[4][NWORDS_ORDER] = { 0 };
    digit_t *got_ptr[4] = { got[0], got[1], got[2], got[3] };

    make_weil_generator(&g, &BASIS_C, FIVEpF, FIVEpF_bitlen);

    for (int i = 0; i < 4; i++) {
        digit_t exp[NWORDS_ORDER] = { 0 };

        set_order_minus_small(exp, FIVEpF, offsets[i]);
        fp2_pow_vartime(&f[i], &g, exp, NWORDS_ORDER);
        if (!fp2_dlog_5e(expected[i], &f[i], &g, POWER_OF_5)) {
            printf("scalar fp2_dlog_5e result=FAIL\n");
            return 0;
        }
    }

    if (!fp2_dlog_5e_4x(got_ptr, f, &g, POWER_OF_5)) {
        printf("fp2_dlog_5e_4x result=FAIL\n");
        return 0;
    }

    for (int i = 0; i < 4; i++) {
        if (!scalars_equal(got[i], expected[i])) {
            printf("fp2_dlog_5e_4x result=FAIL\n");
            print_scalar_hex("expected", expected[i]);
            print_scalar_hex("got", got[i]);
            return 0;
        }
    }

    printf("fp2_dlog_5e_4x result=PASS\n");
    return 1;
}

static int
run_direct_35_4x_case(void)
{
    static const digit_t offsets[4] = { 7, 17, 103, 409 };
    fp2_t g;
    fp2_t f[4];
    digit_t expected[4][NWORDS_ORDER] = { 0 };
    digit_t got[4][NWORDS_ORDER] = { 0 };
    digit_t *got_ptr[4] = { got[0], got[1], got[2], got[3] };

    make_composite_35_generator(&g);

    for (int i = 0; i < 4; i++) {
        digit_t exp[NWORDS_ORDER] = { 0 };
        fp2_t f3;
        fp2_t g3;
        digit_t a3[NWORDS_ORDER] = { 0 };

        set_order_minus_small(exp, THREE_FIVE_pF, offsets[i]);
        fp2_pow_vartime(&f[i], &g, exp, NWORDS_ORDER);
        fp2_copy(&f3, &f[i]);
        fp2_copy(&g3, &g);
        for (int j = 0; j < POWER_OF_5; j++) {
            fp2_pow5(&f3, &f3);
            fp2_pow5(&g3, &g3);
        }
        if (!fp2_dlog_3e(a3, &f3, &g3, POWER_OF_3)) {
            printf("scalar fp2_dlog_3e component result=FAIL lane=%d\n", i);
            return 0;
        }
        if (!fp2_dlog_35(expected[i], &f[i], &g)) {
            printf("scalar fp2_dlog_35 result=FAIL\n");
            return 0;
        }
    }

    if (!fp2_dlog_35_4x(got_ptr, f, &g)) {
        printf("fp2_dlog_35_4x result=FAIL\n");
        return 0;
    }

    for (int i = 0; i < 4; i++) {
        if (!scalars_equal(got[i], expected[i])) {
            printf("fp2_dlog_35_4x result=FAIL\n");
            print_scalar_hex("expected", expected[i]);
            print_scalar_hex("got", got[i]);
            return 0;
        }
    }

    printf("fp2_dlog_35_4x result=PASS\n");
    return 1;
}

static void
fp2_64to51_test_local(fp2_51t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}

static int
run_direct_51_4x_case(void)
{
    static const digit_t offsets[4] = { 7, 17, 103, 409 };
    fp2_t g5, g35;
    fp2_t f5[4], f35[4];
    fp2_51t g5_51, g35_51;
    fp2_51t f5_51[4], f35_51[4];
    digit_t expected5[4][NWORDS_ORDER] = { 0 };
    digit_t expected35[4][NWORDS_ORDER] = { 0 };
    digit_t got5[4][NWORDS_ORDER] = { 0 };
    digit_t got35[4][NWORDS_ORDER] = { 0 };
    digit_t *expected5_ptr[4] = { expected5[0], expected5[1], expected5[2], expected5[3] };
    digit_t *expected35_ptr[4] = { expected35[0], expected35[1], expected35[2], expected35[3] };
    digit_t *got5_ptr[4] = { got5[0], got5[1], got5[2], got5[3] };
    digit_t *got35_ptr[4] = { got35[0], got35[1], got35[2], got35[3] };

    make_weil_generator(&g5, &BASIS_C, FIVEpF, FIVEpF_bitlen);
    make_composite_35_generator(&g35);
    fp2_64to51_test_local(&g5_51, &g5);
    fp2_64to51_test_local(&g35_51, &g35);

    for (int i = 0; i < 4; i++) {
        digit_t exp5[NWORDS_ORDER] = { 0 };
        digit_t exp35[NWORDS_ORDER] = { 0 };

        set_order_minus_small(exp5, FIVEpF, offsets[i]);
        set_order_minus_small(exp35, THREE_FIVE_pF, offsets[i]);
        fp2_pow_vartime(&f5[i], &g5, exp5, NWORDS_ORDER);
        fp2_pow_vartime(&f35[i], &g35, exp35, NWORDS_ORDER);
        fp2_64to51_test_local(&f5_51[i], &f5[i]);
        fp2_64to51_test_local(&f35_51[i], &f35[i]);
    }

    if (!fp2_dlog_5e_4x(expected5_ptr, f5, &g5, POWER_OF_5) ||
        !fp2_dlog_5e_4x51(got5_ptr, f5_51, &g5_51, POWER_OF_5)) {
        printf("fp2_dlog_5e_4x51 result=FAIL\n");
        return 0;
    }
    if (!fp2_dlog_35_4x(expected35_ptr, f35, &g35) ||
        !fp2_dlog_35_4x51(got35_ptr, f35_51, &g35_51)) {
        printf("fp2_dlog_35_4x51 result=FAIL\n");
        return 0;
    }

    for (int i = 0; i < 4; i++) {
        if (!scalars_equal(got5[i], expected5[i])) {
            printf("fp2_dlog_5e_4x51 result=FAIL\n");
            print_scalar_hex("expected", expected5[i]);
            print_scalar_hex("got", got5[i]);
            return 0;
        }
        if (!scalars_equal(got35[i], expected35[i])) {
            printf("fp2_dlog_35_4x51 result=FAIL\n");
            print_scalar_hex("expected", expected35[i]);
            print_scalar_hex("got", got35[i]);
            return 0;
        }
    }

    printf("fp2_dlog_5e_4x51 result=PASS\n");
    printf("fp2_dlog_35_4x51 result=PASS\n");
    return 1;
}

static void
make_dlog_input(ec_basis_t *PQ, ec_basis_t *basis, ec_curve_t *curve, const ec_basis_t *source, const digit_t *order)
{
    digit_t p1[NWORDS_ORDER];
    digit_t q1[NWORDS_ORDER];
    digit_t p2[NWORDS_ORDER];
    digit_t q2[NWORDS_ORDER];
    digit_t pmq_p[NWORDS_ORDER];
    digit_t pmq_q[NWORDS_ORDER];

    *curve = CURVE_E0;
    *PQ = *source;

    set_order_minus_small(p1, order, 7);
    set_order_minus_small(q1, order, 17);
    set_order_minus_small(p2, order, 103);
    set_order_minus_small(q2, order, 409);
    scalar_mod_sub(pmq_p, p1, p2, order);
    scalar_mod_sub(pmq_q, q1, q2, order);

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

    make_dlog_input(&scalar_pq,
                    &scalar_basis,
                    &scalar_curve,
                    source,
                    source == &BASIS_C ? FIVEpF : THREE_FIVE_pF);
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
        print_scalar_hex("scalar_p1", scalar_p1);
        print_scalar_hex("parallel_p1", parallel_p1);
        print_scalar_hex("scalar_q1", scalar_q1);
        print_scalar_hex("parallel_q1", parallel_q1);
        print_scalar_hex("scalar_p2", scalar_p2);
        print_scalar_hex("parallel_p2", parallel_p2);
        print_scalar_hex("scalar_q2", scalar_q2);
        print_scalar_hex("parallel_q2", parallel_q2);
        return 0;
    }

    printf("%s result=PASS\n", label);
    return 1;
}

static void
ec_basis_64to51_local(ec_basis_51t *dst, const ec_basis_t *src)
{
    ec64to51(&dst->P, &src->P);
    ec64to51(&dst->Q, &src->Q);
    ec64to51(&dst->PmQ, &src->PmQ);
}

static void
curve_64to51_local(ec_point_51t *dst, const ec_curve_t *src)
{
    mp_64to51(&dst->X.re, &src->A.re);
    mp_64to51(&dst->X.im, &src->A.im);
    mp_64to51(&dst->Z.re, &src->C.re);
    mp_64to51(&dst->Z.im, &src->C.im);
}

static void
dirty_fp2_51_raw(fp2_51t *x)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        x->re[i] += P51[i];
        x->im[i] += P51[i];
    }
}

static void
dirty_point_51_raw(ec_point_51t *P)
{
    dirty_fp2_51_raw(&P->X);
    dirty_fp2_51_raw(&P->Z);
}

static void
dirty_basis_51_raw(ec_basis_51t *basis)
{
    dirty_point_51_raw(&basis->P);
    dirty_point_51_raw(&basis->Q);
    dirty_point_51_raw(&basis->PmQ);
}

static int
run_pairing_51_case(const char *label,
                    const ec_basis_t *source,
                    dlog_fn_t parallel_fn,
                    dlog_51_fn_t parallel_51_fn,
                    int dirty_raw)
{
    digit_t baseline_p1[NWORDS_ORDER] = { 0 };
    digit_t baseline_q1[NWORDS_ORDER] = { 0 };
    digit_t baseline_p2[NWORDS_ORDER] = { 0 };
    digit_t baseline_q2[NWORDS_ORDER] = { 0 };
    digit_t got_p1[NWORDS_ORDER] = { 0 };
    digit_t got_q1[NWORDS_ORDER] = { 0 };
    digit_t got_p2[NWORDS_ORDER] = { 0 };
    digit_t got_q2[NWORDS_ORDER] = { 0 };
    ec_basis_t pq;
    ec_basis_t basis;
    ec_curve_t curve;
    ec_basis_t baseline_pq;
    ec_basis_t baseline_basis;
    ec_curve_t baseline_curve;
    ec_basis_51t pq51;
    ec_basis_51t basis51;
    ec_point_51t curve51;

    make_dlog_input(&pq,
                    &basis,
                    &curve,
                    source,
                    source == &BASIS_C ? FIVEpF : THREE_FIVE_pF);
    baseline_pq = pq;
    baseline_basis = basis;
    baseline_curve = curve;

    parallel_fn(baseline_p1,
                baseline_q1,
                baseline_p2,
                baseline_q2,
                &baseline_pq,
                &baseline_basis,
                &baseline_curve);

    ec_basis_64to51_local(&pq51, &pq);
    ec_basis_64to51_local(&basis51, &basis);
    curve_64to51_local(&curve51, &curve);
    if (dirty_raw) {
        dirty_basis_51_raw(&pq51);
        dirty_basis_51_raw(&basis51);
        dirty_point_51_raw(&curve51);
    }
    parallel_51_fn(got_p1, got_q1, got_p2, got_q2, &pq51, &basis51, &curve51);

    if (!scalars_equal(baseline_p1, got_p1) ||
        !scalars_equal(baseline_q1, got_q1) ||
        !scalars_equal(baseline_p2, got_p2) ||
        !scalars_equal(baseline_q2, got_q2)) {
        printf("%s result=FAIL\n", label);
        print_scalar_hex("baseline_p1", baseline_p1);
        print_scalar_hex("got_p1", got_p1);
        print_scalar_hex("baseline_q1", baseline_q1);
        print_scalar_hex("got_q1", got_q1);
        print_scalar_hex("baseline_p2", baseline_p2);
        print_scalar_hex("got_p2", got_p2);
        print_scalar_hex("baseline_q2", baseline_q2);
        print_scalar_hex("got_q2", got_q2);
        return 0;
    }

    printf("%s result=PASS\n", label);
    return 1;
}

int
main(void)
{
    int ok = 1;

    ok &= run_is_one_mask_4x_case();
    ok &= run_root_inverse_case();
    ok &= run_direct_pow_chains_4x_case();
    ok &= run_direct_5e_4x_case();
    ok &= run_direct_35_4x_case();
    ok &= run_direct_51_4x_case();
    ok &= run_case("ec_dlog_weil_5_pairing_parallel",
                   &BASIS_C,
                   ec_dlog_weil_5,
                   ec_dlog_weil_5_pairing_parallel);
    ok &= run_case("ec_dlog_weil_35_pairing_parallel",
                   &BASIS_CHALLENGE,
                   ec_dlog_weil_35,
                   ec_dlog_weil_35_pairing_parallel);
    ok &= run_pairing_51_case("ec_dlog_weil_5_pairing_parallel_51",
                              &BASIS_C,
                              ec_dlog_weil_5_pairing_parallel,
                              ec_dlog_weil_5_pairing_parallel_51,
                              0);
    ok &= run_pairing_51_case("ec_dlog_weil_35_pairing_parallel_51",
                              &BASIS_CHALLENGE,
                              ec_dlog_weil_35_pairing_parallel,
                              ec_dlog_weil_35_pairing_parallel_51,
                              0);
    ok &= run_pairing_51_case("ec_dlog_weil_35_pairing_parallel_51_dirty_raw",
                              &BASIS_CHALLENGE,
                              ec_dlog_weil_35_pairing_parallel,
                              ec_dlog_weil_35_pairing_parallel_51,
                              1);

    return ok ? 0 : 1;
}
