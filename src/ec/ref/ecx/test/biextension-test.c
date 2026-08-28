
#include <tutil.h>
#include <ec_params.h>
#include "ec.h"
#include "fp.h"
#include "intbig.h"
#include <stdio.h>
#include <curve_extras.h>
#include <biextension.h>
#include <endomorphism_action.h>
#include <torsion_constants.h>

int
compare_words(digit_t *a, digit_t *b, unsigned int nwords)
{ // Comparing "nword" elements, a=b? : (1) a>b, (0) a=b, (-1) a<b
  // SECURITY NOTE: this function does not have constant-time execution. TO BE USED FOR TESTING
  // ONLY.
    int i;

    for (i = nwords - 1; i >= 0; i--) {
        if (a[i] > b[i])
            return 1;
        else if (a[i] < b[i])
            return -1;
    }

    return 0;
}

static int
reduced_tate_bilinearity_test(void)
{
    ec_curve_t curve = CURVE_E0;
    ec_basis_t basis;
    ec_point_t curve_ac;
    ec_point_t curve_a24;
    ec_point_t twice_p;
    ec_point_t twice_q;
    ec_point_t twice_p_minus_q;
    ec_point_t p_minus_twice_q;
    ec_point_t p;
    ec_point_t q;
    ec_point_t p_minus_q;
    jac_point_t affine_p;
    jac_point_t affine_q;
    jac_point_t affine_twice_p;
    jac_point_t affine_twice_q;
    jac_point_t difference;
    fp2_t pairing;
    fp2_t pairing_twice_first;
    fp2_t pairing_twice_second;
    fp2_t pairing_squared;
    fp2_t order_check;

    fp2_copy(&curve_ac.x, &curve.A);
    fp2_copy(&curve_ac.z, &curve.C);
    A24_from_AC(&curve_a24, &curve_ac);
    ec_curve_to_basis_35(&basis, &curve);
    lift_basis(&affine_p, &affine_q, &basis, &curve);

    DBL(&affine_twice_p, &affine_p, &curve);
    jac_to_xz(&twice_p, &affine_twice_p);
    DBL(&affine_twice_q, &affine_q, &curve);
    jac_to_xz(&twice_q, &affine_twice_q);
    jac_neg(&difference, &affine_q);
    ADD(&difference, &difference, &affine_twice_p, &curve);
    jac_to_xz(&twice_p_minus_q, &difference);
    jac_neg(&difference, &affine_twice_q);
    ADD(&difference, &difference, &affine_p, &curve);
    jac_to_xz(&p_minus_twice_q, &difference);

    copy_point(&p, &basis.P);
    copy_point(&q, &basis.Q);
    copy_point(&p_minus_q, &basis.PmQ);
    tate_odd(&pairing,
             THREE_FIVE_pF,
             THREE_FIVE_bitlen,
             &p,
             &q,
             &p_minus_q,
             &curve_a24);
    fp2_pow_vartime(&order_check,
                    &pairing,
                    THREE_FIVE_pF,
                    (THREE_FIVE_bitlen + RADIX - 1) / RADIX);
    copy_point(&p, &twice_p);
    copy_point(&q, &basis.Q);
    copy_point(&p_minus_q, &twice_p_minus_q);
    tate_odd(&pairing_twice_first,
             THREE_FIVE_pF,
             THREE_FIVE_bitlen,
             &p,
             &q,
             &p_minus_q,
             &curve_a24);
    copy_point(&p, &basis.P);
    copy_point(&q, &twice_q);
    copy_point(&p_minus_q, &p_minus_twice_q);
    tate_odd(&pairing_twice_second,
             THREE_FIVE_pF,
             THREE_FIVE_bitlen,
             &p,
             &q,
             &p_minus_q,
             &curve_a24);
    fp2_sqr(&pairing_squared, &pairing);

    if (!fp2_is_one(&order_check) ||
        !fp2_is_equal(&pairing_squared, &pairing_twice_first) ||
        !fp2_is_equal(&pairing_squared, &pairing_twice_second)) {
        printf("reduced_tate_bilinearity_test failed\n");
        return 1;
    }
    return 0;
}

int dlog_2_test() {
    ec_curve_t E0 = CURVE_E0;
    ec_basis_t even_basis = BASIS_EVEN;
    ibz_t a, b, c, d;
    digit_t x[NWORDS_ORDER] = {0}, y[NWORDS_ORDER] = {0};
    ibz_init(&a); ibz_init(&b);
    ibz_init(&c); ibz_init(&d);
    ibz_rand_interval(&a, &ibz_const_zero, &TORSION_PLUS_2POWER);
    ibz_rand_interval(&b, &ibz_const_zero, &TORSION_PLUS_2POWER);

    ibz_to_digits(x, &a);
    ibz_to_digits(y, &b);

    ibz_copy_digits(&a, x, NWORDS_ORDER);
    ibz_copy_digits(&b, y, NWORDS_ORDER);

    ec_point_t R = {0}, S = {0};
    digit_t z[NWORDS_ORDER] = {0}, w[NWORDS_ORDER] = {0};
    ec_biscalar_mul(&R, &E0, x, y, &even_basis);

    ec_dlog_2(z ,w, &even_basis, &R, &E0);
    ec_biscalar_mul(&S, &E0, z, w, &even_basis);
    
    if (!is_point_equal(&S, &R)) {
        point_print("R : ", R);
        point_print("S : ", S);
        printf("dlog_2_test failed\n");
        return 1;
    }

    ibz_finalize(&a); ibz_finalize(&b);
    return 0;
}

int dlog_3_test() {
    ec_curve_t E0 = CURVE_E0;
    ec_basis_t three_basis = BASIS_THREE;
    ibz_t a, b, c, d;
    digit_t x[NWORDS_ORDER] = {0}, y[NWORDS_ORDER] = {0};
    ibz_init(&a); ibz_init(&b);
    ibz_init(&c); ibz_init(&d);
    ibz_rand_interval(&a, &ibz_const_zero, &TORSION_PLUS_3POWER);
    ibz_rand_interval(&b, &ibz_const_zero, &TORSION_PLUS_3POWER);
    // ibz_set(&a, 1);
    // ibz_set(&b, 1);

    ibz_to_digits(x, &a);
    ibz_to_digits(y, &b);

    ibz_copy_digits(&a, x, NWORDS_ORDER);
    ibz_copy_digits(&b, y, NWORDS_ORDER);

    ec_point_t R = {0}, S = {0};
    digit_t z[NWORDS_ORDER] = {0}, w[NWORDS_ORDER] = {0};
    ec_biscalar_mul(&R, &E0, x, y, &three_basis);

    ec_dlog_3(z ,w, &three_basis, &R, &E0);
    ec_biscalar_mul(&S, &E0, z, w, &three_basis);
    
    if (!is_point_equal(&S, &R)) {
        // point_print("R : ", R);
        // point_print("S : ", S);
        ibz_copy_digits(&c, z, NWORDS_ORDER);
        ibz_copy_digits(&d, w, NWORDS_ORDER);
        gmp_printf("x, y: %Zx, %Zx\n", a, b);
        gmp_printf("z, w: %Zx, %Zx\n", c, d);

        printf("dlog_3_test failed\n");
        return 1;
    }

    ibz_finalize(&a); ibz_finalize(&b);
    return 0;
}

int dlog_5_test() {
    ec_curve_t E0 = CURVE_E0;
    // ec_curve_t E0 = {{{0x3940dda05af233c7, 0xe0c71dc8daee1591, 0x35e393cf98c157e9, 0xd2252bee0da49865, 0xcc4a01728e08dada, 0xbffac66fba663d66, 0x000003c75e8d09a6}, {0x9a8b8a94847e2c26, 0x58fdcc22f9ad5a13, 0x195169d7cd6ca624, 0xbd48d79e4afd5257, 0xa8c29a3da26b5655, 0x982604249a9ddd98, 0x00004b889895687f}}, {{0x1}}};

    ec_basis_t five_basis = BASIS_C;
    ibz_t a, b, c, d;
    digit_t x[NWORDS_ORDER] = {0}, y[NWORDS_ORDER] = {0};
    ibz_init(&a); ibz_init(&b);
    ibz_init(&c); ibz_init(&d);
    ibz_rand_interval(&a, &ibz_const_zero, &TORSION_PLUS_CPOWER);
    ibz_rand_interval(&b, &ibz_const_zero, &TORSION_PLUS_CPOWER);

    ibz_to_digits(x, &a);
    ibz_to_digits(y, &b);

    ibz_copy_digits(&a, x, NWORDS_ORDER);
    ibz_copy_digits(&b, y, NWORDS_ORDER);

    ec_point_t R = {0}, S = {0};
    digit_t z[NWORDS_ORDER] = {0}, w[NWORDS_ORDER] = {0};
    ec_biscalar_mul(&R, &E0, x, y, &five_basis);

    ec_dlog_5(z ,w, &five_basis, &R, &E0);
    ec_biscalar_mul(&S, &E0, z, w, &five_basis);
    
    if (!is_point_equal(&S, &R)) {
        point_print("R : ", R);
        point_print("five_basis.P : ", five_basis.P);
        point_print("five_basis.Q : ", five_basis.Q);
        ibz_copy_digits(&c, z, NWORDS_ORDER);
        ibz_copy_digits(&d, w, NWORDS_ORDER);
        curve_print("E0 : ", E0);
        gmp_printf("x, y: %Zx, %Zx\n", a, b);
        gmp_printf("z, w: %Zx, %Zx\n", c, d);

        printf("dlog_5_test failed\n");
        return 1;
    }

    ibz_finalize(&a); ibz_finalize(&b);
    return 0;
}

int main (int argc, char* argv[]) {
    int test_num = 1;
    if (argc > 1) {
        test_num = atoi(argv[1]);
    }
    for (int i = 0; i < test_num; i++){
        if (reduced_tate_bilinearity_test())
            return 1;
    }
    for (int i = 0; i < test_num; i++){
        if (dlog_2_test())
            return 1;
    }

    for (int i = 0; i < test_num; i++){
        if (dlog_3_test())
            return 1;
    }

    for (int i = 0; i < test_num; i++){
        if (dlog_5_test())
            return 1;
    }
    return 0;
}
