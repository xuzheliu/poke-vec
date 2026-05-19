#include <curve_extras.h>
#include <ec_params.h>
#include <endomorphism_action.h>
#include <stdio.h>
#include <string.h>

static void
set_scalar(digit_t *scalar, digit_t value)
{
    memset(scalar, 0, NWORDS_ORDER * sizeof(digit_t));
    scalar[0] = value;
}

static void
scalar_add_one(digit_t *out, const digit_t *in, int nwords)
{
    digit_t carry = 1;

    memcpy(out, in, (size_t)nwords * sizeof(digit_t));
    for (int i = 0; i < nwords && carry != 0; i++) {
        digit_t next = out[i] + carry;
        carry = next < out[i];
        out[i] = next;
    }
}

static int
check_case(const char *label, const digit_t *k, int nwords)
{
    ec_curve_t curve = CURVE_E0;
    ec_basis_t basis = BASIS_EVEN;
    ec_point_t got_kP;
    ec_point_t got_k1P;
    ec_point_t expected_kP;
    ec_point_t expected_k1P;
    digit_t k1[NWORDS_ORDER] = { 0 };

    scalar_add_one(k1, k, nwords);

    xMULv3(&got_kP, &got_k1P, &basis.P, k, nwords, &curve);
    xMUL(&expected_kP, &basis.P, k, &curve);
    xMUL(&expected_k1P, &basis.P, k1, &curve);

    if (!ec_is_equal(&got_kP, &expected_kP) || !ec_is_equal(&got_k1P, &expected_k1P)) {
        printf("%s: xMULv3 mismatch\n", label);
        return 1;
    }

    return 0;
}

static int
check_lift_case(const char *label, digit_t value)
{
    ec_curve_t curve = CURVE_E0;
    ec_basis_t basis = BASIS_EVEN;
    ec_point_t base_x = basis.P;
    ec_point_t got_x;
    ec_point_t got_next_x;
    jac_point_t base;
    jac_point_t got;
    jac_point_t expected;
    digit_t scalar[NWORDS_ORDER] = { 0 };

    lift_point(&base, &base_x, &curve);
    set_scalar(scalar, value);

    xMULv3(&got_x, &got_next_x, &base_x, scalar, NWORDS_ORDER, &curve);
    lift_point_from_y_and_next(&got, &base.x, &base.y, &got_x, &got_next_x, &curve);
    MUL_generic(&expected, &base, scalar, NWORDS_ORDER, &curve);

    if (!is_jac_equal(&got, &expected)) {
        printf("%s: lift_point_from_y_and_next mismatch\n", label);
        return 1;
    }

    return 0;
}

int
main(void)
{
    int failed = 0;
    digit_t scalar[NWORDS_ORDER] = { 0 };

    set_scalar(scalar, 0);
    failed |= check_case("zero", scalar, NWORDS_ORDER);

    set_scalar(scalar, 7);
    failed |= check_case("small", scalar, NWORDS_ORDER);

    memset(scalar, 0, sizeof(scalar));
    scalar[0] = (digit_t)-1;
    failed |= check_case("carry", scalar, NWORDS_ORDER);

    failed |= check_lift_case("lift-one", 1);
    failed |= check_lift_case("lift-small", 7);

    if (failed == 0) {
        printf("xMULv3: PASS\n");
    }

    return failed;
}
