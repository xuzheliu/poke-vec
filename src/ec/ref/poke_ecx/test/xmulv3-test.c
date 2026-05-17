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

    if (failed == 0) {
        printf("xMULv3: PASS\n");
    }

    return failed;
}
