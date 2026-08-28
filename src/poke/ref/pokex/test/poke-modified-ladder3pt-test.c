#include <curve_extras.h>
#include <ec.h>
#include <endomorphism_action.h>
#include <poke.h>
#include <poke_modified.h>
#include <torsion_constants.h>

#include <stdint.h>
#include <stdio.h>
#include <string.h>

static int
points_are_equal(const ec_point_t *left, const ec_point_t *right)
{
    if (ec_is_zero(left) || ec_is_zero(right)) {
        return ec_is_zero(left) && ec_is_zero(right);
    }
    return ec_is_equal(left, right);
}

static void
mask_to_three_power_bits(digit_t scalar[NWORDS_ORDER])
{
    const size_t word = THREEpF_bitlen >> LOG2RADIX;
    const size_t remaining = THREEpF_bitlen & (RADIX - 1);

    if (remaining != 0) {
        scalar[word] &= (((digit_t)1 << remaining) - 1);
    }
    for (size_t i = word + (remaining != 0); i < NWORDS_ORDER; i++) {
        scalar[i] = 0;
    }
}

static int
check_against_biscalar(const digit_t scalar[NWORDS_ORDER],
                       size_t case_index,
                       const ec_curve_t *curve,
                       const ec_basis_t *basis)
{
    const digit_t one[NWORDS_ORDER] = { 1 };
    ec_point_t expected, actual;

    if (!ec_biscalar_mul_bounded(&expected,
                                 curve,
                                 one,
                                 scalar,
                                 basis,
                                 THREEpF_bitlen)) {
        fprintf(stderr, "bounded biscalar oracle failed for case %zu\n",
                case_index);
        return 0;
    }
    poke_modified_ladder3pt(&actual,
                            scalar,
                            THREEpF_bitlen,
                            &basis->P,
                            &basis->Q,
                            &basis->PmQ,
                            curve);
    if (!points_are_equal(&actual, &expected)) {
        fprintf(stderr,
                "modified ladder3pt disagrees with [1]P+[m]Q for case %zu\n",
                case_index);
        return 0;
    }
    return 1;
}

int
main(void)
{
    digit_t cases[3][NWORDS_ORDER] = { { 0 } };
    digit_t low[NWORDS_ORDER] = { 0 };
    digit_t high[NWORDS_ORDER] = { 0 };
    ec_curve_t curve = CURVE_E0;
    ec_point_t low_result, high_result;
    poke_sk_t sk;
    poke_pk_t pk;

    cases[0][0] = 1;
    for (size_t i = 0; i < NWORDS_ORDER; i++) {
        cases[1][i] = (digit_t)(UINT64_C(0x9e3779b97f4a7c15) *
                               (uint64_t)(i + 1));
    }
    mask_to_three_power_bits(cases[1]);
    cases[2][0] = 5;
    cases[2][(THREEpF_bitlen - 1) >> LOG2RADIX] |=
        (digit_t)1 << ((THREEpF_bitlen - 1) & (RADIX - 1));

    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        if (!check_against_biscalar(cases[i],
                                    i,
                                    &curve,
                                    &BASIS_THREE)) {
            return 1;
        }
    }

    if (!keygen(&sk, &pk)) {
        fprintf(stderr, "keygen failed for nonzero-A ladder3pt case\n");
        return 1;
    }
    if (fp2_is_zero(&pk.EA.A)) {
        fprintf(stderr, "generated ladder3pt test curve has A=0\n");
        return 1;
    }
    if (!check_against_biscalar(cases[1], 3, &pk.EA, &pk.PQ3)) {
        return 1;
    }

    low[0] = 7;
    memcpy(high, low, sizeof(high));
    high[THREEpF_bitlen >> LOG2RADIX] |=
        (digit_t)1 << (THREEpF_bitlen & (RADIX - 1));
    poke_modified_ladder3pt(&low_result,
                            low,
                            THREEpF_bitlen,
                            &BASIS_THREE.P,
                            &BASIS_THREE.Q,
                            &BASIS_THREE.PmQ,
                            &curve);
    poke_modified_ladder3pt(&high_result,
                            high,
                            THREEpF_bitlen,
                            &BASIS_THREE.P,
                            &BASIS_THREE.Q,
                            &BASIS_THREE.PmQ,
                            &curve);
    if (!points_are_equal(&low_result, &high_result)) {
        fprintf(stderr, "modified ladder3pt read bits above scalar_bits\n");
        return 1;
    }

    printf("modified bounded ladder3pt equivalence: PASS (%u bits)\n",
           (unsigned)THREEpF_bitlen);
    return 0;
}
