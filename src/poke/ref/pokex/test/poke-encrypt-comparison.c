#include "poke-encrypt-comparison.h"

#include <stdio.h>
#include <string.h>

#include <endomorphism_action.h>
#include <torsion_constants.h>

const char *const poke_encrypt_stage_names[POKE_ENCRYPT_STAGE_COUNT] = {
    [POKE_ENCRYPT_STAGE_RAND_INPUTS] = "RAND_INPUTS",
    [POKE_ENCRYPT_STAGE_CONVERSION_ROUNDTRIP] = "CONVERSION_ROUNDTRIP",
    [POKE_ENCRYPT_STAGE_KERNEL_E0] = "KERNEL_E0",
    [POKE_ENCRYPT_STAGE_KERNEL_EA] = "KERNEL_EA",
    [POKE_ENCRYPT_STAGE_ISOG_EB_CURVE] = "ISOG_EB_CURVE",
    [POKE_ENCRYPT_STAGE_ISOG_EAB_CURVE] = "ISOG_EAB_CURVE",
    [POKE_ENCRYPT_STAGE_ISOG_EB_POINTS] = "ISOG_EB_POINTS",
    [POKE_ENCRYPT_STAGE_ISOG_EAB_POINTS] = "ISOG_EAB_POINTS",
    [POKE_ENCRYPT_STAGE_XMUL_EB_PQ2] = "XMUL_EB_PQ2",
    [POKE_ENCRYPT_STAGE_XMUL_EAB_PQ2] = "XMUL_EAB_PQ2",
    [POKE_ENCRYPT_STAGE_PAQ_EB] = "PAQ_EB",
    [POKE_ENCRYPT_STAGE_PAQ_EAB] = "PAQ_EAB",
    [POKE_ENCRYPT_STAGE_TAIL_R0] = "TAIL_R0",
    [POKE_ENCRYPT_STAGE_TAIL_R1] = "TAIL_R1",
    [POKE_ENCRYPT_STAGE_TAIL_R2] = "TAIL_R2",
    [POKE_ENCRYPT_STAGE_TAIL_R3] = "TAIL_R3",
    [POKE_ENCRYPT_STAGE_TAIL_R4] = "TAIL_R4",
    [POKE_ENCRYPT_STAGE_TAIL_R5] = "TAIL_R5",
    [POKE_ENCRYPT_STAGE_TAIL_R6] = "TAIL_R6",
    [POKE_ENCRYPT_STAGE_TAIL_R7] = "TAIL_R7",
    [POKE_ENCRYPT_STAGE_CT_FIELD_EB] = "CT_FIELD_EB",
    [POKE_ENCRYPT_STAGE_CT_FIELD_EAB] = "CT_FIELD_EAB",
    [POKE_ENCRYPT_STAGE_HASH_INPUT] = "HASH_INPUT",
    [POKE_ENCRYPT_STAGE_DECRYPT_PREP] = "DECRYPT_PREP",
    [POKE_ENCRYPT_STAGE_DIM2_EVAL] = "DIM2_EVAL",
};

const char *
poke_encrypt_stage_name(poke_encrypt_stage_t stage)
{
    if (stage < 0 || stage >= POKE_ENCRYPT_STAGE_COUNT) {
        return "UNKNOWN_STAGE";
    }
    return poke_encrypt_stage_names[stage];
}

void
poke_encrypt_point52_to64_canonical(ec_point_t *dst, const ec_point_52t *src)
{
    ec52to64(dst, src);
}

void
poke_encrypt_curve_a24_52_to64_canonical(ec_curve_t *dst, const ec_point_52t *a24_src)
{
    ec_point_t a24_64;
    poke_encrypt_point52_to64_canonical(&a24_64, a24_src);
    A24_to_AC(dst, &a24_64);
    fp2_copy(&dst->A24.x, &a24_64.x);
    fp2_copy(&dst->A24.z, &a24_64.z);
    dst->is_A24_computed_and_normalized = true;
}

int
poke_encrypt_projective_point_equal(const ec_point_t *a, const ec_point_t *b)
{
    int a_zero = fp2_is_zero(&a->x) && fp2_is_zero(&a->z);
    int b_zero = fp2_is_zero(&b->x) && fp2_is_zero(&b->z);
    fp2_t lhs;
    fp2_t rhs;

    if (a_zero || b_zero) {
        return a_zero && b_zero;
    }

    fp2_mul(&lhs, &a->x, &b->z);
    fp2_mul(&rhs, &b->x, &a->z);
    fp2_sub(&lhs, &lhs, &rhs);
    return fp2_is_zero(&lhs);
}

int
poke_encrypt_curve_equal(const ec_curve_t *a, const ec_curve_t *b)
{
    int a_zero = fp2_is_zero(&a->A) && fp2_is_zero(&a->C);
    int b_zero = fp2_is_zero(&b->A) && fp2_is_zero(&b->C);
    fp2_t lhs;
    fp2_t rhs;

    if (a_zero || b_zero) {
        return a_zero && b_zero;
    }

    fp2_mul(&lhs, &a->A, &b->C);
    fp2_mul(&rhs, &b->A, &a->C);
    fp2_sub(&lhs, &lhs, &rhs);
    return fp2_is_zero(&lhs);
}

int
poke_encrypt_conversion_roundtrip_self_test(void)
{
    ec_point_t point_start;
    ec_point_52t point_52;
    ec_point_t point_recovered;
    ec_point_t point_perturbed;
    ec_point_52t a24_52;
    ec_point_52t a24_52_perturbed;
    ec_curve_t curve_ref;
    ec_curve_t curve_recovered;
    ec_curve_t curve_perturbed;
    int canonical_point_ok;
    int canonical_point_rejects_perturb;
    int curve_ok;
    int curve_rejects_perturb;

    memset(&curve_recovered, 0, sizeof(curve_recovered));
    memset(&curve_perturbed, 0, sizeof(curve_perturbed));
    memset(&curve_ref, 0, sizeof(curve_ref));

    point_start = BASIS_EVEN.P;
    ec64to52(&point_52, &point_start);
    poke_encrypt_point52_to64_canonical(&point_recovered, &point_52);

    canonical_point_ok = poke_encrypt_projective_point_equal(&point_start, &point_recovered);

    point_52.X.re[0] ^= (digit_t)1;
    poke_encrypt_point52_to64_canonical(&point_perturbed, &point_52);
    canonical_point_rejects_perturb = !poke_encrypt_projective_point_equal(&point_start, &point_perturbed);

    if (canonical_point_ok && canonical_point_rejects_perturb) {
        printf("CANONICAL_COMPARE_PASS\n");
    } else {
        printf("CANONICAL_COMPARE_FAIL\n");
        return 0;
    }

    ec64to52(&a24_52, &CURVE_E0.A24);
    A24_to_AC(&curve_ref, &CURVE_E0.A24);
    poke_encrypt_curve_a24_52_to64_canonical(&curve_recovered, &a24_52);
    curve_ok = poke_encrypt_curve_equal(&curve_ref, &curve_recovered);

    a24_52_perturbed = a24_52;
    a24_52_perturbed.Z.re[0] ^= (digit_t)1;
    poke_encrypt_curve_a24_52_to64_canonical(&curve_perturbed, &a24_52_perturbed);
    curve_rejects_perturb = !poke_encrypt_curve_equal(&curve_ref, &curve_perturbed);

    if (curve_ok && curve_rejects_perturb) {
        printf("A24_TO_AC_PASS\n");
        return 1;
    }

    printf("A24_TO_AC_FAIL\n");
    return 0;
}

int
main(void)
{
    return poke_encrypt_conversion_roundtrip_self_test() ? 0 : 1;
}
