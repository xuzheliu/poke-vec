#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include <curve.h>
#include <fips202.h>

#include "poke-encrypt-comparison.h"

#define main poke_encrypt_fixture_embedded_main
#include "poke-encrypt-fixture.c"
#undef main

#define main poke_encrypt_comparison_embedded_main
#include "poke-encrypt-comparison.c"
#undef main

static void
print_lane_input_fingerprint(int lane,
                             const char *label,
                             const ec_basis_52t *basis,
                             const fp2_52t *curve_a,
                             const digit_t beta_scalar[NWORDS_ORDER])
{
    unsigned char material[sizeof(ec_basis_52t) + sizeof(fp2_52t) + sizeof(digit_t) * NWORDS_ORDER] = {0};
    unsigned char digest[16] = {0};
    char digest_hex[33] = {0};
    size_t offset = 0;

    memcpy(material + offset, basis, sizeof(ec_basis_52t));
    offset += sizeof(ec_basis_52t);
    memcpy(material + offset, curve_a, sizeof(fp2_52t));
    offset += sizeof(fp2_52t);
    memcpy(material + offset, beta_scalar, sizeof(digit_t) * NWORDS_ORDER);

    SHAKE256(digest, sizeof(digest), material, sizeof(material));
    hex_encode(digest_hex, digest, sizeof(digest));

    printf("PROTOCOL_SHAPE_INPUT lane=%d label=%s fingerprint=%s\n", lane, label, digest_hex);
}

int
main(void)
{
    const poke_encrypt_fixture_t *fixture = poke_encrypt_fixture_get();
    scalar_encrypt_replay_checkpoints_t checkpoints = {0};

    digit_t one_scalar[NWORDS_ORDER] = {1};

    ec_point_t scalar_k1 = {0};
    ec_point_t scalar_k2 = {0};
    ec_point_t vector_k1 = {0};
    ec_point_t vector_k2 = {0};

    ec_basis_52t E0_three = {0};
    ec_basis_52t EA_three = {0};
    ec_curve_t E0_64;

    printf("CONTRACT_STATUS=NORMALIZED_A_OVER_C\n");
    ec_curve_52t E0 = {0};
    ec_curve_52t EA = {0};
    ec_point_52t vec_k1_52 = {0};
    ec_point_52t vec_k2_52 = {0};

    int lane_e0_ok;
    int lane_ea_ok;

    printf("COVERAGE_CLASS=PROTOCOL_SHAPED_MIXED_LANE\n");

    if (!scalar_encrypt_replay(&(poke_ct_t){0}, &checkpoints)) {
        printf("PROTOCOL_SHAPED_MIXED_LANE setup=FAIL\n");
        return 1;
    }

    E0_64 = CURVE_E0;
    AC_to_A24(&E0_64.A24, &E0_64);

    xDBLMUL(&scalar_k1,
            &BASIS_THREE.P,
            one_scalar,
            &BASIS_THREE.Q,
            checkpoints.beta_scalar,
            &BASIS_THREE.PmQ,
            &E0_64);
    xDBLMUL(&scalar_k2,
            &fixture->pk.PQ3.P,
            one_scalar,
            &fixture->pk.PQ3.Q,
            checkpoints.beta_scalar,
            &fixture->pk.PQ3.PmQ,
            &fixture->pk.EA);

    mp_64to52(&E0.A.re, &E0_64.A.re);
    mp_64to52(&E0.A.im, &E0_64.A.im);
    mp_64to52(&E0.C.re, &E0_64.C.re);
    mp_64to52(&E0.C.im, &E0_64.C.im);
    ec64to52(&E0.A24, &E0_64.A24);
    E0.is_A24_computed_and_normalized = true;

    mp_64to52(&EA.A.re, &fixture->pk.EA.A.re);
    mp_64to52(&EA.A.im, &fixture->pk.EA.A.im);
    mp_64to52(&EA.C.re, &fixture->pk.EA.C.re);
    mp_64to52(&EA.C.im, &fixture->pk.EA.C.im);
    ec64to52(&EA.A24, &fixture->pk.EA.A24);
    EA.is_A24_computed_and_normalized = fixture->pk.EA.is_A24_computed_and_normalized;

    ec64to52(&E0_three.P, &BASIS_THREE.P);
    ec64to52(&E0_three.Q, &BASIS_THREE.Q);
    ec64to52(&E0_three.PmQ, &BASIS_THREE.PmQ);

    ec64to52(&EA_three.P, &fixture->pk.PQ3.P);
    ec64to52(&EA_three.Q, &fixture->pk.PQ3.Q);
    ec64to52(&EA_three.PmQ, &fixture->pk.PQ3.PmQ);

    print_lane_input_fingerprint(0, "E0", &E0_three, &E0.A, checkpoints.beta_scalar);
    print_lane_input_fingerprint(1, "EA", &EA_three, &EA.A, checkpoints.beta_scalar);

    ladder3pt_2x4x1x1w(&vec_k1_52,
                       &vec_k2_52,
                       &E0_three.P,
                       &E0_three.Q,
                       &E0_three.PmQ,
                       &EA_three.P,
                       &EA_three.Q,
                       &EA_three.PmQ,
                       &E0.A,
                       &EA.A,
                       checkpoints.beta_scalar,
                       260);

    poke_encrypt_point52_to64_canonical(&vector_k1, &vec_k1_52);
    poke_encrypt_point52_to64_canonical(&vector_k2, &vec_k2_52);

    lane_e0_ok = poke_encrypt_projective_point_equal(&scalar_k1, &vector_k1);
    lane_ea_ok = poke_encrypt_projective_point_equal(&scalar_k2, &vector_k2);

    printf("PROTOCOL_SHAPED_MIXED_LANE lane=0 label=E0 status=%s\n", lane_e0_ok ? "PASS" : "FAIL");
    printf("PROTOCOL_SHAPED_MIXED_LANE lane=1 label=EA status=%s\n", lane_ea_ok ? "PASS" : "FAIL");

    if (lane_e0_ok && !lane_ea_ok) {
        printf("PROTOCOL_SHAPED_MIXED_LANE result=E0_PASS_EA_FAIL\n");
    } else {
        printf("PROTOCOL_SHAPED_MIXED_LANE result=NO_MISMATCH\n");
    }

    return 0;
}
