#ifndef POKE_ENCRYPT_FIXTURE_H
#define POKE_ENCRYPT_FIXTURE_H

#include <poke.h>

typedef struct poke_encrypt_fixture_t {
    const char *fixture_id;
    poke_pk_t pk;
    poke_sk_t sk;
    ec_basis_t E0_two;
    ec_basis_t E0_xy;
    ec_basis_t EA_two;
    ec_basis_t EA_xy;
    uint8_t message[32];
    uint8_t seed[32];
} poke_encrypt_fixture_t;

typedef struct scalar_encrypt_replay_checkpoints_t {
    digit_t beta_scalar[NWORDS_ORDER];
    digit_t omega_scalar[NWORDS_ORDER];
    digit_t omega_inv_scalar[NWORDS_ORDER];
    digit_t mask_xy_scalar[6][NWORDS_ORDER];
    ec_basis_t E0_two_after_eval;
    ec_basis_t E0_xy_after_eval;
    ec_basis_t EA_two_after_eval;
    ec_basis_t EA_xy_after_eval;
    ec_curve_t EB;
    ec_curve_t EAB;
    ec_basis_t EAB_xy;
} scalar_encrypt_replay_checkpoints_t;

const poke_encrypt_fixture_t *
poke_encrypt_fixture_get(void);

int
scalar_encrypt_replay(poke_ct_t *ct, scalar_encrypt_replay_checkpoints_t *checkpoints);

#endif
