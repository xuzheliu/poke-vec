#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#include <curve.h>
#include <hd.h>
#include <intbig.h>
#include <torsion_constants.h>

#include "poke-encrypt-comparison.h"

#define main poke_encrypt_fixture_embedded_main
#include "poke-encrypt-fixture.c"
#undef main

#define main poke_encrypt_comparison_embedded_main
#include "poke-encrypt-comparison.c"
#undef main

int
eval_dimtwo_isog(theta_chain_t *phi,
                 ibz_t *q,
                 ec_basis_t *evalPQ,
                 ec_basis_t *PQ,
                 theta_couple_curve_t *E01,
                 bool is_five);

void
ec_mul_ibz(ec_point_t *res,
           const ec_curve_t *curve,
           const ibz_t *scalarP,
           const ec_point_t *P);

typedef enum correlation_mode_t {
    CORRELATION_MODE_VECTOR_ONLY = 0,
    CORRELATION_MODE_SCALAR_REPLAY,
    CORRELATION_MODE_GRAFT_B_CURVES,
    CORRELATION_MODE_GRAFT_C_POST_ISOG_FIELDS,
    CORRELATION_MODE_COUNT
} correlation_mode_t;

typedef struct decrypt_stage_status_t {
    int decrypt_prep_ok;
    int dim2_eval_ok;
} decrypt_stage_status_t;

static const char *const k_mode_names[CORRELATION_MODE_COUNT] = {
    [CORRELATION_MODE_VECTOR_ONLY] = "A_VECTOR_ONLY",
    [CORRELATION_MODE_SCALAR_REPLAY] = "SCALAR_REPLAY",
    [CORRELATION_MODE_GRAFT_B_CURVES] = "B_CURVES_GRAFT",
    [CORRELATION_MODE_GRAFT_C_POST_ISOG_FIELDS] = "C_POST_ISOG_FIELDS_GRAFT",
};

static const char *
status_name(int ok)
{
    return ok ? "PASS" : "FAIL";
}

static decrypt_stage_status_t
probe_decrypt_stages(const poke_ct_t *ct, const poke_sk_t *sk)
{
    theta_chain_t hd_isog;
    theta_couple_curve_t EBAB;
    theta_couple_point_t T1;
    theta_couple_point_t T2;
    theta_couple_point_t T1m2;
    ec_basis_t eval_points;
    ec_point_t pointT;
    digit_t T1_scalar[NWORDS_ORDER] = {0};
    digit_t T2_scalar[NWORDS_ORDER] = {0};
    ibz_t alpha_inv;
    ibz_t beta_inv;
    ibz_t deg;
    ibz_t A;
    decrypt_stage_status_t status = {0, 0};

    ibz_init(&alpha_inv);
    ibz_init(&beta_inv);
    ibz_init(&deg);
    ibz_init(&A);

    ibz_copy_digits(&deg, sk->deg, NWORDS_ORDER);
    ibz_div_2exp(&A, &TORSION_PLUS_2POWER, 2);
    ibz_copy_digits(&alpha_inv, sk->alpha, NWORDS_ORDER);
    ibz_copy_digits(&beta_inv, sk->beta, NWORDS_ORDER);
    ibz_invmod(&alpha_inv, &alpha_inv, &TORSION_PLUS_2POWER);
    ibz_invmod(&beta_inv, &beta_inv, &TORSION_PLUS_2POWER);

    EBAB.E1 = ct->EB;
    EBAB.E2 = ct->EAB;

    ec_mul_ibz(&T1.P1, &EBAB.E1, &deg, &ct->PQ2_B.P);
    ec_mul_ibz(&T2.P1, &EBAB.E1, &deg, &ct->PQ2_B.Q);
    ec_mul_ibz(&T1m2.P1, &EBAB.E1, &deg, &ct->PQ2_B.PmQ);
    ibz_to_digits(T1_scalar, &alpha_inv);
    ibz_to_digits(T2_scalar, &beta_inv);
    xMUL(&T1.P2, &ct->PQ2_AB.P, T1_scalar, &EBAB.E2);
    xMUL(&T2.P2, &ct->PQ2_AB.Q, T2_scalar, &EBAB.E2);
    xADD(&pointT, &ct->PQ2_AB.P, &ct->PQ2_AB.Q, &ct->PQ2_AB.PmQ);
    xDBLMUL(&T1m2.P2, &ct->PQ2_AB.P, T1_scalar, &ct->PQ2_AB.Q, T2_scalar, &pointT, &EBAB.E2);

    theta_chain_comput_strategy(
        &hd_isog,
        TORSION_PLUS_EVEN_POWER - 2,
        &EBAB,
        &T1,
        &T2,
        &T1m2,
        strategies[2],
        1);

    eval_points.P = ct->PQxy_B.P;
    eval_points.Q = ct->PQxy_B.Q;
    eval_points.PmQ = ct->PQxy_B.PmQ;
    ibz_sub(&deg, &A, &deg);

    status.decrypt_prep_ok = 1;
    status.dim2_eval_ok = eval_dimtwo_isog(&hd_isog, &deg, &eval_points, &eval_points, &EBAB, true);

    ibz_finalize(&alpha_inv);
    ibz_finalize(&beta_inv);
    ibz_finalize(&deg);
    ibz_finalize(&A);

    return status;
}

static decrypt_stage_status_t
run_probe_in_subprocess(const poke_ct_t *ct, const poke_sk_t *sk)
{
    int pipefd[2] = {-1, -1};
    pid_t pid;
    int wait_status = 0;
    decrypt_stage_status_t status = {0, 0};
    ssize_t read_bytes;

    if (pipe(pipefd) != 0) {
        return probe_decrypt_stages(ct, sk);
    }

    pid = fork();
    if (pid < 0) {
        close(pipefd[0]);
        close(pipefd[1]);
        return probe_decrypt_stages(ct, sk);
    }

    if (pid == 0) {
        decrypt_stage_status_t child_status = probe_decrypt_stages(ct, sk);
        close(pipefd[0]);
        (void)write(pipefd[1], &child_status, sizeof(child_status));
        close(pipefd[1]);
        _exit(0);
    }

    close(pipefd[1]);
    read_bytes = read(pipefd[0], &status, sizeof(status));
    close(pipefd[0]);

    if (waitpid(pid, &wait_status, 0) < 0 || !WIFEXITED(wait_status) || WEXITSTATUS(wait_status) != 0) {
        status.decrypt_prep_ok = 0;
        status.dim2_eval_ok = 0;
        return status;
    }

    if (read_bytes != (ssize_t)sizeof(status)) {
        status.decrypt_prep_ok = 0;
        status.dim2_eval_ok = 0;
    }

    return status;
}

static poke_encrypt_stage_t
detect_first_encrypt_mismatch(const poke_encrypt_fixture_t *fixture, const scalar_encrypt_replay_checkpoints_t *checkpoints)
{
    digit_t one_scalar[NWORDS_ORDER] = {1};
    ec_point_t scalar_k1 = {0};
    ec_point_t scalar_k2 = {0};
    ec_point_t vector_k1 = {0};
    ec_point_t vector_k2 = {0};
    ec_basis_52t E0_three = {0};
    ec_basis_52t EA_three = {0};
    ec_curve_t E0_64;
    ec_curve_52t E0 = {0};
    ec_curve_52t EA = {0};
    ec_point_52t vec_k1_52 = {0};
    ec_point_52t vec_k2_52 = {0};
    int kernel_e0_ok;
    int kernel_ea_ok;

    E0_64 = CURVE_E0;
    AC_to_A24(&E0_64.A24, &E0_64);

    xDBLMUL(&scalar_k1, &BASIS_THREE.P, one_scalar, &BASIS_THREE.Q, checkpoints->beta_scalar, &BASIS_THREE.PmQ, &E0_64);
    xDBLMUL(&scalar_k2,
            &fixture->pk.PQ3.P,
            one_scalar,
            &fixture->pk.PQ3.Q,
            checkpoints->beta_scalar,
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
                       checkpoints->beta_scalar,
                       260);

    poke_encrypt_point52_to64_canonical(&vector_k1, &vec_k1_52);
    poke_encrypt_point52_to64_canonical(&vector_k2, &vec_k2_52);

    kernel_e0_ok = poke_encrypt_projective_point_equal(&scalar_k1, &vector_k1);
    kernel_ea_ok = poke_encrypt_projective_point_equal(&scalar_k2, &vector_k2);

    if (!kernel_e0_ok) {
        return POKE_ENCRYPT_STAGE_KERNEL_E0;
    }
    if (!kernel_ea_ok) {
        return POKE_ENCRYPT_STAGE_KERNEL_EA;
    }

    return POKE_ENCRYPT_STAGE_COUNT;
}

int
main(void)
{
    const poke_encrypt_fixture_t *fixture = poke_encrypt_fixture_get();
    scalar_encrypt_replay_checkpoints_t checkpoints = {0};
    poke_ct_t vector_ct = {0};
    poke_ct_t scalar_ct = {0};
    poke_ct_t mode_ct[CORRELATION_MODE_COUNT] = {0};
    decrypt_stage_status_t mode_status[CORRELATION_MODE_COUNT] = {{0, 0}};
    poke_encrypt_stage_t first_mismatch_stage;
    const char *classification = "CORRELATION=NO_FAIL";
    int any_dim2_fail = 0;
    int ok = 1;

    printf("CONTRACT_STATUS=NORMALIZED_A_OVER_C\n");

    if (!encrypt(&vector_ct,
                 &fixture->pk,
                 fixture->message,
                 sizeof(fixture->message),
                 fixture->seed,
                 sizeof(fixture->seed))) {
        ok = 0;
    }

    if (ok && !scalar_encrypt_replay(&scalar_ct, &checkpoints)) {
        ok = 0;
    }

    if (!ok) {
        printf("DECRYPT_PREP=%s\n", status_name(0));
        printf("DIM2_EVAL=%s\n", status_name(0));
        printf("CORRELATION=DECRYPT_ONLY\n");
        return 1;
    }

    mode_ct[CORRELATION_MODE_VECTOR_ONLY] = vector_ct;
    mode_ct[CORRELATION_MODE_SCALAR_REPLAY] = scalar_ct;

    mode_ct[CORRELATION_MODE_GRAFT_B_CURVES] = vector_ct;
    mode_ct[CORRELATION_MODE_GRAFT_B_CURVES].EB = scalar_ct.EB;
    mode_ct[CORRELATION_MODE_GRAFT_B_CURVES].EAB = scalar_ct.EAB;

    mode_ct[CORRELATION_MODE_GRAFT_C_POST_ISOG_FIELDS] = vector_ct;
    mode_ct[CORRELATION_MODE_GRAFT_C_POST_ISOG_FIELDS].PQ2_B = scalar_ct.PQ2_B;
    mode_ct[CORRELATION_MODE_GRAFT_C_POST_ISOG_FIELDS].PQxy_B = scalar_ct.PQxy_B;
    mode_ct[CORRELATION_MODE_GRAFT_C_POST_ISOG_FIELDS].PQ2_AB = scalar_ct.PQ2_AB;

    first_mismatch_stage = detect_first_encrypt_mismatch(fixture, &checkpoints);

    for (int mode = 0; mode < CORRELATION_MODE_COUNT; ++mode) {
        mode_status[mode] = run_probe_in_subprocess(&mode_ct[mode], &fixture->sk);
        printf("MODE=%s DECRYPT_PREP=%s DIM2_EVAL=%s\n",
               k_mode_names[mode],
               status_name(mode_status[mode].decrypt_prep_ok),
               status_name(mode_status[mode].dim2_eval_ok));
        if (!mode_status[mode].dim2_eval_ok) {
            any_dim2_fail = 1;
        }
    }

    printf("FIRST_MISMATCH_STAGE=%s\n",
           first_mismatch_stage == POKE_ENCRYPT_STAGE_COUNT
               ? "NONE"
               : poke_encrypt_stage_name(first_mismatch_stage));

    if (!any_dim2_fail) {
        classification = "CORRELATION=NO_FAIL";
    } else if (first_mismatch_stage != POKE_ENCRYPT_STAGE_COUNT) {
        classification = "CORRELATION=ENCRYPT_STAGE_CAUSES_DECRYPT_FAIL";
    } else {
        classification = "CORRELATION=DECRYPT_ONLY";
    }

    printf("%s\n", classification);
    return 0;
}
