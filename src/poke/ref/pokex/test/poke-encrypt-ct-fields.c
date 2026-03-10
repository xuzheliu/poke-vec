#include <stdbool.h>
#include <fcntl.h>
#include <stdio.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#include <hd.h>
#include <intbig.h>
#include <torsion_constants.h>

#include "poke-encrypt-comparison.h"

#define main poke_encrypt_fixture_embedded_main
#include "poke-encrypt-fixture.c"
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

typedef enum ct_mode_t {
    CT_MODE_A_VECTOR_ONLY = 0,
    CT_MODE_B_CURVES_GRAFT,
    CT_MODE_C_POST_ISOG_FIELDS_GRAFT,
    CT_MODE_COUNT
} ct_mode_t;

static const poke_encrypt_stage_t k_stage_flow[2] = {
    POKE_ENCRYPT_STAGE_DECRYPT_PREP,
    POKE_ENCRYPT_STAGE_DIM2_EVAL,
};

static int
run_decrypt_prep_through_dim2(const poke_ct_t *ct, const poke_sk_t *sk)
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
    int dim2_ok;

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
    xDBLMUL(&T1m2.P2,
            &ct->PQ2_AB.P,
            T1_scalar,
            &ct->PQ2_AB.Q,
            T2_scalar,
            &pointT,
            &EBAB.E2);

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

    dim2_ok = eval_dimtwo_isog(&hd_isog, &deg, &eval_points, &eval_points, &EBAB, true);

    ibz_finalize(&alpha_inv);
    ibz_finalize(&beta_inv);
    ibz_finalize(&deg);
    ibz_finalize(&A);

    return dim2_ok;
}

static int
run_mode_in_subprocess(const poke_ct_t *ct, const poke_sk_t *sk)
{
    pid_t pid = fork();
    int status = 0;

    if (pid == 0) {
        int ok = run_decrypt_prep_through_dim2(ct, sk);
        _exit(ok ? 0 : 1);
    }

    if (pid < 0) {
        return run_decrypt_prep_through_dim2(ct, sk);
    }

    if (waitpid(pid, &status, 0) < 0) {
        return 0;
    }

    if (WIFEXITED(status)) {
        return WEXITSTATUS(status) == 0;
    }

    return 0;
}

static const char *
classify_root_cause(int mode_a_ok, int mode_b_ok, int mode_c_ok)
{
    if (mode_b_ok && !mode_a_ok && !mode_c_ok) {
        return "CT_CURVES_ONLY";
    }

    if (mode_c_ok && !mode_a_ok && !mode_b_ok) {
        return "POST_ISOG_FIELDS";
    }

    if (!mode_a_ok && !mode_b_ok && !mode_c_ok) {
        return "UPSTREAM_STATE";
    }

    return "MULTIPLE_FACTORS";
}

int
main(void)
{
    const poke_encrypt_fixture_t *fixture = poke_encrypt_fixture_get();
    scalar_encrypt_replay_checkpoints_t checkpoints = {0};
    poke_ct_t vector_ct = {0};
    poke_ct_t scalar_ct = {0};
    poke_ct_t mode_ct[CT_MODE_COUNT] = {0};
    int mode_ok[CT_MODE_COUNT] = {0};
    int nullfd = -1;
    int saved_stdout = -1;
    int saved_stderr = -1;
    int ok = 1;
    const char *root_cause;

    (void)k_stage_flow;

    saved_stdout = dup(STDOUT_FILENO);
    saved_stderr = dup(STDERR_FILENO);
    nullfd = open("/dev/null", O_WRONLY);
    if (nullfd >= 0 && saved_stdout >= 0 && saved_stderr >= 0) {
        (void)dup2(nullfd, STDOUT_FILENO);
        (void)dup2(nullfd, STDERR_FILENO);
    }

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

    if (ok) {
        mode_ct[CT_MODE_A_VECTOR_ONLY] = vector_ct;

        mode_ct[CT_MODE_B_CURVES_GRAFT] = vector_ct;
        mode_ct[CT_MODE_B_CURVES_GRAFT].EB = scalar_ct.EB;
        mode_ct[CT_MODE_B_CURVES_GRAFT].EAB = scalar_ct.EAB;

        mode_ct[CT_MODE_C_POST_ISOG_FIELDS_GRAFT] = vector_ct;
        mode_ct[CT_MODE_C_POST_ISOG_FIELDS_GRAFT].PQ2_B = scalar_ct.PQ2_B;
        mode_ct[CT_MODE_C_POST_ISOG_FIELDS_GRAFT].PQxy_B = scalar_ct.PQxy_B;
        mode_ct[CT_MODE_C_POST_ISOG_FIELDS_GRAFT].PQ2_AB = scalar_ct.PQ2_AB;

        for (int mode = 0; mode < CT_MODE_COUNT; ++mode) {
            mode_ok[mode] = run_mode_in_subprocess(&mode_ct[mode], &fixture->sk);
        }
    }

    if (nullfd >= 0 && saved_stdout >= 0 && saved_stderr >= 0) {
        (void)dup2(saved_stdout, STDOUT_FILENO);
        (void)dup2(saved_stderr, STDERR_FILENO);
    }
    if (nullfd >= 0) {
        close(nullfd);
    }
    if (saved_stdout >= 0) {
        close(saved_stdout);
    }
    if (saved_stderr >= 0) {
        close(saved_stderr);
    }

    root_cause = classify_root_cause(mode_ok[CT_MODE_A_VECTOR_ONLY],
                                     mode_ok[CT_MODE_B_CURVES_GRAFT],
                                     mode_ok[CT_MODE_C_POST_ISOG_FIELDS_GRAFT]);
    printf("ROOT_CAUSE=%s\n", root_cause);

    return ok ? 0 : 1;
}
