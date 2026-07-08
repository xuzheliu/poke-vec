#include <poke_ref_profile.h>

#if POKE_REF_PROFILE

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>

static const char *const poke_ref_profile_op_names[POKE_REF_PROFILE_OP_COUNT] = {
    "keygen",
    "encrypt",
    "decrypt"
};

static const char *const poke_ref_profile_stage_names[POKE_REF_PROFILE_STAGE_COUNT] = {
    "represent_integer",
    "endomorphism_action_3_basis",
    "endomorphism_action_2_basis",
    "3_isog_chain",
    "theta_chain_strategy",
    "theta_eval_special_6calls",
    "torsion_basis_5",
    "torsion_basis_35",
    "ec_dlog_weil_35",
    "ec_dlog_weil_5",
    "theta_image_biscalar",
    "2torsion_PmQ_biscalar",
    "scalar_mul_ibz_ec_mul",
    "scalar_mul_digit_xmul",
    "lift_basis_23C",
    "pubkey_PQxy_PQ3_projection",
    "delta_hash_finalize",
    "encrypt_scalar_mask_derivation",
    "encrypt_bounded_biscalar",
    "encrypt_hash_finalize",
    "dlog_lift_basis",
    "dlog_difference_points",
    "dlog_weil_odd",
    "dlog_monodromy",
    "dlog_biext_ladder",
    "dlog_ratio_inv",
    "dlog_fp2_dlog",
    "ec_biscalar_xDBLMUL",
    "ec_biscalar_bounded_xDBLMUL",
    "ec_ladder3pt",
    "ec_lift_basis",
    "ec_mul_xMUL"
};

static const unsigned char poke_ref_profile_primary[POKE_REF_PROFILE_STAGE_COUNT] = {
    1, /* represent_integer */
    1, /* endomorphism_action_3_basis */
    1, /* endomorphism_action_2_basis */
    1, /* 3_isog_chain */
    1, /* theta_chain_strategy */
    1, /* theta_eval_special_6calls */
    1, /* torsion_basis_5 */
    1, /* torsion_basis_35 */
    1, /* ec_dlog_weil_35 */
    1, /* ec_dlog_weil_5 */
    1, /* theta_image_biscalar */
    1, /* 2torsion_PmQ_biscalar */
    1, /* scalar_mul_ibz_ec_mul */
    1, /* scalar_mul_digit_xmul */
    1, /* lift_basis_23C */
    1, /* pubkey_PQxy_PQ3_projection */
    1, /* delta_hash_finalize */
    1, /* encrypt_scalar_mask_derivation */
    1, /* encrypt_bounded_biscalar */
    1, /* encrypt_hash_finalize */
    0, /* dlog_lift_basis */
    0, /* dlog_difference_points */
    0, /* dlog_weil_odd */
    0, /* dlog_monodromy */
    0, /* dlog_biext_ladder */
    0, /* dlog_ratio_inv */
    0, /* dlog_fp2_dlog */
    0, /* ec_biscalar_xDBLMUL */
    0, /* ec_biscalar_bounded_xDBLMUL */
    0, /* ec_ladder3pt */
    0, /* ec_lift_basis */
    0  /* ec_mul_xMUL */
};

static uint64_t poke_ref_profile_totals[POKE_REF_PROFILE_OP_COUNT][POKE_REF_PROFILE_STAGE_COUNT];
static uint64_t poke_ref_profile_op_totals[POKE_REF_PROFILE_OP_COUNT];
static uint64_t poke_ref_profile_counts[POKE_REF_PROFILE_OP_COUNT];
static poke_ref_profile_op_t poke_ref_profile_active_op = POKE_REF_PROFILE_OP_NONE;
static uint64_t poke_ref_profile_op_start;
static int poke_ref_profile_registered;

static void
poke_ref_profile_print_line(const char *name, uint64_t total, uint64_t op_total, uint64_t count)
{
    const double avg = (double)total / (double)count;
    const double pct = (op_total == 0) ? 0.0 : (double)total * 100.0 / (double)op_total;

    printf("  %-32s %14.2f %s %6.2f%%\n", name, avg, BENCH_UNITS, pct);
}

static void
poke_ref_profile_report_one(poke_ref_profile_op_t op)
{
    const uint64_t count = poke_ref_profile_counts[op];
    const uint64_t op_total = poke_ref_profile_op_totals[op];
    uint64_t primary_total = 0;

    if (count == 0) {
        return;
    }

    printf("poke_ref_profile %s loops: %" PRIu64 "\n", poke_ref_profile_op_names[op], count);
    printf("  %-32s %14.2f %s %6.2f%%\n",
           "total",
           (double)op_total / (double)count,
           BENCH_UNITS,
           100.0);

    printf("  primary buckets\n");
    for (int i = 0; i < POKE_REF_PROFILE_STAGE_COUNT; i++) {
        const uint64_t stage_total = poke_ref_profile_totals[op][i];
        if (i == POKE_REF_PROFILE_STAGE_SCALAR_MUL_DIGIT) {
            continue;
        }
        if (i == POKE_REF_PROFILE_STAGE_SCALAR_MUL_IBZ) {
            const uint64_t scalar_total =
                poke_ref_profile_totals[op][POKE_REF_PROFILE_STAGE_SCALAR_MUL_IBZ] +
                poke_ref_profile_totals[op][POKE_REF_PROFILE_STAGE_SCALAR_MUL_DIGIT];
            if (scalar_total != 0) {
                primary_total += scalar_total;
                poke_ref_profile_print_line("scalar_multiplication_total", scalar_total, op_total, count);
            }
            continue;
        }
        if (!poke_ref_profile_primary[i] || stage_total == 0) {
            continue;
        }
        primary_total += stage_total;
        poke_ref_profile_print_line(poke_ref_profile_stage_names[i], stage_total, op_total, count);
    }

    {
        const uint64_t theta_total =
            poke_ref_profile_totals[op][POKE_REF_PROFILE_STAGE_THETA_CHAIN_STRATEGY] +
            poke_ref_profile_totals[op][POKE_REF_PROFILE_STAGE_THETA_EVAL_SPECIAL];
        if (theta_total != 0) {
            poke_ref_profile_print_line("theta_strategy+6eval", theta_total, op_total, count);
        }
    }

    {
        const uint64_t dlog_total =
            poke_ref_profile_totals[op][POKE_REF_PROFILE_STAGE_DLOG_WEIL_35] +
            poke_ref_profile_totals[op][POKE_REF_PROFILE_STAGE_DLOG_WEIL_5];
        if (dlog_total != 0) {
            poke_ref_profile_print_line("dlog_total", dlog_total, op_total, count);
        }
    }

    if (op_total > primary_total) {
        poke_ref_profile_print_line("other_primary_uninstrumented", op_total - primary_total, op_total, count);
    }

    printf("  internal overlap buckets\n");
    for (int i = 0; i < POKE_REF_PROFILE_STAGE_COUNT; i++) {
        const uint64_t stage_total = poke_ref_profile_totals[op][i];
        if (poke_ref_profile_primary[i] || stage_total == 0) {
            continue;
        }
        poke_ref_profile_print_line(poke_ref_profile_stage_names[i], stage_total, op_total, count);
    }
}

static void
poke_ref_profile_report(void)
{
    for (int op = 0; op < POKE_REF_PROFILE_OP_COUNT; op++) {
        poke_ref_profile_report_one((poke_ref_profile_op_t)op);
    }
}

static void
poke_ref_profile_register_once(void)
{
    if (!poke_ref_profile_registered) {
        atexit(poke_ref_profile_report);
        poke_ref_profile_registered = 1;
    }
}

void
poke_ref_profile_begin(poke_ref_profile_op_t op)
{
    poke_ref_profile_register_once();
    poke_ref_profile_active_op = op;
    poke_ref_profile_op_start = (uint64_t)cpucycles();
}

void
poke_ref_profile_end(poke_ref_profile_op_t op)
{
    poke_ref_profile_op_totals[op] += (uint64_t)cpucycles() - poke_ref_profile_op_start;
    poke_ref_profile_counts[op]++;
    poke_ref_profile_active_op = POKE_REF_PROFILE_OP_NONE;
}

void
poke_ref_profile_cancel(void)
{
    poke_ref_profile_active_op = POKE_REF_PROFILE_OP_NONE;
}

int
poke_ref_profile_is_active(void)
{
    return poke_ref_profile_active_op != POKE_REF_PROFILE_OP_NONE;
}

void
poke_ref_profile_add(poke_ref_profile_stage_t stage, uint64_t cycles)
{
    if (poke_ref_profile_active_op == POKE_REF_PROFILE_OP_NONE) {
        return;
    }
    poke_ref_profile_totals[poke_ref_profile_active_op][stage] += cycles;
}

#endif
