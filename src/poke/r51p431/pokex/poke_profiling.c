#include <bench.h>
#include <biextension.h>
#include <curve.h>
#include <ec.h>
#include <fips202.h>
#include <fp2_51.h>
#include <hd_opt.h>
#include <intbig.h>
#include <klpt.h>
#include <quaternion.h>
#include <rng.h>

#include "poke_profile_stats.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef enum {
    PROFILE_PHASE_KEYGEN = 0,
    PROFILE_PHASE_ENCRYPT,
    PROFILE_PHASE_DECRYPT,
    PROFILE_PHASE_COUNT
} profile_phase_t;

typedef enum {
    PROFILE_BUCKET_BIGINT = 0,
    PROFILE_BUCKET_BIGINT_INVMOD,
    PROFILE_BUCKET_REPRESENT_INTEGER,
    PROFILE_BUCKET_TORSION_BASIS,
    PROFILE_BUCKET_LIFT_BASIS,
    PROFILE_BUCKET_FP2_SQRT_64,
    PROFILE_BUCKET_FP2_51_SQRT,
    PROFILE_BUCKET_FP2_51_BATCHED_INV,
    PROFILE_BUCKET_SHAKE256,
    PROFILE_BUCKET_THETA_CHAIN,
    PROFILE_BUCKET_DLOG35,
    PROFILE_BUCKET_DLOG5,
    PROFILE_BUCKET_VEC3ISOG,
    PROFILE_BUCKET_LADDER3PT_2X,
    PROFILE_BUCKET_XDBLMUL_2X4,
    PROFILE_BUCKET_XDBLMUL_1X4_PACK,
    PROFILE_BUCKET_XDBLMUL_1X4,
    PROFILE_BUCKET_XMUL_2X4,
    PROFILE_BUCKET_XMUL_4X,
    PROFILE_BUCKET_XMUL_8X,
    PROFILE_BUCKET_BISCALAR_8X,
    PROFILE_BUCKET_EC_NORMALIZE,
    PROFILE_BUCKET_COUNT
} profile_bucket_id_t;

typedef enum {
    PROFILE_STAGE_BIGINT_DERIVATION = 0,
    PROFILE_STAGE_INTEGER_REPRESENTATION,
    PROFILE_STAGE_THREE_ISOGENY_CHAIN,
    PROFILE_STAGE_TWO_TWO_ISOGENY_CHAIN,
    PROFILE_STAGE_TORSION_BASIS,
    PROFILE_STAGE_WEIL_DLOG,
    PROFILE_STAGE_DOUBLE_SCALAR,
    PROFILE_STAGE_SCALAR,
    PROFILE_STAGE_LIFT_BASIS,
    PROFILE_STAGE_POINT_NORMALIZATION,
    PROFILE_STAGE_INTEGER_INVERSION,
    PROFILE_STAGE_HASH_XOF,
    PROFILE_STAGE_COUNT
} profile_stage_t;

typedef enum {
    PROFILE_DLOG_LIFT_BASIS = 0,
    PROFILE_DLOG_INPUT_NORMALIZATION,
    PROFILE_DLOG_LADDERS,
    PROFILE_DLOG_RATIO_INVERSION,
    PROFILE_DLOG_RESIDUAL,
    PROFILE_DLOG_COUNT
} profile_dlog_stage_t;

typedef struct {
    uint64_t calls;
    uint64_t cycles;
} profile_bucket_t;

typedef struct {
    uint64_t total;
    uint64_t stages[PROFILE_STAGE_COUNT];
    uint64_t dlog[PROFILE_DLOG_COUNT];
} profile_sample_t;

static const char *const phase_names[PROFILE_PHASE_COUNT] = {
    "keygen",
    "encrypt",
    "decrypt"
};

static const char *const stage_names[PROFILE_STAGE_COUNT] = {
    "big-integer scalar/mask derivation",
    "integer representation",
    "3-isogeny chain",
    "(2,2)-isogeny chain",
    "torsion-basis generation",
    "Weil-pairing discrete logarithms",
    "double-scalar multiplication",
    "scalar multiplication",
    "lift-basis computation",
    "point normalization/inversion",
    "integer modular inversion",
    "hash/XOF"
};

static const char *const dlog_stage_names[PROFILE_DLOG_COUNT] = {
    "dlog lift-basis sqrt/inversion helpers",
    "dlog input normalization/inversion",
    "10 biextension ladders",
    "ratio/inversion",
    "other DLog work (including finite-field dlog)"
};

static profile_bucket_t current_buckets[PROFILE_BUCKET_COUNT];
static uint64_t current_dlog[PROFILE_DLOG_COUNT];
static profile_sample_t *samples[PROFILE_PHASE_COUNT];
static size_t sample_counts[PROFILE_PHASE_COUNT];
static size_t sample_capacities[PROFILE_PHASE_COUNT];
static int phase_active;
static int represent_integer_depth;
static int measured_stage_depth;
static int dlog_depth;

static void
profile_add(profile_bucket_id_t bucket, uint64_t start)
{
    if (!phase_active) {
        return;
    }
    current_buckets[bucket].calls++;
    current_buckets[bucket].cycles += (uint64_t)cpucycles() - start;
}

static void
profile_add_dlog(profile_dlog_stage_t stage, uint64_t start)
{
    if (phase_active && dlog_depth != 0) {
        current_dlog[stage] += (uint64_t)cpucycles() - start;
    }
}

static void
profile_enter_measured_stage(void)
{
    if (phase_active) {
        measured_stage_depth++;
    }
}

static void
profile_leave_measured_stage(void)
{
    if (phase_active) {
        measured_stage_depth--;
    }
}

static void
profile_add_uncovered(profile_bucket_id_t bucket, uint64_t start)
{
    if (measured_stage_depth != 0) {
        return;
    }
    profile_add(bucket, start);
}

static void
profile_add_bigint(uint64_t start)
{
    if (represent_integer_depth != 0 || measured_stage_depth != 0) {
        return;
    }
    profile_add(PROFILE_BUCKET_BIGINT, start);
}

static void
profile_add_bucket(profile_bucket_id_t bucket, uint64_t start)
{
    if (bucket == PROFILE_BUCKET_BIGINT) {
        profile_add_bigint(start);
    } else {
        profile_add_uncovered(bucket, start);
    }
}

#define PROFILE_WRAP_VOID_1(wrapper, real, bucket, t1) \
    void real(t1); \
    void wrapper(t1 a) \
    { \
        const uint64_t start = (uint64_t)cpucycles(); \
        real(a); \
        profile_add_bucket((bucket), start); \
    }

#define PROFILE_WRAP_VOID_2(wrapper, real, bucket, t1, t2) \
    void real(t1, t2); \
    void wrapper(t1 a, t2 b) \
    { \
        const uint64_t start = (uint64_t)cpucycles(); \
        real(a, b); \
        profile_add_bucket((bucket), start); \
    }

#define PROFILE_WRAP_VOID_3(wrapper, real, bucket, t1, t2, t3) \
    void real(t1, t2, t3); \
    void wrapper(t1 a, t2 b, t3 c) \
    { \
        const uint64_t start = (uint64_t)cpucycles(); \
        real(a, b, c); \
        profile_add_bucket((bucket), start); \
    }

#define PROFILE_WRAP_INT_1(wrapper, real, bucket, t1) \
    int real(t1); \
    int wrapper(t1 a) \
    { \
        const uint64_t start = (uint64_t)cpucycles(); \
        const int ret = real(a); \
        profile_add_bucket((bucket), start); \
        return ret; \
    }

#define PROFILE_WRAP_INT_2(wrapper, real, bucket, t1, t2) \
    int real(t1, t2); \
    int wrapper(t1 a, t2 b) \
    { \
        const uint64_t start = (uint64_t)cpucycles(); \
        const int ret = real(a, b); \
        profile_add_bucket((bucket), start); \
        return ret; \
    }

#define PROFILE_WRAP_INT_3(wrapper, real, bucket, t1, t2, t3) \
    int real(t1, t2, t3); \
    int wrapper(t1 a, t2 b, t3 c) \
    { \
        const uint64_t start = (uint64_t)cpucycles(); \
        const int ret = real(a, b, c); \
        profile_add_bucket((bucket), start); \
        return ret; \
    }

PROFILE_WRAP_VOID_1(__wrap_ibz_init, __real_ibz_init, PROFILE_BUCKET_BIGINT, ibz_t *)
PROFILE_WRAP_VOID_1(__wrap_ibz_finalize, __real_ibz_finalize, PROFILE_BUCKET_BIGINT, ibz_t *)
PROFILE_WRAP_VOID_1(__wrap_ibz_vec_4_init, __real_ibz_vec_4_init, PROFILE_BUCKET_BIGINT, ibz_vec_4_t *)
PROFILE_WRAP_VOID_1(__wrap_ibz_vec_4_finalize, __real_ibz_vec_4_finalize, PROFILE_BUCKET_BIGINT, ibz_vec_4_t *)
PROFILE_WRAP_VOID_1(__wrap_ibz_mat_2x2_init, __real_ibz_mat_2x2_init, PROFILE_BUCKET_BIGINT, ibz_mat_2x2_t *)
PROFILE_WRAP_VOID_1(__wrap_ibz_mat_2x2_finalize, __real_ibz_mat_2x2_finalize, PROFILE_BUCKET_BIGINT, ibz_mat_2x2_t *)
PROFILE_WRAP_VOID_2(__wrap_ibz_set, __real_ibz_set, PROFILE_BUCKET_BIGINT, ibz_t *, int64_t)
PROFILE_WRAP_VOID_2(__wrap_ibz_copy, __real_ibz_copy, PROFILE_BUCKET_BIGINT, ibz_t *, const ibz_t *)
PROFILE_WRAP_VOID_2(__wrap_ibz_to_digits, __real_ibz_to_digits, PROFILE_BUCKET_BIGINT, digit_t *, const ibz_t *)
PROFILE_WRAP_VOID_3(__wrap_ibz_add, __real_ibz_add, PROFILE_BUCKET_BIGINT, ibz_t *, const ibz_t *, const ibz_t *)
PROFILE_WRAP_VOID_3(__wrap_ibz_sub, __real_ibz_sub, PROFILE_BUCKET_BIGINT, ibz_t *, const ibz_t *, const ibz_t *)
PROFILE_WRAP_VOID_3(__wrap_ibz_mul, __real_ibz_mul, PROFILE_BUCKET_BIGINT, ibz_t *, const ibz_t *, const ibz_t *)
PROFILE_WRAP_VOID_3(__wrap_ibz_div_2exp, __real_ibz_div_2exp, PROFILE_BUCKET_BIGINT, ibz_t *, const ibz_t *, uint64_t)
PROFILE_WRAP_VOID_3(__wrap_ibz_mod, __real_ibz_mod, PROFILE_BUCKET_BIGINT, ibz_t *, const ibz_t *, const ibz_t *)
PROFILE_WRAP_VOID_3(__wrap_ibz_gcd, __real_ibz_gcd, PROFILE_BUCKET_BIGINT, ibz_t *, const ibz_t *, const ibz_t *)
PROFILE_WRAP_VOID_3(__wrap_ibz_pow, __real_ibz_pow, PROFILE_BUCKET_BIGINT, ibz_t *, const ibz_t *, int64_t)
PROFILE_WRAP_INT_1(__wrap_ibz_is_one, __real_ibz_is_one, PROFILE_BUCKET_BIGINT, const ibz_t *)
PROFILE_WRAP_INT_2(__wrap_ibz_divides, __real_ibz_divides, PROFILE_BUCKET_BIGINT, const ibz_t *, const ibz_t *)
PROFILE_WRAP_INT_3(__wrap_ibz_rand_interval, __real_ibz_rand_interval, PROFILE_BUCKET_BIGINT, ibz_t *, const ibz_t *, const ibz_t *)

void __real_ibz_div(ibz_t *quotient, ibz_t *remainder, const ibz_t *a, const ibz_t *b);
void
__wrap_ibz_div(ibz_t *quotient, ibz_t *remainder, const ibz_t *a, const ibz_t *b)
{
    const uint64_t start = (uint64_t)cpucycles();
    __real_ibz_div(quotient, remainder, a, b);
    profile_add_bigint(start);
}

void __real_ibz_copy_digits(ibz_t *target, const digit_t *dig, int dig_len);
void
__wrap_ibz_copy_digits(ibz_t *target, const digit_t *dig, int dig_len)
{
    const uint64_t start = (uint64_t)cpucycles();
    __real_ibz_copy_digits(target, dig, dig_len);
    profile_add_bigint(start);
}

int64_t __real_ibz_get(const ibz_t *i);
int64_t
__wrap_ibz_get(const ibz_t *i)
{
    const uint64_t start = (uint64_t)cpucycles();
    const int64_t ret = __real_ibz_get(i);
    profile_add_bigint(start);
    return ret;
}

int __real_ibz_invmod(ibz_t *inv, const ibz_t *a, const ibz_t *mod);
int
__wrap_ibz_invmod(ibz_t *inv, const ibz_t *a, const ibz_t *mod)
{
    const uint64_t start = (uint64_t)cpucycles();
    const int ret = __real_ibz_invmod(inv, a, mod);
    const uint64_t end = (uint64_t)cpucycles();

    if (phase_active && represent_integer_depth == 0 && measured_stage_depth == 0) {
        current_buckets[PROFILE_BUCKET_BIGINT].calls++;
        current_buckets[PROFILE_BUCKET_BIGINT].cycles += end - start;
        current_buckets[PROFILE_BUCKET_BIGINT_INVMOD].calls++;
        current_buckets[PROFILE_BUCKET_BIGINT_INVMOD].cycles += end - start;
    }
    return ret;
}

int __real_ibz_rand_interval_with_state(ibz_t *rand,
                                        const ibz_t *a,
                                        const ibz_t *b,
                                        shake256ctx *state);
int
__wrap_ibz_rand_interval_with_state(ibz_t *rand,
                                    const ibz_t *a,
                                    const ibz_t *b,
                                    shake256ctx *state)
{
    const uint64_t start = (uint64_t)cpucycles();
    const int ret = __real_ibz_rand_interval_with_state(rand, a, b, state);
    profile_add_bigint(start);
    return ret;
}

int __real_represent_integer(quat_alg_elem_t *gamma,
                             ibz_t *n_gamma,
                             const quat_alg_t *Bpoo);
int
__wrap_represent_integer(quat_alg_elem_t *gamma, ibz_t *n_gamma, const quat_alg_t *Bpoo)
{
    const uint64_t start = (uint64_t)cpucycles();
    int ret;

    profile_enter_measured_stage();
    represent_integer_depth++;
    ret = __real_represent_integer(gamma, n_gamma, Bpoo);
    represent_integer_depth--;
    profile_leave_measured_stage();
    profile_add_uncovered(PROFILE_BUCKET_REPRESENT_INTEGER, start);
    return ret;
}

void __real_ec_curve_to_basis_5(ec_basis_t *PQ5, const ec_curve_t *curve);
void
__wrap_ec_curve_to_basis_5(ec_basis_t *PQ5, const ec_curve_t *curve)
{
    const uint64_t start = (uint64_t)cpucycles();
    profile_enter_measured_stage();
    __real_ec_curve_to_basis_5(PQ5, curve);
    profile_leave_measured_stage();
    profile_add_uncovered(PROFILE_BUCKET_TORSION_BASIS, start);
}

void __real_ec_curve_to_basis_35(ec_basis_t *PQ35, const ec_curve_t *curve);
void
__wrap_ec_curve_to_basis_35(ec_basis_t *PQ35, const ec_curve_t *curve)
{
    const uint64_t start = (uint64_t)cpucycles();
    profile_enter_measured_stage();
    __real_ec_curve_to_basis_35(PQ35, curve);
    profile_leave_measured_stage();
    profile_add_uncovered(PROFILE_BUCKET_TORSION_BASIS, start);
}

void __real_lift_basis(jac_point_t *P, jac_point_t *Q, ec_basis_t *B, ec_curve_t *E);
void
__wrap_lift_basis(jac_point_t *P, jac_point_t *Q, ec_basis_t *B, ec_curve_t *E)
{
    const uint64_t start = (uint64_t)cpucycles();

    profile_enter_measured_stage();
    __real_lift_basis(P, Q, B, E);
    profile_leave_measured_stage();
    if (dlog_depth != 0) {
        profile_add_dlog(PROFILE_DLOG_LIFT_BASIS, start);
    }
    profile_add_uncovered(PROFILE_BUCKET_LIFT_BASIS, start);
}

void __real_fp2_sqrt(fp2_t *x);
void
__wrap_fp2_sqrt(fp2_t *x)
{
    const uint64_t start = (uint64_t)cpucycles();
    __real_fp2_sqrt(x);
    profile_add_uncovered(PROFILE_BUCKET_FP2_SQRT_64, start);
}

void __real_fp2_51_sqrt(fp2_51t *x);
void
__wrap_fp2_51_sqrt(fp2_51t *x)
{
    const uint64_t start = (uint64_t)cpucycles();
    __real_fp2_51_sqrt(x);
    profile_add_dlog(PROFILE_DLOG_LIFT_BASIS, start);
    profile_add_uncovered(PROFILE_BUCKET_FP2_51_SQRT, start);
}

void __real_fp2_51_batched_inv(fp2_51t *x, int len);
void
__wrap_fp2_51_batched_inv(fp2_51t *x, int len)
{
    const uint64_t start = (uint64_t)cpucycles();
    __real_fp2_51_batched_inv(x, len);
    if (dlog_depth != 0) {
        if (len == 4) {
            profile_add_dlog(PROFILE_DLOG_LIFT_BASIS, start);
        } else if (len == 5) {
            profile_add_dlog(PROFILE_DLOG_RATIO_INVERSION, start);
        } else {
            profile_add_dlog(PROFILE_DLOG_INPUT_NORMALIZATION, start);
        }
    }
    profile_add_uncovered(PROFILE_BUCKET_FP2_51_BATCHED_INV, start);
}

int __real_SHAKE256(unsigned char *output,
                    size_t outputByteLen,
                    const unsigned char *input,
                    size_t inputByteLen);
int
__wrap_SHAKE256(unsigned char *output,
                size_t outputByteLen,
                const unsigned char *input,
                size_t inputByteLen)
{
    const uint64_t start = (uint64_t)cpucycles();

    profile_enter_measured_stage();
    const int ret = __real_SHAKE256(output, outputByteLen, input, inputByteLen);
    profile_leave_measured_stage();
    profile_add_uncovered(PROFILE_BUCKET_SHAKE256, start);
    return ret;
}

void __real_shake256_absorb(shake256ctx *state, const uint8_t *input, size_t inlen);
void
__wrap_shake256_absorb(shake256ctx *state, const uint8_t *input, size_t inlen)
{
    const uint64_t start = (uint64_t)cpucycles();

    profile_enter_measured_stage();
    __real_shake256_absorb(state, input, inlen);
    profile_leave_measured_stage();
    profile_add_uncovered(PROFILE_BUCKET_SHAKE256, start);
}

void __real_shake256_ctx_release(shake256ctx *state);
void
__wrap_shake256_ctx_release(shake256ctx *state)
{
    const uint64_t start = (uint64_t)cpucycles();

    profile_enter_measured_stage();
    __real_shake256_ctx_release(state);
    profile_leave_measured_stage();
    profile_add_uncovered(PROFILE_BUCKET_SHAKE256, start);
}

int __real_theta_chain_compute1x(vfp2_t out[HD_OPT_CHAIN_FIXED_SLOTS],
                                 fp8_51 *out_curve,
                                 const fp8_51 *kernel_X,
                                 const fp8_51 *kernel_Z,
                                 const fp8_51 *A24,
                                 const fp8_51 *C24,
                                 const fp8_51 *A_lift,
                                 const fp8_51 *xP,
                                 const fp8_51 *yP,
                                 const theta_chain_eval_point_51t eval[6],
                                 int e,
                                 const int *strategy);
int
__wrap_theta_chain_compute1x(vfp2_t out[HD_OPT_CHAIN_FIXED_SLOTS],
                             fp8_51 *out_curve,
                             const fp8_51 *kernel_X,
                             const fp8_51 *kernel_Z,
                             const fp8_51 *A24,
                             const fp8_51 *C24,
                             const fp8_51 *A_lift,
                             const fp8_51 *xP,
                             const fp8_51 *yP,
                             const theta_chain_eval_point_51t eval[6],
                             int e,
                             const int *strategy)
{
    const uint64_t start = (uint64_t)cpucycles();
    int ok;

    profile_enter_measured_stage();
    ok = __real_theta_chain_compute1x(out, out_curve, kernel_X, kernel_Z,
                                      A24, C24, A_lift, xP, yP, eval,
                                      e, strategy);
    profile_leave_measured_stage();
    profile_add_uncovered(PROFILE_BUCKET_THETA_CHAIN, start);
    return ok;
}

void __real_ec_dlog_weil_35_pairing_parallel_51(digit_t *scalarP1,
                                                 digit_t *scalarQ1,
                                                 digit_t *scalarP2,
                                                 digit_t *scalarQ2,
                                                 ec_basis_51t *PQ,
                                                 ec_basis_51t *basis,
                                                 ec_point_51t *curve);
void
__wrap_ec_dlog_weil_35_pairing_parallel_51(digit_t *scalarP1,
                                           digit_t *scalarQ1,
                                           digit_t *scalarP2,
                                           digit_t *scalarQ2,
                                           ec_basis_51t *PQ,
                                           ec_basis_51t *basis,
                                           ec_point_51t *curve)
{
    const uint64_t start = (uint64_t)cpucycles();
    dlog_depth++;
    profile_enter_measured_stage();
    __real_ec_dlog_weil_35_pairing_parallel_51(scalarP1, scalarQ1, scalarP2,
                                               scalarQ2, PQ, basis, curve);
    profile_leave_measured_stage();
    dlog_depth--;
    profile_add_uncovered(PROFILE_BUCKET_DLOG35, start);
}

void __real_ec_dlog_weil_5_pairing_parallel_51(digit_t *scalarP1,
                                                digit_t *scalarQ1,
                                                digit_t *scalarP2,
                                                digit_t *scalarQ2,
                                                ec_basis_51t *PQ,
                                                ec_basis_51t *basis,
                                                ec_point_51t *curve);
void
__wrap_ec_dlog_weil_5_pairing_parallel_51(digit_t *scalarP1,
                                          digit_t *scalarQ1,
                                          digit_t *scalarP2,
                                          digit_t *scalarQ2,
                                          ec_basis_51t *PQ,
                                          ec_basis_51t *basis,
                                          ec_point_51t *curve)
{
    const uint64_t start = (uint64_t)cpucycles();
    dlog_depth++;
    profile_enter_measured_stage();
    __real_ec_dlog_weil_5_pairing_parallel_51(scalarP1, scalarQ1, scalarP2,
                                              scalarQ2, PQ, basis, curve);
    profile_leave_measured_stage();
    dlog_depth--;
    profile_add_uncovered(PROFILE_BUCKET_DLOG5, start);
}

void __real_vec_3isog_strategy(ec_point_51t *R,
                               ec_point_51t *A24,
                               ec_point_51t *pts,
                               unsigned short eval_npts,
                               uint8_t e);
void
__wrap_vec_3isog_strategy(ec_point_51t *R,
                          ec_point_51t *A24,
                          ec_point_51t *pts,
                          unsigned short eval_npts,
                          uint8_t e)
{
    const uint64_t start = (uint64_t)cpucycles();

    profile_enter_measured_stage();
    __real_vec_3isog_strategy(R, A24, pts, eval_npts, e);
    profile_leave_measured_stage();
    profile_add_uncovered(PROFILE_BUCKET_VEC3ISOG, start);
}

void __real_ladder3pt_2x4x1x1w(ec_point_51t *R,
                               ec_point_51t *_R,
                               const ec_point_51t *P,
                               const ec_point_51t *Q,
                               const ec_point_51t *PQ,
                               const ec_point_51t *_P,
                               const ec_point_51t *_Q,
                               const ec_point_51t *_PQ,
                               fp2_51t *A,
                               fp2_51t *_A,
                               const digit_t *m,
                               size_t mbitlen);
void
__wrap_ladder3pt_2x4x1x1w(ec_point_51t *R,
                          ec_point_51t *_R,
                          const ec_point_51t *P,
                          const ec_point_51t *Q,
                          const ec_point_51t *PQ,
                          const ec_point_51t *_P,
                          const ec_point_51t *_Q,
                          const ec_point_51t *_PQ,
                          fp2_51t *A,
                          fp2_51t *_A,
                          const digit_t *m,
                          size_t mbitlen)
{
    const uint64_t start = (uint64_t)cpucycles();

    profile_enter_measured_stage();
    __real_ladder3pt_2x4x1x1w(R, _R, P, Q, PQ, _P, _Q, _PQ,
                              A, _A, m, mbitlen);
    profile_leave_measured_stage();
    profile_add_uncovered(PROFILE_BUCKET_LADDER3PT_2X, start);
}

void __real_ec_normalize_point(ec_point_t *P);
void
__wrap_ec_normalize_point(ec_point_t *P)
{
    const uint64_t start = (uint64_t)cpucycles();

    profile_enter_measured_stage();
    __real_ec_normalize_point(P);
    profile_leave_measured_stage();
    profile_add_uncovered(PROFILE_BUCKET_EC_NORMALIZE, start);
}

void __real_ladder_8x1x1x1w(ec_point_51t QnP[8],
                            ec_point_51t nP[8],
                            const ec_point_51t P[8],
                            const ec_point_51t Q[8],
                            const ec_point_51t PQ[8],
                            const fp2_51t ixP[8],
                            const fp2_51t ixQ[8],
                            const fp2_51t ixPQ[8],
                            const fp2_51t A24[8],
                            const digit_t *m,
                            size_t mbitlen);
void
__wrap_ladder_8x1x1x1w(ec_point_51t QnP[8],
                        ec_point_51t nP[8],
                        const ec_point_51t P[8],
                        const ec_point_51t Q[8],
                        const ec_point_51t PQ[8],
                        const fp2_51t ixP[8],
                        const fp2_51t ixQ[8],
                        const fp2_51t ixPQ[8],
                        const fp2_51t A24[8],
                        const digit_t *m,
                        size_t mbitlen)
{
    const uint64_t start = (uint64_t)cpucycles();

    __real_ladder_8x1x1x1w(QnP, nP, P, Q, PQ, ixP, ixQ, ixPQ,
                           A24, m, mbitlen);
    profile_add_dlog(PROFILE_DLOG_LADDERS, start);
}

void __real_cubical_ladder2x_2x4x1x1w(ec_point_51t *QnP,
                                      ec_point_51t *nP,
                                      ec_point_51t *PnQ,
                                      ec_point_51t *nQ,
                                      const ec_point_51t *P,
                                      const ec_point_51t *Q,
                                      const ec_point_51t *PQ,
                                      const fp2_51t *ixP,
                                      const fp2_51t *ixQ,
                                      const fp2_51t *ixPQ,
                                      const fp2_51t *A,
                                      const digit_t *m,
                                      size_t mbitlen);
void
__wrap_cubical_ladder2x_2x4x1x1w(ec_point_51t *QnP,
                                  ec_point_51t *nP,
                                  ec_point_51t *PnQ,
                                  ec_point_51t *nQ,
                                  const ec_point_51t *P,
                                  const ec_point_51t *Q,
                                  const ec_point_51t *PQ,
                                  const fp2_51t *ixP,
                                  const fp2_51t *ixQ,
                                  const fp2_51t *ixPQ,
                                  const fp2_51t *A,
                                  const digit_t *m,
                                  size_t mbitlen)
{
    const uint64_t start = (uint64_t)cpucycles();

    __real_cubical_ladder2x_2x4x1x1w(QnP, nP, PnQ, nQ, P, Q, PQ,
                                     ixP, ixQ, ixPQ, A, m, mbitlen);
    profile_add_dlog(PROFILE_DLOG_LADDERS, start);
}

int __real_xDBLMUL_2x4x1x1w(ec_point_51t S[2],
                            const ec_point_51t P_norm[2],
                            const digit_t k[2][NWORDS_ORDER],
                            const ec_point_51t Q_norm[2],
                            const digit_t l[2][NWORDS_ORDER],
                            const ec_point_51t PpQ_norm[2],
                            const ec_point_51t PmQ_norm[2],
                            const unsigned kbits[2],
                            const fp2_51t A_affine[2]);
int
__wrap_xDBLMUL_2x4x1x1w(ec_point_51t S[2],
                        const ec_point_51t P_norm[2],
                        const digit_t k[2][NWORDS_ORDER],
                        const ec_point_51t Q_norm[2],
                        const digit_t l[2][NWORDS_ORDER],
                        const ec_point_51t PpQ_norm[2],
                        const ec_point_51t PmQ_norm[2],
                        const unsigned kbits[2],
                        const fp2_51t A_affine[2])
{
    const uint64_t start = (uint64_t)cpucycles();
    int ok;

    profile_enter_measured_stage();
    ok = __real_xDBLMUL_2x4x1x1w(S, P_norm, k, Q_norm, l,
                                 PpQ_norm, PmQ_norm, kbits,
                                 A_affine);
    profile_leave_measured_stage();
    profile_add_uncovered(PROFILE_BUCKET_XDBLMUL_2X4, start);
    return ok;
}

int __real_xDBLMUL_1x4x2x1w_package(xdbmul_1x4x2x1w_package_t *pack,
                                    const ec_point_51t *P_norm,
                                    const digit_t k[NWORDS_ORDER],
                                    const ec_point_51t *Q_norm,
                                    const digit_t l[NWORDS_ORDER],
                                    const ec_point_51t *PpQ_norm,
                                    const ec_point_51t *PmQ_norm,
                                    unsigned kbits,
                                    const fp2_51t *A_affine);
int
__wrap_xDBLMUL_1x4x2x1w_package(xdbmul_1x4x2x1w_package_t *pack,
                                const ec_point_51t *P_norm,
                                const digit_t k[NWORDS_ORDER],
                                const ec_point_51t *Q_norm,
                                const digit_t l[NWORDS_ORDER],
                                const ec_point_51t *PpQ_norm,
                                const ec_point_51t *PmQ_norm,
                                unsigned kbits,
                                const fp2_51t *A_affine)
{
    const uint64_t start = (uint64_t)cpucycles();
    int ok;

    profile_enter_measured_stage();
    ok = __real_xDBLMUL_1x4x2x1w_package(pack, P_norm, k, Q_norm, l,
                                         PpQ_norm, PmQ_norm, kbits,
                                         A_affine);
    profile_leave_measured_stage();
    profile_add_uncovered(PROFILE_BUCKET_XDBLMUL_1X4_PACK, start);
    return ok;
}

int __real_xDBLMUL_1x4x2x1w(ec_point_51t *S,
                            const xdbmul_1x4x2x1w_package_t *pack);
int
__wrap_xDBLMUL_1x4x2x1w(ec_point_51t *S, const xdbmul_1x4x2x1w_package_t *pack)
{
    const uint64_t start = (uint64_t)cpucycles();
    int ok;

    profile_enter_measured_stage();
    ok = __real_xDBLMUL_1x4x2x1w(S, pack);
    profile_leave_measured_stage();
    profile_add_uncovered(PROFILE_BUCKET_XDBLMUL_1X4, start);
    return ok;
}

void __real_xMUL_2x4x1x1w(ec_point_51t *Q0,
                          ec_point_51t *Q1,
                          const ec_point_51t *P0,
                          const ec_point_51t *P1,
                          const digit_t k0[NWORDS_ORDER],
                          const digit_t k1[NWORDS_ORDER],
                          unsigned kbits,
                          const fp2_51t *A0,
                          const fp2_51t *A1);
void
__wrap_xMUL_2x4x1x1w(ec_point_51t *Q0,
                     ec_point_51t *Q1,
                     const ec_point_51t *P0,
                     const ec_point_51t *P1,
                     const digit_t k0[NWORDS_ORDER],
                     const digit_t k1[NWORDS_ORDER],
                     unsigned kbits,
                     const fp2_51t *A0,
                     const fp2_51t *A1)
{
    const uint64_t start = (uint64_t)cpucycles();
    profile_enter_measured_stage();
    __real_xMUL_2x4x1x1w(Q0, Q1, P0, P1, k0, k1, kbits, A0, A1);
    profile_leave_measured_stage();
    profile_add_uncovered(PROFILE_BUCKET_XMUL_2X4, start);
}

void __real_xMUL_4x2x1x1w(ec_point_51t *P1,
                          ec_point_51t *P2,
                          ec_point_51t *P3,
                          ec_point_51t *P4,
                          const digit_t w1[NWORDS_ORDER],
                          const digit_t w2[NWORDS_ORDER],
                          unsigned kbits,
                          const fp2_51t *A24,
                          const fp2_51t *_A24,
                          const fp2_51t *C24,
                          const fp2_51t *_C24);
void
__wrap_xMUL_4x2x1x1w(ec_point_51t *P1,
                     ec_point_51t *P2,
                     ec_point_51t *P3,
                     ec_point_51t *P4,
                     const digit_t w1[NWORDS_ORDER],
                     const digit_t w2[NWORDS_ORDER],
                     unsigned kbits,
                     const fp2_51t *A24,
                     const fp2_51t *_A24,
                     const fp2_51t *C24,
                     const fp2_51t *_C24)
{
    const uint64_t start = (uint64_t)cpucycles();
    profile_enter_measured_stage();
    __real_xMUL_4x2x1x1w(P1, P2, P3, P4, w1, w2, kbits, A24, _A24, C24, _C24);
    profile_leave_measured_stage();
    profile_add_uncovered(PROFILE_BUCKET_XMUL_4X, start);
}

void __real_xMUL_8x1x1x1w(ec_point_51t Q[8],
                          const ec_point_51t P[8],
                          const digit_t k[8][NWORDS_ORDER],
                          unsigned kbits,
                          const fp2_51t A24plus[8],
                          const fp2_51t C24[8]);
void
__wrap_xMUL_8x1x1x1w(ec_point_51t Q[8],
                     const ec_point_51t P[8],
                     const digit_t k[8][NWORDS_ORDER],
                     unsigned kbits,
                     const fp2_51t A24plus[8],
                     const fp2_51t C24[8])
{
    const uint64_t start = (uint64_t)cpucycles();
    profile_enter_measured_stage();
    __real_xMUL_8x1x1x1w(Q, P, k, kbits, A24plus, C24);
    profile_leave_measured_stage();
    profile_add_uncovered(PROFILE_BUCKET_XMUL_8X, start);
}

void __real_vec_biscalar_8x1w(ec_point_51t *S,
                              const ec_point_51t *P,
                              const ec_point_51t *Q,
                              const ec_point_51t *PmQ,
                              const uint64_t *k,
                              const uint64_t *l,
                              const fp2_51t *A24plus,
                              const fp2_51t *C24,
                              unsigned kbits,
                              const fp2_51t *_A24plus,
                              const fp2_51t *_C24);
void
__wrap_vec_biscalar_8x1w(ec_point_51t *S,
                         const ec_point_51t *P,
                         const ec_point_51t *Q,
                         const ec_point_51t *PmQ,
                         const uint64_t *k,
                         const uint64_t *l,
                         const fp2_51t *A24plus,
                         const fp2_51t *C24,
                         unsigned kbits,
                         const fp2_51t *_A24plus,
                         const fp2_51t *_C24)
{
    const uint64_t start = (uint64_t)cpucycles();
    profile_enter_measured_stage();
    __real_vec_biscalar_8x1w(S, P, Q, PmQ, k, l, A24plus, C24,
                             kbits, _A24plus, _C24);
    profile_leave_measured_stage();
    profile_add_uncovered(PROFILE_BUCKET_BISCALAR_8X, start);
}

#define keygen profile_keygen_impl
#define encrypt profile_encrypt_impl
#define decrypt profile_decrypt_impl
#define check_ct profile_check_ct_impl
#define encaps profile_encaps_impl
#define decaps profile_decaps_impl
#include "poke.c"
#undef decaps
#undef encaps
#undef check_ct
#undef decrypt
#undef encrypt
#undef keygen

static int
profile_reserve(profile_phase_t phase)
{
    profile_sample_t *new_samples;
    size_t capacity;

    if (sample_counts[phase] < sample_capacities[phase]) {
        return 1;
    }

    capacity = sample_capacities[phase] == 0 ? 16 : 2 * sample_capacities[phase];
    new_samples = realloc(samples[phase], capacity * sizeof(*new_samples));
    if (new_samples == NULL) {
        return 0;
    }

    samples[phase] = new_samples;
    sample_capacities[phase] = capacity;
    return 1;
}

static profile_sample_t
profile_make_sample(uint64_t total)
{
    profile_sample_t sample = { 0 };

    sample.total = total;
    sample.stages[PROFILE_STAGE_BIGINT_DERIVATION] =
        poke_r51_profile_disjoint_cycles(
            current_buckets[PROFILE_BUCKET_BIGINT].cycles,
            current_buckets[PROFILE_BUCKET_BIGINT_INVMOD].cycles);
    sample.stages[PROFILE_STAGE_INTEGER_REPRESENTATION] =
        current_buckets[PROFILE_BUCKET_REPRESENT_INTEGER].cycles;
    sample.stages[PROFILE_STAGE_THREE_ISOGENY_CHAIN] =
        current_buckets[PROFILE_BUCKET_VEC3ISOG].cycles;
    sample.stages[PROFILE_STAGE_TWO_TWO_ISOGENY_CHAIN] =
        current_buckets[PROFILE_BUCKET_THETA_CHAIN].cycles;
    sample.stages[PROFILE_STAGE_TORSION_BASIS] =
        current_buckets[PROFILE_BUCKET_TORSION_BASIS].cycles;
    sample.stages[PROFILE_STAGE_WEIL_DLOG] =
        current_buckets[PROFILE_BUCKET_DLOG35].cycles +
        current_buckets[PROFILE_BUCKET_DLOG5].cycles;
    sample.stages[PROFILE_STAGE_DOUBLE_SCALAR] =
        current_buckets[PROFILE_BUCKET_XDBLMUL_2X4].cycles +
        current_buckets[PROFILE_BUCKET_XDBLMUL_1X4_PACK].cycles +
        current_buckets[PROFILE_BUCKET_XDBLMUL_1X4].cycles +
        current_buckets[PROFILE_BUCKET_BISCALAR_8X].cycles;
    sample.stages[PROFILE_STAGE_SCALAR] = poke_r51_profile_scalar_cycles(
        current_buckets[PROFILE_BUCKET_XMUL_2X4].cycles,
        current_buckets[PROFILE_BUCKET_XMUL_4X].cycles,
        current_buckets[PROFILE_BUCKET_XMUL_8X].cycles,
        current_buckets[PROFILE_BUCKET_LADDER3PT_2X].cycles);
    sample.stages[PROFILE_STAGE_LIFT_BASIS] =
        current_buckets[PROFILE_BUCKET_LIFT_BASIS].cycles +
        current_buckets[PROFILE_BUCKET_FP2_51_SQRT].cycles;
    sample.stages[PROFILE_STAGE_POINT_NORMALIZATION] =
        current_buckets[PROFILE_BUCKET_FP2_51_BATCHED_INV].cycles +
        current_buckets[PROFILE_BUCKET_EC_NORMALIZE].cycles;
    sample.stages[PROFILE_STAGE_INTEGER_INVERSION] =
        current_buckets[PROFILE_BUCKET_BIGINT_INVMOD].cycles;
    sample.stages[PROFILE_STAGE_HASH_XOF] =
        current_buckets[PROFILE_BUCKET_SHAKE256].cycles;

    memcpy(sample.dlog, current_dlog, sizeof(sample.dlog));
    {
        uint64_t measured_dlog = 0;

        for (int stage = 0; stage < PROFILE_DLOG_RESIDUAL; stage++) {
            measured_dlog += sample.dlog[stage];
        }
        if (sample.stages[PROFILE_STAGE_WEIL_DLOG] > measured_dlog) {
            sample.dlog[PROFILE_DLOG_RESIDUAL] =
                sample.stages[PROFILE_STAGE_WEIL_DLOG] - measured_dlog;
        }
    }

    return sample;
}

static int
profile_run_phase(profile_phase_t phase, int (*fn)(void))
{
    uint64_t start;
    uint64_t total;
    int ok;

    memset(current_buckets, 0, sizeof(current_buckets));
    memset(current_dlog, 0, sizeof(current_dlog));
    measured_stage_depth = 0;
    represent_integer_depth = 0;
    dlog_depth = 0;

    start = (uint64_t)cpucycles();
    phase_active = 1;
    ok = fn();
    total = (uint64_t)cpucycles() - start;
    phase_active = 0;

    if (!ok) {
        return 0;
    }
    if (!profile_reserve(phase)) {
        fprintf(stderr, "r51_profile: unable to store sample\n");
        return 0;
    }
    samples[phase][sample_counts[phase]++] = profile_make_sample(total);
    return 1;
}

static poke_sk_t round_sk;
static poke_pk_t round_pk;
static poke_ct_t round_ct;
static unsigned char round_m[32];
static unsigned char round_seed[32];
static unsigned char round_dec_m[32];
static size_t round_dec_len;

static int
run_keygen_phase(void)
{
    return profile_keygen_impl(&round_sk, &round_pk);
}

static int
run_encrypt_phase(void)
{
    return profile_encrypt_impl(&round_ct, &round_pk, round_m, sizeof(round_m),
                                round_seed, sizeof(round_seed));
}

static int
run_decrypt_phase(void)
{
    memset(round_dec_m, 0, sizeof(round_dec_m));
    round_dec_len = 0;
    return profile_decrypt_impl(round_dec_m, &round_dec_len, &round_ct, &round_sk);
}

static int
run_round(void)
{
    randombytes(round_m, sizeof(round_m));
    randombytes(round_seed, sizeof(round_seed));

    if (!profile_run_phase(PROFILE_PHASE_KEYGEN, run_keygen_phase)) {
        printf("r51_profile: keygen failed\n");
        return 0;
    }
    if (!profile_run_phase(PROFILE_PHASE_ENCRYPT, run_encrypt_phase)) {
        printf("r51_profile: encrypt failed\n");
        return 0;
    }
    if (!profile_run_phase(PROFILE_PHASE_DECRYPT, run_decrypt_phase)) {
        printf("r51_profile: decrypt failed\n");
        return 0;
    }
    if (round_dec_len != sizeof(round_m) || memcmp(round_m, round_dec_m, sizeof(round_m)) != 0) {
        printf("r51_profile: decrypt mismatch\n");
        return 0;
    }
    return 1;
}

static double
profile_field_median(profile_phase_t phase, int stage, int nested)
{
    const size_t count = sample_counts[phase];
    uint64_t *values;
    double median;

    if (count == 0) {
        return 0.0;
    }
    values = malloc(count * sizeof(*values));
    if (values == NULL) {
        return 0.0;
    }
    for (size_t i = 0; i < count; i++) {
        if (stage < 0) {
            values[i] = samples[phase][i].total;
        } else if (nested) {
            values[i] = samples[phase][i].dlog[stage];
        } else {
            values[i] = samples[phase][i].stages[stage];
        }
    }
    median = poke_r51_profile_median(values, count);
    free(values);
    return median;
}

static double
profile_field_share_median(profile_phase_t phase, int stage, int nested)
{
    const size_t count = sample_counts[phase];
    uint64_t *numerators = malloc(count * sizeof(*numerators));
    uint64_t *denominators = malloc(count * sizeof(*denominators));
    double median;

    if (numerators == NULL || denominators == NULL) {
        free(numerators);
        free(denominators);
        return 0.0;
    }
    for (size_t i = 0; i < count; i++) {
        if (stage < 0) {
            numerators[i] = samples[phase][i].total;
        } else if (nested) {
            numerators[i] = samples[phase][i].dlog[stage];
        } else {
            numerators[i] = samples[phase][i].stages[stage];
        }
        denominators[i] = samples[phase][i].total;
    }
    median = poke_r51_profile_share_median(numerators, denominators, count);
    free(numerators);
    free(denominators);
    return median;
}

static double
profile_uninstrumented_median(profile_phase_t phase)
{
    const size_t count = sample_counts[phase];
    uint64_t *values;
    double median;

    values = malloc(count * sizeof(*values));
    if (values == NULL) {
        return 0.0;
    }
    for (size_t i = 0; i < count; i++) {
        uint64_t covered = 0;

        for (int stage = 0; stage < PROFILE_STAGE_COUNT; stage++) {
            covered += samples[phase][i].stages[stage];
        }
        values[i] = samples[phase][i].total > covered
                        ? samples[phase][i].total - covered
                        : 0;
    }
    median = poke_r51_profile_median(values, count);
    free(values);
    return median;
}

static double
profile_derived_share_median(profile_phase_t phase, int uncovered)
{
    const size_t count = sample_counts[phase];
    uint64_t *numerators = malloc(count * sizeof(*numerators));
    uint64_t *denominators = malloc(count * sizeof(*denominators));
    double median;

    if (numerators == NULL || denominators == NULL) {
        free(numerators);
        free(denominators);
        return 0.0;
    }
    for (size_t i = 0; i < count; i++) {
        uint64_t covered = 0;

        for (int stage = 0; stage < PROFILE_STAGE_COUNT; stage++) {
            covered += samples[phase][i].stages[stage];
        }
        denominators[i] = samples[phase][i].total;
        numerators[i] = uncovered
                            ? (denominators[i] > covered ? denominators[i] - covered : 0)
                            : covered;
    }
    median = poke_r51_profile_share_median(numerators, denominators, count);
    free(numerators);
    free(denominators);
    return median;
}

static void
profile_print_line(const char *name, double cycles, double share)
{
    printf("  %-42s %14.2f %s %6.2f%%\n", name, cycles, BENCH_UNITS, share);
}

static void
profile_report_phase(profile_phase_t phase)
{
    const size_t count = sample_counts[phase];
    double stage_medians[PROFILE_STAGE_COUNT] = { 0 };
    double dlog_medians[PROFILE_DLOG_COUNT] = { 0 };
    double total;
    double covered;

    if (count == 0) {
        return;
    }
    total = profile_field_median(phase, -1, 0);
    for (int stage = 0; stage < PROFILE_STAGE_COUNT; stage++) {
        stage_medians[stage] = profile_field_median(phase, stage, 0);
    }
    for (int stage = 0; stage < PROFILE_DLOG_COUNT; stage++) {
        dlog_medians[stage] = profile_field_median(phase, stage, 1);
    }

    printf("poke_r51_profile %s samples: %zu\n", phase_names[phase], count);
    profile_print_line("operation total median", total, 100.0);
    printf("  protocol helper categories (disjoint)\n");
    for (int stage = 0; stage < PROFILE_STAGE_COUNT; stage++) {
        if (stage_medians[stage] != 0.0) {
            profile_print_line(stage_names[stage],
                               stage_medians[stage],
                               profile_field_share_median(phase, stage, 0));
        }
    }
    covered = poke_r51_profile_row_sum_median(
        samples[phase][0].stages,
        count,
        PROFILE_STAGE_COUNT,
        sizeof(profile_sample_t) / sizeof(uint64_t));
    profile_print_line("covered subtotal",
                       covered,
                       profile_derived_share_median(phase, 0));
    profile_print_line("other/uninstrumented median",
                       profile_uninstrumented_median(phase),
                       profile_derived_share_median(phase, 1));

    if (dlog_medians[PROFILE_DLOG_LIFT_BASIS] != 0.0 ||
        dlog_medians[PROFILE_DLOG_LADDERS] != 0.0 ||
        dlog_medians[PROFILE_DLOG_RESIDUAL] != 0.0) {
        printf("  EC Weil-DLog internal medians (nested, not additive)\n");
        for (int stage = 0; stage < PROFILE_DLOG_COUNT; stage++) {
            if (dlog_medians[stage] != 0.0) {
                profile_print_line(dlog_stage_names[stage],
                                   dlog_medians[stage],
                                   profile_field_share_median(phase, stage, 1));
            }
        }
    }
}

static void
profile_report_phase_totals(void)
{
    size_t count = sample_counts[0];
    uint64_t *phase_cycles;
    uint64_t *round_cycles;
    double round_median;

    for (int phase = 1; phase < PROFILE_PHASE_COUNT; phase++) {
        if (sample_counts[phase] < count) {
            count = sample_counts[phase];
        }
    }
    if (count == 0) {
        return;
    }
    phase_cycles = malloc(count * sizeof(*phase_cycles));
    round_cycles = malloc(count * sizeof(*round_cycles));
    if (phase_cycles == NULL || round_cycles == NULL) {
        free(phase_cycles);
        free(round_cycles);
        return;
    }
    for (size_t i = 0; i < count; i++) {
        round_cycles[i] = 0;
        for (int phase = 0; phase < PROFILE_PHASE_COUNT; phase++) {
            round_cycles[i] += samples[phase][i].total;
        }
    }
    round_median = poke_r51_profile_median(round_cycles, count);
    printf("poke_r51_profile protocol-round samples: %zu\n", count);
    for (int phase = 0; phase < PROFILE_PHASE_COUNT; phase++) {
        for (size_t i = 0; i < count; i++) {
            phase_cycles[i] = samples[phase][i].total;
        }
        profile_print_line(phase_names[phase],
                           poke_r51_profile_median(phase_cycles, count),
                           poke_r51_profile_share_median(phase_cycles,
                                                         round_cycles,
                                                         count));
    }
    profile_print_line("keygen+encrypt+decrypt median", round_median, 100.0);
    free(phase_cycles);
    free(round_cycles);
}

static void
print_report(int loops)
{
    printf("poke_r51_profile requested_samples=%d units=%s\n", loops, BENCH_UNITS);
    printf("note=main categories time only protocol-direct helpers and are disjoint.\n");
    printf("note=EC Weil-DLog internal rows are nested context and are not additive.\n");
    printf("note=shares are medians of per-sample paired ratios.\n");

    profile_report_phase_totals();
    for (int phase = 0; phase < PROFILE_PHASE_COUNT; phase++) {
        profile_report_phase((profile_phase_t)phase);
    }
}

int
main(int argc, char **argv)
{
    int loops = 3;

    if (argc > 1) {
        loops = atoi(argv[1]);
    }
    if (loops <= 0) {
        loops = 1;
    }

    for (int i = 0; i < loops; i++) {
        if (!run_round()) {
            return 1;
        }
    }

    print_report(loops);
    return 0;
}
