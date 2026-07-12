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

#include <inttypes.h>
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
    PROFILE_STAGE_INTEGER_INVERSION,
    PROFILE_STAGE_HASH_XOF,
    PROFILE_STAGE_COUNT
} profile_stage_t;

typedef struct {
    uint64_t calls;
    uint64_t cycles;
} profile_bucket_t;

typedef struct {
    uint64_t total;
    uint64_t stages[PROFILE_STAGE_COUNT];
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
    "integer modular inversion",
    "hash/XOF"
};

static profile_bucket_t current_buckets[PROFILE_BUCKET_COUNT];
static profile_sample_t *samples[PROFILE_PHASE_COUNT];
static size_t sample_counts[PROFILE_PHASE_COUNT];
static size_t sample_capacities[PROFILE_PHASE_COUNT];
static int phase_active;
static int represent_integer_depth;
static int measured_stage_depth;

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

int __real_theta_chain_run51(ec_point_51t out_curve[2],
                             ec_point_51t out_point1[6],
                             ec_point_51t out_point2[6],
                             fp2_51t A_aff_out[2],
                             const fp2_51t A_aff_in[2],
                             const fp2_51t A[2],
                             const fp2_51t C[2],
                             const ec_point_51t kernel[4],
                             const ec_point_51t t1m2[2],
                             const theta_chain_eval_point_51t eval[6],
                             int e,
                             const int *strategy);
int
__wrap_theta_chain_run51(ec_point_51t out_curve[2],
                         ec_point_51t out_point1[6],
                         ec_point_51t out_point2[6],
                         fp2_51t A_aff_out[2],
                         const fp2_51t A_aff_in[2],
                         const fp2_51t A[2],
                         const fp2_51t C[2],
                         const ec_point_51t kernel[4],
                         const ec_point_51t t1m2[2],
                         const theta_chain_eval_point_51t eval[6],
                         int e,
                         const int *strategy)
{
    const uint64_t start = (uint64_t)cpucycles();
    int ok;

    profile_enter_measured_stage();
    ok = __real_theta_chain_run51(out_curve, out_point1, out_point2,
                                  A_aff_out, A_aff_in, A, C, kernel, t1m2,
                                  eval, e, strategy);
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
    profile_enter_measured_stage();
    __real_ec_dlog_weil_35_pairing_parallel_51(scalarP1, scalarQ1, scalarP2,
                                               scalarQ2, PQ, basis, curve);
    profile_leave_measured_stage();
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
    profile_enter_measured_stage();
    __real_ec_dlog_weil_5_pairing_parallel_51(scalarP1, scalarQ1, scalarP2,
                                              scalarQ2, PQ, basis, curve);
    profile_leave_measured_stage();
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
    sample.stages[PROFILE_STAGE_INTEGER_INVERSION] =
        current_buckets[PROFILE_BUCKET_BIGINT_INVMOD].cycles;
    sample.stages[PROFILE_STAGE_HASH_XOF] =
        current_buckets[PROFILE_BUCKET_SHAKE256].cycles;

    return sample;
}

static int
profile_validate_sample(profile_phase_t phase, const profile_sample_t *sample)
{
    uint64_t covered = 0;
    uint64_t other;

    for (int stage = 0; stage < PROFILE_STAGE_COUNT; stage++) {
        covered += sample->stages[stage];
    }
    if (!poke_r51_profile_accounting_other(sample->total, covered, &other)) {
        fprintf(stderr,
                "r51_profile: %s accounting exceeds total: covered=%" PRIu64
                " total=%" PRIu64 "\n",
                phase_names[phase], covered, sample->total);
        return 0;
    }
    return 1;
}

static int
profile_run_phase(profile_phase_t phase, int (*fn)(void))
{
    uint64_t start;
    uint64_t total;
    profile_sample_t sample;
    int ok;

    memset(current_buckets, 0, sizeof(current_buckets));
    measured_stage_depth = 0;
    represent_integer_depth = 0;

    start = (uint64_t)cpucycles();
    phase_active = 1;
    ok = fn();
    total = (uint64_t)cpucycles() - start;
    phase_active = 0;

    if (!ok) {
        return 0;
    }
    sample = profile_make_sample(total);
    if (!profile_validate_sample(phase, &sample)) {
        return 0;
    }
    if (!profile_reserve(phase)) {
        fprintf(stderr, "r51_profile: unable to store sample\n");
        return 0;
    }
    samples[phase][sample_counts[phase]++] = sample;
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
profile_share(uint64_t cycles, uint64_t total)
{
    return total == 0 ? 0.0 : 100.0 * (double)cycles / (double)total;
}

static void
profile_print_line(const char *name, double cycles, double share)
{
    printf("  %-42s %14.2f %s %6.2f%%\n", name, cycles, BENCH_UNITS, share);
}

static void
profile_report_phase(profile_phase_t phase, size_t selected)
{
    const size_t count = sample_counts[phase];
    const profile_sample_t *sample;
    uint64_t covered = 0;
    uint64_t uncovered;

    if (selected >= count) {
        return;
    }
    sample = &samples[phase][selected];

    printf("poke_r51_profile %s samples: %zu\n", phase_names[phase], count);
    profile_print_line("operation total (selected round)", sample->total, 100.0);
    printf("  protocol helper categories (disjoint)\n");
    for (int stage = 0; stage < PROFILE_STAGE_COUNT; stage++) {
        const uint64_t cycles = sample->stages[stage];

        covered += cycles;
        if (cycles != 0) {
            profile_print_line(stage_names[stage],
                               cycles,
                               profile_share(cycles, sample->total));
        }
    }
    if (!poke_r51_profile_accounting_other(sample->total, covered, &uncovered)) {
        return;
    }
    profile_print_line("covered subtotal",
                       covered,
                       profile_share(covered, sample->total));
    profile_print_line("other/uninstrumented",
                       uncovered,
                       profile_share(uncovered, sample->total));

}

static size_t
profile_report_phase_totals(void)
{
    size_t count = sample_counts[0];
    uint64_t *round_cycles;
    size_t selected;

    for (int phase = 1; phase < PROFILE_PHASE_COUNT; phase++) {
        if (sample_counts[phase] < count) {
            count = sample_counts[phase];
        }
    }
    if (count == 0) {
        return SIZE_MAX;
    }
    round_cycles = malloc(count * sizeof(*round_cycles));
    if (round_cycles == NULL) {
        return SIZE_MAX;
    }
    for (size_t i = 0; i < count; i++) {
        round_cycles[i] = 0;
        for (int phase = 0; phase < PROFILE_PHASE_COUNT; phase++) {
            round_cycles[i] += samples[phase][i].total;
        }
    }
    selected = poke_r51_profile_lower_median_index(round_cycles, count);
    if (selected == SIZE_MAX) {
        free(round_cycles);
        return SIZE_MAX;
    }
    printf("poke_r51_profile protocol-round samples: %zu\n", count);
    printf("poke_r51_profile selection: lower-median round sample %zu/%zu\n",
           selected + 1, count);
    for (int phase = 0; phase < PROFILE_PHASE_COUNT; phase++) {
        const uint64_t cycles = samples[phase][selected].total;

        profile_print_line(phase_names[phase],
                           cycles,
                           profile_share(cycles, round_cycles[selected]));
    }
    profile_print_line("keygen+encrypt+decrypt selected round",
                       round_cycles[selected], 100.0);
    free(round_cycles);
    return selected;
}

static void
print_report(int loops)
{
    size_t selected;

    printf("poke_r51_profile requested_samples=%d units=%s\n", loops, BENCH_UNITS);
    printf("note=all reported values use one lower-median protocol round.\n");
    printf("note=main categories time only protocol-direct helpers and are disjoint.\n");
    printf("note=covered subtotal plus other/uninstrumented equals each operation total.\n");
    printf("note=shares use the selected operation total.\n");

    selected = profile_report_phase_totals();
    if (selected == SIZE_MAX) {
        return;
    }
    for (int phase = 0; phase < PROFILE_PHASE_COUNT; phase++) {
        profile_report_phase((profile_phase_t)phase, selected);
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
