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
    PROFILE_BUCKET_LIFT_BASIS,
    PROFILE_BUCKET_FP2_SQRT_64,
    PROFILE_BUCKET_FP2_51_SQRT,
    PROFILE_BUCKET_FP2_51_BATCHED_INV,
    PROFILE_BUCKET_SHAKE256,
    PROFILE_BUCKET_THETA_CHAIN,
    PROFILE_BUCKET_DLOG35,
    PROFILE_BUCKET_DLOG5,
    PROFILE_BUCKET_XDBLMUL_2X4,
    PROFILE_BUCKET_XDBLMUL_1X4_PACK,
    PROFILE_BUCKET_XDBLMUL_1X4,
    PROFILE_BUCKET_XMUL_2X4,
    PROFILE_BUCKET_XMUL_4X,
    PROFILE_BUCKET_XMUL_8X,
    PROFILE_BUCKET_BISCALAR_8X,
    PROFILE_BUCKET_COUNT
} profile_bucket_id_t;

typedef struct {
    uint64_t calls;
    uint64_t cycles;
} profile_bucket_t;

static const char *const phase_names[PROFILE_PHASE_COUNT] = {
    "keygen",
    "encrypt",
    "decrypt"
};

static const char *const bucket_names[PROFILE_BUCKET_COUNT] = {
    "big_integer_total",
    "big_integer_invmod_uncovered",
    "represent_integer",
    "torsion_basis",
    "lift_basis",
    "fp2_sqrt_radix64_uncovered",
    "fp2_51_sqrt_uncovered",
    "fp2_51_batched_inv_uncovered",
    "shake256_uncovered",
    "theta_chain_compute1x",
    "ec_dlog_weil_35_pairing_parallel_51",
    "ec_dlog_weil_5_pairing_parallel_51",
    "xDBLMUL_2x4x1x1w",
    "xDBLMUL_1x4x2x1w_package",
    "xDBLMUL_1x4x2x1w",
    "xMUL_2x4x1x1w",
    "xMUL_4x2x1x1w",
    "xMUL_8x1x1x1w",
    "vec_biscalar_8x1w"
};

static const char *const bucket_class_names[PROFILE_BUCKET_COUNT] = {
    "nonvector-stage",   /* big_integer_total */
    "nonvector-uncovered", /* big_integer_invmod_uncovered */
    "nonvector-stage",   /* represent_integer */
    "nonvector-stage",   /* torsion_basis */
    "nonvector-stage",   /* lift_basis */
    "nonvector-uncovered", /* fp2_sqrt_radix64_uncovered */
    "nonvector-uncovered", /* fp2_51_sqrt_uncovered */
    "nonvector-uncovered", /* fp2_51_batched_inv_uncovered */
    "nonvector-uncovered", /* shake256_uncovered */
    "vector",            /* theta_chain_compute1x */
    "vector",            /* ec_dlog_weil_35_pairing_parallel_51 */
    "vector",            /* ec_dlog_weil_5_pairing_parallel_51 */
    "vector",            /* xDBLMUL_2x4x1x1w */
    "vector",            /* xDBLMUL_1x4x2x1w_package */
    "vector",            /* xDBLMUL_1x4x2x1w */
    "vector",            /* xMUL_2x4x1x1w */
    "vector",            /* xMUL_4x2x1x1w */
    "vector",            /* xMUL_8x1x1x1w */
    "vector"             /* vec_biscalar_8x1w */
};

static profile_bucket_t buckets[PROFILE_PHASE_COUNT][PROFILE_BUCKET_COUNT];
static uint64_t phase_cycles[PROFILE_PHASE_COUNT];
static uint64_t phase_calls[PROFILE_PHASE_COUNT];
static profile_phase_t current_phase = PROFILE_PHASE_KEYGEN;
static int phase_active;
static int represent_integer_depth;
static int measured_stage_depth;

static void
profile_add(profile_bucket_id_t bucket, uint64_t start)
{
    if (!phase_active) {
        return;
    }
    buckets[current_phase][bucket].calls++;
    buckets[current_phase][bucket].cycles += (uint64_t)cpucycles() - start;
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
        buckets[current_phase][PROFILE_BUCKET_BIGINT].calls++;
        buckets[current_phase][PROFILE_BUCKET_BIGINT].cycles += end - start;
        buckets[current_phase][PROFILE_BUCKET_BIGINT_INVMOD].calls++;
        buckets[current_phase][PROFILE_BUCKET_BIGINT_INVMOD].cycles += end - start;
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
    profile_add_uncovered(PROFILE_BUCKET_FP2_51_SQRT, start);
}

void __real_fp2_51_batched_inv(fp2_51t *x, int len);
void
__wrap_fp2_51_batched_inv(fp2_51t *x, int len)
{
    const uint64_t start = (uint64_t)cpucycles();
    __real_fp2_51_batched_inv(x, len);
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
    const int ret = __real_SHAKE256(output, outputByteLen, input, inputByteLen);
    profile_add_uncovered(PROFILE_BUCKET_SHAKE256, start);
    return ret;
}

void __real_shake256_absorb(shake256ctx *state, const uint8_t *input, size_t inlen);
void
__wrap_shake256_absorb(shake256ctx *state, const uint8_t *input, size_t inlen)
{
    const uint64_t start = (uint64_t)cpucycles();
    __real_shake256_absorb(state, input, inlen);
    profile_add_uncovered(PROFILE_BUCKET_SHAKE256, start);
}

void __real_shake256_squeezeblocks(uint8_t *output, size_t nblocks, shake256ctx *state);
void
__wrap_shake256_squeezeblocks(uint8_t *output, size_t nblocks, shake256ctx *state)
{
    const uint64_t start = (uint64_t)cpucycles();
    __real_shake256_squeezeblocks(output, nblocks, state);
    profile_add_uncovered(PROFILE_BUCKET_SHAKE256, start);
}

void __real_shake256_ctx_release(shake256ctx *state);
void
__wrap_shake256_ctx_release(shake256ctx *state)
{
    const uint64_t start = (uint64_t)cpucycles();
    __real_shake256_ctx_release(state);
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
profile_run_phase(profile_phase_t phase, int (*fn)(void))
{
    const uint64_t start = (uint64_t)cpucycles();
    int ok;

    current_phase = phase;
    phase_active = 1;
    ok = fn();
    phase_active = 0;
    phase_cycles[phase] += (uint64_t)cpucycles() - start;
    phase_calls[phase]++;
    return ok;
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

static void
print_bucket(profile_phase_t phase, profile_bucket_id_t bucket)
{
    const profile_bucket_t *b = &buckets[phase][bucket];
    const double avg = (b->calls == 0) ? 0.0 : (double)b->cycles / (double)b->calls;
    const double phase_avg = (phase_calls[phase] == 0)
        ? 0.0
        : (double)phase_cycles[phase] / (double)phase_calls[phase];
    const double bucket_avg_per_phase = (phase_calls[phase] == 0)
        ? 0.0
        : (double)b->cycles / (double)phase_calls[phase];
    const double pct = (phase_cycles[phase] == 0)
        ? 0.0
        : (double)b->cycles * 100.0 / (double)phase_cycles[phase];

    if (b->calls == 0) {
        return;
    }

    printf("  %-38s class=%s calls=%" PRIu64 " avg_call=%.2f avg_phase=%.2f phase_pct=%.2f%%\n",
           bucket_names[bucket],
           bucket_class_names[bucket],
           b->calls,
           avg,
           bucket_avg_per_phase,
           pct);
    (void)phase_avg;
}

static int
bucket_is_nonvector(profile_bucket_id_t bucket)
{
    return bucket <= PROFILE_BUCKET_SHAKE256;
}

static void
print_nonvector_total(profile_phase_t phase)
{
    uint64_t total = 0;
    const double total_avg = (phase_calls[phase] == 0)
        ? 0.0
        : (double)phase_cycles[phase] / (double)phase_calls[phase];

    for (int bucket = 0; bucket < PROFILE_BUCKET_COUNT; bucket++) {
        if (bucket_is_nonvector((profile_bucket_id_t)bucket)) {
            total += buckets[phase][bucket].cycles;
        }
    }
    if (total == 0) {
        return;
    }

    printf("  %-38s class=nonvector-total avg_phase=%.2f phase_pct=%.2f%%\n",
           "nonvector_total",
           (double)total / (double)phase_calls[phase],
           (total_avg == 0.0) ? 0.0 : (double)total * 100.0 / (double)phase_cycles[phase]);
}

static void
print_report(int loops)
{
    printf("poke_r51_profile loops=%d units=%s\n", loops, BENCH_UNITS);
    printf("note=nonvector-stage rows are outer scalar/ref stages; nonvector-uncovered rows are primitive costs not already included in a measured upper stage.\n");
    printf("note=encrypt nonvector work should be read as big-integer scalar/mask derivation plus SHAKE; EC/HD work is in vector rows.\n");

    for (int phase = 0; phase < PROFILE_PHASE_COUNT; phase++) {
        const double phase_avg = (phase_calls[phase] == 0)
            ? 0.0
            : (double)phase_cycles[phase] / (double)phase_calls[phase];

        printf("phase=%s calls=%" PRIu64 " avg_phase=%.2f\n",
               phase_names[phase], phase_calls[phase], phase_avg);
        print_nonvector_total((profile_phase_t)phase);
        for (int bucket = 0; bucket < PROFILE_BUCKET_COUNT; bucket++) {
            print_bucket((profile_phase_t)phase, (profile_bucket_id_t)bucket);
        }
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
