#include <bench.h>
#include <curve.h>
#include <hd_opt.h>
#include <poke.h>
#include <rng.h>

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef enum {
    PROFILE_KEYGEN = 0,
    PROFILE_ENCRYPT,
    PROFILE_DECRYPT,
    PROFILE_PHASES
} profile_phase_t;

typedef enum {
    PROFILE_THETA_CHAIN = 0,
    PROFILE_DLOG35,
    PROFILE_DLOG5,
    PROFILE_XDBLMUL_2X4,
    PROFILE_XDBLMUL_1X4_PACK,
    PROFILE_XDBLMUL_1X4,
    PROFILE_XMUL_2X4,
    PROFILE_XMUL_4X,
    PROFILE_XMUL_8X,
    PROFILE_BISCALAR_8X,
    PROFILE_OPS
} profile_op_t;

typedef struct {
    uint64_t calls;
    uint64_t cycles;
} profile_bucket_t;

static const char *const phase_name[PROFILE_PHASES] = {
    "keygen",
    "encrypt",
    "decrypt"
};

static const char *const op_name[PROFILE_OPS] = {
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

static profile_bucket_t buckets[PROFILE_PHASES][PROFILE_OPS];
static profile_phase_t current_phase = PROFILE_KEYGEN;

static void
profile_add(profile_op_t op, uint64_t start)
{
    profile_bucket_t *bucket = &buckets[current_phase][op];

    bucket->calls++;
    bucket->cycles += (uint64_t)cpucycles() - start;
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
void __real_ec_dlog_weil_35_pairing_parallel_51(digit_t *scalarP1,
                                                 digit_t *scalarQ1,
                                                 digit_t *scalarP2,
                                                 digit_t *scalarQ2,
                                                 ec_basis_51t *PQ,
                                                 ec_basis_51t *basis,
                                                 ec_point_51t *curve);
void __real_ec_dlog_weil_5_pairing_parallel_51(digit_t *scalarP1,
                                                digit_t *scalarQ1,
                                                digit_t *scalarP2,
                                                digit_t *scalarQ2,
                                                ec_basis_51t *PQ,
                                                ec_basis_51t *basis,
                                                ec_point_51t *curve);
int __real_xDBLMUL_2x4x1x1w(ec_point_51t S[2],
                            const ec_point_51t P_norm[2],
                            const digit_t k[2][NWORDS_ORDER],
                            const ec_point_51t Q_norm[2],
                            const digit_t l[2][NWORDS_ORDER],
                            const ec_point_51t PpQ_norm[2],
                            const ec_point_51t PmQ_norm[2],
                            const unsigned kbits[2],
                            const fp2_51t A_affine[2]);
int __real_xDBLMUL_1x4x2x1w_package(xdbmul_1x4x2x1w_package_t *pack,
                                    const ec_point_51t *P_norm,
                                    const digit_t k[NWORDS_ORDER],
                                    const ec_point_51t *Q_norm,
                                    const digit_t l[NWORDS_ORDER],
                                    const ec_point_51t *PpQ_norm,
                                    const ec_point_51t *PmQ_norm,
                                    unsigned kbits,
                                    const fp2_51t *A_affine);
int __real_xDBLMUL_1x4x2x1w(ec_point_51t *S,
                            const xdbmul_1x4x2x1w_package_t *pack);
void __real_xMUL_2x4x1x1w(ec_point_51t *Q0,
                          ec_point_51t *Q1,
                          const ec_point_51t *P0,
                          const ec_point_51t *P1,
                          const digit_t k0[NWORDS_ORDER],
                          const digit_t k1[NWORDS_ORDER],
                          unsigned kbits,
                          const fp2_51t *A0,
                          const fp2_51t *A1);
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
void __real_xMUL_8x1x1x1w(ec_point_51t Q[8],
                          const ec_point_51t P[8],
                          const digit_t k[8][NWORDS_ORDER],
                          unsigned kbits,
                          const fp2_51t A24plus[8],
                          const fp2_51t C24[8]);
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
    const int ok = __real_theta_chain_compute1x(out, out_curve, kernel_X, kernel_Z,
                                                A24, C24, A_lift, xP, yP, eval,
                                                e, strategy);
    profile_add(PROFILE_THETA_CHAIN, start);
    return ok;
}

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
    __real_ec_dlog_weil_35_pairing_parallel_51(scalarP1, scalarQ1, scalarP2,
                                               scalarQ2, PQ, basis, curve);
    profile_add(PROFILE_DLOG35, start);
}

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
    __real_ec_dlog_weil_5_pairing_parallel_51(scalarP1, scalarQ1, scalarP2,
                                              scalarQ2, PQ, basis, curve);
    profile_add(PROFILE_DLOG5, start);
}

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
    const int ok = __real_xDBLMUL_2x4x1x1w(S, P_norm, k, Q_norm, l,
                                           PpQ_norm, PmQ_norm, kbits,
                                           A_affine);
    profile_add(PROFILE_XDBLMUL_2X4, start);
    return ok;
}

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
    const int ok = __real_xDBLMUL_1x4x2x1w_package(pack, P_norm, k, Q_norm, l,
                                                   PpQ_norm, PmQ_norm, kbits,
                                                   A_affine);
    profile_add(PROFILE_XDBLMUL_1X4_PACK, start);
    return ok;
}

int
__wrap_xDBLMUL_1x4x2x1w(ec_point_51t *S,
                        const xdbmul_1x4x2x1w_package_t *pack)
{
    const uint64_t start = (uint64_t)cpucycles();
    const int ok = __real_xDBLMUL_1x4x2x1w(S, pack);
    profile_add(PROFILE_XDBLMUL_1X4, start);
    return ok;
}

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
    __real_xMUL_2x4x1x1w(Q0, Q1, P0, P1, k0, k1, kbits, A0, A1);
    profile_add(PROFILE_XMUL_2X4, start);
}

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
    __real_xMUL_4x2x1x1w(P1, P2, P3, P4, w1, w2, kbits, A24, _A24, C24, _C24);
    profile_add(PROFILE_XMUL_4X, start);
}

void
__wrap_xMUL_8x1x1x1w(ec_point_51t Q[8],
                     const ec_point_51t P[8],
                     const digit_t k[8][NWORDS_ORDER],
                     unsigned kbits,
                     const fp2_51t A24plus[8],
                     const fp2_51t C24[8])
{
    const uint64_t start = (uint64_t)cpucycles();
    __real_xMUL_8x1x1x1w(Q, P, k, kbits, A24plus, C24);
    profile_add(PROFILE_XMUL_8X, start);
}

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
    __real_vec_biscalar_8x1w(S, P, Q, PmQ, k, l, A24plus, C24,
                             kbits, _A24plus, _C24);
    profile_add(PROFILE_BISCALAR_8X, start);
}

static int
run_round(void)
{
    poke_sk_t sk = { 0 };
    poke_pk_t pk = { 0 };
    poke_ct_t ct = { 0 };
    unsigned char m[32];
    unsigned char dec_m[32] = { 0 };
    size_t dec_len = 0;

    randombytes(m, sizeof(m));

    current_phase = PROFILE_KEYGEN;
    if (!keygen(&sk, &pk)) {
        printf("profile: keygen failed\n");
        return 0;
    }

    current_phase = PROFILE_ENCRYPT;
    if (!encrypt(&ct, &pk, m, sizeof(m), NULL, 0)) {
        printf("profile: encrypt failed\n");
        return 0;
    }

    current_phase = PROFILE_DECRYPT;
    if (!decrypt(dec_m, &dec_len, &ct, &sk)) {
        printf("profile: decrypt failed\n");
        return 0;
    }
    if (dec_len != sizeof(m) || memcmp(m, dec_m, sizeof(m)) != 0) {
        printf("profile: decrypt mismatch\n");
        return 0;
    }
    return 1;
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

    printf("poke profile loops=%d units=%s\n", loops, BENCH_UNITS);
    for (int phase = 0; phase < PROFILE_PHASES; phase++) {
        printf("phase=%s\n", phase_name[phase]);
        for (int op = 0; op < PROFILE_OPS; op++) {
            const profile_bucket_t *bucket = &buckets[phase][op];
            const double avg = bucket->calls == 0
                ? 0.0
                : (double)bucket->cycles / (double)bucket->calls;

            printf("  %-38s calls=%" PRIu64 " total=%" PRIu64 " avg=%.2f\n",
                   op_name[op], bucket->calls, bucket->cycles, avg);
        }
    }
    return 0;
}
