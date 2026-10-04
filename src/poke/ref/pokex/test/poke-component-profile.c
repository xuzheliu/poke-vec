#include "poke.h"

#include <bench.h>
#include <biextension.h>
#include <ec.h>
#include <fips202.h>
#include <hd.h>
#include <intbig.h>
#include <klpt.h>
#include <poke_component_profile.h>
#include <quaternion.h>
#include <rng.h>

#include <inttypes.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if POKE_COMPONENT_PROFILE_VECTOR
#include <curve.h>
#if POKE_COMPONENT_PROFILE_LVL1
#include <hd_opt.h>
#endif
#endif

#ifndef POKE_COMPONENT_PROFILE_IMPL
#define POKE_COMPONENT_PROFILE_IMPL "unknown"
#endif

#ifndef POKE_COMPONENT_PROFILE_LEVEL
#define POKE_COMPONENT_PROFILE_LEVEL "unknown"
#endif

#if POWER_OF_2 <= 128
#define POKE_COMPONENT_DEFAULT_LOOPS 100
#elif POWER_OF_2 <= 192
#define POKE_COMPONENT_DEFAULT_LOOPS 50
#else
#define POKE_COMPONENT_DEFAULT_LOOPS 20
#endif

static const char *const operation_names[POKE_COMPONENT_OP_COUNT] = {
    "keygen",
    "encrypt",
    "decrypt"
};

static const char *const stage_names[POKE_COMPONENT_STAGE_COUNT] = {
    "integer_representation",
    "three_isogeny_chain",
    "two_two_isogeny_chain",
    "torsion_basis_generation",
    "weil_pairing_discrete_logarithms",
    "double_scalar_multiplication",
    "scalar_multiplication",
    "integer_modular_inversion",
    "hash_xof"
};

static int
profile_wrapper_begin(uint64_t *start)
{
    return poke_component_profile_try_stage(start);
}

static void
profile_wrapper_end(poke_component_profile_stage_t stage,
                    uint64_t start,
                    int active)
{
    if (active) {
        poke_component_profile_end_stage(stage, start);
    }
}

int __real_represent_integer(quat_alg_elem_t *gamma,
                             ibz_t *norm,
                             const quat_alg_t *algebra);

int
__wrap_represent_integer(quat_alg_elem_t *gamma,
                         ibz_t *norm,
                         const quat_alg_t *algebra)
{
    uint64_t start = 0;
    int active = profile_wrapper_begin(&start);
    int result = __real_represent_integer(gamma, norm, algebra);

    profile_wrapper_end(POKE_COMPONENT_STAGE_INTEGER_REPRESENTATION,
                        start,
                        active);
    return result;
}

void __real_ec_curve_to_basis_5(ec_basis_t *basis,
                                const ec_curve_t *curve);

void
__wrap_ec_curve_to_basis_5(ec_basis_t *basis, const ec_curve_t *curve)
{
    uint64_t start = 0;
    int active = profile_wrapper_begin(&start);

    __real_ec_curve_to_basis_5(basis, curve);
    profile_wrapper_end(POKE_COMPONENT_STAGE_TORSION_BASIS, start, active);
}

void __real_ec_curve_to_basis_35(ec_basis_t *basis,
                                 const ec_curve_t *curve);

void
__wrap_ec_curve_to_basis_35(ec_basis_t *basis, const ec_curve_t *curve)
{
    uint64_t start = 0;
    int active = profile_wrapper_begin(&start);

    __real_ec_curve_to_basis_35(basis, curve);
    profile_wrapper_end(POKE_COMPONENT_STAGE_TORSION_BASIS, start, active);
}

int __real_ibz_invmod(ibz_t *inverse, const ibz_t *value, const ibz_t *modulus);

int
__wrap_ibz_invmod(ibz_t *inverse, const ibz_t *value, const ibz_t *modulus)
{
    uint64_t start = 0;
    int active = profile_wrapper_begin(&start);
    int result = __real_ibz_invmod(inverse, value, modulus);

    profile_wrapper_end(POKE_COMPONENT_STAGE_INTEGER_INVERSION, start, active);
    return result;
}

int __real_SHAKE256(unsigned char *output,
                    size_t output_len,
                    const unsigned char *input,
                    size_t input_len);

int
__wrap_SHAKE256(unsigned char *output,
                size_t output_len,
                const unsigned char *input,
                size_t input_len)
{
    uint64_t start = 0;
    int active = profile_wrapper_begin(&start);
    int result = __real_SHAKE256(output, output_len, input, input_len);

    profile_wrapper_end(POKE_COMPONENT_STAGE_HASH_XOF, start, active);
    return result;
}

#if !POKE_COMPONENT_PROFILE_VECTOR

int __real_theta_chain_comput_strategy(theta_chain_t *out,
                                       int n,
                                       theta_couple_curve_t *curves,
                                       const theta_couple_point_t *T1,
                                       const theta_couple_point_t *T2,
                                       const theta_couple_point_t *T1m2,
                                       int *strategy,
                                       int eight_above);

int
__wrap_theta_chain_comput_strategy(theta_chain_t *out,
                                   int n,
                                   theta_couple_curve_t *curves,
                                   const theta_couple_point_t *T1,
                                   const theta_couple_point_t *T2,
                                   const theta_couple_point_t *T1m2,
                                   int *strategy,
                                   int eight_above)
{
    uint64_t start = 0;
    int active = profile_wrapper_begin(&start);
    int result = __real_theta_chain_comput_strategy(out,
                                                    n,
                                                    curves,
                                                    T1,
                                                    T2,
                                                    T1m2,
                                                    strategy,
                                                    eight_above);

    profile_wrapper_end(POKE_COMPONENT_STAGE_TWO_TWO_ISOGENY_CHAIN,
                        start,
                        active);
    return result;
}

void __real_theta_chain_eval_special_case(theta_couple_point_t *out,
                                          theta_chain_t *chain,
                                          theta_couple_point_t *point,
                                          const theta_couple_curve_t *curves);

void
__wrap_theta_chain_eval_special_case(theta_couple_point_t *out,
                                     theta_chain_t *chain,
                                     theta_couple_point_t *point,
                                     const theta_couple_curve_t *curves)
{
    uint64_t start = 0;
    int active = profile_wrapper_begin(&start);

    __real_theta_chain_eval_special_case(out, chain, point, curves);
    profile_wrapper_end(POKE_COMPONENT_STAGE_TWO_TWO_ISOGENY_CHAIN,
                        start,
                        active);
}

void __real_ec_eval_three(ec_curve_t *image,
                          const ec_isog_odd_t *isogeny,
                          ec_point_t *points,
                          unsigned short length);

void
__wrap_ec_eval_three(ec_curve_t *image,
                     const ec_isog_odd_t *isogeny,
                     ec_point_t *points,
                     unsigned short length)
{
    uint64_t start = 0;
    int active = profile_wrapper_begin(&start);

    __real_ec_eval_three(image, isogeny, points, length);
    profile_wrapper_end(POKE_COMPONENT_STAGE_THREE_ISOGENY_CHAIN,
                        start,
                        active);
}

void __real_ec_dlog_weil_5(digit_t *scalarP1,
                           digit_t *scalarQ1,
                           digit_t *scalarP2,
                           digit_t *scalarQ2,
                           ec_basis_t *PQ,
                           ec_basis_t *basis,
                           ec_curve_t *curve);

void
__wrap_ec_dlog_weil_5(digit_t *scalarP1,
                      digit_t *scalarQ1,
                      digit_t *scalarP2,
                      digit_t *scalarQ2,
                      ec_basis_t *PQ,
                      ec_basis_t *basis,
                      ec_curve_t *curve)
{
    uint64_t start = 0;
    int active = profile_wrapper_begin(&start);

    __real_ec_dlog_weil_5(scalarP1,
                          scalarQ1,
                          scalarP2,
                          scalarQ2,
                          PQ,
                          basis,
                          curve);
    profile_wrapper_end(POKE_COMPONENT_STAGE_WEIL_DLOG, start, active);
}

void __real_ec_dlog_weil_35(digit_t *scalarP1,
                            digit_t *scalarQ1,
                            digit_t *scalarP2,
                            digit_t *scalarQ2,
                            ec_basis_t *PQ,
                            ec_basis_t *basis,
                            ec_curve_t *curve);

void
__wrap_ec_dlog_weil_35(digit_t *scalarP1,
                       digit_t *scalarQ1,
                       digit_t *scalarP2,
                       digit_t *scalarQ2,
                       ec_basis_t *PQ,
                       ec_basis_t *basis,
                       ec_curve_t *curve)
{
    uint64_t start = 0;
    int active = profile_wrapper_begin(&start);

    __real_ec_dlog_weil_35(scalarP1,
                           scalarQ1,
                           scalarP2,
                           scalarQ2,
                           PQ,
                           basis,
                           curve);
    profile_wrapper_end(POKE_COMPONENT_STAGE_WEIL_DLOG, start, active);
}

#else

#if POKE_COMPONENT_PROFILE_LVL1
int __real_theta_chain_run51(ec_point_51t out_curve[2],
                             ec_point_51t out_point1[6],
                             ec_point_51t out_point2[6],
                             fp2_vec_t A_aff_out[2],
                             const fp2_vec_t A_aff_in[2],
                             const fp2_vec_t A[2],
                             const fp2_vec_t C[2],
                             const ec_point_51t kernel[4],
                             const ec_point_51t t1m2[2],
                             const theta_chain_eval_point_51t eval[6],
                             int e,
                             const int *strategy);

int
__wrap_theta_chain_run51(ec_point_51t out_curve[2],
                         ec_point_51t out_point1[6],
                         ec_point_51t out_point2[6],
                         fp2_vec_t A_aff_out[2],
                         const fp2_vec_t A_aff_in[2],
                         const fp2_vec_t A[2],
                         const fp2_vec_t C[2],
                         const ec_point_51t kernel[4],
                         const ec_point_51t t1m2[2],
                         const theta_chain_eval_point_51t eval[6],
                         int e,
                         const int *strategy)
{
    uint64_t start = 0;
    int active = profile_wrapper_begin(&start);
    int result = __real_theta_chain_run51(out_curve,
                                          out_point1,
                                          out_point2,
                                          A_aff_out,
                                          A_aff_in,
                                          A,
                                          C,
                                          kernel,
                                          t1m2,
                                          eval,
                                          e,
                                          strategy);

    profile_wrapper_end(POKE_COMPONENT_STAGE_TWO_TWO_ISOGENY_CHAIN,
                        start,
                        active);
    return result;
}
#endif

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
    uint64_t start = 0;
    int active = profile_wrapper_begin(&start);

    __real_ec_dlog_weil_5_pairing_parallel_51(scalarP1,
                                              scalarQ1,
                                              scalarP2,
                                              scalarQ2,
                                              PQ,
                                              basis,
                                              curve);
    profile_wrapper_end(POKE_COMPONENT_STAGE_WEIL_DLOG, start, active);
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
    uint64_t start = 0;
    int active = profile_wrapper_begin(&start);

    __real_ec_dlog_weil_35_pairing_parallel_51(scalarP1,
                                               scalarQ1,
                                               scalarP2,
                                               scalarQ2,
                                               PQ,
                                               basis,
                                               curve);
    profile_wrapper_end(POKE_COMPONENT_STAGE_WEIL_DLOG, start, active);
}

void __real_xMUL_2x4x1x1w(ec_point_51t *Q0,
                           ec_point_51t *Q1,
                           const ec_point_51t *P0,
                           const ec_point_51t *P1,
                           const digit_t k0[NWORDS_ORDER],
                           const digit_t k1[NWORDS_ORDER],
                           unsigned kbits,
                           const fp2_vec_t *A0,
                           const fp2_vec_t *A1);

void
__wrap_xMUL_2x4x1x1w(ec_point_51t *Q0,
                      ec_point_51t *Q1,
                      const ec_point_51t *P0,
                      const ec_point_51t *P1,
                      const digit_t k0[NWORDS_ORDER],
                      const digit_t k1[NWORDS_ORDER],
                      unsigned kbits,
                      const fp2_vec_t *A0,
                      const fp2_vec_t *A1)
{
    uint64_t start = 0;
    int active = profile_wrapper_begin(&start);

    __real_xMUL_2x4x1x1w(Q0, Q1, P0, P1, k0, k1, kbits, A0, A1);
    profile_wrapper_end(POKE_COMPONENT_STAGE_SCALAR, start, active);
}

void __real_xMUL_4x2x1x1w(ec_point_51t *P1,
                           ec_point_51t *P2,
                           ec_point_51t *P3,
                           ec_point_51t *P4,
                           const digit_t w1[NWORDS_ORDER],
                           const digit_t w2[NWORDS_ORDER],
                           unsigned kbits,
                           const fp2_vec_t *A24,
                           const fp2_vec_t *A24_second,
                           const fp2_vec_t *C24,
                           const fp2_vec_t *C24_second);

void
__wrap_xMUL_4x2x1x1w(ec_point_51t *P1,
                      ec_point_51t *P2,
                      ec_point_51t *P3,
                      ec_point_51t *P4,
                      const digit_t w1[NWORDS_ORDER],
                      const digit_t w2[NWORDS_ORDER],
                      unsigned kbits,
                      const fp2_vec_t *A24,
                      const fp2_vec_t *A24_second,
                      const fp2_vec_t *C24,
                      const fp2_vec_t *C24_second)
{
    uint64_t start = 0;
    int active = profile_wrapper_begin(&start);

    __real_xMUL_4x2x1x1w(P1,
                         P2,
                         P3,
                         P4,
                         w1,
                         w2,
                         kbits,
                         A24,
                         A24_second,
                         C24,
                         C24_second);
    profile_wrapper_end(POKE_COMPONENT_STAGE_SCALAR, start, active);
}

void __real_xMUL_8x1x1x1w(ec_point_51t Q[8],
                           const ec_point_51t P[8],
                           const digit_t k[8][NWORDS_ORDER],
                           unsigned kbits,
                           const fp2_vec_t A24plus[8],
                           const fp2_vec_t C24[8]);

void
__wrap_xMUL_8x1x1x1w(ec_point_51t Q[8],
                      const ec_point_51t P[8],
                      const digit_t k[8][NWORDS_ORDER],
                      unsigned kbits,
                      const fp2_vec_t A24plus[8],
                      const fp2_vec_t C24[8])
{
    uint64_t start = 0;
    int active = profile_wrapper_begin(&start);

    __real_xMUL_8x1x1x1w(Q, P, k, kbits, A24plus, C24);
    profile_wrapper_end(POKE_COMPONENT_STAGE_SCALAR, start, active);
}

int __real_xDBLMUL_1x4x2x1w_package(
    xdbmul_1x4x2x1w_package_t *pack,
    const ec_point_51t *P,
    const digit_t k[NWORDS_ORDER],
    const ec_point_51t *Q,
    const digit_t l[NWORDS_ORDER],
    const ec_point_51t *PpQ,
    const ec_point_51t *PmQ,
    unsigned kbits,
    const fp2_vec_t *A);

int
__wrap_xDBLMUL_1x4x2x1w_package(xdbmul_1x4x2x1w_package_t *pack,
                                 const ec_point_51t *P,
                                 const digit_t k[NWORDS_ORDER],
                                 const ec_point_51t *Q,
                                 const digit_t l[NWORDS_ORDER],
                                 const ec_point_51t *PpQ,
                                 const ec_point_51t *PmQ,
                                 unsigned kbits,
                                 const fp2_vec_t *A)
{
    uint64_t start = 0;
    int active = profile_wrapper_begin(&start);
    int result = __real_xDBLMUL_1x4x2x1w_package(pack,
                                                 P,
                                                 k,
                                                 Q,
                                                 l,
                                                 PpQ,
                                                 PmQ,
                                                 kbits,
                                                 A);

    profile_wrapper_end(POKE_COMPONENT_STAGE_DOUBLE_SCALAR, start, active);
    return result;
}

int __real_xDBLMUL_1x4x2x1w(
    ec_point_51t *result,
    const xdbmul_1x4x2x1w_package_t *pack);

int
__wrap_xDBLMUL_1x4x2x1w(ec_point_51t *result,
                         const xdbmul_1x4x2x1w_package_t *pack)
{
    uint64_t start = 0;
    int active = profile_wrapper_begin(&start);
    int ok = __real_xDBLMUL_1x4x2x1w(result, pack);

    profile_wrapper_end(POKE_COMPONENT_STAGE_DOUBLE_SCALAR, start, active);
    return ok;
}

int __real_xDBLMUL_2x4x1x1w(
    ec_point_51t result[2],
    const ec_point_51t P[2],
    const digit_t k[2][NWORDS_ORDER],
    const ec_point_51t Q[2],
    const digit_t l[2][NWORDS_ORDER],
    const ec_point_51t PpQ[2],
    const ec_point_51t PmQ[2],
    const unsigned kbits[2],
    const fp2_vec_t A[2]);

int
__wrap_xDBLMUL_2x4x1x1w(ec_point_51t result[2],
                         const ec_point_51t P[2],
                         const digit_t k[2][NWORDS_ORDER],
                         const ec_point_51t Q[2],
                         const digit_t l[2][NWORDS_ORDER],
                         const ec_point_51t PpQ[2],
                         const ec_point_51t PmQ[2],
                         const unsigned kbits[2],
                         const fp2_vec_t A[2])
{
    uint64_t start = 0;
    int active = profile_wrapper_begin(&start);
    int ok = __real_xDBLMUL_2x4x1x1w(result,
                                     P,
                                     k,
                                     Q,
                                     l,
                                     PpQ,
                                     PmQ,
                                     kbits,
                                     A);

    profile_wrapper_end(POKE_COMPONENT_STAGE_DOUBLE_SCALAR, start, active);
    return ok;
}

void __real_vec_biscalar_8x1w(ec_point_51t *result,
                              const ec_point_51t *P,
                              const ec_point_51t *Q,
                              const ec_point_51t *PmQ,
                              const uint64_t *k,
                              const uint64_t *l,
                              const fp2_vec_t *A24plus,
                              const fp2_vec_t *C24,
                              unsigned kbits,
                              const fp2_vec_t *A24plus_second,
                              const fp2_vec_t *C24_second);

void
__wrap_vec_biscalar_8x1w(ec_point_51t *result,
                          const ec_point_51t *P,
                          const ec_point_51t *Q,
                          const ec_point_51t *PmQ,
                          const uint64_t *k,
                          const uint64_t *l,
                          const fp2_vec_t *A24plus,
                          const fp2_vec_t *C24,
                          unsigned kbits,
                          const fp2_vec_t *A24plus_second,
                          const fp2_vec_t *C24_second)
{
    uint64_t start = 0;
    int active = profile_wrapper_begin(&start);

    __real_vec_biscalar_8x1w(result,
                             P,
                             Q,
                             PmQ,
                             k,
                             l,
                             A24plus,
                             C24,
                             kbits,
                             A24plus_second,
                             C24_second);
    profile_wrapper_end(POKE_COMPONENT_STAGE_DOUBLE_SCALAR, start, active);
}

void __real_ladder3pt_2x4x1x1w(ec_point_51t *R,
                                ec_point_51t *second_R,
                                const ec_point_51t *P,
                                const ec_point_51t *Q,
                                const ec_point_51t *PmQ,
                                const ec_point_51t *second_P,
                                const ec_point_51t *second_Q,
                                const ec_point_51t *second_PmQ,
                                fp2_vec_t *A,
                                fp2_vec_t *second_A,
                                const digit_t *scalar,
                                size_t scalar_bits);

void
__wrap_ladder3pt_2x4x1x1w(ec_point_51t *R,
                           ec_point_51t *second_R,
                           const ec_point_51t *P,
                           const ec_point_51t *Q,
                           const ec_point_51t *PmQ,
                           const ec_point_51t *second_P,
                           const ec_point_51t *second_Q,
                           const ec_point_51t *second_PmQ,
                           fp2_vec_t *A,
                           fp2_vec_t *second_A,
                           const digit_t *scalar,
                           size_t scalar_bits)
{
    uint64_t start = 0;
    int active = profile_wrapper_begin(&start);

    __real_ladder3pt_2x4x1x1w(R,
                               second_R,
                               P,
                               Q,
                               PmQ,
                               second_P,
                               second_Q,
                               second_PmQ,
                               A,
                               second_A,
                               scalar,
                               scalar_bits);
    profile_wrapper_end(POKE_COMPONENT_STAGE_SCALAR, start, active);
}

#if POKE_COMPONENT_PROFILE_LVL1
void __real_vec_3isog_strategy(ec_point_51t *kernel,
                               ec_point_51t *A24,
                               ec_point_51t *points,
                               unsigned short point_count,
                               uint8_t exponent);

void
__wrap_vec_3isog_strategy(ec_point_51t *kernel,
                          ec_point_51t *A24,
                          ec_point_51t *points,
                          unsigned short point_count,
                          uint8_t exponent)
#else
void __real_vec_3isog_strategy(ec_point_51t *kernel,
                               ec_point_51t *A24,
                               ec_point_51t *points,
                               unsigned short point_count,
                               unsigned exponent);

void
__wrap_vec_3isog_strategy(ec_point_51t *kernel,
                          ec_point_51t *A24,
                          ec_point_51t *points,
                          unsigned short point_count,
                          unsigned exponent)
#endif
{
    uint64_t start = 0;
    int active = profile_wrapper_begin(&start);

    __real_vec_3isog_strategy(kernel, A24, points, point_count, exponent);
    profile_wrapper_end(POKE_COMPONENT_STAGE_THREE_ISOGENY_CHAIN,
                        start,
                        active);
}

#endif

static int
run_round(int measured, int round)
{
    poke_sk_t sk = { 0 };
    poke_pk_t pk = { 0 };
    poke_ct_t ciphertext = { 0 };
    unsigned char message[32] = { 0 };
    unsigned char decrypted[32] = { 0 };
    size_t decrypted_len = 0;

    randombytes(message, sizeof(message));

    if (measured) {
        poke_component_profile_begin(POKE_COMPONENT_OP_KEYGEN);
    }
    if (!keygen(&sk, &pk)) {
        poke_component_profile_cancel();
        fprintf(stderr, "keygen failed at round %d\n", round);
        return 0;
    }
    if (measured && !poke_component_profile_end(POKE_COMPONENT_OP_KEYGEN)) {
        fprintf(stderr, "keygen profile accounting failed at round %d\n", round);
        return 0;
    }

    if (measured) {
        poke_component_profile_begin(POKE_COMPONENT_OP_ENCRYPT);
    }
    if (!encrypt(&ciphertext,
                 &pk,
                 message,
                 sizeof(message),
                 NULL,
                 0)) {
        poke_component_profile_cancel();
        fprintf(stderr, "encrypt failed at round %d\n", round);
        return 0;
    }
    if (measured && !poke_component_profile_end(POKE_COMPONENT_OP_ENCRYPT)) {
        fprintf(stderr, "encrypt profile accounting failed at round %d\n", round);
        return 0;
    }

    if (measured) {
        poke_component_profile_begin(POKE_COMPONENT_OP_DECRYPT);
    }
    if (!decrypt(decrypted,
                 &decrypted_len,
                 &ciphertext,
                 &sk)) {
        poke_component_profile_cancel();
        fprintf(stderr, "decrypt failed at round %d\n", round);
        return 0;
    }
    if (measured && !poke_component_profile_end(POKE_COMPONENT_OP_DECRYPT)) {
        fprintf(stderr, "decrypt profile accounting failed at round %d\n", round);
        return 0;
    }

    if (decrypted_len != sizeof(message) ||
        memcmp(message, decrypted, sizeof(message)) != 0) {
        fprintf(stderr, "round-trip mismatch at round %d\n", round);
        return 0;
    }
    return 1;
}

static int
validate_expected_stages(poke_component_profile_op_t operation,
                         const poke_component_profile_run_mean_t *mean)
{
#if POKE_COMPONENT_PROFILE_VECTOR
    static const unsigned
        expected_calls[POKE_COMPONENT_OP_COUNT][POKE_COMPONENT_STAGE_COUNT] = {
#if POKE_COMPONENT_PROFILE_LVL1
        { 1, 1, 1, 1, 1, 6, 4, 3, 0 },
#else
        /* KeyGen uses two three-call xMUL batches and two other xMUL calls. */
        { 1, 1, 1, 1, 1, 6, 8, 3, 0 },
#endif
        { 0, 2, 0, 0, 0, 1, 2, 1, 1 },
        { 0, 0, 1, 1, 1, 5, 4, 2, 1 }
    };
#else
    static const unsigned
        expected_calls[POKE_COMPONENT_OP_COUNT][POKE_COMPONENT_STAGE_COUNT] = {
        { 1, 1, 7, 1, 1, 5, 16, 3, 0 },
        { 0, 2, 0, 0, 0, 8, 6, 1, 1 },
        { 0, 0, 7, 1, 1, 4, 7, 2, 1 }
    };
#endif

    for (int stage = 0; stage < POKE_COMPONENT_STAGE_COUNT; stage++) {
        if (mean->calls[stage] != (double)expected_calls[operation][stage]) {
            fprintf(stderr,
                    "unexpected call count operation=%s stage=%s "
                    "expected=%u actual=%.3f\n",
                    operation_names[operation],
                    stage_names[stage],
                    expected_calls[operation][stage],
                    mean->calls[stage]);
            return 0;
        }
    }
    return 1;
}

static void
print_metric(const char *operation,
             const char *category,
             size_t samples,
             double cycles,
             double total,
             double calls)
{
    double share = total == 0.0 ? 0.0 : 100.0 * cycles / total;

    printf("poke_component_profile impl=%s level=%s operation=%s "
           "category=%s samples=%zu mean=%.3f share=%.6f calls=%.3f\n",
           POKE_COMPONENT_PROFILE_IMPL,
           POKE_COMPONENT_PROFILE_LEVEL,
           operation,
           category,
           samples,
           cycles,
           share,
           calls);
}

static int
report_operation(poke_component_profile_op_t operation)
{
    poke_component_profile_run_mean_t mean;
    size_t count = 0;
    const poke_component_profile_sample_t *samples =
        poke_component_profile_samples(operation, &count);

    if (!poke_component_profile_summarize(samples, count, &mean) ||
        !validate_expected_stages(operation, &mean)) {
        return 0;
    }

    print_metric(operation_names[operation],
                 "full",
                 count,
                 mean.total,
                 mean.total,
                 1.0);
    for (int stage = 0; stage < POKE_COMPONENT_STAGE_COUNT; stage++) {
        print_metric(operation_names[operation],
                     stage_names[stage],
                     count,
                     mean.stages[stage],
                     mean.total,
                     mean.calls[stage]);
    }
    print_metric(operation_names[operation],
                 "covered_subtotal",
                 count,
                 mean.covered,
                 mean.total,
                 0.0);
    print_metric(operation_names[operation],
                 "other_uninstrumented",
                 count,
                 mean.other,
                 mean.total,
                 0.0);
    print_metric(operation_names[operation],
                 "adjusted_without_common_heavy",
                 count,
                 mean.adjusted,
                 mean.total,
                 0.0);
    return 1;
}

int
main(int argc, char **argv)
{
    int loops = POKE_COMPONENT_DEFAULT_LOOPS;

    if (argc > 1) {
        loops = atoi(argv[1]);
    }
    if (loops <= 0) {
        fprintf(stderr, "loop count must be positive\n");
        return 1;
    }

    if (!run_round(0, -1)) {
        return 1;
    }
    poke_component_profile_reset();
    for (int round = 0; round < loops; round++) {
        if (!run_round(1, round)) {
            poke_component_profile_reset();
            return 1;
        }
    }

    for (int operation = 0; operation < POKE_COMPONENT_OP_COUNT; operation++) {
        if (!report_operation((poke_component_profile_op_t)operation)) {
            poke_component_profile_reset();
            return 1;
        }
    }
    poke_component_profile_reset();
    return 0;
}
