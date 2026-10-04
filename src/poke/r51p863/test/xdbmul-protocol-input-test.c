#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <rng.h>
#include <poke.h>
#include <curve.h>
#include <curve_extras.h>

static unsigned g_xdbmul_1x4_packages;
static unsigned g_xdbmul_2x4_calls;
static unsigned g_biscalar_8x_calls;
static unsigned g_failures;
static unsigned g_xdbmul_4x2_calls, g_tail_calls;
static int g_tail_pending;

int __real_xDBLMUL_1x4x2x1w_package(xdbmul_1x4x2x1w_package_t *pack,
                                    const ec_point_51t *P_norm,
                                    const digit_t k[NWORDS_ORDER],
                                    const ec_point_51t *Q_norm,
                                    const digit_t l[NWORDS_ORDER],
                                    const ec_point_51t *PpQ_norm,
                                    const ec_point_51t *PmQ_norm,
                                    unsigned kbits,
                                    const fp2_vec_t *A_affine);
int __real_xDBLMUL_2x4x1x1w(ec_point_51t S[2],
                            const ec_point_51t P_norm[2],
                            const digit_t k[2][NWORDS_ORDER],
                            const ec_point_51t Q_norm[2],
                            const digit_t l[2][NWORDS_ORDER],
                            const ec_point_51t PpQ_norm[2],
                            const ec_point_51t PmQ_norm[2],
                            const unsigned kbits[2],
                            const fp2_vec_t A_affine[2]);
void __real_vec_biscalar_8x1w(ec_point_51t *S,
                              const ec_point_51t *P,
                              const ec_point_51t *Q,
                              const ec_point_51t *PmQ,
                              const uint64_t *k,
                              const uint64_t *l,
                              const fp2_vec_t *A24plus,
                              const fp2_vec_t *C24,
                              unsigned kbits,
                              const fp2_vec_t *_A24plus,
                              const fp2_vec_t *_C24);

static void
curve_from_affine_A(ec_curve_t *curve, const fp2_vec_t *A_affine)
{
    fp2_set_one(&curve->C);
    mp_51to64(&curve->A.re, &A_affine->re);
    mp_51to64(&curve->A.im, &A_affine->im);
    AC_to_A24(&curve->A24, curve);
    ec_normalize_point(&curve->A24);
    curve->is_A24_computed_and_normalized = true;
}

static int
validate_one(const char *label,
             const ec_point_51t *got51,
             const ec_point_51t *P_norm,
             const digit_t k[NWORDS_ORDER],
             const ec_point_51t *Q_norm,
             const digit_t l[NWORDS_ORDER],
             const ec_point_51t *PmQ_norm,
             unsigned kbits,
             const fp2_vec_t *A_affine)
{
    ec_curve_t curve;
    ec_point_t P64, Q64, PmQ64, got64, want64;

    curve_from_affine_A(&curve, A_affine);
    ec51to64(&P64, P_norm);
    ec51to64(&Q64, Q_norm);
    ec51to64(&PmQ64, PmQ_norm);
    ec51to64(&got64, got51);

    if (!xDBLMUL_bounded(&want64, &P64, k, &Q64, l, &PmQ64, &curve, (int)kbits)) {
        printf("%s scalar oracle rejected protocol input\n", label);
        return 0;
    }
    if (!ec_is_equal(&want64, &got64)) {
        printf("%s mismatch against scalar oracle\n", label);
        return 0;
    }
    return 1;
}

void __real_xDBLMUL_4x2x1x1w(vfp2_t *S, const vfp2_t *P,
    const digit_t k[4][NWORDS_ORDER], const vfp2_t *Q,
    const digit_t l[4][NWORDS_ORDER], const vfp2_t *D,
    unsigned bits, const vfp2_t *A24);

void
__wrap_xDBLMUL_4x2x1x1w(vfp2_t *S, const vfp2_t *P,
    const digit_t k[4][NWORDS_ORDER], const vfp2_t *Q,
    const digit_t l[4][NWORDS_ORDER], const vfp2_t *D,
    unsigned bits, const vfp2_t *A24)
{
    ec_point_51t pp[4], qq[4], dd[4], out[4], coeff;
    ec_point_t coeff64;
    fp2_t inverse, affine, two;
    fp2_vec_t A_affine;
    // Capture before the real call so exact aliases remain valid test inputs.
    for (int lane = 0; lane < 4; lane++) {
        get_channel_8x1w(pp[lane].X.re, &P->re, 7 - 2*lane);
        get_channel_8x1w(pp[lane].X.im, &P->im, 7 - 2*lane);
        get_channel_8x1w(pp[lane].Z.re, &P->re, 6 - 2*lane);
        get_channel_8x1w(pp[lane].Z.im, &P->im, 6 - 2*lane);
        get_channel_8x1w(qq[lane].X.re, &Q->re, 7 - 2*lane);
        get_channel_8x1w(qq[lane].X.im, &Q->im, 7 - 2*lane);
        get_channel_8x1w(qq[lane].Z.re, &Q->re, 6 - 2*lane);
        get_channel_8x1w(qq[lane].Z.im, &Q->im, 6 - 2*lane);
        get_channel_8x1w(dd[lane].X.re, &D->re, 7 - 2*lane);
        get_channel_8x1w(dd[lane].X.im, &D->im, 7 - 2*lane);
        get_channel_8x1w(dd[lane].Z.re, &D->re, 6 - 2*lane);
        get_channel_8x1w(dd[lane].Z.im, &D->im, 6 - 2*lane);
    }
    get_channel_8x1w(coeff.X.re, &A24->re, 7);
    get_channel_8x1w(coeff.X.im, &A24->im, 7);
    get_channel_8x1w(coeff.Z.re, &A24->re, 6);
    get_channel_8x1w(coeff.Z.im, &A24->im, 6);
    ec51to64(&coeff64, &coeff);
    fp2_copy(&inverse, &coeff64.z);
    fp2_inv(&inverse);
    fp2_mul(&affine, &coeff64.x, &inverse);
    fp2_add(&affine, &affine, &affine);
    fp2_add(&affine, &affine, &affine);
    fp2_set_one(&two);
    fp2_add(&two, &two, &two);
    fp2_sub(&affine, &affine, &two); // A/C = 4*(A+2C)/(4C)-2.
    mp_64to51(&A_affine.re, &affine.re);
    mp_64to51(&A_affine.im, &affine.im);

    __real_xDBLMUL_4x2x1x1w(S, P, k, Q, l, D, bits, A24);
    g_xdbmul_4x2_calls++;
    if (g_tail_pending || bits != THREEpF_bitlen) g_failures++;
    g_tail_pending = 1;
    for (int lane = 0; lane < 4; lane++) {
        get_channel_8x1w(out[lane].X.re, &S->re, 7 - 2*lane);
        get_channel_8x1w(out[lane].X.im, &S->im, 7 - 2*lane);
        get_channel_8x1w(out[lane].Z.re, &S->re, 6 - 2*lane);
        get_channel_8x1w(out[lane].Z.im, &S->im, 6 - 2*lane);
        if (!validate_one("endomorphism four-lane result", &out[lane], &pp[lane],
                          k[lane], &qq[lane], l[lane], &dd[lane], bits, &A_affine)) {
            g_failures++;
        }
    }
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
                                const fp2_vec_t *A_affine)
{
    ec_point_51t got51;
    int ok;

    ok = __real_xDBLMUL_1x4x2x1w_package(pack, P_norm, k, Q_norm, l,
                                         PpQ_norm, PmQ_norm, kbits,
                                         A_affine);
    if (!ok) {
        return ok;
    }

    g_xdbmul_1x4_packages++;
    if (!xDBLMUL_1x4x2x1w(&got51, pack) ||
        !validate_one("protocol xDBLMUL_1x4x2x1w", &got51, P_norm, k,
                      Q_norm, l, PmQ_norm, kbits, A_affine)) {
        g_failures++;
    }
    return ok;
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
                        const fp2_vec_t A_affine[2])
{
    int ok;

    ok = __real_xDBLMUL_2x4x1x1w(S, P_norm, k, Q_norm, l, PpQ_norm,
                                 PmQ_norm, kbits, A_affine);
    if (!ok) {
        return ok;
    }

    g_xdbmul_2x4_calls++;
    if (g_tail_pending) {
        if (kbits[0] != POWER_OF_2 || kbits[1] != POWER_OF_2) g_failures++;
        g_tail_calls++;
        g_tail_pending = 0;
    }
    for (int lane = 0; lane < 2; lane++) {
        char label[64];
        snprintf(label, sizeof(label), "protocol xDBLMUL_2x4x1x1w lane %d", lane);
        if (!validate_one(label, &S[lane], &P_norm[lane], k[lane],
                          &Q_norm[lane], l[lane], &PmQ_norm[lane],
                          kbits[lane], &A_affine[lane])) {
            g_failures++;
        }
    }
    return ok;
}

void
__wrap_vec_biscalar_8x1w(ec_point_51t *S,
                         const ec_point_51t *P,
                         const ec_point_51t *Q,
                         const ec_point_51t *PmQ,
                         const uint64_t *k,
                         const uint64_t *l,
                         const fp2_vec_t *A24plus,
                         const fp2_vec_t *C24,
                         unsigned kbits,
                         const fp2_vec_t *_A24plus,
                         const fp2_vec_t *_C24)
{
    g_biscalar_8x_calls++;
    __real_vec_biscalar_8x1w(S, P, Q, PmQ, k, l, A24plus, C24,
                             kbits, _A24plus, _C24);
}

static int
run_protocol_round(void)
{
    poke_sk_t sk = { 0 };
    poke_pk_t pk = { 0 };
    poke_ct_t ct = { 0 };
    unsigned char m[32];
    unsigned char dec_m[32] = { 0 };
    size_t dec_len = 0;

    randombytes(m, sizeof(m));
    if (!keygen(&sk, &pk)) {
        printf("protocol xDBLMUL input test: keygen failed\n");
        return 0;
    }
    if (!encrypt(&ct, &pk, m, sizeof(m), NULL, 0)) {
        printf("protocol xDBLMUL input test: encrypt failed\n");
        return 0;
    }
    if (!decrypt(dec_m, &dec_len, &ct, &sk)) {
        printf("protocol xDBLMUL input test: decrypt failed\n");
        return 0;
    }
    if (dec_len != sizeof(m) || memcmp(m, dec_m, sizeof(m)) != 0) {
        printf("protocol xDBLMUL input test: decrypt mismatch\n");
        return 0;
    }
    return 1;
}

int
main(int argc, char **argv)
{
    unsigned loops = 3;

    if (argc > 1) {
        loops = (unsigned)atoi(argv[1]);
    }

    for (unsigned i = 0; i < loops; i++) {
        if (!run_protocol_round()) {
            return 1;
        }
    }

    if (g_xdbmul_1x4_packages == 0 || g_xdbmul_2x4_calls == 0) {
        printf("protocol xDBLMUL input test: no wrapped calls captured\n");
        return 1;
    }
    if (g_biscalar_8x_calls == 0) {
        printf("protocol xDBLMUL input test: production encrypt did not call vec_biscalar_8x1w\n");
        return 1;
    }
    if (g_xdbmul_4x2_calls != loops || g_tail_calls != loops || g_tail_pending) {
        printf("endomorphism 4+2 route: expected %u complete batches, got %u/%u\n",
               loops, g_xdbmul_4x2_calls, g_tail_calls);
        return 1;
    }
    if (g_failures != 0) {
        printf("protocol xDBLMUL input test: %u oracle failures\n", g_failures);
        return 1;
    }

    printf("protocol xDBLMUL input test: PASS (%u rounds, %u 1x4 packages, %u 2x4 calls, %u biscalar8 calls)\n",
           loops, g_xdbmul_1x4_packages, g_xdbmul_2x4_calls, g_biscalar_8x_calls);
    return 0;
}
