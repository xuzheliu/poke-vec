#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <rng.h>
#include <poke.h>
#include <curve.h>
#include <curve_extras.h>

static unsigned g_xdbmul_1x4_packages;
static unsigned g_xdbmul_2x4_calls;
#if POKE_TEST_LEVEL == 5
static unsigned g_biscalar_8x_calls;
#endif
static unsigned g_failures;
static unsigned g_route_step, g_route_rounds;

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
#if POKE_TEST_LEVEL == 5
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
#endif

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

    if (!xDBLMUL_bounded(&want64, &P64, k, &Q64, l, &PmQ64, &curve, THREE_FIVE_bitlen)) {
        printf("%s scalar oracle rejected protocol input\n", label);
        return 0;
    }
    if (!ec_is_equal(&want64, &got64)) {
        printf("%s mismatch against scalar oracle\n", label);
        return 0;
    }
    return 1;
}

/* KeyGen endomorphism route: consecutive (2x4x1x1)- and (1x4x2x1)-way
 * calls at THREEpF_bitlen, then the same pair at POWER_OF_2. Only that
 * call site uses THREEpF_bitlen for double-scalar multiplication. */
static void
route_step(int pair, unsigned bits)
{
    static const struct { int pair; unsigned bits; } want[4] = {
        { 1, THREEpF_bitlen }, { 0, THREEpF_bitlen },
        { 1, POWER_OF_2 }, { 0, POWER_OF_2 }
    };

    if (g_route_step == 0 && !(pair && bits == THREEpF_bitlen)) return;
    if (want[g_route_step].pair != pair || want[g_route_step].bits != bits) {
        g_failures++;
        g_route_step = 0;
        return;
    }
    if (++g_route_step == 4) {
        g_route_step = 0;
        g_route_rounds++;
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
    route_step(0, kbits);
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
    if (kbits[0] != kbits[1]) g_failures++;
    route_step(1, kbits[0]);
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

#if POKE_TEST_LEVEL == 5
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

#endif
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
#if POKE_TEST_LEVEL == 5
    const unsigned pairs = g_xdbmul_2x4_calls;
    const unsigned singles = g_xdbmul_1x4_packages;
    const unsigned eight = g_biscalar_8x_calls;
    if (!encrypt(&ct, &pk, m, sizeof(m), NULL, 0)) {
        printf("protocol xDBLMUL input test: encrypt failed\n");
        return 0;
    }
    if (g_xdbmul_2x4_calls != pairs + 3 ||
        g_xdbmul_1x4_packages != singles + 1 ||
        g_biscalar_8x_calls != eight) {
        printf("protocol xDBLMUL input test: encrypt expected three pairs and one single\n");
#else
    if (!encrypt(&ct, &pk, m, sizeof(m), NULL, 0)) {
        printf("protocol xDBLMUL input test: encrypt failed\n");
#endif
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
    if (g_route_rounds != loops || g_route_step != 0) {
        printf("endomorphism 3+3 route: expected %u complete batches, got %u\n",
               loops, g_route_rounds);
        return 1;
    }
    if (g_failures != 0) {
        printf("protocol xDBLMUL input test: %u oracle failures\n", g_failures);
        return 1;
    }

#if POKE_TEST_LEVEL == 5
    printf("protocol xDBLMUL input test: PASS (%u rounds, %u 1x4 packages, %u 2x4 calls, %u biscalar8 calls)\n",
           loops, g_xdbmul_1x4_packages, g_xdbmul_2x4_calls, g_biscalar_8x_calls);
#else
    printf("protocol xDBLMUL input test: PASS (%u rounds, %u 1x4 packages, %u 2x4 calls)\n",
           loops, g_xdbmul_1x4_packages, g_xdbmul_2x4_calls);
#endif
    return 0;
}
