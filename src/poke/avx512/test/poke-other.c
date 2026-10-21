#include <poke.h>
#include <curve.h>
#include <curve_extras.h>
#include <endomorphism_action.h>
#include <torsion_constants.h>
#include <fips202.h>
#include <intbig.h>
#include <quaternion.h>
#include <rng.h>
#include <klpt.h>
#include <hd_opt.h>
#include <bench.h>
#include <mp.h>
#include <gmp.h>
#include <x86intrin.h>
#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { PK_XDBMUL, PK_CUBICAL, PK_BATCH };

static int pk_case;

static unsigned xdbmul_xdbmul_1x4_packages;
static unsigned xdbmul_xdbmul_2x4_calls;
#if POKE_TEST_LEVEL == 5
static unsigned xdbmul_biscalar_8x_calls;
#endif
static unsigned xdbmul_failures;
static unsigned xdbmul_route_step, xdbmul_route_rounds;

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
xdbmul_curve(ec_curve_t *curve, const fp2_vec_t *A_affine)
{
    fp2_set_one(&curve->C);
    mp_51to64(&curve->A.re, &A_affine->re);
    mp_51to64(&curve->A.im, &A_affine->im);
    AC_to_A24(&curve->A24, curve);
    ec_normalize_point(&curve->A24);
    curve->is_A24_computed_and_normalized = true;
}

static int
xdbmul_check(const char *label,
             const ec_point_51t *gotv,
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

    xdbmul_curve(&curve, A_affine);
    ec51to64(&P64, P_norm);
    ec51to64(&Q64, Q_norm);
    ec51to64(&PmQ64, PmQ_norm);
    ec51to64(&got64, gotv);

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
xdbmul_route(int pair, unsigned bits)
{
    static const struct { int pair; unsigned bits; } want[4] = {
        { 1, THREEpF_bitlen }, { 0, THREEpF_bitlen },
        { 1, POWER_OF_2 }, { 0, POWER_OF_2 }
    };

    if (xdbmul_route_step == 0 && !(pair && bits == THREEpF_bitlen)) return;
    if (want[xdbmul_route_step].pair != pair || want[xdbmul_route_step].bits != bits) {
        xdbmul_failures++;
        xdbmul_route_step = 0;
        return;
    }
    if (++xdbmul_route_step == 4) {
        xdbmul_route_step = 0;
        xdbmul_route_rounds++;
    }
}

int
xdbmul_package(xdbmul_1x4x2x1w_package_t *pack,
                                const ec_point_51t *P_norm,
                                const digit_t k[NWORDS_ORDER],
                                const ec_point_51t *Q_norm,
                                const digit_t l[NWORDS_ORDER],
                                const ec_point_51t *PpQ_norm,
                                const ec_point_51t *PmQ_norm,
                                unsigned kbits,
                                const fp2_vec_t *A_affine)
{
    ec_point_51t gotv;
    int ok;

    ok = __real_xDBLMUL_1x4x2x1w_package(pack, P_norm, k, Q_norm, l,
                                         PpQ_norm, PmQ_norm, kbits,
                                         A_affine);
    if (!ok) {
        return ok;
    }

    xdbmul_xdbmul_1x4_packages++;
    xdbmul_route(0, kbits);
    if (!xDBLMUL_1x4x2x1w(&gotv, pack) ||
        !xdbmul_check("protocol xDBLMUL_1x4x2x1w", &gotv, P_norm, k,
                      Q_norm, l, PmQ_norm, kbits, A_affine)) {
        xdbmul_failures++;
    }
    return ok;
}

int
xdbmul_pair(ec_point_51t S[2],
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

    xdbmul_xdbmul_2x4_calls++;
    if (kbits[0] != kbits[1]) xdbmul_failures++;
    xdbmul_route(1, kbits[0]);
    for (int lane = 0; lane < 2; lane++) {
        char label[64];
        snprintf(label, sizeof(label), "protocol xDBLMUL_2x4x1x1w lane %d", lane);
        if (!xdbmul_check(label, &S[lane], &P_norm[lane], k[lane],
                          &Q_norm[lane], l[lane], &PmQ_norm[lane],
                          kbits[lane], &A_affine[lane])) {
            xdbmul_failures++;
        }
    }
    return ok;
}

#if POKE_TEST_LEVEL == 5
void
xdbmul_biscalar8(ec_point_51t *S,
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
    xdbmul_biscalar_8x_calls++;
    __real_vec_biscalar_8x1w(S, P, Q, PmQ, k, l, A24plus, C24,
                             kbits, _A24plus, _C24);
}

#endif
static int
xdbmul_round(void)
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
    const unsigned pairs = xdbmul_xdbmul_2x4_calls;
    const unsigned singles = xdbmul_xdbmul_1x4_packages;
    const unsigned eight = xdbmul_biscalar_8x_calls;
    if (!encrypt(&ct, &pk, m, sizeof(m), NULL, 0)) {
        printf("protocol xDBLMUL input test: encrypt failed\n");
        return 0;
    }
    if (xdbmul_xdbmul_2x4_calls != pairs + 3 ||
        xdbmul_xdbmul_1x4_packages != singles + 1 ||
        xdbmul_biscalar_8x_calls != eight) {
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
pk_xdbmul(int argc, char **argv)
{
    unsigned loops = 3;

    if (argc > 1) {
        loops = (unsigned)atoi(argv[1]);
    }

    for (unsigned i = 0; i < loops; i++) {
        if (!xdbmul_round()) {
            return 1;
        }
    }

    if (xdbmul_xdbmul_1x4_packages == 0 || xdbmul_xdbmul_2x4_calls == 0) {
        printf("protocol xDBLMUL input test: no wrapped calls captured\n");
        return 1;
    }
    if (xdbmul_route_rounds != loops || xdbmul_route_step != 0) {
        printf("endomorphism 3+3 route: expected %u complete batches, got %u\n",
               loops, xdbmul_route_rounds);
        return 1;
    }
    if (xdbmul_failures != 0) {
        printf("protocol xDBLMUL input test: %u oracle failures\n", xdbmul_failures);
        return 1;
    }

#if POKE_TEST_LEVEL == 5
    printf("protocol xDBLMUL input test: PASS (%u rounds, %u 1x4 packages, %u 2x4 calls, %u biscalar8 calls)\n",
           loops, xdbmul_xdbmul_1x4_packages, xdbmul_xdbmul_2x4_calls, xdbmul_biscalar_8x_calls);
#else
    printf("protocol xDBLMUL input test: PASS (%u rounds, %u 1x4 packages, %u 2x4 calls)\n",
           loops, xdbmul_xdbmul_1x4_packages, xdbmul_xdbmul_2x4_calls);
#endif
    return 0;
}

void biext_ladder_qq4_reference(const digit_t *n,
                                const int n_bitlen,
                                ec_point_t *QnP,
                                ec_point_t *nP,
                                ec_point_t const *P,
                                ec_point_t const *Q,
                                ec_point_t const *PQ,
                                fp2_t const *ixP,
                                fp2_t const *ixQ,
                                fp2_t const *ixPQ,
                                ec_point_t const *A24);

static unsigned cubical_ladder2x_calls;
static unsigned cubical_failures;

void __real_cubical_ladder2x4x1x1w(ec_point_51t *QnP,
                                         ec_point_51t *nP,
                                         ec_point_51t *PnQ,
                                         ec_point_51t *nQ,
                                         const ec_point_51t *P,
                                         const ec_point_51t *Q,
                                         const ec_point_51t *PQ,
                                         const fp2_vec_t *ixP,
                                         const fp2_vec_t *ixQ,
                                         const fp2_vec_t *ixPQ,
                                         const fp2_vec_t *A,
                                         const digit_t *m,
                                         size_t mbitlen);

static int
cubical_equal(const ec_point_t *a, const ec_point_t *b)
{
    fp2_t lhs;
    fp2_t rhs;

    if (ec_is_zero(a) || ec_is_zero(b)) {
        return ec_is_zero(a) && ec_is_zero(b);
    }

    fp2_mul(&lhs, &a->x, &b->z);
    fp2_mul(&rhs, &b->x, &a->z);
    fp2_sub(&lhs, &lhs, &rhs);
    return fp2_is_zero(&lhs);
}

static void
cubical_a24(ec_point_t *A24, const fp2_vec_t *A)
{
    ec_curve_t curve;

    fp2_51to64(&curve.A, A);
    fp2_set_one(&curve.C);
    AC_to_A24(A24, &curve);
    ec_normalize_point(A24);
}

static int
cubical_outputs(const ec_point_51t *QnPv,
                           const ec_point_51t *nPv,
                           const ec_point_51t *PnQv,
                           const ec_point_51t *nQv,
                           const ec_point_51t *P51,
                           const ec_point_51t *Qv,
                           const ec_point_51t *PQv,
                           const fp2_vec_t *ixPv,
                           const fp2_vec_t *ixQv,
                           const fp2_vec_t *ixPQv,
                           const fp2_vec_t *Av,
                           const digit_t *m,
                           size_t mbitlen)
{
    ec_point_t P, Q, PQ, QnP, nP, PnQ, nQ;
    ec_point_t ref_QnP, ref_nP, ref_PnQ, ref_nQ, A24;
    fp2_t ixP, ixQ, ixPQ;

    ec51to64(&P, P51);
    ec51to64(&Q, Qv);
    ec51to64(&PQ, PQv);
    ec51to64(&QnP, QnPv);
    ec51to64(&nP, nPv);
    ec51to64(&PnQ, PnQv);
    ec51to64(&nQ, nQv);
    fp2_51to64(&ixP, ixPv);
    fp2_51to64(&ixQ, ixQv);
    fp2_51to64(&ixPQ, ixPQv);
    cubical_a24(&A24, Av);

    biext_ladder_qq4_reference(m, (int)mbitlen, &ref_QnP, &ref_nP,
                               &P, &Q, &PQ, &ixP, &ixQ, &ixPQ, &A24);
    biext_ladder_qq4_reference(m, (int)mbitlen, &ref_PnQ, &ref_nQ,
                               &Q, &P, &PQ, &ixQ, &ixP, &ixPQ, &A24);

    if (!cubical_equal(&QnP, &ref_QnP) ||
        !cubical_equal(&nP, &ref_nP) ||
        !cubical_equal(&PnQ, &ref_PnQ) ||
        !cubical_equal(&nQ, &ref_nQ)) {
        printf("protocol cubical ladder2x mismatch: QnP=%s nP=%s PnQ=%s nQ=%s\n",
               cubical_equal(&QnP, &ref_QnP) ? "PASS" : "FAIL",
               cubical_equal(&nP, &ref_nP) ? "PASS" : "FAIL",
               cubical_equal(&PnQ, &ref_PnQ) ? "PASS" : "FAIL",
               cubical_equal(&nQ, &ref_nQ) ? "PASS" : "FAIL");
        return 0;
    }
    return 1;
}

void
cubical_check(ec_point_51t *QnP,
                                    ec_point_51t *nP,
                                    ec_point_51t *PnQ,
                                    ec_point_51t *nQ,
                                    const ec_point_51t *P,
                                    const ec_point_51t *Q,
                                    const ec_point_51t *PQ,
                                    const fp2_vec_t *ixP,
                                    const fp2_vec_t *ixQ,
                                    const fp2_vec_t *ixPQ,
                                    const fp2_vec_t *A,
                                    const digit_t *m,
                                    size_t mbitlen)
{
    __real_cubical_ladder2x4x1x1w(QnP, nP, PnQ, nQ,
                                        P, Q, PQ,
                                        ixP, ixQ, ixPQ,
                                        A, m, mbitlen);
    cubical_ladder2x_calls++;
    if (!cubical_outputs(QnP, nP, PnQ, nQ, P, Q, PQ,
                                   ixP, ixQ, ixPQ, A, m, mbitlen)) {
        cubical_failures++;
    }
}

static int
cubical_round(void)
{
    poke_sk_t sk = { 0 };
    poke_pk_t pk = { 0 };
    poke_ct_t ct = { 0 };
    unsigned char m[32];
    unsigned char dec_m[32] = { 0 };
    size_t dec_len = 0;

    randombytes(m, sizeof(m));
    if (!keygen(&sk, &pk)) {
        printf("protocol cubical postmix input test: keygen failed\n");
        return 0;
    }
    if (!encrypt(&ct, &pk, m, sizeof(m), NULL, 0)) {
        printf("protocol cubical postmix input test: encrypt failed\n");
        return 0;
    }
    if (!decrypt(dec_m, &dec_len, &ct, &sk)) {
        printf("protocol cubical postmix input test: decrypt failed\n");
        return 0;
    }
    if (dec_len != sizeof(m) || memcmp(m, dec_m, sizeof(m)) != 0) {
        printf("protocol cubical postmix input test: decrypt mismatch\n");
        return 0;
    }
    return 1;
}

int
pk_cubical(int argc, char **argv)
{
    unsigned loops = 2;

    if (argc > 1) {
        loops = (unsigned)atoi(argv[1]);
    }

    for (unsigned i = 0; i < loops; i++) {
        if (!cubical_round()) {
            return 1;
        }
    }

    if (cubical_ladder2x_calls == 0) {
        printf("protocol cubical postmix input test: no ladder2x calls captured\n");
        return 1;
    }
    if (cubical_failures != 0) {
        printf("protocol cubical postmix input test: %u oracle failures\n", cubical_failures);
        return 1;
    }

    printf("protocol cubical postmix input test: PASS (%u rounds, %u ladder2x calls)\n",
           loops, cubical_ladder2x_calls);
    return 0;
}

static int batch_point_equal(const ec_point_51t *, const ec_point_t *);

typedef struct {
    ec_point_51t P[8];
    digit_t k[8][NWORDS_ORDER];
    fp2_vec_t A24[8], C24[8];
    unsigned bits;
} keygen_job_t;

typedef struct {
    ec_point_t P[3];
    digit_t k[NWORDS_ORDER];
    fp2_vec_t A;
    unsigned bits;
} decrypt_job_t;

typedef struct {
    keygen_job_t keygen;
    decrypt_job_t decrypt;
} fixture_t;

static fixture_t batch_fixtures[3];
static int batch_phase, batch_candidate, batch_capture = -1;
static unsigned batch_keygen_calls, batch_decrypt_calls, batch_decrypt_calls4, batch_failures;
static unsigned batch_keygen4, batch_keygen2;
static int batch_keygen_tail;
static ec_point_t batch_keygen_pq2[2];
static digit_t batch_keygen_scalars[2][NWORDS_ORDER];
static const poke_ct_t *batch_ciphertext;
static const digit_t *batch_degree;

void __real_xMUL_8x1x1x1w(ec_point_51t Q[8], const ec_point_51t P[8],
    const digit_t k[8][NWORDS_ORDER], unsigned bits,
    const fp2_vec_t A[8], const fp2_vec_t C[8]);
void __real_xMUL_2x4x1x1w(ec_point_51t *, ec_point_51t *,
    const ec_point_51t *, const ec_point_51t *, const digit_t *, const digit_t *,
    unsigned, const fp2_vec_t *, const fp2_vec_t *);
void __real_xMUL_4x2x1x1w(ec_point_51t *, ec_point_51t *, ec_point_51t *, ec_point_51t *,
    const digit_t *const[4], unsigned, const fp2_vec_t *const[4], const fp2_vec_t *const[4]);

static void
batch_keygen_4x(ec_point_51t out[8], const keygen_job_t *job)
{
    memcpy(out, job->P, 8 * sizeof(*out));
    for (int base = 0; base < 8; base += 4) {
        __real_xMUL_4x2x1x1w(&out[base], &out[base+1], &out[base+2], &out[base+3],
            (const digit_t *const[]){job->k[base], job->k[base+1], job->k[base+2], job->k[base+3]},
            job->bits,
            (const fp2_vec_t *const[]){&job->A24[base], &job->A24[base+1], &job->A24[base+2], &job->A24[base+3]},
            (const fp2_vec_t *const[]){&job->C24[base], &job->C24[base+1], &job->C24[base+2], &job->C24[base+3]});
    }
}

static void
batch_decrypt_curve(fp2_vec_t *A24, fp2_vec_t *C24, const fp2_vec_t *A)
{
    fp8_t a, one, two, four;
    for (int i = 0; i < FP51_LIMBS; i++) {
        a.limb[i] = VSET(A->im[i],A->re[i],A->im[i],A->re[i],
                         A->im[i],A->re[i],A->im[i],A->re[i]);
        one.limb[i] = VSET(0,ONE_51[i],0,ONE_51[i],0,ONE_51[i],0,ONE_51[i]);
    }
    /* ONE<p, A<2p: two<2p, four<4p and A+two<4p.
     * Two boundary contractions give carried A24=A+2, C24=4, both <2p. */
    mp_add8x1w(&two, &one, &one);
    mp_add8x1w(&four, &two, &two);
    fp_condsub_8x1w(&four, &four, P51_X2);
    mp_add8x1w(&a, &a, &two);
    fp_condsub_8x1w(&a, &a, P51_X2);
    get_channel_8x1w(A24->re, &a, 0); get_channel_8x1w(A24->im, &a, 1);
    get_channel_8x1w(C24->re, &four, 0); get_channel_8x1w(C24->im, &four, 1);
}

static void
batch_decrypt_2x(ec_point_51t out[3], const decrypt_job_t *job)
{
    ec_point_51t P[3], tail[2];
    ec64to51(&P[0], &job->P[0]);
    ec64to51(&P[1], &job->P[1]);
    __real_xMUL_2x4x1x1w(&out[0], &out[1], &P[0], &P[1],
        job->k, job->k, job->bits, &job->A, &job->A);
    ec64to51(&P[2], &job->P[2]);
    __real_xMUL_2x4x1x1w(&tail[0], &tail[1], &P[2], &P[2],
        job->k, job->k, job->bits, &job->A, &job->A);
    out[2] = tail[0];
}

static void
batch_decrypt_4x(ec_point_51t out[3], const decrypt_job_t *job)
{
    ec_point_51t P[4];
    fp2_vec_t A24, C24;
    for (int i = 0; i < 3; i++) ec64to51(&P[i], &job->P[i]);
    P[3] = P[2];
    batch_decrypt_curve(&A24, &C24, &job->A);
    xMUL_4x2x1x1w(&P[0], &P[1], &P[2], &P[3],
        (const digit_t *const[]){job->k, job->k, job->k, job->k}, job->bits,
        (const fp2_vec_t *const[]){&A24, &A24, &A24, &A24},
        (const fp2_vec_t *const[]){&C24, &C24, &C24, &C24});
    memcpy(out, P, 3 * sizeof(*out));
}

void
batch_mul8(ec_point_51t Q[8], const ec_point_51t P[8],
    const digit_t k[8][NWORDS_ORDER], unsigned bits,
    const fp2_vec_t A[8], const fp2_vec_t C[8])
{
    keygen_job_t job = {0};
    memcpy(job.P, P, sizeof(job.P)); memcpy(job.k, k, sizeof(job.k));
    memcpy(job.A24, A, sizeof(job.A24)); memcpy(job.C24, C, sizeof(job.C24));
    job.bits = bits;
    if (batch_phase == 1) {
        batch_keygen_calls++;
        if (batch_capture >= 0) batch_fixtures[batch_capture].keygen = job;
    }
    if (batch_phase == 1 && batch_candidate) batch_keygen_4x(Q, &job);
    else __real_xMUL_8x1x1x1w(Q, P, k, bits, A, C);
    if (batch_phase == 1) for (int i = 0; i < 2; i++) {
        ec51to64(&batch_keygen_pq2[i], &Q[6+i]);
        memcpy(batch_keygen_scalars[i], k[6+i], sizeof(batch_keygen_scalars[i]));
    }
}

void
batch_mul2(ec_point_51t *Q0, ec_point_51t *Q1,
    const ec_point_51t *P0, const ec_point_51t *P1,
    const digit_t *k0, const digit_t *k1, unsigned bits,
    const fp2_vec_t *A0, const fp2_vec_t *A1)
{
    ec_point_t want[2];
    int first_tail = batch_phase == 1 && batch_keygen_tail;
    if (first_tail) {
        batch_keygen2++; batch_keygen_tail = 0;
        const ec_point_51t *p[2] = {P0, P1};
        const digit_t *k[2] = {k0, k1};
        const fp2_vec_t *a[2] = {A0, A1};
        for (int i = 0; i < 2; i++) {
            ec_point_t x, a24; ec_curve_t curve = {0};
            ec51to64(&x, p[i]); fp2_51to64(&curve.A, a[i]);
            fp2_set_one(&curve.C); AC_to_A24(&a24, &curve);
            xMULv2(&want[i], &x, k[i], NWORDS_ORDER * RADIX, &a24);
        }
    }
    if (batch_phase == 2) batch_decrypt_calls++;
    __real_xMUL_2x4x1x1w(Q0, Q1, P0, P1, k0, k1, bits, A0, A1);
    if (first_tail) batch_failures += !batch_point_equal(Q0, &want[0]) || !batch_point_equal(Q1, &want[1]);
}

static int
batch_range_ok(const uint64_t x[FP51_LIMBS])
{
    for (int i = 0; i < FP51_LIMBS; i++) if (x[i] >> 51) return 0;
    for (int i = FP51_LIMBS - 1; i >= 0; i--)
        if (x[i] != P51_X2[i]) return x[i] < P51_X2[i];
    return 0;
}

static int
batch_field_range(const fp2_vec_t *x)
{
    return batch_range_ok(x->re) && batch_range_ok(x->im);
}

static int
batch_point_range(const ec_point_51t *P)
{
    return batch_field_range(&P->X) && batch_field_range(&P->Z);
}

static int
batch_point_equal(const ec_point_51t *got, const ec_point_t *want)
{
    ec_point_t P;
    ec51to64(&P, got);
    int z = fp2_is_zero(&P.x) && fp2_is_zero(&P.z);
    int w = fp2_is_zero(&want->x) && fp2_is_zero(&want->z);
    return (z || w) ? z == w : ec_is_equal(&P, want);
}

void
batch_mul4(ec_point_51t *P0, ec_point_51t *P1,
    ec_point_51t *P2, ec_point_51t *P3, const digit_t *const k[4], unsigned bits,
    const fp2_vec_t *const A[4], const fp2_vec_t *const C[4])
{
    ec_point_51t *P[4] = {P0, P1, P2, P3};
    ec_point_t want[4];
    int first_batch = batch_phase == 1 && bits == (POWER_OF_2 == 128 ? 126 : POWER_OF_2 == 192 ? 189 : 256);
    if (first_batch) {
        batch_keygen4++; batch_keygen_tail = 1;
        for (int i = 0; i < 4; i++) {
            ec_point_t p, a24; ec51to64(&p, P[i]);
            fp2_51to64(&a24.x, A[i]); fp2_51to64(&a24.z, C[i]);
            xMULv2(&want[i], &p, k[i], NWORDS_ORDER * RADIX, &a24);
        }
    }
    if (batch_phase == 2) {
        batch_decrypt_calls4++;
        decrypt_job_t job = {0};
        ec_curve_t curve = batch_ciphertext->EB;
        fp2_t inverse = curve.C;
        fp2_inv(&inverse);
        fp2_mul(&curve.A, &curve.A, &inverse);
        fp2_set_one(&curve.C); AC_to_A24(&curve.A24, &curve);
        job.P[0] = batch_ciphertext->PQ2_B.P; job.P[1] = batch_ciphertext->PQ2_B.Q;
        job.P[2] = batch_ciphertext->PQ2_B.PmQ;
        memcpy(job.k, batch_degree, sizeof(job.k));
        fp2_64to51(&job.A, &curve.A); job.bits = POWER_OF_2 - 4;
        if (batch_capture >= 0) batch_fixtures[batch_capture].decrypt = job;
        batch_failures += bits != job.bits;
        for (int i = 0; i < 4; i++) {
            int lane = i < 3 ? i : 2;
            ec_point_t a24;
            fp2_51to64(&a24.x, A[i]); fp2_51to64(&a24.z, C[i]);
            batch_failures += !batch_point_range(P[i]) || !batch_field_range(A[i]) || !batch_field_range(C[i]) ||
                !batch_point_equal(P[i], &job.P[lane]) || !ec_is_equal(&a24, &curve.A24) ||
                memcmp(k[i], batch_degree, sizeof(job.k)) != 0;
            for (int j = 0; j < i; j++) batch_failures += P[i] == P[j];
            xMULv2(&want[i], &job.P[lane], batch_degree, job.bits, &curve.A24);
        }
    }
    __real_xMUL_4x2x1x1w(P0, P1, P2, P3, k, bits, A, C);
    if (batch_phase == 2 || first_batch) {
        for (int i = 0; i < 4; i++)
            batch_failures += !batch_point_range(P[i]) || !batch_point_equal(P[i], &want[i]);
    }
}

static int
batch_check_fixture(const fixture_t *fixture)
{
    ec_point_51t old[8], next[8];
    const keygen_job_t *job = &fixture->keygen;
    __real_xMUL_8x1x1x1w(old, job->P, job->k, job->bits, job->A24, job->C24); batch_keygen_4x(next, job);
    for (int i = 0; i < 8; i++) {
        ec_point_t P, A24, want;
        if (!batch_point_range(&job->P[i]) || !batch_field_range(&job->A24[i]) ||
            !batch_field_range(&job->C24[i])) return 1;
        ec51to64(&P, &job->P[i]);
        fp2_51to64(&A24.x, &job->A24[i]); fp2_51to64(&A24.z, &job->C24[i]);
        unsigned bits = job->bits > 64*NWORDS_ORDER ? 64*NWORDS_ORDER : job->bits;
        xMULv2(&want, &P, job->k[i], bits, &A24);
        if (!batch_point_range(&old[i]) || !batch_point_range(&next[i]) ||
            !batch_point_equal(&old[i], &want) || !batch_point_equal(&next[i], &want)) {
            printf("keygen batch oracle/range FAIL lane=%d bits=%u\n", i, job->bits);
            return 1;
        }
    }
    const decrypt_job_t *dec = &fixture->decrypt;
    ec_curve_t curve = {0};
    fp2_vec_t A24, C24;
    batch_decrypt_curve(&A24, &C24, &dec->A);
    if (!batch_field_range(&dec->A) || !batch_field_range(&A24) || !batch_field_range(&C24)) return 1;
    fp2_51to64(&curve.A, &dec->A); fp2_set_one(&curve.C);
    AC_to_A24(&curve.A24, &curve);
    batch_decrypt_2x(old, dec); batch_decrypt_4x(next, dec);
    for (int i = 0; i < 3; i++) {
        ec_point_51t input;
        ec64to51(&input, &dec->P[i]);
        if (!batch_point_range(&input)) return 1;
        ec_point_t want;
        unsigned bits = dec->bits > 64*NWORDS_ORDER ? 64*NWORDS_ORDER : dec->bits;
        xMULv2(&want, &dec->P[i], dec->k, bits, &curve.A24);
        if (!batch_point_range(&old[i]) || !batch_point_range(&next[i]) ||
            !batch_point_equal(&old[i], &want) || !batch_point_equal(&next[i], &want)) {
            printf("decrypt batch oracle/range FAIL lane=%d bits=%u\n", i, dec->bits);
            return 1;
        }
    }
    return 0;
}

static void
batch_load(mpz_t r, const uint64_t x[FP51_LIMBS])
{
    mpz_set_ui(r, 0);
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        mpz_mul_2exp(r, r, 51); mpz_add_ui(r, r, x[i]);
    }
}

static void
batch_store(uint64_t x[FP51_LIMBS], const mpz_t a)
{
    mpz_t t;
    mpz_init_set(t, a);
    for (int i = 0; i < FP51_LIMBS; i++) {
        x[i] = mpz_get_ui(t) & FP51_MASK; mpz_fdiv_q_2exp(t, t, 51);
    }
    mpz_clear(t);
}

static int
batch_check_curve(void)
{
    mpz_t p, one, edge[6], expected, got;
    mpz_inits(p, one, expected, got, NULL); batch_load(p, P51); batch_load(one, ONE_51);
    for (int i = 0; i < 6; i++) mpz_init(edge[i]);
    mpz_set_ui(edge[0], 0); mpz_set_ui(edge[1], 1);
    mpz_sub_ui(edge[2], p, 1); mpz_set(edge[3], p); mpz_add_ui(edge[4], p, 1);
    mpz_mul_ui(edge[5], p, 2); mpz_sub_ui(edge[5], edge[5], 1);
    int failed = 0;
    for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) {
        fp2_vec_t A, A24, C24;
        batch_store(A.re, edge[i]); batch_store(A.im, edge[j]);
        batch_decrypt_curve(&A24, &C24, &A);
        failed |= !batch_field_range(&A24) || !batch_field_range(&C24);
        mpz_mul_ui(expected, one, 2); mpz_add(expected, expected, edge[i]);
        mpz_mod(expected, expected, p); batch_load(got, A24.re); mpz_mod(got, got, p);
        failed |= mpz_cmp(got, expected) != 0;
        mpz_mod(expected, edge[j], p); batch_load(got, A24.im); mpz_mod(got, got, p);
        failed |= mpz_cmp(got, expected) != 0;
        mpz_mul_ui(expected, one, 4); mpz_mod(expected, expected, p);
        batch_load(got, C24.re); mpz_mod(got, got, p);
        failed |= mpz_cmp(got, expected) != 0;
        batch_load(got, C24.im); failed |= mpz_sgn(got) != 0;
    }
    for (int i = 0; i < 6; i++) mpz_clear(edge[i]);
    mpz_clears(p, one, expected, got, NULL);
    if (failed) puts("decrypt A24 preparation GMP/range FAIL");
    return failed;
}

static void
batch_make_lazy(fp2_vec_t *a)
{
    fp2_vec_normalize(a);
    uint64_t *x[2] = {a->re, a->im};
    for (int j = 0; j < 2; j++) {
        uint64_t carry = 0;
        for (int i = 0; i < FP51_LIMBS; i++) {
            uint64_t t = x[j][i] + P51[i] + carry;
            x[j][i] = t & FP51_MASK; carry = t >> 51;
        }
    }
}

static int
batch_check_all(void)
{
    if (batch_check_curve()) return 1;
    const unsigned widths[] = {0, 1, 63, 64, 65, POWER_OF_2,
                              THREE_FIVE_bitlen, 64*NWORDS_ORDER, 64*NWORDS_ORDER+1};
    for (int f = 0; f < 3; f++) {
        if (batch_check_fixture(&batch_fixtures[f])) return 1;
        for (int test = 0; test < 18; test++) {
            fixture_t job = batch_fixtures[f];
            job.keygen.bits = job.decrypt.bits = widths[test % 9];
            for (int i = 0; i < NWORDS_ORDER; i++) {
                job.decrypt.k[i] = UINT64_MAX;
                for (int lane = 0; lane < 8; lane++)
                    job.keygen.k[lane][i] = UINT64_C(0x917ab135dca209e8) ^
                        (UINT64_C(0x102030405060708) * (lane + 1)) ^ (uint64_t)i;
            }
            for (int lane = 0; lane < 8; lane++) {
                ec_point_t P;
                fp2_t scale, a, c;
                ec51to64(&P, &job.keygen.P[lane]);
                fp2_set_small(&scale, 2 + lane); fp_set_small(&scale.im, 1 + lane);
                fp2_mul(&P.x, &P.x, &scale); fp2_mul(&P.z, &P.z, &scale);
                ec64to51(&job.keygen.P[lane], &P);
                fp2_51to64(&a, &job.keygen.A24[lane]); fp2_51to64(&c, &job.keygen.C24[lane]);
                fp2_mul(&a, &a, &scale); fp2_mul(&c, &c, &scale);
                fp2_64to51(&job.keygen.A24[lane], &a); fp2_64to51(&job.keygen.C24[lane], &c);
                if (test >= 9) {
                    batch_make_lazy(&job.keygen.P[lane].X); batch_make_lazy(&job.keygen.P[lane].Z);
                    batch_make_lazy(&job.keygen.A24[lane]); batch_make_lazy(&job.keygen.C24[lane]);
                }
            }
            for (int i = 0; i < 3; i++) {
                fp2_t scale;
                fp2_set_small(&scale, i+2); fp_set_small(&scale.im, i+1);
                fp2_mul(&job.decrypt.P[i].x, &job.decrypt.P[i].x, &scale);
                fp2_mul(&job.decrypt.P[i].z, &job.decrypt.P[i].z, &scale);
            }
            if (test >= 9) batch_make_lazy(&job.decrypt.A);
            if (batch_check_fixture(&job)) return 1;
        }
    }
    puts("batch oracle/range PASS: 57 fixture cases, 627 outputs, 36 GMP curve boundaries");
    return 0;
}

static int
batch_protocol_round(int alternative, int index)
{
    poke_sk_t sk = {0}; poke_pk_t pk = {0}; poke_ct_t ct = {0};
    unsigned char msg[32] = {1,2,3}, out[32] = {0};
    size_t len = 0;
    batch_candidate = alternative; batch_capture = index;
    batch_keygen_calls = batch_decrypt_calls = batch_decrypt_calls4 = batch_failures = 0;
    batch_keygen4 = batch_keygen2 = 0; batch_keygen_tail = 0;
    batch_phase = 1;
    if (!keygen(&sk, &pk) || batch_keygen_calls != 1 || batch_keygen4 != 1 || batch_keygen2 != 1) return 1;
    if (memcmp(batch_keygen_scalars[0], sk.alpha, sizeof(sk.alpha)) ||
        memcmp(batch_keygen_scalars[1], sk.beta, sizeof(sk.beta)) ||
        !ec_is_equal(&batch_keygen_pq2[0], &pk.PQ2.P) || !ec_is_equal(&batch_keygen_pq2[1], &pk.PQ2.Q)) return 1;
    batch_phase = 0;
    if (!encrypt(&ct, &pk, msg, sizeof(msg), NULL, 0)) return 1;
    batch_phase = 2; batch_ciphertext = &ct; batch_degree = sk.deg;
    int ok = decrypt(out, &len, &ct, &sk);
    if (batch_decrypt_calls != 2 || batch_decrypt_calls4 != 1 || batch_failures) {
        printf("production Decrypt: expected one four-way and two later two-way calls, got %u/%u; oracle/range batch_failures=%u\n",
            batch_decrypt_calls4, batch_decrypt_calls, batch_failures);
        return 1;
    }
    if (!ok ||
        len != sizeof(msg) || memcmp(out, msg, len)) return 1;
    batch_phase = 0;
    return 0;
}

static uint64_t
batch_ticks(void)
{
    unsigned aux;
    _mm_lfence(); uint64_t t = __rdtscp(&aux); _mm_lfence();
    return t;
}

static void
batch_bench(unsigned pairs, unsigned warmup)
{
    const char *value = getenv("POKE_BENCH_PHASE");
    unsigned order_phase = value ? (unsigned)strtoul(value, NULL, 10) & 1u : 0;
    for (int f = 0; f < 3; f++) for (int family_index = 0; family_index < 2; family_index++) {
        int family = family_index ^ order_phase;
        for (int n = -(int)warmup; n < (int)pairs; n++) {
            uint64_t elapsed[2];
            for (int order = 0; order < 2; order++) {
                int path = (n & 1) ^ order ^ order_phase;
                ec_point_51t out[8];
                uint64_t begin = batch_ticks();
                if (family == 0) {
                    ec_point_t result[8];
                    if (path) batch_keygen_4x(out, &batch_fixtures[f].keygen);
                    else {
                        const keygen_job_t *job = &batch_fixtures[f].keygen;
                        __real_xMUL_8x1x1x1w(out, job->P, job->k, job->bits, job->A24, job->C24);
                    }
                    for (int i = 0; i < 8; i++) ec51to64(&result[i], &out[i]);
                    __asm__ volatile("" : : "m"(result) : "memory");
                } else {
                    if (path) batch_decrypt_4x(out, &batch_fixtures[f].decrypt);
                    else batch_decrypt_2x(out, &batch_fixtures[f].decrypt);
                    __asm__ volatile("" : : "m"(*(ec_point_51t (*)[3])out) : "memory");
                }
                elapsed[path] = batch_ticks() - begin;
            }
            if (n >= 0) printf("sample family=%s fixture=%d pair=%d first=%d old=%" PRIu64 " new=%" PRIu64 "\n",
                family == 0 ? "keygen8" : "decrypt3", f, n, (n&1)^order_phase, elapsed[0], elapsed[1]);
        }
    }
}

int
pk_batch(int argc, char **argv)
{
    if (argc >= 3 && (!strcmp(argv[1], "--batch_bench") || !strcmp(argv[1], "--check"))) {
        FILE *in = fopen(argv[2], "rb");
        if (!in || fread(batch_fixtures, sizeof(batch_fixtures), 1, in) != 1) return 2;
        fclose(in);
        if (batch_check_all()) return 1;
        if (!strcmp(argv[1], "--check")) return 0;
        printf("batch metadata power2=%u keygen_bits=%u decrypt_bits=%u effective_outputs=8,3\n",
            POWER_OF_2, batch_fixtures[0].keygen.bits, batch_fixtures[0].decrypt.bits);
        batch_bench(argc > 3 ? (unsigned)strtoul(argv[3], NULL, 10) : 31,
              argc > 4 ? (unsigned)strtoul(argv[4], NULL, 10) : 8);
        return 0;
    }
    for (int i = 0; i < 3; i++) if (batch_protocol_round(0, i)) return 1;
    if (batch_check_all()) return 1;
    for (int i = 0; i < 3; i++) if (batch_protocol_round(1, -1)) return 1;
    puts("production Decrypt four-way PASS: 6 roundtrips; alternate KeyGen grouping also checked");
    if (argc == 3 && !strcmp(argv[1], "--batch_capture")) {
        FILE *out = fopen(argv[2], "wb");
        if (!out || fwrite(batch_fixtures, sizeof(batch_fixtures), 1, out) != 1) return 2;
        fclose(out);
    }
    return 0;
}





int __real_xDBLMUL_1x4x2x1w_package(
    xdbmul_1x4x2x1w_package_t *pack, const ec_point_51t *P_norm, const uint64_t *k,
    const ec_point_51t *Q_norm, const uint64_t *l, const ec_point_51t *PpQ_norm,
    const ec_point_51t *PmQ_norm, unsigned int kbits, const fp2_vec_t *A_affine);
int xdbmul_package(
    xdbmul_1x4x2x1w_package_t *pack, const ec_point_51t *P_norm, const uint64_t *k,
    const ec_point_51t *Q_norm, const uint64_t *l, const ec_point_51t *PpQ_norm,
    const ec_point_51t *PmQ_norm, unsigned int kbits, const fp2_vec_t *A_affine);

int
__wrap_xDBLMUL_1x4x2x1w_package(
    xdbmul_1x4x2x1w_package_t *pack, const ec_point_51t *P_norm, const uint64_t *k,
    const ec_point_51t *Q_norm, const uint64_t *l, const ec_point_51t *PpQ_norm,
    const ec_point_51t *PmQ_norm, unsigned int kbits, const fp2_vec_t *A_affine)
{
    if (pk_case == PK_XDBMUL) return xdbmul_package(pack, P_norm, k, Q_norm, l, PpQ_norm, PmQ_norm, kbits, A_affine);
    return __real_xDBLMUL_1x4x2x1w_package(pack, P_norm, k, Q_norm, l, PpQ_norm, PmQ_norm, kbits, A_affine);
}

int __real_xDBLMUL_2x4x1x1w(
    ec_point_51t *S, const ec_point_51t *P_norm, const uint64_t (*k)[NWORDS_ORDER],
    const ec_point_51t *Q_norm, const uint64_t (*l)[NWORDS_ORDER], const ec_point_51t *PpQ_norm,
    const ec_point_51t *PmQ_norm, const unsigned int *kbits, const fp2_vec_t *A_affine);
int xdbmul_pair(
    ec_point_51t *S, const ec_point_51t *P_norm, const uint64_t (*k)[NWORDS_ORDER],
    const ec_point_51t *Q_norm, const uint64_t (*l)[NWORDS_ORDER], const ec_point_51t *PpQ_norm,
    const ec_point_51t *PmQ_norm, const unsigned int *kbits, const fp2_vec_t *A_affine);

int
__wrap_xDBLMUL_2x4x1x1w(
    ec_point_51t *S, const ec_point_51t *P_norm, const uint64_t (*k)[NWORDS_ORDER],
    const ec_point_51t *Q_norm, const uint64_t (*l)[NWORDS_ORDER], const ec_point_51t *PpQ_norm,
    const ec_point_51t *PmQ_norm, const unsigned int *kbits, const fp2_vec_t *A_affine)
{
    if (pk_case == PK_XDBMUL) return xdbmul_pair(S, P_norm, k, Q_norm, l, PpQ_norm, PmQ_norm, kbits, A_affine);
    return __real_xDBLMUL_2x4x1x1w(S, P_norm, k, Q_norm, l, PpQ_norm, PmQ_norm, kbits, A_affine);
}

void __real_cubical_ladder2x4x1x1w(
    ec_point_51t *QnP, ec_point_51t *nP, ec_point_51t *PnQ, ec_point_51t *nQ, const ec_point_51t *P,
    const ec_point_51t *Q, const ec_point_51t *PQ, const fp2_vec_t *ixP, const fp2_vec_t *ixQ,
    const fp2_vec_t *ixPQ, const fp2_vec_t *A, const uint64_t *m, size_t mbitlen);
void cubical_check(
    ec_point_51t *QnP, ec_point_51t *nP, ec_point_51t *PnQ, ec_point_51t *nQ, const ec_point_51t *P,
    const ec_point_51t *Q, const ec_point_51t *PQ, const fp2_vec_t *ixP, const fp2_vec_t *ixQ,
    const fp2_vec_t *ixPQ, const fp2_vec_t *A, const uint64_t *m, size_t mbitlen);

void
__wrap_cubical_ladder2x4x1x1w(
    ec_point_51t *QnP, ec_point_51t *nP, ec_point_51t *PnQ, ec_point_51t *nQ, const ec_point_51t *P,
    const ec_point_51t *Q, const ec_point_51t *PQ, const fp2_vec_t *ixP, const fp2_vec_t *ixQ,
    const fp2_vec_t *ixPQ, const fp2_vec_t *A, const uint64_t *m, size_t mbitlen)
{
    if (pk_case == PK_CUBICAL) {
        cubical_check(QnP, nP, PnQ, nQ, P, Q, PQ, ixP, ixQ, ixPQ, A, m, mbitlen);
        return;
    }
    __real_cubical_ladder2x4x1x1w(QnP, nP, PnQ, nQ, P, Q, PQ, ixP, ixQ, ixPQ, A, m, mbitlen);
}

void __real_xMUL_8x1x1x1w(
    ec_point_51t *Q, const ec_point_51t *P, const uint64_t (*k)[NWORDS_ORDER], unsigned int bits,
    const fp2_vec_t *a, const fp2_vec_t *c);
void batch_mul8(
    ec_point_51t *Q, const ec_point_51t *P, const uint64_t (*k)[NWORDS_ORDER], unsigned int bits,
    const fp2_vec_t *a, const fp2_vec_t *c);

void
__wrap_xMUL_8x1x1x1w(
    ec_point_51t *Q, const ec_point_51t *P, const uint64_t (*k)[NWORDS_ORDER], unsigned int bits,
    const fp2_vec_t *a, const fp2_vec_t *c)
{
    if (pk_case == PK_BATCH) {
        batch_mul8(Q, P, k, bits, a, c);
        return;
    }
    __real_xMUL_8x1x1x1w(Q, P, k, bits, a, c);
}

void __real_xMUL_4x2x1x1w(
    ec_point_51t *p0, ec_point_51t *p1, ec_point_51t *p2, ec_point_51t *p3,
    const uint64_t *const *k, unsigned int bits, const fp2_vec_t *const *a,
    const fp2_vec_t *const *c);
void batch_mul4(
    ec_point_51t *p0, ec_point_51t *p1, ec_point_51t *p2, ec_point_51t *p3,
    const uint64_t *const *k, unsigned int bits, const fp2_vec_t *const *a,
    const fp2_vec_t *const *c);

void
__wrap_xMUL_4x2x1x1w(
    ec_point_51t *p0, ec_point_51t *p1, ec_point_51t *p2, ec_point_51t *p3,
    const uint64_t *const *k, unsigned int bits, const fp2_vec_t *const *a,
    const fp2_vec_t *const *c)
{
    if (pk_case == PK_BATCH) {
        batch_mul4(p0, p1, p2, p3, k, bits, a, c);
        return;
    }
    __real_xMUL_4x2x1x1w(p0, p1, p2, p3, k, bits, a, c);
}

void __real_xMUL_2x4x1x1w(
    ec_point_51t *q0, ec_point_51t *q1, const ec_point_51t *p0, const ec_point_51t *p1,
    const uint64_t *k0, const uint64_t *k1, unsigned int bits, const fp2_vec_t *a0,
    const fp2_vec_t *a1);
void batch_mul2(
    ec_point_51t *q0, ec_point_51t *q1, const ec_point_51t *p0, const ec_point_51t *p1,
    const uint64_t *k0, const uint64_t *k1, unsigned int bits, const fp2_vec_t *a0,
    const fp2_vec_t *a1);

void
__wrap_xMUL_2x4x1x1w(
    ec_point_51t *q0, ec_point_51t *q1, const ec_point_51t *p0, const ec_point_51t *p1,
    const uint64_t *k0, const uint64_t *k1, unsigned int bits, const fp2_vec_t *a0,
    const fp2_vec_t *a1)
{
    if (pk_case == PK_BATCH) {
        batch_mul2(q0, q1, p0, p1, k0, k1, bits, a0, a1);
        return;
    }
    __real_xMUL_2x4x1x1w(q0, q1, p0, p1, k0, k1, bits, a0, a1);
}

#if POKE_TEST_LEVEL == 5
void __real_vec_biscalar_8x1w(
    ec_point_51t *S, const ec_point_51t *P, const ec_point_51t *Q, const ec_point_51t *PmQ,
    const uint64_t *k, const uint64_t *l, const fp2_vec_t *A24plus, const fp2_vec_t *C24,
    unsigned int kbits, const fp2_vec_t *_A24plus, const fp2_vec_t *_C24);
void xdbmul_biscalar8(
    ec_point_51t *S, const ec_point_51t *P, const ec_point_51t *Q, const ec_point_51t *PmQ,
    const uint64_t *k, const uint64_t *l, const fp2_vec_t *A24plus, const fp2_vec_t *C24,
    unsigned int kbits, const fp2_vec_t *_A24plus, const fp2_vec_t *_C24);

void
__wrap_vec_biscalar_8x1w(
    ec_point_51t *S, const ec_point_51t *P, const ec_point_51t *Q, const ec_point_51t *PmQ,
    const uint64_t *k, const uint64_t *l, const fp2_vec_t *A24plus, const fp2_vec_t *C24,
    unsigned int kbits, const fp2_vec_t *_A24plus, const fp2_vec_t *_C24)
{
    if (pk_case == PK_XDBMUL) {
        xdbmul_biscalar8(S, P, Q, PmQ, k, l, A24plus, C24, kbits, _A24plus, _C24);
        return;
    }
    __real_vec_biscalar_8x1w(S, P, Q, PmQ, k, l, A24plus, C24, kbits, _A24plus, _C24);
}
#endif

static int
run_case(int id, int argc, char **argv)
{
    switch (id) {
    case PK_XDBMUL: return pk_xdbmul(argc, argv);
    case PK_CUBICAL: return pk_cubical(argc, argv);
    case PK_BATCH: return pk_batch(argc, argv);
    default: return 2;
    }
}

int
main(int argc, char **argv)
{
    const char *selected = "correctness";
    int first = 1;
    if (argc > 1 && !strcmp(argv[1], "--case")) {
        if (argc < 3) return 2;
        selected = argv[2]; first = 3;
    }
    const struct { const char *name; int id; const char *count; } cases[] = {
        { "xdbmul", PK_XDBMUL, "1" },
        { "cubical", PK_CUBICAL, "1" },
        { "batch", PK_BATCH, NULL },
    };
    int all = !strcmp(selected, "correctness"), found = 0, failed = 0;
    for (unsigned i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        if (!all && strcmp(selected, cases[i].name)) continue;
        found = 1;
        unsigned char seed[48] = "poke-test-v1";
        randombytes_init(seed, NULL, 256);
        pk_case = cases[i].id;
        char *args[] = { (char *)cases[i].name, (char *)cases[i].count, NULL };
        int count = args[1] ? 2 : 1;
        int status = first < argc && !all ? run_case(pk_case, argc - first + 1, argv + first - 1) :
                                           run_case(pk_case, count, args);
        if (status) {
            fprintf(stderr, "POKE test failed: %s\n", cases[i].name);
            failed = 1;
        }
    }
    if (!found) fprintf(stderr, "unknown POKE test case: %s\n", selected);
    return found ? failed : 2;
}
