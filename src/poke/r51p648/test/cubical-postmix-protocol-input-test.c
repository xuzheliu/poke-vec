#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <rng.h>
#include <poke.h>
#include <curve.h>
#include <curve_extras.h>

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

static unsigned g_ladder2x_calls;
static unsigned g_failures;

void __real_cubical_ladder2x_2x4x1x1w(ec_point_51t *QnP,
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

static void
fp2_51to64_local(fp2_t *dst, const fp2_vec_t *src)
{
    mp_51to64(&dst->re, &src->re);
    mp_51to64(&dst->im, &src->im);
}

static int
xz_projective_equal_local(const ec_point_t *a, const ec_point_t *b)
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
curve_a24_from_affine_A(ec_point_t *A24, const fp2_vec_t *A)
{
    ec_curve_t curve;

    fp2_51to64_local(&curve.A, A);
    fp2_set_one(&curve.C);
    AC_to_A24(A24, &curve);
    ec_normalize_point(A24);
}

static int
validate_ladder2x_outputs(const ec_point_51t *QnP51,
                           const ec_point_51t *nP51,
                           const ec_point_51t *PnQ51,
                           const ec_point_51t *nQ51,
                           const ec_point_51t *P51,
                           const ec_point_51t *Q51,
                           const ec_point_51t *PQ51,
                           const fp2_vec_t *ixP51,
                           const fp2_vec_t *ixQ51,
                           const fp2_vec_t *ixPQ51,
                           const fp2_vec_t *A51,
                           const digit_t *m,
                           size_t mbitlen)
{
    ec_point_t P, Q, PQ, QnP, nP, PnQ, nQ;
    ec_point_t ref_QnP, ref_nP, ref_PnQ, ref_nQ, A24;
    fp2_t ixP, ixQ, ixPQ;

    ec51to64(&P, P51);
    ec51to64(&Q, Q51);
    ec51to64(&PQ, PQ51);
    ec51to64(&QnP, QnP51);
    ec51to64(&nP, nP51);
    ec51to64(&PnQ, PnQ51);
    ec51to64(&nQ, nQ51);
    fp2_51to64_local(&ixP, ixP51);
    fp2_51to64_local(&ixQ, ixQ51);
    fp2_51to64_local(&ixPQ, ixPQ51);
    curve_a24_from_affine_A(&A24, A51);

    biext_ladder_qq4_reference(m, (int)mbitlen, &ref_QnP, &ref_nP,
                               &P, &Q, &PQ, &ixP, &ixQ, &ixPQ, &A24);
    biext_ladder_qq4_reference(m, (int)mbitlen, &ref_PnQ, &ref_nQ,
                               &Q, &P, &PQ, &ixQ, &ixP, &ixPQ, &A24);

    if (!xz_projective_equal_local(&QnP, &ref_QnP) ||
        !xz_projective_equal_local(&nP, &ref_nP) ||
        !xz_projective_equal_local(&PnQ, &ref_PnQ) ||
        !xz_projective_equal_local(&nQ, &ref_nQ)) {
        printf("protocol cubical ladder2x mismatch: QnP=%s nP=%s PnQ=%s nQ=%s\n",
               xz_projective_equal_local(&QnP, &ref_QnP) ? "PASS" : "FAIL",
               xz_projective_equal_local(&nP, &ref_nP) ? "PASS" : "FAIL",
               xz_projective_equal_local(&PnQ, &ref_PnQ) ? "PASS" : "FAIL",
               xz_projective_equal_local(&nQ, &ref_nQ) ? "PASS" : "FAIL");
        return 0;
    }
    return 1;
}

void
__wrap_cubical_ladder2x_2x4x1x1w(ec_point_51t *QnP,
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
    __real_cubical_ladder2x_2x4x1x1w(QnP, nP, PnQ, nQ,
                                        P, Q, PQ,
                                        ixP, ixQ, ixPQ,
                                        A, m, mbitlen);
    g_ladder2x_calls++;
    if (!validate_ladder2x_outputs(QnP, nP, PnQ, nQ, P, Q, PQ,
                                   ixP, ixQ, ixPQ, A, m, mbitlen)) {
        g_failures++;
    }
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
main(int argc, char **argv)
{
    unsigned loops = 2;

    if (argc > 1) {
        loops = (unsigned)atoi(argv[1]);
    }

    for (unsigned i = 0; i < loops; i++) {
        if (!run_protocol_round()) {
            return 1;
        }
    }

    if (g_ladder2x_calls == 0) {
        printf("protocol cubical postmix input test: no ladder2x calls captured\n");
        return 1;
    }
    if (g_failures != 0) {
        printf("protocol cubical postmix input test: %u oracle failures\n", g_failures);
        return 1;
    }

    printf("protocol cubical postmix input test: PASS (%u rounds, %u ladder2x calls)\n",
           loops, g_ladder2x_calls);
    return 0;
}
