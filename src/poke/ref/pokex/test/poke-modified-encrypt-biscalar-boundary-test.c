#include <curve_extras.h>
#include <ec.h>
#include <poke.h>

#include <stdio.h>
#include <string.h>

static unsigned biscalar_helper_calls;
static unsigned xdbmul_kernel_calls;

int
__real_ec_biscalar_mul_bounded(ec_point_t *res,
                               const ec_curve_t *curve,
                               const digit_t *scalarP,
                               const digit_t *scalarQ,
                               const ec_basis_t *PQ,
                               int kbits);

int
__wrap_ec_biscalar_mul_bounded(ec_point_t *res,
                               const ec_curve_t *curve,
                               const digit_t *scalarP,
                               const digit_t *scalarQ,
                               const ec_basis_t *PQ,
                               int kbits)
{
    biscalar_helper_calls++;
    return __real_ec_biscalar_mul_bounded(res,
                                          curve,
                                          scalarP,
                                          scalarQ,
                                          PQ,
                                          kbits);
}

void
__real_xDBLMUL_bounded(ec_point_t *R,
                       const ec_point_t *P,
                       const digit_t *k,
                       const ec_point_t *Q,
                       const digit_t *l,
                       const ec_point_t *PmQ,
                       const ec_curve_t *curve,
                       int kbits);

void
__wrap_xDBLMUL_bounded(ec_point_t *R,
                       const ec_point_t *P,
                       const digit_t *k,
                       const ec_point_t *Q,
                       const digit_t *l,
                       const ec_point_t *PmQ,
                       const ec_curve_t *curve,
                       int kbits)
{
    xdbmul_kernel_calls++;
    __real_xDBLMUL_bounded(R, P, k, Q, l, PmQ, curve, kbits);
}

int
main(void)
{
    poke_sk_t secret_key = { 0 };
    poke_pk_t public_key = { 0 };
    poke_ct_t ciphertext = { 0 };
    unsigned char message[32] = { 0 };
    unsigned char decrypted[32] = { 0 };
    size_t decrypted_len = 0;

    if (!keygen(&secret_key, &public_key)) {
        fprintf(stderr, "keygen failed\n");
        return 1;
    }

    biscalar_helper_calls = 0;
    xdbmul_kernel_calls = 0;
    if (!encrypt(&ciphertext,
                 &public_key,
                 message,
                 sizeof(message),
                 NULL,
                 0)) {
        fprintf(stderr, "encrypt failed\n");
        return 1;
    }
    if (biscalar_helper_calls != 0) {
        fprintf(stderr,
                "Encrypt used ec_biscalar_mul_bounded %u times\n",
                biscalar_helper_calls);
        return 1;
    }
    if (xdbmul_kernel_calls != 7) {
        fprintf(stderr,
                "Encrypt used xDBLMUL_bounded %u times instead of 7\n",
                xdbmul_kernel_calls);
        return 1;
    }

    if (!decrypt(decrypted,
                 &decrypted_len,
                 &ciphertext,
                 &secret_key)) {
        fprintf(stderr, "decrypt failed\n");
        return 1;
    }
    if (decrypted_len != sizeof(message) ||
        memcmp(decrypted, message, sizeof(message)) != 0) {
        fprintf(stderr, "decrypt mismatch\n");
        return 1;
    }

    printf("modified Encrypt biscalar boundary: PASS\n");
    return 0;
}
