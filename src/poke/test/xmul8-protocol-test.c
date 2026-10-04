#include <stdio.h>
#include <string.h>
#include <poke.h>
#include <curve.h>
#include <curve_extras.h>

static unsigned calls, failures;
static ec_point_t pq2[2];
static digit_t pq2_k[2][NWORDS_ORDER];
void __real_xMUL_8x1x1x1w(ec_point_51t Q[8], const ec_point_51t P[8],
    const digit_t k[8][NWORDS_ORDER], unsigned bits,
    const fp2_vec_t a[8], const fp2_vec_t c[8]);

void
__wrap_xMUL_8x1x1x1w(ec_point_51t Q[8], const ec_point_51t P[8],
    const digit_t k[8][NWORDS_ORDER], unsigned bits,
    const fp2_vec_t a[8], const fp2_vec_t c[8])
{
    ec_point_t want[8], got;
    for (int lane = 0; lane < 8; lane++) {
        ec_point_t p, a24;
        ec51to64(&p, &P[lane]);
        fp2_51to64(&a24.x, &a[lane]);
        fp2_51to64(&a24.z, &c[lane]);
        xMULv2(&want[lane], &p, k[lane], bits, &a24);
    }
    __real_xMUL_8x1x1x1w(Q, P, k, bits, a, c);
    calls++;
    if (calls % 2 == 0) {
        for (int i = 0; i < 2; i++) {
            ec51to64(&pq2[i], &Q[6+i]);
            memcpy(pq2_k[i], k[6+i], sizeof(pq2_k[i]));
        }
    }
    for (int lane = 0; lane < 8; lane++) {
        ec51to64(&got, &Q[lane]);
        int zero = fp2_is_zero(&got.x) && fp2_is_zero(&got.z);
        int want_zero = fp2_is_zero(&want[lane].x) && fp2_is_zero(&want[lane].z);
        if ((zero || want_zero) ? zero != want_zero : !ec_is_equal(&got, &want[lane])) {
            printf("production xmul8: call=%u lane=%d oracle FAIL\n", calls, lane);
            failures++;
        }
    }
}

int
main(void)
{
    for (int round = 0; round < 2; round++) {
        poke_sk_t sk = {0};
        poke_pk_t pk = {0};
        poke_ct_t ct = {0};
        unsigned char msg[32] = {1, 2, 3}, out[32] = {0};
        size_t len = 0;
        unsigned before = calls;
        if (!keygen(&sk, &pk)) return 1;
        if (calls - before != 2) {
            printf("production keygen: expected two xmul8 batches, got %u\n", calls-before);
            failures++;
        }
        if (memcmp(pq2_k[0], sk.alpha, sizeof(pq2_k[0])) ||
            memcmp(pq2_k[1], sk.beta, sizeof(pq2_k[1])) ||
            !ec_is_equal(&pq2[0], &pk.PQ2.P) || !ec_is_equal(&pq2[1], &pk.PQ2.Q)) {
            printf("production keygen: lanes 6/7 must produce PQ2.P/Q\n");
            failures++;
        }
        if (!encrypt(&ct, &pk, msg, sizeof(msg), NULL, 0) ||
            !decrypt(out, &len, &ct, &sk) || len != sizeof(msg) ||
            memcmp(out, msg, len)) {
            printf("production xmul8: roundtrip FAIL\n");
            return 1;
        }
    }
    printf("production xmul8: %s (%u batches, all eight outputs checked)\n",
           failures ? "FAIL" : "PASS", calls);
    return failures != 0;
}
