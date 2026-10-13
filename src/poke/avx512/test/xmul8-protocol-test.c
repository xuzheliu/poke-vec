#include <stdio.h>
#include <string.h>
#include <poke.h>
#include <curve.h>
#include <curve_extras.h>

static unsigned calls, calls4, calls2, failures;
static int in_keygen, tail_pending;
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
        xMULv2(&want[lane], &p, k[lane], NWORDS_ORDER * RADIX, &a24);
    }
    __real_xMUL_8x1x1x1w(Q, P, k, bits, a, c);
    calls++;
    if (in_keygen) {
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

static void check_output(const ec_point_51t *p, const ec_point_t *want)
{
    ec_point_t got;
    ec51to64(&got, p);
    int z = fp2_is_zero(&got.x) && fp2_is_zero(&got.z);
    int w = fp2_is_zero(&want->x) && fp2_is_zero(&want->z);
    if ((z || w) ? z != w : !ec_is_equal(&got, want)) failures++;
}

void __real_xMUL_4x2x1x1w(ec_point_51t *, ec_point_51t *, ec_point_51t *, ec_point_51t *,
    const digit_t *const[4], unsigned, const fp2_vec_t *const[4], const fp2_vec_t *const[4]);
void __wrap_xMUL_4x2x1x1w(ec_point_51t *p0, ec_point_51t *p1,
    ec_point_51t *p2, ec_point_51t *p3, const digit_t *const k[4], unsigned bits,
    const fp2_vec_t *const a[4], const fp2_vec_t *const c[4])
{
    ec_point_51t *p[4] = {p0, p1, p2, p3};
    ec_point_t want[4];
    if (in_keygen && bits == (POWER_OF_2 == 128 ? 126 : POWER_OF_2 == 192 ? 189 : 256)) {
        calls4++;
        tail_pending = 1;
        for (int i = 0; i < 4; i++) {
            ec_point_t x, a24;
            ec51to64(&x, p[i]);
            fp2_51to64(&a24.x, a[i]); fp2_51to64(&a24.z, c[i]);
            xMULv2(&want[i], &x, k[i], NWORDS_ORDER * RADIX, &a24);
        }
    }
    __real_xMUL_4x2x1x1w(p0, p1, p2, p3, k, bits, a, c);
    if (in_keygen && bits == (POWER_OF_2 == 128 ? 126 : POWER_OF_2 == 192 ? 189 : 256)) {
        for (int i = 0; i < 4; i++) check_output(p[i], &want[i]);
    }
}

void __real_xMUL_2x4x1x1w(ec_point_51t *, ec_point_51t *,
    const ec_point_51t *, const ec_point_51t *, const digit_t *, const digit_t *,
    unsigned, const fp2_vec_t *, const fp2_vec_t *);
void __wrap_xMUL_2x4x1x1w(ec_point_51t *q0, ec_point_51t *q1,
    const ec_point_51t *p0, const ec_point_51t *p1, const digit_t *k0, const digit_t *k1,
    unsigned bits, const fp2_vec_t *a0, const fp2_vec_t *a1)
{
    ec_point_t want[2];
    int check_tail = in_keygen && tail_pending && bits == (POWER_OF_2 == 128 ? 126 : POWER_OF_2 == 192 ? 189 : 256);
    if (check_tail) {
        calls2++;
        tail_pending = 0;
        const ec_point_51t *p[2] = {p0, p1};
        const digit_t *k[2] = {k0, k1};
        const fp2_vec_t *a[2] = {a0, a1};
        for (int i = 0; i < 2; i++) {
            ec_point_t x, a24;
            ec_curve_t curve = {0};
            ec51to64(&x, p[i]); fp2_51to64(&curve.A, a[i]);
            fp2_set_one(&curve.C); AC_to_A24(&a24, &curve);
            xMULv2(&want[i], &x, k[i], NWORDS_ORDER * RADIX, &a24);
        }
    }
    __real_xMUL_2x4x1x1w(q0, q1, p0, p1, k0, k1, bits, a0, a1);
    if (check_tail) {
        check_output(q0, &want[0]); check_output(q1, &want[1]);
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
        unsigned before = calls, before4 = calls4, before2 = calls2;
        in_keygen = 1;
        if (!keygen(&sk, &pk)) return 1;
        in_keygen = 0;
        if (calls - before != 1 || calls4-before4 != 1 || calls2-before2 != 1) {
            printf("production keygen: expected 4+2 then 8, got %u/%u/%u\n",
                   calls4-before4, calls2-before2, calls-before);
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
    printf("production xmul 4+2/8: %s (%u eight-way batches; first six and all eight outputs checked)\n",
           failures ? "FAIL" : "PASS", calls);
    return failures != 0;
}
