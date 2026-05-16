#include <encoded_sizes.h>
#include <fp.h>
#include <stdint.h>
#include <string.h>

#define FP52_RADIX 52u
#define FP52_MASK ((((uint64_t)1) << FP52_RADIX) - 1u)

typedef int64_t sspint;
typedef uint64_t spint;
typedef __uint128_t dpint;

const uint64_t p[FP_LIMBS] = { 0xfffffffffffff, 0xfffffffffffff, 0x5f69451ffffff,
                               0x99d03d346b3e6, 0x77ef3ecff1930, 0xff93faead9147,
                               0x673c50d17a556, 0xf4180690c6124, 0x6a0b };
const uint64_t ZERO[FP_LIMBS] = { 0 };
const uint64_t ONE[FP_LIMBS] = { 0x269fdeeb47,     0x0,             0x1599742000000,
                                 0xa1bc03f963f8d, 0xa2cb73c8997f2, 0x991a20c852dbb,
                                 0xa6c384f847e3a, 0x3c07b53c0a88a, 0xb36 };

static inline spint
prop(spint *n)
{
    sspint carry = (sspint)n[0];
    carry >>= FP52_RADIX;
    n[0] &= FP52_MASK;
    for (int i = 1; i < 8; i++) {
        carry += (sspint)n[i];
        n[i] = (spint)carry & FP52_MASK;
        carry >>= FP52_RADIX;
    }
    n[8] += (spint)carry;
    return -((n[8] >> 1) >> 62u);
}

static inline spint
flatten(spint *n)
{
    spint carry = prop(n);
    n[0] -= (spint)1u & carry;
    n[2] += ((spint)0x5f69452000000u) & carry;
    n[3] += ((spint)0x99d03d346b3e6u) & carry;
    n[4] += ((spint)0x77ef3ecff1930u) & carry;
    n[5] += ((spint)0xff93faead9147u) & carry;
    n[6] += ((spint)0x673c50d17a556u) & carry;
    n[7] += ((spint)0xf4180690c6124u) & carry;
    n[8] += ((spint)0x6a0bu) & carry;
    (void)prop(n);
    return carry & 1u;
}

static inline spint
modfsb(spint *n)
{
    n[0] += (spint)1u;
    n[2] -= (spint)0x5f69452000000u;
    n[3] -= (spint)0x99d03d346b3e6u;
    n[4] -= (spint)0x77ef3ecff1930u;
    n[5] -= (spint)0xff93faead9147u;
    n[6] -= (spint)0x673c50d17a556u;
    n[7] -= (spint)0xf4180690c6124u;
    n[8] -= (spint)0x6a0bu;
    return flatten(n);
}

static inline void
modadd(const spint *a, const spint *b, spint *n)
{
    n[0] = a[0] + b[0];
    n[1] = a[1] + b[1];
    n[2] = a[2] + b[2];
    n[3] = a[3] + b[3];
    n[4] = a[4] + b[4];
    n[5] = a[5] + b[5];
    n[6] = a[6] + b[6];
    n[7] = a[7] + b[7];
    n[8] = a[8] + b[8];
    n[0] += (spint)2u;
    n[2] -= (spint)0xbed28a4000000u;
    n[3] -= (spint)0x133a07a68d67ccu;
    n[4] -= (spint)0xefde7d9fe3260u;
    n[5] -= (spint)0x1ff27f5d5b228eu;
    n[6] -= (spint)0xce78a1a2f4aacu;
    n[7] -= (spint)0x1e8300d218c248u;
    n[8] -= (spint)0xd416u;
    spint carry = prop(n);
    n[0] -= (spint)2u & carry;
    n[2] += ((spint)0xbed28a4000000u) & carry;
    n[3] += ((spint)0x133a07a68d67ccu) & carry;
    n[4] += ((spint)0xefde7d9fe3260u) & carry;
    n[5] += ((spint)0x1ff27f5d5b228eu) & carry;
    n[6] += ((spint)0xce78a1a2f4aacu) & carry;
    n[7] += ((spint)0x1e8300d218c248u) & carry;
    n[8] += ((spint)0xd416u) & carry;
    (void)prop(n);
}

static inline void
modsub(const spint *a, const spint *b, spint *n)
{
    n[0] = a[0] - b[0];
    n[1] = a[1] - b[1];
    n[2] = a[2] - b[2];
    n[3] = a[3] - b[3];
    n[4] = a[4] - b[4];
    n[5] = a[5] - b[5];
    n[6] = a[6] - b[6];
    n[7] = a[7] - b[7];
    n[8] = a[8] - b[8];
    spint carry = prop(n);
    n[0] -= (spint)2u & carry;
    n[2] += ((spint)0xbed28a4000000u) & carry;
    n[3] += ((spint)0x133a07a68d67ccu) & carry;
    n[4] += ((spint)0xefde7d9fe3260u) & carry;
    n[5] += ((spint)0x1ff27f5d5b228eu) & carry;
    n[6] += ((spint)0xce78a1a2f4aacu) & carry;
    n[7] += ((spint)0x1e8300d218c248u) & carry;
    n[8] += ((spint)0xd416u) & carry;
    (void)prop(n);
}

static inline void
modneg(const spint *b, spint *n)
{
    for (int i = 0; i < 9; i++) {
        n[i] = (spint)0 - b[i];
    }
    spint carry = prop(n);
    n[0] -= (spint)2u & carry;
    n[2] += ((spint)0xbed28a4000000u) & carry;
    n[3] += ((spint)0x133a07a68d67ccu) & carry;
    n[4] += ((spint)0xefde7d9fe3260u) & carry;
    n[5] += ((spint)0x1ff27f5d5b228eu) & carry;
    n[6] += ((spint)0xce78a1a2f4aacu) & carry;
    n[7] += ((spint)0x1e8300d218c248u) & carry;
    n[8] += ((spint)0xd416u) & carry;
    (void)prop(n);
}

static inline void
modmul(const spint *a, const spint *b, spint *c)
{
    dpint t = 0;
    const spint p2 = 0x5f69452000000u;
    const spint p3 = 0x99d03d346b3e6u;
    const spint p4 = 0x77ef3ecff1930u;
    const spint p5 = 0xff93faead9147u;
    const spint p6 = 0x673c50d17a556u;
    const spint p7 = 0xf4180690c6124u;
    const spint p8 = 0x6a0bu;
    const spint mask = FP52_MASK;
    t += (dpint)a[0] * b[0];
    spint v0 = ((spint)t & mask);
    t >>= 52;
    t += (dpint)a[0] * b[1]; t += (dpint)a[1] * b[0];
    spint v1 = ((spint)t & mask);
    t >>= 52;
    t += (dpint)a[0] * b[2]; t += (dpint)a[1] * b[1]; t += (dpint)a[2] * b[0]; t += (dpint)v0 * p2;
    spint v2 = ((spint)t & mask);
    t >>= 52;
    t += (dpint)a[0] * b[3]; t += (dpint)a[1] * b[2]; t += (dpint)a[2] * b[1]; t += (dpint)a[3] * b[0]; t += (dpint)v0 * p3; t += (dpint)v1 * p2;
    spint v3 = ((spint)t & mask);
    t >>= 52;
    t += (dpint)a[0] * b[4]; t += (dpint)a[1] * b[3]; t += (dpint)a[2] * b[2]; t += (dpint)a[3] * b[1]; t += (dpint)a[4] * b[0]; t += (dpint)v0 * p4; t += (dpint)v1 * p3; t += (dpint)v2 * p2;
    spint v4 = ((spint)t & mask);
    t >>= 52;
    t += (dpint)a[0] * b[5]; t += (dpint)a[1] * b[4]; t += (dpint)a[2] * b[3]; t += (dpint)a[3] * b[2]; t += (dpint)a[4] * b[1]; t += (dpint)a[5] * b[0]; t += (dpint)v0 * p5; t += (dpint)v1 * p4; t += (dpint)v2 * p3; t += (dpint)v3 * p2;
    spint v5 = ((spint)t & mask);
    t >>= 52;
    t += (dpint)a[0] * b[6]; t += (dpint)a[1] * b[5]; t += (dpint)a[2] * b[4]; t += (dpint)a[3] * b[3]; t += (dpint)a[4] * b[2]; t += (dpint)a[5] * b[1]; t += (dpint)a[6] * b[0]; t += (dpint)v0 * p6; t += (dpint)v1 * p5; t += (dpint)v2 * p4; t += (dpint)v3 * p3; t += (dpint)v4 * p2;
    spint v6 = ((spint)t & mask);
    t >>= 52;
    t += (dpint)a[0] * b[7]; t += (dpint)a[1] * b[6]; t += (dpint)a[2] * b[5]; t += (dpint)a[3] * b[4]; t += (dpint)a[4] * b[3]; t += (dpint)a[5] * b[2]; t += (dpint)a[6] * b[1]; t += (dpint)a[7] * b[0]; t += (dpint)v0 * p7; t += (dpint)v1 * p6; t += (dpint)v2 * p5; t += (dpint)v3 * p4; t += (dpint)v4 * p3; t += (dpint)v5 * p2;
    spint v7 = ((spint)t & mask);
    t >>= 52;
    t += (dpint)a[0] * b[8]; t += (dpint)a[1] * b[7]; t += (dpint)a[2] * b[6]; t += (dpint)a[3] * b[5]; t += (dpint)a[4] * b[4]; t += (dpint)a[5] * b[3]; t += (dpint)a[6] * b[2]; t += (dpint)a[7] * b[1]; t += (dpint)a[8] * b[0]; t += (dpint)v0 * p8; t += (dpint)v1 * p7; t += (dpint)v2 * p6; t += (dpint)v3 * p5; t += (dpint)v4 * p4; t += (dpint)v5 * p3; t += (dpint)v6 * p2;
    spint v8 = ((spint)t & mask);
    t >>= 52;
    t += (dpint)a[1] * b[8]; t += (dpint)a[2] * b[7]; t += (dpint)a[3] * b[6]; t += (dpint)a[4] * b[5]; t += (dpint)a[5] * b[4]; t += (dpint)a[6] * b[3]; t += (dpint)a[7] * b[2]; t += (dpint)a[8] * b[1]; t += (dpint)v1 * p8; t += (dpint)v2 * p7; t += (dpint)v3 * p6; t += (dpint)v4 * p5; t += (dpint)v5 * p4; t += (dpint)v6 * p3; t += (dpint)v7 * p2;
    c[0] = ((spint)t & mask);
    t >>= 52;
    t += (dpint)a[2] * b[8]; t += (dpint)a[3] * b[7]; t += (dpint)a[4] * b[6]; t += (dpint)a[5] * b[5]; t += (dpint)a[6] * b[4]; t += (dpint)a[7] * b[3]; t += (dpint)a[8] * b[2]; t += (dpint)v2 * p8; t += (dpint)v3 * p7; t += (dpint)v4 * p6; t += (dpint)v5 * p5; t += (dpint)v6 * p4; t += (dpint)v7 * p3; t += (dpint)v8 * p2;
    c[1] = ((spint)t & mask);
    t >>= 52;
    t += (dpint)a[3] * b[8]; t += (dpint)a[4] * b[7]; t += (dpint)a[5] * b[6]; t += (dpint)a[6] * b[5]; t += (dpint)a[7] * b[4]; t += (dpint)a[8] * b[3]; t += (dpint)v3 * p8; t += (dpint)v4 * p7; t += (dpint)v5 * p6; t += (dpint)v6 * p5; t += (dpint)v7 * p4; t += (dpint)v8 * p3;
    c[2] = ((spint)t & mask);
    t >>= 52;
    t += (dpint)a[4] * b[8]; t += (dpint)a[5] * b[7]; t += (dpint)a[6] * b[6]; t += (dpint)a[7] * b[5]; t += (dpint)a[8] * b[4]; t += (dpint)v4 * p8; t += (dpint)v5 * p7; t += (dpint)v6 * p6; t += (dpint)v7 * p5; t += (dpint)v8 * p4;
    c[3] = ((spint)t & mask);
    t >>= 52;
    t += (dpint)a[5] * b[8]; t += (dpint)a[6] * b[7]; t += (dpint)a[7] * b[6]; t += (dpint)a[8] * b[5]; t += (dpint)v5 * p8; t += (dpint)v6 * p7; t += (dpint)v7 * p6; t += (dpint)v8 * p5;
    c[4] = ((spint)t & mask);
    t >>= 52;
    t += (dpint)a[6] * b[8]; t += (dpint)a[7] * b[7]; t += (dpint)a[8] * b[6]; t += (dpint)v6 * p8; t += (dpint)v7 * p7; t += (dpint)v8 * p6;
    c[5] = ((spint)t & mask);
    t >>= 52;
    t += (dpint)a[7] * b[8]; t += (dpint)a[8] * b[7]; t += (dpint)v7 * p8; t += (dpint)v8 * p7;
    c[6] = ((spint)t & mask);
    t >>= 52;
    t += (dpint)a[8] * b[8]; t += (dpint)v8 * p8;
    c[7] = ((spint)t & mask);
    t >>= 52;
    c[8] = (spint)t;
}

static inline void
modsqr(const spint *a, spint *c)
{
    dpint tot;
    dpint t = 0;
    spint p2 = 0x5f69452000000u;
    spint p3 = 0x99d03d346b3e6u;
    spint p4 = 0x77ef3ecff1930u;
    spint p5 = 0xff93faead9147u;
    spint p6 = 0x673c50d17a556u;
    spint p7 = 0xf4180690c6124u;
    spint p8 = 0x6a0bu;
    spint mask = FP52_MASK;
    tot = (dpint)a[0] * a[0];
    t = tot;
    spint v0 = ((spint)t & mask);
    t >>= 52;
    tot = (dpint)a[0] * a[1];
    tot *= 2;
    t += tot;
    spint v1 = ((spint)t & mask);
    t >>= 52;
    tot = (dpint)a[0] * a[2];
    tot *= 2;
    tot += (dpint)a[1] * a[1];
    t += tot;
    t += (dpint)v0 * p2;
    spint v2 = ((spint)t & mask);
    t >>= 52;
    tot = (dpint)a[0] * a[3];
    tot += (dpint)a[1] * a[2];
    tot *= 2;
    t += tot;
    t += (dpint)v0 * p3;
    t += (dpint)v1 * p2;
    spint v3 = ((spint)t & mask);
    t >>= 52;
    tot = (dpint)a[0] * a[4];
    tot += (dpint)a[1] * a[3];
    tot *= 2;
    tot += (dpint)a[2] * a[2];
    t += tot;
    t += (dpint)v0 * p4;
    t += (dpint)v1 * p3;
    t += (dpint)v2 * p2;
    spint v4 = ((spint)t & mask);
    t >>= 52;
    tot = (dpint)a[0] * a[5];
    tot += (dpint)a[1] * a[4];
    tot += (dpint)a[2] * a[3];
    tot *= 2;
    t += tot;
    t += (dpint)v0 * p5;
    t += (dpint)v1 * p4;
    t += (dpint)v2 * p3;
    t += (dpint)v3 * p2;
    spint v5 = ((spint)t & mask);
    t >>= 52;
    tot = (dpint)a[0] * a[6];
    tot += (dpint)a[1] * a[5];
    tot += (dpint)a[2] * a[4];
    tot *= 2;
    tot += (dpint)a[3] * a[3];
    t += tot;
    t += (dpint)v0 * p6;
    t += (dpint)v1 * p5;
    t += (dpint)v2 * p4;
    t += (dpint)v3 * p3;
    t += (dpint)v4 * p2;
    spint v6 = ((spint)t & mask);
    t >>= 52;
    tot = (dpint)a[0] * a[7];
    tot += (dpint)a[1] * a[6];
    tot += (dpint)a[2] * a[5];
    tot += (dpint)a[3] * a[4];
    tot *= 2;
    t += tot;
    t += (dpint)v0 * p7;
    t += (dpint)v1 * p6;
    t += (dpint)v2 * p5;
    t += (dpint)v3 * p4;
    t += (dpint)v4 * p3;
    t += (dpint)v5 * p2;
    spint v7 = ((spint)t & mask);
    t >>= 52;
    tot = (dpint)a[0] * a[8];
    tot += (dpint)a[1] * a[7];
    tot += (dpint)a[2] * a[6];
    tot += (dpint)a[3] * a[5];
    tot *= 2;
    tot += (dpint)a[4] * a[4];
    t += tot;
    t += (dpint)v0 * p8;
    t += (dpint)v1 * p7;
    t += (dpint)v2 * p6;
    t += (dpint)v3 * p5;
    t += (dpint)v4 * p4;
    t += (dpint)v5 * p3;
    t += (dpint)v6 * p2;
    spint v8 = ((spint)t & mask);
    t >>= 52;
    tot = (dpint)a[1] * a[8];
    tot += (dpint)a[2] * a[7];
    tot += (dpint)a[3] * a[6];
    tot += (dpint)a[4] * a[5];
    tot *= 2;
    t += tot;
    t += (dpint)v1 * p8;
    t += (dpint)v2 * p7;
    t += (dpint)v3 * p6;
    t += (dpint)v4 * p5;
    t += (dpint)v5 * p4;
    t += (dpint)v6 * p3;
    t += (dpint)v7 * p2;
    c[0] = ((spint)t & mask);
    t >>= 52;
    tot = (dpint)a[2] * a[8];
    tot += (dpint)a[3] * a[7];
    tot += (dpint)a[4] * a[6];
    tot *= 2;
    tot += (dpint)a[5] * a[5];
    t += tot;
    t += (dpint)v2 * p8;
    t += (dpint)v3 * p7;
    t += (dpint)v4 * p6;
    t += (dpint)v5 * p5;
    t += (dpint)v6 * p4;
    t += (dpint)v7 * p3;
    t += (dpint)v8 * p2;
    c[1] = ((spint)t & mask);
    t >>= 52;
    tot = (dpint)a[3] * a[8];
    tot += (dpint)a[4] * a[7];
    tot += (dpint)a[5] * a[6];
    tot *= 2;
    t += tot;
    t += (dpint)v3 * p8;
    t += (dpint)v4 * p7;
    t += (dpint)v5 * p6;
    t += (dpint)v6 * p5;
    t += (dpint)v7 * p4;
    t += (dpint)v8 * p3;
    c[2] = ((spint)t & mask);
    t >>= 52;
    tot = (dpint)a[4] * a[8];
    tot += (dpint)a[5] * a[7];
    tot *= 2;
    tot += (dpint)a[6] * a[6];
    t += tot;
    t += (dpint)v4 * p8;
    t += (dpint)v5 * p7;
    t += (dpint)v6 * p6;
    t += (dpint)v7 * p5;
    t += (dpint)v8 * p4;
    c[3] = ((spint)t & mask);
    t >>= 52;
    tot = (dpint)a[5] * a[8];
    tot += (dpint)a[6] * a[7];
    tot *= 2;
    t += tot;
    t += (dpint)v5 * p8;
    t += (dpint)v6 * p7;
    t += (dpint)v7 * p6;
    t += (dpint)v8 * p5;
    c[4] = ((spint)t & mask);
    t >>= 52;
    tot = (dpint)a[6] * a[8];
    tot *= 2;
    tot += (dpint)a[7] * a[7];
    t += tot;
    t += (dpint)v6 * p8;
    t += (dpint)v7 * p7;
    t += (dpint)v8 * p6;
    c[5] = ((spint)t & mask);
    t >>= 52;
    tot = (dpint)a[7] * a[8];
    tot *= 2;
    t += tot;
    t += (dpint)v7 * p8;
    t += (dpint)v8 * p7;
    c[6] = ((spint)t & mask);
    t >>= 52;
    tot = (dpint)a[8] * a[8];
    t += tot;
    t += (dpint)v8 * p8;
    c[7] = ((spint)t & mask);
    t >>= 52;
    c[8] = (spint)t;
}
static inline void
modcpy(const spint *a, spint *c)
{
    memcpy(c, a, sizeof(spint) * 9);
}

static void
modnsqr(spint *a, int n)
{
    for (int i = 0; i < n; i++) {
        modsqr(a, a);
    }
}

static void
modpro(const spint *w, spint *z)
{
    spint x[9], t0[9], t1[9], t2[9], t3[9], t4[9], t5[9], t6[9], t7[9], t8[9], t9[9];
    spint t10[9], t11[9], t12[9], t13[9], t14[9], t15[9], t16[9], t17[9], t18[9], t19[9];
    spint t20[9], t21[9], t22[9], t23[9], t24[9], t25[9], t26[9], t27[9], t28[9];
    modcpy(w, x);
    modsqr(x, z);
    modmul(x, z, t26); modmul(z, t26, t0); modmul(t26, t0, t5); modmul(z, t5, t2);
    modmul(t26, t2, t6); modmul(z, t6, t22); modmul(x, t22, t3); modmul(t2, t22, t10);
    modmul(z, t10, t16); modmul(t22, t3, t4); modmul(t2, t16, t1); modmul(t3, t16, t20);
    modmul(t2, t1, t21); modmul(t2, t20, t17); modmul(t5, t17, t7); modmul(z, t7, t13);
    modmul(t5, t7, t15); modmul(t2, t13, t23); modmul(t2, t15, t19); modmul(t3, t19, t27);
    modmul(z, t27, t9); modmul(z, t9, t24); modmul(z, t24, t3); modmul(z, t3, t8);
    modmul(z, t8, t25); modmul(z, t25, t5); modmul(t2, t5, t18); modmul(z, t18, t14);
    modmul(z, t14, t12); modmul(z, t12, t2); modmul(t27, t18, z); modmul(t20, z, t11);
    modsqr(z, t28); modsqr(t11, z); modmul(x, z, z);
    modnsqr(t28, 9); modmul(t27, t28, t27);
    modnsqr(t27, 3); modmul(t0, t27, t27);
    modnsqr(t27, 7); modmul(t26, t27, t26);
    modnsqr(t26, 15); modmul(t25, t26, t25);
    modnsqr(t25, 11); modmul(t24, t25, t24);
    modnsqr(t24, 11); modmul(t23, t24, t23);
    modnsqr(t23, 10); modmul(t8, t23, t23);
    modnsqr(t23, 6); modmul(t22, t23, t22);
    modnsqr(t22, 6); modmul(t0, t22, t22);
    modnsqr(t22, 8); modmul(t6, t22, t22);
    modnsqr(t22, 9); modmul(t21, t22, t21);
    modnsqr(t21, 7); modmul(t1, t21, t21);
    modnsqr(t21, 7); modmul(t20, t21, t20);
    modnsqr(t20, 10); modmul(z, t20, t20);
    modnsqr(t20, 9); modmul(t19, t20, t19);
    modnsqr(t19, 7); modmul(t18, t19, t18);
    modnsqr(t18, 6); modmul(t17, t18, t17);
    modnsqr(t17, 6); modmul(t16, t17, t16);
    modnsqr(t16, 9); modmul(t15, t16, t15);
    modnsqr(t15, 10); modmul(t14, t15, t14);
    modnsqr(t14, 7); modmul(t13, t14, t13);
    modnsqr(t13, 8); modmul(t12, t13, t12);
    modnsqr(t12, 7); modmul(t2, t12, t12);
    modnsqr(t12, 10); modmul(t11, t12, t11);
    modnsqr(t11, 8); modmul(t10, t11, t10);
    modnsqr(t10, 9); modmul(t9, t10, t9);
    modnsqr(t9, 9); modmul(t8, t9, t8);
    modnsqr(t8, 2); modmul(x, t8, t8);
    modnsqr(t8, 12); modmul(t7, t8, t7);
    modnsqr(t7, 6); modmul(t6, t7, t6);
    modnsqr(t6, 10); modmul(t5, t6, t5);
    modnsqr(t5, 7); modmul(t4, t5, t4);
    modnsqr(t4, 9); modmul(t3, t4, t3);
    modnsqr(t3, 7); modmul(t2, t3, t2);
    modnsqr(t2, 7); modmul(t1, t2, t1);
    modnsqr(t1, 6); modmul(t0, t1, t0);
    modnsqr(t0, 12); modmul(z, t0, t0);
    for (int i = 0; i < 12; i++) {
        modnsqr(t0, 9);
        modmul(z, t0, t0);
    }
    modnsqr(t0, 9);
    modmul(z, t0, z);
    modsqr(z, z);
    modmul(x, z, z);
}

static void
modinv(const spint *x, spint *z)
{
    spint t[9];
    modpro(x, t);
    modnsqr(t, 2);
    modmul(x, t, z);
}

static void
nres(const spint *m, spint *n)
{
    const spint c[9] = { 0x764ba201b9153u, 0xd3f3063f1c72fu, 0x80de388cb4478u,
                         0x916d2d27754b9u, 0x75f4427ed08ffu, 0x12f3ebd53cd48u,
                         0xa27240a49d5f5u, 0xa9db74508e56eu, 0x37fdu };
    modmul(m, c, n);
}

static void
redc(const spint *n, spint *m)
{
    spint c[9] = { 1, 0, 0, 0, 0, 0, 0, 0, 0 };
    modmul(n, c, m);
    (void)modfsb(m);
}

static int
modis1(const spint *a)
{
    spint c[9], d = 0;
    redc(a, c);
    for (int i = 1; i < 9; i++) {
        d |= c[i];
    }
    return (spint)1 & ((d - (spint)1) >> 52u) & (((c[0] ^ (spint)1) - (spint)1) >> 52u);
}

static int
modis0(const spint *a)
{
    spint c[9], d = 0;
    redc(a, c);
    for (int i = 0; i < 9; i++) {
        d |= c[i];
    }
    return (spint)1 & ((d - (spint)1) >> 52u);
}

static int
modcmp(const spint *a, const spint *b)
{
    spint c[9], d[9];
    int eq = 1;
    redc(a, c);
    redc(b, d);
    for (int i = 0; i < 9; i++) {
        eq &= (((c[i] ^ d[i]) - 1) >> 52) & 1;
    }
    return eq;
}

static int
modqr(const spint *x)
{
    spint r[9];
    modpro(x, r);
    modsqr(r, r);
    modmul(r, x, r);
    return modis1(r) | modis0(x);
}

static void
modshl(unsigned int n, spint *a)
{
    a[8] = (a[8] << n) | (a[7] >> (52u - n));
    for (int i = 7; i > 0; i--) {
        a[i] = ((a[i] << n) & FP52_MASK) | (a[i - 1] >> (52u - n));
    }
    a[0] = (a[0] << n) & FP52_MASK;
}

static int
modshr(unsigned int n, spint *a)
{
    spint r = a[0] & (((spint)1 << n) - (spint)1);
    for (int i = 0; i < 8; i++) {
        a[i] = (a[i] >> n) | ((a[i + 1] << (52u - n)) & FP52_MASK);
    }
    a[8] >>= n;
    return (int)r;
}

void
fp_set_small(fp_t *x, const digit_t val)
{
    fp_set_zero(x);
    (*x)[0] = val;
    fp_tomont(x, x);
}

void
fp_set_zero(fp_t *x)
{
    memset(*x, 0, sizeof(fp_t));
}

void
fp_set_one(fp_t *x)
{
    memcpy(*x, ONE, sizeof(fp_t));
}

uint32_t
fp_is_equal(const fp_t *a, const fp_t *b)
{
    return -(uint32_t)modcmp(*a, *b);
}

uint32_t
fp_is_zero(const fp_t *a)
{
    return -(uint32_t)modis0(*a);
}

void
fp_copy(fp_t *out, const fp_t *a)
{
    memcpy(*out, *a, sizeof(fp_t));
}

void
fp_select(fp_t *d, const fp_t *a0, const fp_t *a1, uint32_t ctl)
{
    digit_t cw = (digit_t)*(int32_t *)&ctl;
    for (unsigned int i = 0; i < FP_LIMBS; i++) {
        (*d)[i] = (*a0)[i] ^ (cw & ((*a0)[i] ^ (*a1)[i]));
    }
}

void
fp_cswap(fp_t *a, fp_t *b, uint32_t ctl)
{
    digit_t cw = (digit_t)*(int32_t *)&ctl;
    for (unsigned int i = 0; i < FP_LIMBS; i++) {
        digit_t t = cw & ((*a)[i] ^ (*b)[i]);
        (*a)[i] ^= t;
        (*b)[i] ^= t;
    }
}

void
fp_add(fp_t *out, const fp_t *a, const fp_t *b)
{
    modadd(*a, *b, *out);
}

void
fp_sub(fp_t *out, const fp_t *a, const fp_t *b)
{
    modsub(*a, *b, *out);
}

void
fp_neg(fp_t *out, const fp_t *a)
{
    modneg(*a, *out);
}

void
fp_sqr(fp_t *out, const fp_t *a)
{
    modsqr(*a, *out);
}

void
fp_mul(fp_t *out, const fp_t *a, const fp_t *b)
{
    modmul(*a, *b, *out);
}

void
fp_inv(fp_t *a)
{
    fp_t z;
    modinv(*a, z);
    fp_copy(a, &z);
}

uint32_t
fp_is_square(const fp_t *a)
{
    return -(uint32_t)modqr(*a);
}

void
fp_sqrt(fp_t *a)
{
    fp_t t;
    modpro(*a, t);
    fp_mul(a, &t, a);
    fp_frommont(&t, a);
    uint32_t ctl = -((uint32_t)t[0] & 1);
    fp_neg(&t, a);
    fp_select(a, a, &t, ctl);
}

void
fp_half(fp_t *out, const fp_t *a)
{
    fp_t inv_two;
    fp_set_small(&inv_two, 2);
    fp_inv(&inv_two);
    fp_mul(out, a, &inv_two);
}

void
fp_tomont(fp_t *out, const fp_t *a)
{
    nres(*a, *out);
}

void
fp_frommont(fp_t *out, const fp_t *a)
{
    redc(*a, *out);
}

void
fp_mont_setone(fp_t *out)
{
    fp_set_one(out);
}

void
fp_encode(void *dst, const fp_t *a)
{
    uint8_t *b = dst;
    fp_t c;
    fp_frommont(&c, a);
    for (int i = 0; i < FP_ENCODED_BYTES; i++) {
        b[i] = (uint8_t)(c[0] & 0xffu);
        (void)modshr(8, c);
    }
}

void
fp_decode_reduce(fp_t *d, const void *src, size_t len)
{
    const uint8_t *b = src;
    const size_t nbytes = len < FP_ENCODED_BYTES ? len : FP_ENCODED_BYTES;
    fp_set_zero(d);
    for (size_t i = nbytes; i > 0; i--) {
        modshl(8, *d);
        (*d)[0] += (spint)b[i - 1];
    }
    (void)modfsb(*d);
    fp_tomont(d, d);
}

void
fp_decode(fp_t *d, const void *src)
{
    fp_decode_reduce(d, src, FP_ENCODED_BYTES);
}
