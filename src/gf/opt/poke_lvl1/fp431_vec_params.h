#ifndef FP431_VEC_PARAMS_H
#define FP431_VEC_PARAMS_H

#include <immintrin.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#define FP52_LIMBS   9
#define FP52_RADIX   52
#define FP52_MASK    ((uint64_t)((1ULL << FP52_RADIX) - 1))
#define FP52_VEC_MASK _mm512_set1_epi64((long long)FP52_MASK)
#define FP52_4Wlimbs 4  /* 每个512bit寄存器能装4个52bit limb */

typedef struct {
    __m512i limb[FP52_LIMBS];
} fp8_52;

typedef struct {
    __m512i zmm[5];
} fp4_52;

typedef struct vfp2_t
{
    fp8_52 re;
    fp8_52 im;
} vfp2_t;

// 1-way layout
#define sspint int64_t
#define spint uint64_t
#define dpint __uint128_t
#define sdpint __int128_t
#define Wordlength 64
#define Nlimbs 9
#define Radix 52
#define Nbits 431
#define Nbytes 54

typedef uint64_t digit_t;
typedef digit_t fp52_t[Nlimbs];

// Structure for representing elements in GF(p^2)
typedef struct fp2_52t
{
    fp52_t re, im;
} fp2_52t;

/* LSB 小端序 */
/* p = 2^129*3^164*5^18-1 */
static const uint64_t P52[9] = {
    0x000fffffffffffffULL,  /* p[0] */
    0x000fffffffffffffULL,  /* p[1] */
    0x0005f69451ffffffULL,  /* p[2] */
    0x00099d03d346b3e6ULL,  /* p[3] */
    0x00077ef3ecff1930ULL,  /* p[4] */
    0x000ff93faead9147ULL,  /* p[5] */
    0x000673c50d17a556ULL,  /* p[6] */
    0x0000f4180690c6124ULL, /* p[7] */
    0x000000000006a0bULL    /* p[8] */
};

static const uint64_t P52_X2[9] = {
    0x000ffffffffffffeULL,
    0x000fffffffffffffULL,
    0x000bed28a3ffffffULL,
    0x00033a07a68d67ccULL,
    0x000efde7d9fe3261ULL,
    0x000ff27f5d5b228eULL,
    0x000ce78a1a2f4aadULL,
    0x000e8300d218c248ULL,
    0x00000000000d417ULL
};

static const uint64_t P52_X4[9] = {
    0x000ffffffffffffcULL,
    0x000fffffffffffffULL,
    0x0007da5147ffffffULL,
    0x0006740f4d1acf99ULL,
    0x000dfbcfb3fc64c2ULL,
    0x000fe4febab6451dULL,
    0x0009cf14345e955bULL,
    0x000d0601a4318491ULL,
    0x00000000001a82fULL
};

static const uint64_t P52_X8[9] = {
    0x000ffffffffffff8ULL,
    0x000fffffffffffffULL,
    0x000fb4a28fffffffULL,
    0x000ce81e9a359f32ULL,
    0x000bf79f67f8c984ULL,
    0x000fc9fd756c8a3bULL,
    0x00039e2868bd2ab7ULL,
    0x000a0c0348630923ULL,
    0x00000000003505fULL
};

static const uint64_t ONE_52[9] = {
    0x000000269fdeeb47ULL,
    0x0000000000000000ULL,
    0x0001599742000000ULL,
    0x000a1bc03f963f8dULL,
    0x000a2cb73c8997f2ULL,
    0x000991a20c852dbbULL,
    0x000a6c384f847e3aULL,
    0x0003c07b53c0a88aULL,
    0x0000000000000b36ULL
};

// 暂时作为P的别名使用 别名移植自sike参数 实际参数为当前P431对应的P
// 实际应该为P431的2P
static const uint64_t vp434x2[9] = {
    0x000fffffffffffffULL,  /* p[0] */
    0x000fffffffffffffULL,  /* p[1] */
    0x0005f69451ffffffULL,  /* p[2] */
    0x00099d03d346b3e6ULL,  /* p[3] */
    0x00077ef3ecff1930ULL,  /* p[4] */
    0x000ff93faead9147ULL,  /* p[5] */
    0x000673c50d17a556ULL,  /* p[6] */
    0x0000f4180690c6124ULL, /* p[7] */
    0x000000000006a0bULL    /* p[8] */
};

/* R = B^9 mod p, i.e. 1 in Montgomery representation */
static const uint64_t R52[9] = {
    0x000000269fdeeb47ULL,
    0x0000000000000000ULL,
    0x0001599742000000ULL,
    0x000a1bc03f963f8dULL,
    0x000a2cb73c8997f2ULL,
    0x000991a20c852dbbULL,
    0x000a6c384f847e3aULL,
    0x0003c07b53c0a88aULL,
    0x0000000000000b36ULL
};

/* R^2 = B^18 mod p */
static const uint64_t R2_52[9] = {
    0x0000764ba201b9153ULL,
    0x0000d3f3063f1c72fULL,
    0x000080de388cb4478ULL,
    0x0000916d2d27754b9ULL,
    0x000075f4427ed08ffULL,
    0x000012f3ebd53cd48ULL,
    0x0000a27240a49d5f5ULL,
    0x0000a9db74508e56eULL,
    0x0000000000037fdULL
};

// 2^428 mod p  (= 2^428 since 2^428 < p)
// Used by mp_52to64: fp_mul(b, repacked, montRdiv) converts
// from R_52=2^468 Montgomery domain to R_64=2^448 Montgomery domain.
// Algebra: (a*2^468) * 2^428 * 2^{-448} = a*2^448.
// Previous value 2^448 mod p was Montgomery "1" (identity) — a no-op bug.
static const uint64_t montRdiv[7] = {
    0x0000000000000000ULL,
    0x0000000000000000ULL,
    0x0000000000000000ULL,
    0x0000000000000000ULL,
    0x0000000000000000ULL,
    0x0000000000000000ULL,
    0x0000100000000000ULL
};

// 2^468 mod p
static const uint64_t montRmul[7] = {
    0x000000269fdeeb47ULL,
    0x0000000000000000ULL,
    0x03f963f8d1599742ULL,
    0x2cb73c8997f2a1bcULL,
    0x3a991a20c852dbbaULL,
    0x0a88aa6c384f847eULL,
    0x00000b363c07b53cULL
};

#endif // FP431_VEC_PARAMS_H
