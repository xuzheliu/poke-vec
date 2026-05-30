#ifndef FP431_VEC_H
#define FP431_VEC_H

#include <immintrin.h>
#include <stdint.h>
#include <stdlib.h>
#include <stdbool.h>
#include <stddef.h>
#include <string.h>
#define FP52_LIMBS   9
#define FP52_RADIX   52
#define FP52_MASK    ((uint64_t)((1ULL << FP52_RADIX) - 1))
#define FP52_VEC_MASK _mm512_set1_epi64((long long)FP52_MASK)
#define FP52_ZERO     _mm512_setzero_si512()
#define FP52_4Wlimbs 4  /* 每个512bit寄存器能装4个52bit limb */

// 掩码：选中偶数位置 (Lane 0, 2, 4, 6) -> 对应 Limb 0, 1, 2, 3, 4
static const __mmask8 MASK_LO = 0x55; 
// 掩码：选中奇数位置 (Lane 1, 3, 5, 7) -> 对应 Limb 5, 6, 7, 8
static const __mmask8 MASK_HI = 0xAA;
// 4-way layout P常量需要提前定义 //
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
}vfp2_t;
// for 4-way parallel fp2 elements 2x2x2 
typedef struct vfp2_4t
{
    fp4_52 re;
    fp4_52 im;
}vfp2_4t;
// AVX-512 header file

// packed 64-bit integer arithmetics (AVX-512IFMA)
#define VADD(X, Y)            _mm512_add_epi64(X, Y)
#define VMADD(W, X, Y, Z)     _mm512_mask_add_epi64(W, X, Y, Z)
#define VSUB(X, Y)            _mm512_sub_epi64(X, Y)
#define VMSUB(W, X, Y, Z)     _mm512_mask_sub_epi64(W, X, Y, Z)
#define VMUL(X, Y)            _mm512_mul_epu32(X, Y)
#define VMACLO(X, Y, Z)       _mm512_madd52lo_epu64(X, Y, Z)
#define VMACHI(X, Y, Z)       _mm512_madd52hi_epu64(X, Y, Z)

// bitwise logical operations
#define VAND(X, Y)            _mm512_and_si512(X, Y)
#define VMAND(W, X, Y, Z)     _mm512_mask_and_epi64(W, X, Y, Z)
#define VZAND(X, Y, Z)        _mm512_maskz_and_epi64(X, Y, Z)
#define VOR(X, Y)             _mm512_or_si512(X, Y)
#define VMOR(W, X, Y, Z)      _mm512_mask_or_epi64(W, X, Y, Z)
#define VRDCOR(X)             _mm512_reduce_or_epi64(X)
#define VXOR(X, Y)            _mm512_xor_si512(X, Y)
#define VMXOR(X, Y, Z, W)     _mm512_mask_xor_epi64(X, Y, Z, W)
#define VSHR(X, Y)            _mm512_srli_epi64(X, Y)
#define VSHL(X, Y)            _mm512_slli_epi64(X, Y)
#define VSRA(X, Y)            _mm512_srai_epi64(X, Y)
#define VZSRA(X, Y, Z)        _mm512_maskz_srai_epi64(X, Y, Z)

// broadcast operations
#define VZERO                 _mm512_setzero_si512()
#define VSET1(X)              _mm512_set1_epi64(X)
#define VSET(X7, X6, X5, X4, X3, X2, X1, X0) \
                              _mm512_set_epi64(X7, X6, X5, X4, X3, X2, X1, X0)
#define VEXTR256(X, Y)        _mm512_extracti64x4_epi64(X, Y)
#define VEXTR64(X, Y)         _mm256_extract_epi64(X, Y) 

// permutation & shuffle operations
#define VPERM(X, Y)           _mm512_permutex_epi64(X, Y)     // 256-bit lane
#define VZPERM(X, Y, Z)       _mm512_maskz_permutex_epi64(X, Y, Z) 
#define VPERMV(X, Y)          _mm512_permutexvar_epi64(X, Y)  // 512-bit lane
#define VSHUF(X, Y)           _mm512_shuffle_epi32(X, Y)      // 128-bit lane
#define VZSHUF(X, Y, Z)       _mm512_maskz_shuffle_epi32(X, Y, Z)
#define VMBLEND(X, Y, Z)      _mm512_mask_blend_epi64(X, Y, Z)
#define VALIGNR(X, Y, Z)      _mm512_alignr_epi64(X, Y, Z)
static __m512i set_vector(const uint64_t a7, const uint64_t a6, const uint64_t a5, const uint64_t a4, 
                          const uint64_t a3, const uint64_t a2, const uint64_t a1, const uint64_t a0)
{
  __m512i r;

  ((uint64_t *)&r)[0] = a0; ((uint64_t *)&r)[1] = a1;
  ((uint64_t *)&r)[2] = a2; ((uint64_t *)&r)[3] = a3;
  ((uint64_t *)&r)[4] = a4; ((uint64_t *)&r)[5] = a5;
  ((uint64_t *)&r)[6] = a6; ((uint64_t *)&r)[7] = a7;

  return r;
}

#define _SET set_vector
// 8x1x1 way fp2 add/sub/mul/sqr
void fp2_add_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_sub_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_mul_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_sqr_8x1x1w(vfp2_t *r, const vfp2_t *a);
void fp2_add_8x1x1w_raw(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_sub_8x1x1w_add2p(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_sub_8x1x1w_add4p(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);

// 4x1x2 way fp2 add/sub/mul/sqr
void fp2_add_4x1x2w(vfp2_4t *r, const vfp2_4t *a, const vfp2_4t *b);
void fp2_sub_4x1x2w(vfp2_4t *r, const vfp2_4t *a, const vfp2_4t *b);
void fp2_mul_4x1x2w(vfp2_4t *r, const vfp2_4t *a, const vfp2_4t *b);
void fp2_sqr_4x1x2w(vfp2_4t *r, const vfp2_4t *a);
void fp2_add_4x1x2w_raw(vfp2_4t *r, const vfp2_4t *a, const vfp2_4t *b);
void fp2_sub_4x1x2w_add2p(vfp2_4t *r, const vfp2_4t *a, const vfp2_4t *b);

// 4x2x1 way fp2 add/sub/mul/sqr
void fp2_add_4x2x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sub_4x2x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_mul_4x2x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sqr_4x2x1w(fp8_52 *r, const fp8_52 *a);
void fp2_add_4x2x1w_raw(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sub_4x2x1w_add2p(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sub_4x2x1w_add4p(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);

// 2x4x1 way fp2 add/sub/mul/sqr
void fp2_add_2x4x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sub_2x4x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_mul_2x4x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sqr_2x4x1w(fp8_52 *r, const fp8_52 *a);
void fp2_add_2x4x1w_raw(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sub_2x4x1w_add2p(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sub_2x4x1w_add4p(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);

// 2x2x2 way fp2 mul/sqr
void fp2_mul_2x2x2w(fp4_52 *r, const fp4_52 *a, const fp4_52 *b);
void fp2_sqr_2x2x2w(fp4_52 *r, const fp4_52 *a);

//1-way layout  //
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
/* p = 2^129*3^164*5^18-1*/

static const uint64_t P52[9] = {
    0x000fffffffffffffULL,  /* p[0] */
    0x000fffffffffffffULL,  /* p[1] */
    0x0005f69451ffffffULL,  /* p[2] */
    0x00099d03d346b3e6ULL,  /* p[3] */
    0x00077ef3ecff1930ULL,  /* p[4] */
    0x000ff93faead9147ULL,  /* p[5] */
    0x000673c50d17a556ULL,  /* p[6] */
    0x0000f4180690c6124ULL,/* p[7] */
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
static const uint64_t ONE_52[9]={0x000000269fdeeb47ULL,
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
    0x0000f4180690c6124ULL,/* p[7] */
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
/* ============================================================================
 * 8-way and 4-way vectorized finite field arithmetic for GF(p431)
 * ============================================================================ */
/* 
1.模数p的预处理
2.平方的卷积乘 配套2limb大小的约简REDC
3.手工展开循环
4.__restrict对于指针指向的内存不重叠的变量
5.没有lazy_reduction 加减乘平方单次运算都立刻约简到modp内
*/

// INPUT  a : 9 scalar RADIX-52 limbs.
// OUTPUT r : all 8 lanes hold the same scalar limb schedule.
static void
fp8_load_scalar(fp8_52 *r, const uint64_t a[FP52_LIMBS])
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = VSET1((long long)a[i]);
    }
}

// INPUT  arr[k] : scalar lane k in RADIX-52.
// OUTPUT r      : r->limb[i] = < lane7 | ... | lane0 >.
static void
fp8_pack_8elements(fp8_52 *r, const fp52_t arr[8])
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = VSET(
            (long long)(arr[7][i] & FP52_MASK),
            (long long)(arr[6][i] & FP52_MASK),
            (long long)(arr[5][i] & FP52_MASK),
            (long long)(arr[4][i] & FP52_MASK),
            (long long)(arr[3][i] & FP52_MASK),
            (long long)(arr[2][i] & FP52_MASK),
            (long long)(arr[1][i] & FP52_MASK),
            (long long)(arr[0][i] & FP52_MASK));
    }
}

// INPUT  a      : a->limb[i] = < lane7 | ... | lane0 >.
// OUTPUT arr[k] : scalar lane k in RADIX-52.
static void
fp8_unpack_8elements(fp52_t arr[8], const fp8_52 *a)
{
    uint64_t temp[8];

    for (int i = 0; i < FP52_LIMBS; i++) {
        _mm512_storeu_si512((__m512i *)temp, a->limb[i]);
        for (int j = 0; j < 8; j++) {
            arr[j][i] = temp[j];
        }
    }
}

// r = a + b, limb-normalized in RADIX-52; caller applies modular correction.
static inline void
mp8_add(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    const __m512i mask = FP52_VEC_MASK;
    __m512i c = VZERO;

    for (int i = 0; i < FP52_LIMBS; i++) {
        __m512i t = VADD(a->limb[i], b->limb[i]);  // t = ai + bi + c
        t = VADD(t, c);
        r->limb[i] = VAND(t, mask);                // r_i = t mod 2^52
        c = VSHR(t, FP52_RADIX);                   // c = t / 2^52
    }
}

static inline void
fp8_add_raw_carry(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    mp8_add(r, a, b);
}

static inline void
mp8_add_const(fp8_52 *r, const fp8_52 *a, const uint64_t cst[FP52_LIMBS])
{
    __m512i c = VZERO;

    for (int i = 0; i < FP52_LIMBS; i++) {
        __m512i t = VADD(a->limb[i], VSET1(cst[i]));
        t = VADD(t, c);
        r->limb[i] = VAND(t, FP52_VEC_MASK);
        c = VSHR(t, FP52_RADIX);
    }
}

static inline void
mp8_sub_noborrow(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    __m512i c = VZERO;

    for (int i = 0; i < FP52_LIMBS; i++) {
        const __m512i t = VSUB(VSUB(a->limb[i], b->limb[i]), c);
        c = VSHR(t, 63);
        r->limb[i] = VAND(t, FP52_VEC_MASK);
    }
}

// r = a + 2p - b.  Use when b is known below 2p.
static inline void
fp8_sub_add2p(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    fp8_52 t;

    mp8_add_const(&t, a, P52_X2);
    mp8_sub_noborrow(r, &t, b);
}

// r = a + 4p - b.  Use when b is known below 4p.
static inline void
fp8_sub_add4p(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    fp8_52 t;

    mp8_add_const(&t, a, P52_X4);
    mp8_sub_noborrow(r, &t, b);
}

// r = a + 8p - b.  Use when b is known below 8p.
static inline void
fp8_sub_add8p(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    fp8_52 t;

    mp8_add_const(&t, a, P52_X8);
    mp8_sub_noborrow(r, &t, b);
}

// r = a - p if a >= p, else a; each lane is corrected independently.
static inline void
fp8_cond_sub_p(fp8_52 *r, const fp8_52 *a)
{
    __m512i c = VZERO;
    __m512i t[FP52_LIMBS];

    for (int i = 0; i < FP52_LIMBS; i++) {
        const __m512i p = VSET1(P52[i]);

        t[i] = VSUB(VSUB(a->limb[i], p), c);   // t = a - p - c
        c = VSHR(t[i], 63);                    // c = borrow bit per lane
    }

    const __mmask8 smask = _mm512_cmpeq_epi64_mask(c, VZERO);
    for (int i = 0; i < FP52_LIMBS; i++) {
        const __m512i sel = VMBLEND(smask, a->limb[i], t[i]);
        r->limb[i] = VAND(sel, FP52_VEC_MASK);
    }
}

static inline void
fp8_cond_sub_2p(fp8_52 *r, const fp8_52 *a)
{
    __m512i c = VZERO;
    __m512i t[FP52_LIMBS];

    for (int i = 0; i < FP52_LIMBS; i++) {
        t[i] = VSUB(VSUB(a->limb[i], VSET1(P52_X2[i])), c);
        c = VSHR(t[i], 63);
    }

    const __mmask8 smask = _mm512_cmpeq_epi64_mask(c, VZERO);
    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = VAND(VMBLEND(smask, a->limb[i], t[i]), FP52_VEC_MASK);
    }
}

static inline void
fp8_cond_sub_4p(fp8_52 *r, const fp8_52 *a)
{
    __m512i c = VZERO;
    __m512i t[FP52_LIMBS];

    for (int i = 0; i < FP52_LIMBS; i++) {
        t[i] = VSUB(VSUB(a->limb[i], VSET1(P52_X4[i])), c);
        c = VSHR(t[i], 63);
    }

    const __mmask8 smask = _mm512_cmpeq_epi64_mask(c, VZERO);
    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = VAND(VMBLEND(smask, a->limb[i], t[i]), FP52_VEC_MASK);
    }
}

/* a + b mod p */
static inline void
fp8_add_mod(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    fp8_add_raw_carry(r, a, b);
    fp8_cond_sub_2p(r, r);
    fp8_cond_sub_p(r, r);
}

// r = a + p - b in [0, 2p); caller applies modular correction when needed.
static inline void
fp8_sub_raw(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    const __m512i one = VSET1(1);
    __m512i c = VZERO;

    for (int i = 0; i < FP52_LIMBS; i++) {
        const __m512i p = VSET1(P52[i]);
        const __m512i t = VADD(VADD(a->limb[i], p), c);  // t = a + p + c
        r->limb[i] = VAND(t, FP52_VEC_MASK);
        c = VSHR(t, FP52_RADIX);
    }

    c = VZERO;
    for (int i = 0; i < FP52_LIMBS; i++) {
        const __m512i t = VSUB(VSUB(r->limb[i], b->limb[i]), c);
        const __m512i s = VSRA(t, 63);
        c = VAND(s, one);                             // c = borrow bit per lane
        r->limb[i] = VAND(t, FP52_VEC_MASK);
    }
}

/* a - b mod p */
static inline void
fp8_sub_mod(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    fp8_sub_add2p(r, a, b);
    fp8_cond_sub_2p(r, r);
    fp8_cond_sub_p(r, r);  
}

// INPUT  a,b : 8 independent RADIX-52 field elements.
// OUTPUT z   : schoolbook wide product a*b as 19 base-2^52 vector limbs.
static inline void
fp8_mul_product(__m512i z[19], const fp8_52 *a, const fp8_52 *b)
{
    #pragma unroll
    for (int i = 0; i < 19; i++) {
        z[i] = VZERO;
    }

    #pragma unroll
    for (int i = 0; i < FP52_LIMBS; i++) {
        #pragma unroll
        for (int j = 0; j < FP52_LIMBS; j++) {
            z[i + j] = VMACLO(z[i + j], a->limb[i], b->limb[j]);
            z[i + j + 1] = VMACHI(z[i + j + 1], a->limb[i], b->limb[j]);
        }
    }
}

// INPUT/OUTPUT z : signed wide product expression modulo p*R.
// If z is negative after signed carry propagation, add p*R so Montgomery REDC
// receives a non-negative 19-limb representative.
static inline void
fp8_product_normalize_mod_pR(__m512i z[19])
{
    __m512i c, smask;

    #pragma unroll
    for (int i = 0; i < 18; i++) {
        c = VSRA(z[i], FP52_RADIX);
        z[i] = VAND(z[i], FP52_VEC_MASK);
        z[i + 1] = VADD(z[i + 1], c);
    }

    smask = VSRA(z[18], 63);
    z[9] = VADD(z[9], VAND(VSET1(P52[0]), smask));
    z[10] = VADD(z[10], VAND(VSET1(P52[1]), smask));
    z[11] = VADD(z[11], VAND(VSET1(P52[2]), smask));
    z[12] = VADD(z[12], VAND(VSET1(P52[3]), smask));
    z[13] = VADD(z[13], VAND(VSET1(P52[4]), smask));
    z[14] = VADD(z[14], VAND(VSET1(P52[5]), smask));
    z[15] = VADD(z[15], VAND(VSET1(P52[6]), smask));
    z[16] = VADD(z[16], VAND(VSET1(P52[7]), smask));
    z[17] = VADD(z[17], VAND(VSET1(P52[8]), smask));

    #pragma unroll
    for (int i = 9; i < 18; i++) {
        c = VSHR(z[i], FP52_RADIX);
        z[i] = VAND(z[i], FP52_VEC_MASK);
        z[i + 1] = VADD(z[i + 1], c);
    }
    z[18] = VAND(z[18], FP52_VEC_MASK);
}

// Montgomery multiplication: r = a * b * R^{-1} mod p, output in [0, 2p).

static void
fp8_montgomery_mul(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    const __m512i a0 = a->limb[0], a1 = a->limb[1], a2 = a->limb[2];
    const __m512i a3 = a->limb[3], a4 = a->limb[4], a5 = a->limb[5];
    const __m512i a6 = a->limb[6], a7 = a->limb[7], a8 = a->limb[8];
    const __m512i b0 = b->limb[0], b1 = b->limb[1], b2 = b->limb[2];
    const __m512i b3 = b->limb[3], b4 = b->limb[4], b5 = b->limb[5];
    const __m512i b6 = b->limb[6], b7 = b->limb[7], b8 = b->limb[8];
    __m512i z0 = VZERO, z1 = VZERO, z2 = VZERO, z3 = VZERO, z4 = VZERO;
    __m512i z5 = VZERO, z6 = VZERO, z7 = VZERO, z8 = VZERO, z9 = VZERO;
    __m512i z10 = VZERO, z11 = VZERO, z12 = VZERO, z13 = VZERO, z14 = VZERO;
    __m512i z15 = VZERO, z16 = VZERO, z17 = VZERO, z18 = VZERO;
    __m512i u;
    const __m512i pc0 = VSET1(P52[2] + 1);
    const __m512i pc1 = VSET1(P52[3]);
    const __m512i pc2 = VSET1(P52[4]);
    const __m512i pc3 = VSET1(P52[5]);
    const __m512i pc4 = VSET1(P52[6]);
    const __m512i pc5 = VSET1(P52[7]);
    const __m512i pc6 = VSET1(P52[8]);

    /* Schoolbook product, grouped by output limb. */
    z0 = VMACLO(z0, a0, b0);
    z1 = VMACHI(z1, a0, b0);

    z1 = VMACLO(z1, a0, b1);
    z2 = VMACHI(z2, a0, b1);
    z1 = VMACLO(z1, a1, b0);
    z2 = VMACHI(z2, a1, b0);

    z2 = VMACLO(z2, a0, b2);
    z3 = VMACHI(z3, a0, b2);
    z2 = VMACLO(z2, a1, b1);
    z3 = VMACHI(z3, a1, b1);
    z2 = VMACLO(z2, a2, b0);
    z3 = VMACHI(z3, a2, b0);

    z3 = VMACLO(z3, a0, b3);
    z4 = VMACHI(z4, a0, b3);
    z3 = VMACLO(z3, a1, b2);
    z4 = VMACHI(z4, a1, b2);
    z3 = VMACLO(z3, a2, b1);
    z4 = VMACHI(z4, a2, b1);
    z3 = VMACLO(z3, a3, b0);
    z4 = VMACHI(z4, a3, b0);

    z4 = VMACLO(z4, a0, b4);
    z5 = VMACHI(z5, a0, b4);
    z4 = VMACLO(z4, a1, b3);
    z5 = VMACHI(z5, a1, b3);
    z4 = VMACLO(z4, a2, b2);
    z5 = VMACHI(z5, a2, b2);
    z4 = VMACLO(z4, a3, b1);
    z5 = VMACHI(z5, a3, b1);
    z4 = VMACLO(z4, a4, b0);
    z5 = VMACHI(z5, a4, b0);

    z5 = VMACLO(z5, a0, b5);
    z6 = VMACHI(z6, a0, b5);
    z5 = VMACLO(z5, a1, b4);
    z6 = VMACHI(z6, a1, b4);
    z5 = VMACLO(z5, a2, b3);
    z6 = VMACHI(z6, a2, b3);
    z5 = VMACLO(z5, a3, b2);
    z6 = VMACHI(z6, a3, b2);
    z5 = VMACLO(z5, a4, b1);
    z6 = VMACHI(z6, a4, b1);
    z5 = VMACLO(z5, a5, b0);
    z6 = VMACHI(z6, a5, b0);

    z6 = VMACLO(z6, a0, b6);
    z7 = VMACHI(z7, a0, b6);
    z6 = VMACLO(z6, a1, b5);
    z7 = VMACHI(z7, a1, b5);
    z6 = VMACLO(z6, a2, b4);
    z7 = VMACHI(z7, a2, b4);
    z6 = VMACLO(z6, a3, b3);
    z7 = VMACHI(z7, a3, b3);
    z6 = VMACLO(z6, a4, b2);
    z7 = VMACHI(z7, a4, b2);
    z6 = VMACLO(z6, a5, b1);
    z7 = VMACHI(z7, a5, b1);
    z6 = VMACLO(z6, a6, b0);
    z7 = VMACHI(z7, a6, b0);

    z7 = VMACLO(z7, a0, b7);
    z8 = VMACHI(z8, a0, b7);
    z7 = VMACLO(z7, a1, b6);
    z8 = VMACHI(z8, a1, b6);
    z7 = VMACLO(z7, a2, b5);
    z8 = VMACHI(z8, a2, b5);
    z7 = VMACLO(z7, a3, b4);
    z8 = VMACHI(z8, a3, b4);
    z7 = VMACLO(z7, a4, b3);
    z8 = VMACHI(z8, a4, b3);
    z7 = VMACLO(z7, a5, b2);
    z8 = VMACHI(z8, a5, b2);
    z7 = VMACLO(z7, a6, b1);
    z8 = VMACHI(z8, a6, b1);
    z7 = VMACLO(z7, a7, b0);
    z8 = VMACHI(z8, a7, b0);

    z8 = VMACLO(z8, a0, b8);
    z9 = VMACHI(z9, a0, b8);
    z8 = VMACLO(z8, a1, b7);
    z9 = VMACHI(z9, a1, b7);
    z8 = VMACLO(z8, a2, b6);
    z9 = VMACHI(z9, a2, b6);
    z8 = VMACLO(z8, a3, b5);
    z9 = VMACHI(z9, a3, b5);
    z8 = VMACLO(z8, a4, b4);
    z9 = VMACHI(z9, a4, b4);
    z8 = VMACLO(z8, a5, b3);
    z9 = VMACHI(z9, a5, b3);
    z8 = VMACLO(z8, a6, b2);
    z9 = VMACHI(z9, a6, b2);
    z8 = VMACLO(z8, a7, b1);
    z9 = VMACHI(z9, a7, b1);
    z8 = VMACLO(z8, a8, b0);
    z9 = VMACHI(z9, a8, b0);

    z9 = VMACLO(z9, a1, b8);
    z10 = VMACHI(z10, a1, b8);
    z9 = VMACLO(z9, a2, b7);
    z10 = VMACHI(z10, a2, b7);
    z9 = VMACLO(z9, a3, b6);
    z10 = VMACHI(z10, a3, b6);
    z9 = VMACLO(z9, a4, b5);
    z10 = VMACHI(z10, a4, b5);
    z9 = VMACLO(z9, a5, b4);
    z10 = VMACHI(z10, a5, b4);
    z9 = VMACLO(z9, a6, b3);
    z10 = VMACHI(z10, a6, b3);
    z9 = VMACLO(z9, a7, b2);
    z10 = VMACHI(z10, a7, b2);
    z9 = VMACLO(z9, a8, b1);
    z10 = VMACHI(z10, a8, b1);

    z10 = VMACLO(z10, a2, b8);
    z11 = VMACHI(z11, a2, b8);
    z10 = VMACLO(z10, a3, b7);
    z11 = VMACHI(z11, a3, b7);
    z10 = VMACLO(z10, a4, b6);
    z11 = VMACHI(z11, a4, b6);
    z10 = VMACLO(z10, a5, b5);
    z11 = VMACHI(z11, a5, b5);
    z10 = VMACLO(z10, a6, b4);
    z11 = VMACHI(z11, a6, b4);
    z10 = VMACLO(z10, a7, b3);
    z11 = VMACHI(z11, a7, b3);
    z10 = VMACLO(z10, a8, b2);
    z11 = VMACHI(z11, a8, b2);

    z11 = VMACLO(z11, a3, b8);
    z12 = VMACHI(z12, a3, b8);
    z11 = VMACLO(z11, a4, b7);
    z12 = VMACHI(z12, a4, b7);
    z11 = VMACLO(z11, a5, b6);
    z12 = VMACHI(z12, a5, b6);
    z11 = VMACLO(z11, a6, b5);
    z12 = VMACHI(z12, a6, b5);
    z11 = VMACLO(z11, a7, b4);
    z12 = VMACHI(z12, a7, b4);
    z11 = VMACLO(z11, a8, b3);
    z12 = VMACHI(z12, a8, b3);

    z12 = VMACLO(z12, a4, b8);
    z13 = VMACHI(z13, a4, b8);
    z12 = VMACLO(z12, a5, b7);
    z13 = VMACHI(z13, a5, b7);
    z12 = VMACLO(z12, a6, b6);
    z13 = VMACHI(z13, a6, b6);
    z12 = VMACLO(z12, a7, b5);
    z13 = VMACHI(z13, a7, b5);
    z12 = VMACLO(z12, a8, b4);
    z13 = VMACHI(z13, a8, b4);

    z13 = VMACLO(z13, a5, b8);
    z14 = VMACHI(z14, a5, b8);
    z13 = VMACLO(z13, a6, b7);
    z14 = VMACHI(z14, a6, b7);
    z13 = VMACLO(z13, a7, b6);
    z14 = VMACHI(z14, a7, b6);
    z13 = VMACLO(z13, a8, b5);
    z14 = VMACHI(z14, a8, b5);

    z14 = VMACLO(z14, a6, b8);
    z15 = VMACHI(z15, a6, b8);
    z14 = VMACLO(z14, a7, b7);
    z15 = VMACHI(z15, a7, b7);
    z14 = VMACLO(z14, a8, b6);
    z15 = VMACHI(z15, a8, b6);

    z15 = VMACLO(z15, a7, b8);
    z16 = VMACHI(z16, a7, b8);
    z15 = VMACLO(z15, a8, b7);
    z16 = VMACHI(z16, a8, b7);

    z16 = VMACLO(z16, a8, b8);
    z17 = VMACHI(z17, a8, b8);

    /* Normalize the 18-limb product before the Montgomery folds. */
    z1 = VADD(z1, VSHR(z0, FP52_RADIX));
    z0 = VAND(z0, FP52_VEC_MASK);
    z2 = VADD(z2, VSHR(z1, FP52_RADIX));
    z1 = VAND(z1, FP52_VEC_MASK);
    z3 = VADD(z3, VSHR(z2, FP52_RADIX));
    z2 = VAND(z2, FP52_VEC_MASK);
    z4 = VADD(z4, VSHR(z3, FP52_RADIX));
    z3 = VAND(z3, FP52_VEC_MASK);
    z5 = VADD(z5, VSHR(z4, FP52_RADIX));
    z4 = VAND(z4, FP52_VEC_MASK);
    z6 = VADD(z6, VSHR(z5, FP52_RADIX));
    z5 = VAND(z5, FP52_VEC_MASK);
    z7 = VADD(z7, VSHR(z6, FP52_RADIX));
    z6 = VAND(z6, FP52_VEC_MASK);
    z8 = VADD(z8, VSHR(z7, FP52_RADIX));
    z7 = VAND(z7, FP52_VEC_MASK);
    z9 = VADD(z9, VSHR(z8, FP52_RADIX));
    z8 = VAND(z8, FP52_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP52_RADIX));
    z9 = VAND(z9, FP52_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP52_RADIX));
    z10 = VAND(z10, FP52_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP52_RADIX));
    z11 = VAND(z11, FP52_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP52_RADIX));
    z12 = VAND(z12, FP52_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP52_RADIX));
    z13 = VAND(z13, FP52_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP52_RADIX));
    z14 = VAND(z14, FP52_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP52_RADIX));
    z15 = VAND(z15, FP52_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP52_RADIX));
    z16 = VAND(z16, FP52_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP52_RADIX));
    z17 = VAND(z17, FP52_VEC_MASK);

    /* Nine Montgomery folds; p0 = -1 mod 2^52, so u is the active low limb. */
    u = z0;
    z2 = VMACLO(z2, u, pc0);
    z3 = VMACHI(z3, u, pc0);
    z3 = VMACLO(z3, u, pc1);
    z4 = VMACHI(z4, u, pc1);
    z4 = VMACLO(z4, u, pc2);
    z5 = VMACHI(z5, u, pc2);
    z5 = VMACLO(z5, u, pc3);
    z6 = VMACHI(z6, u, pc3);
    z6 = VMACLO(z6, u, pc4);
    z7 = VMACHI(z7, u, pc4);
    z7 = VMACLO(z7, u, pc5);
    z8 = VMACHI(z8, u, pc5);
    z8 = VMACLO(z8, u, pc6);
    z9 = VMACHI(z9, u, pc6);
    z3 = VADD(z3, VSHR(z2, FP52_RADIX));
    z2 = VAND(z2, FP52_VEC_MASK);
    z4 = VADD(z4, VSHR(z3, FP52_RADIX));
    z3 = VAND(z3, FP52_VEC_MASK);
    z5 = VADD(z5, VSHR(z4, FP52_RADIX));
    z4 = VAND(z4, FP52_VEC_MASK);
    z6 = VADD(z6, VSHR(z5, FP52_RADIX));
    z5 = VAND(z5, FP52_VEC_MASK);
    z7 = VADD(z7, VSHR(z6, FP52_RADIX));
    z6 = VAND(z6, FP52_VEC_MASK);
    z8 = VADD(z8, VSHR(z7, FP52_RADIX));
    z7 = VAND(z7, FP52_VEC_MASK);
    z9 = VADD(z9, VSHR(z8, FP52_RADIX));
    z8 = VAND(z8, FP52_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP52_RADIX));
    z9 = VAND(z9, FP52_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP52_RADIX));
    z10 = VAND(z10, FP52_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP52_RADIX));
    z11 = VAND(z11, FP52_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP52_RADIX));
    z12 = VAND(z12, FP52_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP52_RADIX));
    z13 = VAND(z13, FP52_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP52_RADIX));
    z14 = VAND(z14, FP52_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP52_RADIX));
    z15 = VAND(z15, FP52_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP52_RADIX));
    z16 = VAND(z16, FP52_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP52_RADIX));
    z17 = VAND(z17, FP52_VEC_MASK);

    u = z1;
    z3 = VMACLO(z3, u, pc0);
    z4 = VMACHI(z4, u, pc0);
    z4 = VMACLO(z4, u, pc1);
    z5 = VMACHI(z5, u, pc1);
    z5 = VMACLO(z5, u, pc2);
    z6 = VMACHI(z6, u, pc2);
    z6 = VMACLO(z6, u, pc3);
    z7 = VMACHI(z7, u, pc3);
    z7 = VMACLO(z7, u, pc4);
    z8 = VMACHI(z8, u, pc4);
    z8 = VMACLO(z8, u, pc5);
    z9 = VMACHI(z9, u, pc5);
    z9 = VMACLO(z9, u, pc6);
    z10 = VMACHI(z10, u, pc6);
    z4 = VADD(z4, VSHR(z3, FP52_RADIX));
    z3 = VAND(z3, FP52_VEC_MASK);
    z5 = VADD(z5, VSHR(z4, FP52_RADIX));
    z4 = VAND(z4, FP52_VEC_MASK);
    z6 = VADD(z6, VSHR(z5, FP52_RADIX));
    z5 = VAND(z5, FP52_VEC_MASK);
    z7 = VADD(z7, VSHR(z6, FP52_RADIX));
    z6 = VAND(z6, FP52_VEC_MASK);
    z8 = VADD(z8, VSHR(z7, FP52_RADIX));
    z7 = VAND(z7, FP52_VEC_MASK);
    z9 = VADD(z9, VSHR(z8, FP52_RADIX));
    z8 = VAND(z8, FP52_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP52_RADIX));
    z9 = VAND(z9, FP52_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP52_RADIX));
    z10 = VAND(z10, FP52_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP52_RADIX));
    z11 = VAND(z11, FP52_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP52_RADIX));
    z12 = VAND(z12, FP52_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP52_RADIX));
    z13 = VAND(z13, FP52_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP52_RADIX));
    z14 = VAND(z14, FP52_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP52_RADIX));
    z15 = VAND(z15, FP52_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP52_RADIX));
    z16 = VAND(z16, FP52_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP52_RADIX));
    z17 = VAND(z17, FP52_VEC_MASK);

    u = z2;
    z4 = VMACLO(z4, u, pc0);
    z5 = VMACHI(z5, u, pc0);
    z5 = VMACLO(z5, u, pc1);
    z6 = VMACHI(z6, u, pc1);
    z6 = VMACLO(z6, u, pc2);
    z7 = VMACHI(z7, u, pc2);
    z7 = VMACLO(z7, u, pc3);
    z8 = VMACHI(z8, u, pc3);
    z8 = VMACLO(z8, u, pc4);
    z9 = VMACHI(z9, u, pc4);
    z9 = VMACLO(z9, u, pc5);
    z10 = VMACHI(z10, u, pc5);
    z10 = VMACLO(z10, u, pc6);
    z11 = VMACHI(z11, u, pc6);
    z5 = VADD(z5, VSHR(z4, FP52_RADIX));
    z4 = VAND(z4, FP52_VEC_MASK);
    z6 = VADD(z6, VSHR(z5, FP52_RADIX));
    z5 = VAND(z5, FP52_VEC_MASK);
    z7 = VADD(z7, VSHR(z6, FP52_RADIX));
    z6 = VAND(z6, FP52_VEC_MASK);
    z8 = VADD(z8, VSHR(z7, FP52_RADIX));
    z7 = VAND(z7, FP52_VEC_MASK);
    z9 = VADD(z9, VSHR(z8, FP52_RADIX));
    z8 = VAND(z8, FP52_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP52_RADIX));
    z9 = VAND(z9, FP52_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP52_RADIX));
    z10 = VAND(z10, FP52_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP52_RADIX));
    z11 = VAND(z11, FP52_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP52_RADIX));
    z12 = VAND(z12, FP52_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP52_RADIX));
    z13 = VAND(z13, FP52_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP52_RADIX));
    z14 = VAND(z14, FP52_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP52_RADIX));
    z15 = VAND(z15, FP52_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP52_RADIX));
    z16 = VAND(z16, FP52_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP52_RADIX));
    z17 = VAND(z17, FP52_VEC_MASK);

    u = z3;
    z5 = VMACLO(z5, u, pc0);
    z6 = VMACHI(z6, u, pc0);
    z6 = VMACLO(z6, u, pc1);
    z7 = VMACHI(z7, u, pc1);
    z7 = VMACLO(z7, u, pc2);
    z8 = VMACHI(z8, u, pc2);
    z8 = VMACLO(z8, u, pc3);
    z9 = VMACHI(z9, u, pc3);
    z9 = VMACLO(z9, u, pc4);
    z10 = VMACHI(z10, u, pc4);
    z10 = VMACLO(z10, u, pc5);
    z11 = VMACHI(z11, u, pc5);
    z11 = VMACLO(z11, u, pc6);
    z12 = VMACHI(z12, u, pc6);
    z6 = VADD(z6, VSHR(z5, FP52_RADIX));
    z5 = VAND(z5, FP52_VEC_MASK);
    z7 = VADD(z7, VSHR(z6, FP52_RADIX));
    z6 = VAND(z6, FP52_VEC_MASK);
    z8 = VADD(z8, VSHR(z7, FP52_RADIX));
    z7 = VAND(z7, FP52_VEC_MASK);
    z9 = VADD(z9, VSHR(z8, FP52_RADIX));
    z8 = VAND(z8, FP52_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP52_RADIX));
    z9 = VAND(z9, FP52_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP52_RADIX));
    z10 = VAND(z10, FP52_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP52_RADIX));
    z11 = VAND(z11, FP52_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP52_RADIX));
    z12 = VAND(z12, FP52_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP52_RADIX));
    z13 = VAND(z13, FP52_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP52_RADIX));
    z14 = VAND(z14, FP52_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP52_RADIX));
    z15 = VAND(z15, FP52_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP52_RADIX));
    z16 = VAND(z16, FP52_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP52_RADIX));
    z17 = VAND(z17, FP52_VEC_MASK);

    u = z4;
    z6 = VMACLO(z6, u, pc0);
    z7 = VMACHI(z7, u, pc0);
    z7 = VMACLO(z7, u, pc1);
    z8 = VMACHI(z8, u, pc1);
    z8 = VMACLO(z8, u, pc2);
    z9 = VMACHI(z9, u, pc2);
    z9 = VMACLO(z9, u, pc3);
    z10 = VMACHI(z10, u, pc3);
    z10 = VMACLO(z10, u, pc4);
    z11 = VMACHI(z11, u, pc4);
    z11 = VMACLO(z11, u, pc5);
    z12 = VMACHI(z12, u, pc5);
    z12 = VMACLO(z12, u, pc6);
    z13 = VMACHI(z13, u, pc6);
    z7 = VADD(z7, VSHR(z6, FP52_RADIX));
    z6 = VAND(z6, FP52_VEC_MASK);
    z8 = VADD(z8, VSHR(z7, FP52_RADIX));
    z7 = VAND(z7, FP52_VEC_MASK);
    z9 = VADD(z9, VSHR(z8, FP52_RADIX));
    z8 = VAND(z8, FP52_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP52_RADIX));
    z9 = VAND(z9, FP52_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP52_RADIX));
    z10 = VAND(z10, FP52_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP52_RADIX));
    z11 = VAND(z11, FP52_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP52_RADIX));
    z12 = VAND(z12, FP52_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP52_RADIX));
    z13 = VAND(z13, FP52_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP52_RADIX));
    z14 = VAND(z14, FP52_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP52_RADIX));
    z15 = VAND(z15, FP52_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP52_RADIX));
    z16 = VAND(z16, FP52_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP52_RADIX));
    z17 = VAND(z17, FP52_VEC_MASK);

    u = z5;
    z7 = VMACLO(z7, u, pc0);
    z8 = VMACHI(z8, u, pc0);
    z8 = VMACLO(z8, u, pc1);
    z9 = VMACHI(z9, u, pc1);
    z9 = VMACLO(z9, u, pc2);
    z10 = VMACHI(z10, u, pc2);
    z10 = VMACLO(z10, u, pc3);
    z11 = VMACHI(z11, u, pc3);
    z11 = VMACLO(z11, u, pc4);
    z12 = VMACHI(z12, u, pc4);
    z12 = VMACLO(z12, u, pc5);
    z13 = VMACHI(z13, u, pc5);
    z13 = VMACLO(z13, u, pc6);
    z14 = VMACHI(z14, u, pc6);
    z8 = VADD(z8, VSHR(z7, FP52_RADIX));
    z7 = VAND(z7, FP52_VEC_MASK);
    z9 = VADD(z9, VSHR(z8, FP52_RADIX));
    z8 = VAND(z8, FP52_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP52_RADIX));
    z9 = VAND(z9, FP52_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP52_RADIX));
    z10 = VAND(z10, FP52_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP52_RADIX));
    z11 = VAND(z11, FP52_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP52_RADIX));
    z12 = VAND(z12, FP52_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP52_RADIX));
    z13 = VAND(z13, FP52_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP52_RADIX));
    z14 = VAND(z14, FP52_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP52_RADIX));
    z15 = VAND(z15, FP52_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP52_RADIX));
    z16 = VAND(z16, FP52_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP52_RADIX));
    z17 = VAND(z17, FP52_VEC_MASK);

    u = z6;
    z8 = VMACLO(z8, u, pc0);
    z9 = VMACHI(z9, u, pc0);
    z9 = VMACLO(z9, u, pc1);
    z10 = VMACHI(z10, u, pc1);
    z10 = VMACLO(z10, u, pc2);
    z11 = VMACHI(z11, u, pc2);
    z11 = VMACLO(z11, u, pc3);
    z12 = VMACHI(z12, u, pc3);
    z12 = VMACLO(z12, u, pc4);
    z13 = VMACHI(z13, u, pc4);
    z13 = VMACLO(z13, u, pc5);
    z14 = VMACHI(z14, u, pc5);
    z14 = VMACLO(z14, u, pc6);
    z15 = VMACHI(z15, u, pc6);
    z9 = VADD(z9, VSHR(z8, FP52_RADIX));
    z8 = VAND(z8, FP52_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP52_RADIX));
    z9 = VAND(z9, FP52_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP52_RADIX));
    z10 = VAND(z10, FP52_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP52_RADIX));
    z11 = VAND(z11, FP52_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP52_RADIX));
    z12 = VAND(z12, FP52_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP52_RADIX));
    z13 = VAND(z13, FP52_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP52_RADIX));
    z14 = VAND(z14, FP52_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP52_RADIX));
    z15 = VAND(z15, FP52_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP52_RADIX));
    z16 = VAND(z16, FP52_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP52_RADIX));
    z17 = VAND(z17, FP52_VEC_MASK);

    u = z7;
    z9 = VMACLO(z9, u, pc0);
    z10 = VMACHI(z10, u, pc0);
    z10 = VMACLO(z10, u, pc1);
    z11 = VMACHI(z11, u, pc1);
    z11 = VMACLO(z11, u, pc2);
    z12 = VMACHI(z12, u, pc2);
    z12 = VMACLO(z12, u, pc3);
    z13 = VMACHI(z13, u, pc3);
    z13 = VMACLO(z13, u, pc4);
    z14 = VMACHI(z14, u, pc4);
    z14 = VMACLO(z14, u, pc5);
    z15 = VMACHI(z15, u, pc5);
    z15 = VMACLO(z15, u, pc6);
    z16 = VMACHI(z16, u, pc6);
    z10 = VADD(z10, VSHR(z9, FP52_RADIX));
    z9 = VAND(z9, FP52_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP52_RADIX));
    z10 = VAND(z10, FP52_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP52_RADIX));
    z11 = VAND(z11, FP52_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP52_RADIX));
    z12 = VAND(z12, FP52_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP52_RADIX));
    z13 = VAND(z13, FP52_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP52_RADIX));
    z14 = VAND(z14, FP52_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP52_RADIX));
    z15 = VAND(z15, FP52_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP52_RADIX));
    z16 = VAND(z16, FP52_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP52_RADIX));
    z17 = VAND(z17, FP52_VEC_MASK);

    u = z8;
    z10 = VMACLO(z10, u, pc0);
    z11 = VMACHI(z11, u, pc0);
    z11 = VMACLO(z11, u, pc1);
    z12 = VMACHI(z12, u, pc1);
    z12 = VMACLO(z12, u, pc2);
    z13 = VMACHI(z13, u, pc2);
    z13 = VMACLO(z13, u, pc3);
    z14 = VMACHI(z14, u, pc3);
    z14 = VMACLO(z14, u, pc4);
    z15 = VMACHI(z15, u, pc4);
    z15 = VMACLO(z15, u, pc5);
    z16 = VMACHI(z16, u, pc5);
    z16 = VMACLO(z16, u, pc6);
    z17 = VMACHI(z17, u, pc6);
    z11 = VADD(z11, VSHR(z10, FP52_RADIX));
    z10 = VAND(z10, FP52_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP52_RADIX));
    z11 = VAND(z11, FP52_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP52_RADIX));
    z12 = VAND(z12, FP52_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP52_RADIX));
    z13 = VAND(z13, FP52_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP52_RADIX));
    z14 = VAND(z14, FP52_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP52_RADIX));
    z15 = VAND(z15, FP52_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP52_RADIX));
    z16 = VAND(z16, FP52_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP52_RADIX));
    z17 = VAND(z17, FP52_VEC_MASK);

    r->limb[0] = z9;
    r->limb[1] = z10;
    r->limb[2] = z11;
    r->limb[3] = z12;
    r->limb[4] = z13;
    r->limb[5] = z14;
    r->limb[6] = z15;
    r->limb[7] = z16;
    r->limb[8] = z17;

}

static inline void
fp8_sqr_product(__m512i z[19], const fp8_52 *a)
{
    __m512i ad[FP52_LIMBS];
    __m512i t0, t1;

    z[0] = VZERO;           z[1] = VZERO;           z[2] = VZERO;
    z[3] = VZERO;           z[4] = VZERO;           z[5] = VZERO;
    z[6] = VZERO;           z[7] = VZERO;           z[8] = VZERO;
    z[9] = VZERO;           z[10] = VZERO;          z[11] = VZERO;
    z[12] = VZERO;          z[13] = VZERO;          z[14] = VZERO;
    z[15] = VZERO;          z[16] = VZERO;          z[17] = VZERO;
    z[18] = VZERO;

    ad[0] = a->limb[0];
    ad[1] = a->limb[1];
    ad[2] = a->limb[2];
    ad[3] = a->limb[3];
    ad[4] = a->limb[4];
    ad[5] = a->limb[5];
    ad[6] = a->limb[6];
    ad[7] = a->limb[7];
    ad[8] = a->limb[8];

    /* Logical square product. Diagonal terms use MACC52, off-diagonals use 2x. */
    z[0] = VMACLO(z[0], ad[0], ad[0]);
    z[1] = VMACHI(z[1], ad[0], ad[0]);
    t0 = VMACLO(VZERO, ad[0], ad[1]);
    t1 = VMACHI(VZERO, ad[0], ad[1]);
    z[1] = VADD(z[1], VADD(t0, t0));
    z[2] = VADD(z[2], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[0], ad[2]);
    t1 = VMACHI(VZERO, ad[0], ad[2]);
    z[2] = VADD(z[2], VADD(t0, t0));
    z[3] = VADD(z[3], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[0], ad[3]);
    t1 = VMACHI(VZERO, ad[0], ad[3]);
    z[3] = VADD(z[3], VADD(t0, t0));
    z[4] = VADD(z[4], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[0], ad[4]);
    t1 = VMACHI(VZERO, ad[0], ad[4]);
    z[4] = VADD(z[4], VADD(t0, t0));
    z[5] = VADD(z[5], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[0], ad[5]);
    t1 = VMACHI(VZERO, ad[0], ad[5]);
    z[5] = VADD(z[5], VADD(t0, t0));
    z[6] = VADD(z[6], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[0], ad[6]);
    t1 = VMACHI(VZERO, ad[0], ad[6]);
    z[6] = VADD(z[6], VADD(t0, t0));
    z[7] = VADD(z[7], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[0], ad[7]);
    t1 = VMACHI(VZERO, ad[0], ad[7]);
    z[7] = VADD(z[7], VADD(t0, t0));
    z[8] = VADD(z[8], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[0], ad[8]);
    t1 = VMACHI(VZERO, ad[0], ad[8]);
    z[8] = VADD(z[8], VADD(t0, t0));
    z[9] = VADD(z[9], VADD(t1, t1));

    z[2] = VMACLO(z[2], ad[1], ad[1]);
    z[3] = VMACHI(z[3], ad[1], ad[1]);
    t0 = VMACLO(VZERO, ad[1], ad[2]);
    t1 = VMACHI(VZERO, ad[1], ad[2]);
    z[3] = VADD(z[3], VADD(t0, t0));
    z[4] = VADD(z[4], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[1], ad[3]);
    t1 = VMACHI(VZERO, ad[1], ad[3]);
    z[4] = VADD(z[4], VADD(t0, t0));
    z[5] = VADD(z[5], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[1], ad[4]);
    t1 = VMACHI(VZERO, ad[1], ad[4]);
    z[5] = VADD(z[5], VADD(t0, t0));
    z[6] = VADD(z[6], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[1], ad[5]);
    t1 = VMACHI(VZERO, ad[1], ad[5]);
    z[6] = VADD(z[6], VADD(t0, t0));
    z[7] = VADD(z[7], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[1], ad[6]);
    t1 = VMACHI(VZERO, ad[1], ad[6]);
    z[7] = VADD(z[7], VADD(t0, t0));
    z[8] = VADD(z[8], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[1], ad[7]);
    t1 = VMACHI(VZERO, ad[1], ad[7]);
    z[8] = VADD(z[8], VADD(t0, t0));
    z[9] = VADD(z[9], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[1], ad[8]);
    t1 = VMACHI(VZERO, ad[1], ad[8]);
    z[9] = VADD(z[9], VADD(t0, t0));
    z[10] = VADD(z[10], VADD(t1, t1));

    z[4] = VMACLO(z[4], ad[2], ad[2]);
    z[5] = VMACHI(z[5], ad[2], ad[2]);
    t0 = VMACLO(VZERO, ad[2], ad[3]);
    t1 = VMACHI(VZERO, ad[2], ad[3]);
    z[5] = VADD(z[5], VADD(t0, t0));
    z[6] = VADD(z[6], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[2], ad[4]);
    t1 = VMACHI(VZERO, ad[2], ad[4]);
    z[6] = VADD(z[6], VADD(t0, t0));
    z[7] = VADD(z[7], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[2], ad[5]);
    t1 = VMACHI(VZERO, ad[2], ad[5]);
    z[7] = VADD(z[7], VADD(t0, t0));
    z[8] = VADD(z[8], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[2], ad[6]);
    t1 = VMACHI(VZERO, ad[2], ad[6]);
    z[8] = VADD(z[8], VADD(t0, t0));
    z[9] = VADD(z[9], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[2], ad[7]);
    t1 = VMACHI(VZERO, ad[2], ad[7]);
    z[9] = VADD(z[9], VADD(t0, t0));
    z[10] = VADD(z[10], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[2], ad[8]);
    t1 = VMACHI(VZERO, ad[2], ad[8]);
    z[10] = VADD(z[10], VADD(t0, t0));
    z[11] = VADD(z[11], VADD(t1, t1));

    z[6] = VMACLO(z[6], ad[3], ad[3]);
    z[7] = VMACHI(z[7], ad[3], ad[3]);
    t0 = VMACLO(VZERO, ad[3], ad[4]);
    t1 = VMACHI(VZERO, ad[3], ad[4]);
    z[7] = VADD(z[7], VADD(t0, t0));
    z[8] = VADD(z[8], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[3], ad[5]);
    t1 = VMACHI(VZERO, ad[3], ad[5]);
    z[8] = VADD(z[8], VADD(t0, t0));
    z[9] = VADD(z[9], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[3], ad[6]);
    t1 = VMACHI(VZERO, ad[3], ad[6]);
    z[9] = VADD(z[9], VADD(t0, t0));
    z[10] = VADD(z[10], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[3], ad[7]);
    t1 = VMACHI(VZERO, ad[3], ad[7]);
    z[10] = VADD(z[10], VADD(t0, t0));
    z[11] = VADD(z[11], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[3], ad[8]);
    t1 = VMACHI(VZERO, ad[3], ad[8]);
    z[11] = VADD(z[11], VADD(t0, t0));
    z[12] = VADD(z[12], VADD(t1, t1));

    z[8] = VMACLO(z[8], ad[4], ad[4]);
    z[9] = VMACHI(z[9], ad[4], ad[4]);
    t0 = VMACLO(VZERO, ad[4], ad[5]);
    t1 = VMACHI(VZERO, ad[4], ad[5]);
    z[9] = VADD(z[9], VADD(t0, t0));
    z[10] = VADD(z[10], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[4], ad[6]);
    t1 = VMACHI(VZERO, ad[4], ad[6]);
    z[10] = VADD(z[10], VADD(t0, t0));
    z[11] = VADD(z[11], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[4], ad[7]);
    t1 = VMACHI(VZERO, ad[4], ad[7]);
    z[11] = VADD(z[11], VADD(t0, t0));
    z[12] = VADD(z[12], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[4], ad[8]);
    t1 = VMACHI(VZERO, ad[4], ad[8]);
    z[12] = VADD(z[12], VADD(t0, t0));
    z[13] = VADD(z[13], VADD(t1, t1));

    z[10] = VMACLO(z[10], ad[5], ad[5]);
    z[11] = VMACHI(z[11], ad[5], ad[5]);
    t0 = VMACLO(VZERO, ad[5], ad[6]);
    t1 = VMACHI(VZERO, ad[5], ad[6]);
    z[11] = VADD(z[11], VADD(t0, t0));
    z[12] = VADD(z[12], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[5], ad[7]);
    t1 = VMACHI(VZERO, ad[5], ad[7]);
    z[12] = VADD(z[12], VADD(t0, t0));
    z[13] = VADD(z[13], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[5], ad[8]);
    t1 = VMACHI(VZERO, ad[5], ad[8]);
    z[13] = VADD(z[13], VADD(t0, t0));
    z[14] = VADD(z[14], VADD(t1, t1));

    z[12] = VMACLO(z[12], ad[6], ad[6]);
    z[13] = VMACHI(z[13], ad[6], ad[6]);
    t0 = VMACLO(VZERO, ad[6], ad[7]);
    t1 = VMACHI(VZERO, ad[6], ad[7]);
    z[13] = VADD(z[13], VADD(t0, t0));
    z[14] = VADD(z[14], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[6], ad[8]);
    t1 = VMACHI(VZERO, ad[6], ad[8]);
    z[14] = VADD(z[14], VADD(t0, t0));
    z[15] = VADD(z[15], VADD(t1, t1));

    z[14] = VMACLO(z[14], ad[7], ad[7]);
    z[15] = VMACHI(z[15], ad[7], ad[7]);
    t0 = VMACLO(VZERO, ad[7], ad[8]);
    t1 = VMACHI(VZERO, ad[7], ad[8]);
    z[15] = VADD(z[15], VADD(t0, t0));
    z[16] = VADD(z[16], VADD(t1, t1));

    z[16] = VMACLO(z[16], ad[8], ad[8]);
    z[17] = VMACHI(z[17], ad[8], ad[8]);
}

static inline void
fp8_rdc_mont_fips_logical(fp8_52 *r, const __m512i in[19])
{
    __m512i z[19];
    __m512i u, fp8_h;
    const __m512i pc0 = VSET1(P52[2] + 1);
    const __m512i pc1 = VSET1(P52[3]);
    const __m512i pc2 = VSET1(P52[4]);
    const __m512i pc3 = VSET1(P52[5]);
    const __m512i pc4 = VSET1(P52[6]);
    const __m512i pc5 = VSET1(P52[7]);
    const __m512i pc6 = VSET1(P52[8]);

    z[0] = in[0];           z[1] = in[1];           z[2] = in[2];
    z[3] = in[3];           z[4] = in[4];           z[5] = in[5];
    z[6] = in[6];           z[7] = in[7];           z[8] = in[8];
    z[9] = in[9];           z[10] = in[10];         z[11] = in[11];
    z[12] = in[12];         z[13] = in[13];         z[14] = in[14];
    z[15] = in[15];         z[16] = in[16];         z[17] = in[17];
    z[18] = in[18];

    // Same nine Montgomery folds as fp8_montgomery_mul.
    z[1] = VADD(z[1], VSHR(z[0], FP52_RADIX));
    z[0] = VAND(z[0], FP52_VEC_MASK);
    z[2] = VADD(z[2], VSHR(z[1], FP52_RADIX));
    z[1] = VAND(z[1], FP52_VEC_MASK);
    z[3] = VADD(z[3], VSHR(z[2], FP52_RADIX));
    z[2] = VAND(z[2], FP52_VEC_MASK);
    z[4] = VADD(z[4], VSHR(z[3], FP52_RADIX));
    z[3] = VAND(z[3], FP52_VEC_MASK);
    z[5] = VADD(z[5], VSHR(z[4], FP52_RADIX));
    z[4] = VAND(z[4], FP52_VEC_MASK);
    z[6] = VADD(z[6], VSHR(z[5], FP52_RADIX));
    z[5] = VAND(z[5], FP52_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP52_RADIX));
    z[6] = VAND(z[6], FP52_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP52_RADIX));
    z[7] = VAND(z[7], FP52_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP52_RADIX));
    z[8] = VAND(z[8], FP52_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP52_RADIX));
    z[9] = VAND(z[9], FP52_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP52_RADIX));
    z[10] = VAND(z[10], FP52_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP52_RADIX));
    z[11] = VAND(z[11], FP52_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP52_RADIX));
    z[12] = VAND(z[12], FP52_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP52_RADIX));
    z[13] = VAND(z[13], FP52_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP52_RADIX));
    z[14] = VAND(z[14], FP52_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP52_RADIX));
    z[15] = VAND(z[15], FP52_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP52_RADIX));
    z[16] = VAND(z[16], FP52_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP52_RADIX));
    z[17] = VAND(z[17], FP52_VEC_MASK);
    z[18] = VAND(z[18], FP52_VEC_MASK);

    // Fold each active low limb with p+1; p0 = -1 and p1 = 0 in RADIX-52.
    u = VAND(z[0], FP52_VEC_MASK);
    z[2] = VMACLO(z[2], u, pc0);
    fp8_h = VMACHI(VZERO, u, pc0);
    z[3] = VADD(z[3], fp8_h);
    z[3] = VMACLO(z[3], u, pc1);
    fp8_h = VMACHI(VZERO, u, pc1);
    z[4] = VADD(z[4], fp8_h);
    z[4] = VMACLO(z[4], u, pc2);
    fp8_h = VMACHI(VZERO, u, pc2);
    z[5] = VADD(z[5], fp8_h);
    z[5] = VMACLO(z[5], u, pc3);
    fp8_h = VMACHI(VZERO, u, pc3);
    z[6] = VADD(z[6], fp8_h);
    z[6] = VMACLO(z[6], u, pc4);
    fp8_h = VMACHI(VZERO, u, pc4);
    z[7] = VADD(z[7], fp8_h);
    z[7] = VMACLO(z[7], u, pc5);
    fp8_h = VMACHI(VZERO, u, pc5);
    z[8] = VADD(z[8], fp8_h);
    z[8] = VMACLO(z[8], u, pc6);
    fp8_h = VMACHI(VZERO, u, pc6);
    z[9] = VADD(z[9], fp8_h);
    z[3] = VADD(z[3], VSHR(z[2], FP52_RADIX));
    z[2] = VAND(z[2], FP52_VEC_MASK);
    z[4] = VADD(z[4], VSHR(z[3], FP52_RADIX));
    z[3] = VAND(z[3], FP52_VEC_MASK);
    z[5] = VADD(z[5], VSHR(z[4], FP52_RADIX));
    z[4] = VAND(z[4], FP52_VEC_MASK);
    z[6] = VADD(z[6], VSHR(z[5], FP52_RADIX));
    z[5] = VAND(z[5], FP52_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP52_RADIX));
    z[6] = VAND(z[6], FP52_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP52_RADIX));
    z[7] = VAND(z[7], FP52_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP52_RADIX));
    z[8] = VAND(z[8], FP52_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP52_RADIX));
    z[9] = VAND(z[9], FP52_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP52_RADIX));
    z[10] = VAND(z[10], FP52_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP52_RADIX));
    z[11] = VAND(z[11], FP52_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP52_RADIX));
    z[12] = VAND(z[12], FP52_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP52_RADIX));
    z[13] = VAND(z[13], FP52_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP52_RADIX));
    z[14] = VAND(z[14], FP52_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP52_RADIX));
    z[15] = VAND(z[15], FP52_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP52_RADIX));
    z[16] = VAND(z[16], FP52_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP52_RADIX));
    z[17] = VAND(z[17], FP52_VEC_MASK);
    z[18] = VAND(z[18], FP52_VEC_MASK);

    u = VAND(z[1], FP52_VEC_MASK);
    z[3] = VMACLO(z[3], u, pc0);
    fp8_h = VMACHI(VZERO, u, pc0);
    z[4] = VADD(z[4], fp8_h);
    z[4] = VMACLO(z[4], u, pc1);
    fp8_h = VMACHI(VZERO, u, pc1);
    z[5] = VADD(z[5], fp8_h);
    z[5] = VMACLO(z[5], u, pc2);
    fp8_h = VMACHI(VZERO, u, pc2);
    z[6] = VADD(z[6], fp8_h);
    z[6] = VMACLO(z[6], u, pc3);
    fp8_h = VMACHI(VZERO, u, pc3);
    z[7] = VADD(z[7], fp8_h);
    z[7] = VMACLO(z[7], u, pc4);
    fp8_h = VMACHI(VZERO, u, pc4);
    z[8] = VADD(z[8], fp8_h);
    z[8] = VMACLO(z[8], u, pc5);
    fp8_h = VMACHI(VZERO, u, pc5);
    z[9] = VADD(z[9], fp8_h);
    z[9] = VMACLO(z[9], u, pc6);
    fp8_h = VMACHI(VZERO, u, pc6);
    z[10] = VADD(z[10], fp8_h);
    z[4] = VADD(z[4], VSHR(z[3], FP52_RADIX));
    z[3] = VAND(z[3], FP52_VEC_MASK);
    z[5] = VADD(z[5], VSHR(z[4], FP52_RADIX));
    z[4] = VAND(z[4], FP52_VEC_MASK);
    z[6] = VADD(z[6], VSHR(z[5], FP52_RADIX));
    z[5] = VAND(z[5], FP52_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP52_RADIX));
    z[6] = VAND(z[6], FP52_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP52_RADIX));
    z[7] = VAND(z[7], FP52_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP52_RADIX));
    z[8] = VAND(z[8], FP52_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP52_RADIX));
    z[9] = VAND(z[9], FP52_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP52_RADIX));
    z[10] = VAND(z[10], FP52_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP52_RADIX));
    z[11] = VAND(z[11], FP52_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP52_RADIX));
    z[12] = VAND(z[12], FP52_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP52_RADIX));
    z[13] = VAND(z[13], FP52_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP52_RADIX));
    z[14] = VAND(z[14], FP52_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP52_RADIX));
    z[15] = VAND(z[15], FP52_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP52_RADIX));
    z[16] = VAND(z[16], FP52_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP52_RADIX));
    z[17] = VAND(z[17], FP52_VEC_MASK);
    z[18] = VAND(z[18], FP52_VEC_MASK);

    u = VAND(z[2], FP52_VEC_MASK);
    z[4] = VMACLO(z[4], u, pc0);
    fp8_h = VMACHI(VZERO, u, pc0);
    z[5] = VADD(z[5], fp8_h);
    z[5] = VMACLO(z[5], u, pc1);
    fp8_h = VMACHI(VZERO, u, pc1);
    z[6] = VADD(z[6], fp8_h);
    z[6] = VMACLO(z[6], u, pc2);
    fp8_h = VMACHI(VZERO, u, pc2);
    z[7] = VADD(z[7], fp8_h);
    z[7] = VMACLO(z[7], u, pc3);
    fp8_h = VMACHI(VZERO, u, pc3);
    z[8] = VADD(z[8], fp8_h);
    z[8] = VMACLO(z[8], u, pc4);
    fp8_h = VMACHI(VZERO, u, pc4);
    z[9] = VADD(z[9], fp8_h);
    z[9] = VMACLO(z[9], u, pc5);
    fp8_h = VMACHI(VZERO, u, pc5);
    z[10] = VADD(z[10], fp8_h);
    z[10] = VMACLO(z[10], u, pc6);
    fp8_h = VMACHI(VZERO, u, pc6);
    z[11] = VADD(z[11], fp8_h);
    z[5] = VADD(z[5], VSHR(z[4], FP52_RADIX));
    z[4] = VAND(z[4], FP52_VEC_MASK);
    z[6] = VADD(z[6], VSHR(z[5], FP52_RADIX));
    z[5] = VAND(z[5], FP52_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP52_RADIX));
    z[6] = VAND(z[6], FP52_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP52_RADIX));
    z[7] = VAND(z[7], FP52_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP52_RADIX));
    z[8] = VAND(z[8], FP52_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP52_RADIX));
    z[9] = VAND(z[9], FP52_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP52_RADIX));
    z[10] = VAND(z[10], FP52_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP52_RADIX));
    z[11] = VAND(z[11], FP52_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP52_RADIX));
    z[12] = VAND(z[12], FP52_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP52_RADIX));
    z[13] = VAND(z[13], FP52_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP52_RADIX));
    z[14] = VAND(z[14], FP52_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP52_RADIX));
    z[15] = VAND(z[15], FP52_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP52_RADIX));
    z[16] = VAND(z[16], FP52_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP52_RADIX));
    z[17] = VAND(z[17], FP52_VEC_MASK);
    z[18] = VAND(z[18], FP52_VEC_MASK);

    u = VAND(z[3], FP52_VEC_MASK);
    z[5] = VMACLO(z[5], u, pc0);
    fp8_h = VMACHI(VZERO, u, pc0);
    z[6] = VADD(z[6], fp8_h);
    z[6] = VMACLO(z[6], u, pc1);
    fp8_h = VMACHI(VZERO, u, pc1);
    z[7] = VADD(z[7], fp8_h);
    z[7] = VMACLO(z[7], u, pc2);
    fp8_h = VMACHI(VZERO, u, pc2);
    z[8] = VADD(z[8], fp8_h);
    z[8] = VMACLO(z[8], u, pc3);
    fp8_h = VMACHI(VZERO, u, pc3);
    z[9] = VADD(z[9], fp8_h);
    z[9] = VMACLO(z[9], u, pc4);
    fp8_h = VMACHI(VZERO, u, pc4);
    z[10] = VADD(z[10], fp8_h);
    z[10] = VMACLO(z[10], u, pc5);
    fp8_h = VMACHI(VZERO, u, pc5);
    z[11] = VADD(z[11], fp8_h);
    z[11] = VMACLO(z[11], u, pc6);
    fp8_h = VMACHI(VZERO, u, pc6);
    z[12] = VADD(z[12], fp8_h);
    z[6] = VADD(z[6], VSHR(z[5], FP52_RADIX));
    z[5] = VAND(z[5], FP52_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP52_RADIX));
    z[6] = VAND(z[6], FP52_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP52_RADIX));
    z[7] = VAND(z[7], FP52_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP52_RADIX));
    z[8] = VAND(z[8], FP52_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP52_RADIX));
    z[9] = VAND(z[9], FP52_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP52_RADIX));
    z[10] = VAND(z[10], FP52_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP52_RADIX));
    z[11] = VAND(z[11], FP52_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP52_RADIX));
    z[12] = VAND(z[12], FP52_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP52_RADIX));
    z[13] = VAND(z[13], FP52_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP52_RADIX));
    z[14] = VAND(z[14], FP52_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP52_RADIX));
    z[15] = VAND(z[15], FP52_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP52_RADIX));
    z[16] = VAND(z[16], FP52_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP52_RADIX));
    z[17] = VAND(z[17], FP52_VEC_MASK);
    z[18] = VAND(z[18], FP52_VEC_MASK);

    u = VAND(z[4], FP52_VEC_MASK);
    z[6] = VMACLO(z[6], u, pc0);
    fp8_h = VMACHI(VZERO, u, pc0);
    z[7] = VADD(z[7], fp8_h);
    z[7] = VMACLO(z[7], u, pc1);
    fp8_h = VMACHI(VZERO, u, pc1);
    z[8] = VADD(z[8], fp8_h);
    z[8] = VMACLO(z[8], u, pc2);
    fp8_h = VMACHI(VZERO, u, pc2);
    z[9] = VADD(z[9], fp8_h);
    z[9] = VMACLO(z[9], u, pc3);
    fp8_h = VMACHI(VZERO, u, pc3);
    z[10] = VADD(z[10], fp8_h);
    z[10] = VMACLO(z[10], u, pc4);
    fp8_h = VMACHI(VZERO, u, pc4);
    z[11] = VADD(z[11], fp8_h);
    z[11] = VMACLO(z[11], u, pc5);
    fp8_h = VMACHI(VZERO, u, pc5);
    z[12] = VADD(z[12], fp8_h);
    z[12] = VMACLO(z[12], u, pc6);
    fp8_h = VMACHI(VZERO, u, pc6);
    z[13] = VADD(z[13], fp8_h);
    z[7] = VADD(z[7], VSHR(z[6], FP52_RADIX));
    z[6] = VAND(z[6], FP52_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP52_RADIX));
    z[7] = VAND(z[7], FP52_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP52_RADIX));
    z[8] = VAND(z[8], FP52_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP52_RADIX));
    z[9] = VAND(z[9], FP52_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP52_RADIX));
    z[10] = VAND(z[10], FP52_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP52_RADIX));
    z[11] = VAND(z[11], FP52_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP52_RADIX));
    z[12] = VAND(z[12], FP52_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP52_RADIX));
    z[13] = VAND(z[13], FP52_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP52_RADIX));
    z[14] = VAND(z[14], FP52_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP52_RADIX));
    z[15] = VAND(z[15], FP52_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP52_RADIX));
    z[16] = VAND(z[16], FP52_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP52_RADIX));
    z[17] = VAND(z[17], FP52_VEC_MASK);
    z[18] = VAND(z[18], FP52_VEC_MASK);

    u = VAND(z[5], FP52_VEC_MASK);
    z[7] = VMACLO(z[7], u, pc0);
    fp8_h = VMACHI(VZERO, u, pc0);
    z[8] = VADD(z[8], fp8_h);
    z[8] = VMACLO(z[8], u, pc1);
    fp8_h = VMACHI(VZERO, u, pc1);
    z[9] = VADD(z[9], fp8_h);
    z[9] = VMACLO(z[9], u, pc2);
    fp8_h = VMACHI(VZERO, u, pc2);
    z[10] = VADD(z[10], fp8_h);
    z[10] = VMACLO(z[10], u, pc3);
    fp8_h = VMACHI(VZERO, u, pc3);
    z[11] = VADD(z[11], fp8_h);
    z[11] = VMACLO(z[11], u, pc4);
    fp8_h = VMACHI(VZERO, u, pc4);
    z[12] = VADD(z[12], fp8_h);
    z[12] = VMACLO(z[12], u, pc5);
    fp8_h = VMACHI(VZERO, u, pc5);
    z[13] = VADD(z[13], fp8_h);
    z[13] = VMACLO(z[13], u, pc6);
    fp8_h = VMACHI(VZERO, u, pc6);
    z[14] = VADD(z[14], fp8_h);
    z[8] = VADD(z[8], VSHR(z[7], FP52_RADIX));
    z[7] = VAND(z[7], FP52_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP52_RADIX));
    z[8] = VAND(z[8], FP52_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP52_RADIX));
    z[9] = VAND(z[9], FP52_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP52_RADIX));
    z[10] = VAND(z[10], FP52_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP52_RADIX));
    z[11] = VAND(z[11], FP52_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP52_RADIX));
    z[12] = VAND(z[12], FP52_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP52_RADIX));
    z[13] = VAND(z[13], FP52_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP52_RADIX));
    z[14] = VAND(z[14], FP52_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP52_RADIX));
    z[15] = VAND(z[15], FP52_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP52_RADIX));
    z[16] = VAND(z[16], FP52_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP52_RADIX));
    z[17] = VAND(z[17], FP52_VEC_MASK);
    z[18] = VAND(z[18], FP52_VEC_MASK);

    u = VAND(z[6], FP52_VEC_MASK);
    z[8] = VMACLO(z[8], u, pc0);
    fp8_h = VMACHI(VZERO, u, pc0);
    z[9] = VADD(z[9], fp8_h);
    z[9] = VMACLO(z[9], u, pc1);
    fp8_h = VMACHI(VZERO, u, pc1);
    z[10] = VADD(z[10], fp8_h);
    z[10] = VMACLO(z[10], u, pc2);
    fp8_h = VMACHI(VZERO, u, pc2);
    z[11] = VADD(z[11], fp8_h);
    z[11] = VMACLO(z[11], u, pc3);
    fp8_h = VMACHI(VZERO, u, pc3);
    z[12] = VADD(z[12], fp8_h);
    z[12] = VMACLO(z[12], u, pc4);
    fp8_h = VMACHI(VZERO, u, pc4);
    z[13] = VADD(z[13], fp8_h);
    z[13] = VMACLO(z[13], u, pc5);
    fp8_h = VMACHI(VZERO, u, pc5);
    z[14] = VADD(z[14], fp8_h);
    z[14] = VMACLO(z[14], u, pc6);
    fp8_h = VMACHI(VZERO, u, pc6);
    z[15] = VADD(z[15], fp8_h);
    z[9] = VADD(z[9], VSHR(z[8], FP52_RADIX));
    z[8] = VAND(z[8], FP52_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP52_RADIX));
    z[9] = VAND(z[9], FP52_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP52_RADIX));
    z[10] = VAND(z[10], FP52_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP52_RADIX));
    z[11] = VAND(z[11], FP52_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP52_RADIX));
    z[12] = VAND(z[12], FP52_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP52_RADIX));
    z[13] = VAND(z[13], FP52_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP52_RADIX));
    z[14] = VAND(z[14], FP52_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP52_RADIX));
    z[15] = VAND(z[15], FP52_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP52_RADIX));
    z[16] = VAND(z[16], FP52_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP52_RADIX));
    z[17] = VAND(z[17], FP52_VEC_MASK);
    z[18] = VAND(z[18], FP52_VEC_MASK);

    u = VAND(z[7], FP52_VEC_MASK);
    z[9] = VMACLO(z[9], u, pc0);
    fp8_h = VMACHI(VZERO, u, pc0);
    z[10] = VADD(z[10], fp8_h);
    z[10] = VMACLO(z[10], u, pc1);
    fp8_h = VMACHI(VZERO, u, pc1);
    z[11] = VADD(z[11], fp8_h);
    z[11] = VMACLO(z[11], u, pc2);
    fp8_h = VMACHI(VZERO, u, pc2);
    z[12] = VADD(z[12], fp8_h);
    z[12] = VMACLO(z[12], u, pc3);
    fp8_h = VMACHI(VZERO, u, pc3);
    z[13] = VADD(z[13], fp8_h);
    z[13] = VMACLO(z[13], u, pc4);
    fp8_h = VMACHI(VZERO, u, pc4);
    z[14] = VADD(z[14], fp8_h);
    z[14] = VMACLO(z[14], u, pc5);
    fp8_h = VMACHI(VZERO, u, pc5);
    z[15] = VADD(z[15], fp8_h);
    z[15] = VMACLO(z[15], u, pc6);
    fp8_h = VMACHI(VZERO, u, pc6);
    z[16] = VADD(z[16], fp8_h);
    z[10] = VADD(z[10], VSHR(z[9], FP52_RADIX));
    z[9] = VAND(z[9], FP52_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP52_RADIX));
    z[10] = VAND(z[10], FP52_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP52_RADIX));
    z[11] = VAND(z[11], FP52_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP52_RADIX));
    z[12] = VAND(z[12], FP52_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP52_RADIX));
    z[13] = VAND(z[13], FP52_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP52_RADIX));
    z[14] = VAND(z[14], FP52_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP52_RADIX));
    z[15] = VAND(z[15], FP52_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP52_RADIX));
    z[16] = VAND(z[16], FP52_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP52_RADIX));
    z[17] = VAND(z[17], FP52_VEC_MASK);
    z[18] = VAND(z[18], FP52_VEC_MASK);

    u = VAND(z[8], FP52_VEC_MASK);
    z[10] = VMACLO(z[10], u, pc0);
    fp8_h = VMACHI(VZERO, u, pc0);
    z[11] = VADD(z[11], fp8_h);
    z[11] = VMACLO(z[11], u, pc1);
    fp8_h = VMACHI(VZERO, u, pc1);
    z[12] = VADD(z[12], fp8_h);
    z[12] = VMACLO(z[12], u, pc2);
    fp8_h = VMACHI(VZERO, u, pc2);
    z[13] = VADD(z[13], fp8_h);
    z[13] = VMACLO(z[13], u, pc3);
    fp8_h = VMACHI(VZERO, u, pc3);
    z[14] = VADD(z[14], fp8_h);
    z[14] = VMACLO(z[14], u, pc4);
    fp8_h = VMACHI(VZERO, u, pc4);
    z[15] = VADD(z[15], fp8_h);
    z[15] = VMACLO(z[15], u, pc5);
    fp8_h = VMACHI(VZERO, u, pc5);
    z[16] = VADD(z[16], fp8_h);
    z[16] = VMACLO(z[16], u, pc6);
    fp8_h = VMACHI(VZERO, u, pc6);
    z[17] = VADD(z[17], fp8_h);
    z[11] = VADD(z[11], VSHR(z[10], FP52_RADIX));
    z[10] = VAND(z[10], FP52_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP52_RADIX));
    z[11] = VAND(z[11], FP52_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP52_RADIX));
    z[12] = VAND(z[12], FP52_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP52_RADIX));
    z[13] = VAND(z[13], FP52_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP52_RADIX));
    z[14] = VAND(z[14], FP52_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP52_RADIX));
    z[15] = VAND(z[15], FP52_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP52_RADIX));
    z[16] = VAND(z[16], FP52_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP52_RADIX));
    z[17] = VAND(z[17], FP52_VEC_MASK);
    z[18] = VAND(z[18], FP52_VEC_MASK);

    r->limb[0] = z[9];
    r->limb[1] = z[10];
    r->limb[2] = z[11];
    r->limb[3] = z[12];
    r->limb[4] = z[13];
    r->limb[5] = z[14];
    r->limb[6] = z[15];
    r->limb[7] = z[16];
    r->limb[8] = z[17];
}

static inline void
fp8_montgomery_sqr(fp8_52 *r, const fp8_52 *a)
{
    __m512i z[19];

    fp8_sqr_product(z, a);
    fp8_rdc_mont_fips_logical(r, z);
}

static inline void
fp8_from_mont(fp8_52 *r, const fp8_52 *a)
{
    fp8_52 one;

    fp8_load_scalar(&one, ONE_52);
    fp8_montgomery_mul(r, a, &one);
    fp8_cond_sub_p(r, r);
}

static inline void
fp8_to_mont(fp8_52 *r, const fp8_52 *a)
{
    fp8_load_scalar(r, R2_52);
    fp8_montgomery_mul(r, a, r);
}

/* 4x2 AVX-512 layout:
 * zmm[0] = < a3.limb5 | a3.limb0 | a2.limb5 | a2.limb0 |
 *            a1.limb5 | a1.limb0 | a0.limb5 | a0.limb0 >.
 * zmm[4] keeps only even lanes for limb4; odd lanes are padding.
 */

static inline void
fp4_load_scalar(fp4_52 *vec, const uint64_t scalar[9])
{
    vec->zmm[0] = VSET(scalar[5], scalar[0], scalar[5], scalar[0],
                       scalar[5], scalar[0], scalar[5], scalar[0]);
    vec->zmm[1] = VSET(scalar[6], scalar[1], scalar[6], scalar[1],
                       scalar[6], scalar[1], scalar[6], scalar[1]);
    vec->zmm[2] = VSET(scalar[7], scalar[2], scalar[7], scalar[2],
                       scalar[7], scalar[2], scalar[7], scalar[2]);
    vec->zmm[3] = VSET(scalar[8], scalar[3], scalar[8], scalar[3],
                       scalar[8], scalar[3], scalar[8], scalar[3]);
    vec->zmm[4] = VSET(0, scalar[4], 0, scalar[4], 0, scalar[4], 0, scalar[4]);
}

static inline void
fp4_pack_4elements(fp4_52 *r, const fp52_t arr[4])
{
    r->zmm[0] = VSET(arr[3][5] & FP52_MASK, arr[3][0] & FP52_MASK,
                     arr[2][5] & FP52_MASK, arr[2][0] & FP52_MASK,
                     arr[1][5] & FP52_MASK, arr[1][0] & FP52_MASK,
                     arr[0][5] & FP52_MASK, arr[0][0] & FP52_MASK);
    r->zmm[1] = VSET(arr[3][6] & FP52_MASK, arr[3][1] & FP52_MASK,
                     arr[2][6] & FP52_MASK, arr[2][1] & FP52_MASK,
                     arr[1][6] & FP52_MASK, arr[1][1] & FP52_MASK,
                     arr[0][6] & FP52_MASK, arr[0][1] & FP52_MASK);
    r->zmm[2] = VSET(arr[3][7] & FP52_MASK, arr[3][2] & FP52_MASK,
                     arr[2][7] & FP52_MASK, arr[2][2] & FP52_MASK,
                     arr[1][7] & FP52_MASK, arr[1][2] & FP52_MASK,
                     arr[0][7] & FP52_MASK, arr[0][2] & FP52_MASK);
    r->zmm[3] = VSET(arr[3][8] & FP52_MASK, arr[3][3] & FP52_MASK,
                     arr[2][8] & FP52_MASK, arr[2][3] & FP52_MASK,
                     arr[1][8] & FP52_MASK, arr[1][3] & FP52_MASK,
                     arr[0][8] & FP52_MASK, arr[0][3] & FP52_MASK);
    r->zmm[4] = VSET(0, arr[3][4] & FP52_MASK, 0, arr[2][4] & FP52_MASK,
                     0, arr[1][4] & FP52_MASK, 0, arr[0][4] & FP52_MASK);
}

static inline void
fp4_unpack_4elements(fp52_t arr[4], const fp4_52 *a)
{
    arr[0][0] = a->zmm[0][0];  arr[0][5] = a->zmm[0][1];
    arr[1][0] = a->zmm[0][2];  arr[1][5] = a->zmm[0][3];
    arr[2][0] = a->zmm[0][4];  arr[2][5] = a->zmm[0][5];
    arr[3][0] = a->zmm[0][6];  arr[3][5] = a->zmm[0][7];

    arr[0][1] = a->zmm[1][0];  arr[0][6] = a->zmm[1][1];
    arr[1][1] = a->zmm[1][2];  arr[1][6] = a->zmm[1][3];
    arr[2][1] = a->zmm[1][4];  arr[2][6] = a->zmm[1][5];
    arr[3][1] = a->zmm[1][6];  arr[3][6] = a->zmm[1][7];

    arr[0][2] = a->zmm[2][0];  arr[0][7] = a->zmm[2][1];
    arr[1][2] = a->zmm[2][2];  arr[1][7] = a->zmm[2][3];
    arr[2][2] = a->zmm[2][4];  arr[2][7] = a->zmm[2][5];
    arr[3][2] = a->zmm[2][6];  arr[3][7] = a->zmm[2][7];

    arr[0][3] = a->zmm[3][0];  arr[0][8] = a->zmm[3][1];
    arr[1][3] = a->zmm[3][2];  arr[1][8] = a->zmm[3][3];
    arr[2][3] = a->zmm[3][4];  arr[2][8] = a->zmm[3][5];
    arr[3][3] = a->zmm[3][6];  arr[3][8] = a->zmm[3][7];

    arr[0][4] = a->zmm[4][0];  arr[1][4] = a->zmm[4][2];
    arr[2][4] = a->zmm[4][4];  arr[3][4] = a->zmm[4][6];
}
// r = a - p if a >= p, else a; mask is expanded over each 4x2 pair.
static inline void
fp4_cond_sub_p(fp4_52 *r, const fp4_52 *a)
{
    fp4_52 p;
    fp4_52 diff;
    const __m512i one = VSET1(1);
    const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    __m512i t, s, c = VZERO;

    fp4_load_scalar(&p, P52);

    diff.zmm[0] = VZERO;  diff.zmm[1] = VZERO;  diff.zmm[2] = VZERO;
    diff.zmm[3] = VZERO;  diff.zmm[4] = VZERO;

    // Subtract p over limbs 0..4 in even lanes.
    t = VMSUB(VZERO, MASK_LO, a->zmm[0], p.zmm[0]);
    t = VMSUB(t, MASK_LO, t, c);
    diff.zmm[0] = VMAND(diff.zmm[0], MASK_LO, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[1], p.zmm[1]);
    t = VMSUB(t, MASK_LO, t, c);
    diff.zmm[1] = VMAND(diff.zmm[1], MASK_LO, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[2], p.zmm[2]);
    t = VMSUB(t, MASK_LO, t, c);
    diff.zmm[2] = VMAND(diff.zmm[2], MASK_LO, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[3], p.zmm[3]);
    t = VMSUB(t, MASK_LO, t, c);
    diff.zmm[3] = VMAND(diff.zmm[3], MASK_LO, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[4], p.zmm[4]);
    t = VMSUB(t, MASK_LO, t, c);
    diff.zmm[4] = VMAND(diff.zmm[4], MASK_LO, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);

    // Carry the borrow from limb4 to limb5 by swapping each 4x2 pair.
    c = VPERMV(pair_idx, c);

    // Continue over limbs 5..8 in odd lanes.
    t = VMSUB(diff.zmm[0], MASK_HI, a->zmm[0], p.zmm[0]);
    t = VMSUB(t, MASK_HI, t, c);
    diff.zmm[0] = VMAND(diff.zmm[0], MASK_HI, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);
    t = VMSUB(diff.zmm[1], MASK_HI, a->zmm[1], p.zmm[1]);
    t = VMSUB(t, MASK_HI, t, c);
    diff.zmm[1] = VMAND(diff.zmm[1], MASK_HI, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);
    t = VMSUB(diff.zmm[2], MASK_HI, a->zmm[2], p.zmm[2]);
    t = VMSUB(t, MASK_HI, t, c);
    diff.zmm[2] = VMAND(diff.zmm[2], MASK_HI, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);
    t = VMSUB(diff.zmm[3], MASK_HI, a->zmm[3], p.zmm[3]);
    t = VMSUB(t, MASK_HI, t, c);
    diff.zmm[3] = VMAND(diff.zmm[3], MASK_HI, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);

    const __mmask8 m_hi = _mm512_test_epi64_mask(c, one);
    const __mmask8 m_pair = (m_hi | (m_hi >> 1));

    r->zmm[0] = VMBLEND(m_pair, diff.zmm[0], a->zmm[0]);
    r->zmm[1] = VMBLEND(m_pair, diff.zmm[1], a->zmm[1]);
    r->zmm[2] = VMBLEND(m_pair, diff.zmm[2], a->zmm[2]);
    r->zmm[3] = VMBLEND(m_pair, diff.zmm[3], a->zmm[3]);
    r->zmm[4] = VMBLEND(m_pair, diff.zmm[4], a->zmm[4]);
    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);
}

static inline void
fp4_mul_product(__m512i z[19], const fp4_52 *a, const fp4_52 *b)
{
    const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    __m512i a0, a1, a2, a3, a4, a5, a6, a7, a8;
    __m512i b0, b1, b2, b3, b4, b5, b6, b7, b8;
    __m512i h0 = VZERO, h1 = VZERO, h2 = VZERO, h3 = VZERO, h4 = VZERO;
    __m512i h5 = VZERO, h6 = VZERO, h7 = VZERO, h8 = VZERO, h9 = VZERO;
    __m512i h10 = VZERO, h11 = VZERO, h12 = VZERO, h13 = VZERO, h14 = VZERO;
    __m512i h15 = VZERO, h16 = VZERO;

    z[0] = VZERO;           z[1] = VZERO;           z[2] = VZERO;
    z[3] = VZERO;           z[4] = VZERO;           z[5] = VZERO;
    z[6] = VZERO;           z[7] = VZERO;           z[8] = VZERO;
    z[9] = VZERO;           z[10] = VZERO;          z[11] = VZERO;
    z[12] = VZERO;          z[13] = VZERO;          z[14] = VZERO;
    z[15] = VZERO;          z[16] = VZERO;          z[17] = VZERO;
    z[18] = VZERO;

    a0 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[0]); a0 = VOR(a0, VPERMV(pair_idx, a0));
    a1 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[1]); a1 = VOR(a1, VPERMV(pair_idx, a1));
    a2 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[2]); a2 = VOR(a2, VPERMV(pair_idx, a2));
    a3 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[3]); a3 = VOR(a3, VPERMV(pair_idx, a3));
    a4 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[4]); a4 = VOR(a4, VPERMV(pair_idx, a4));
    a5 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[0]); a5 = VOR(a5, VPERMV(pair_idx, a5));
    a6 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[1]); a6 = VOR(a6, VPERMV(pair_idx, a6));
    a7 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[2]); a7 = VOR(a7, VPERMV(pair_idx, a7));
    a8 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[3]); a8 = VOR(a8, VPERMV(pair_idx, a8));

    b0 = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[0]); b0 = VOR(b0, VPERMV(pair_idx, b0));
    b1 = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[1]); b1 = VOR(b1, VPERMV(pair_idx, b1));
    b2 = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[2]); b2 = VOR(b2, VPERMV(pair_idx, b2));
    b3 = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[3]); b3 = VOR(b3, VPERMV(pair_idx, b3));
    b4 = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[4]); b4 = VOR(b4, VPERMV(pair_idx, b4));
    b5 = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[0]); b5 = VOR(b5, VPERMV(pair_idx, b5));
    b6 = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[1]); b6 = VOR(b6, VPERMV(pair_idx, b6));
    b7 = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[2]); b7 = VOR(b7, VPERMV(pair_idx, b7));
    b8 = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[3]); b8 = VOR(b8, VPERMV(pair_idx, b8));

    // Schoolbook product, grouped by output limb.
    z[0] = VMACLO(z[0], a0, b0);
    h0 = VMACHI(h0, a0, b0);

    z[1] = VMACLO(z[1], a0, b1);
    h1 = VMACHI(h1, a0, b1);
    z[1] = VMACLO(z[1], a1, b0);
    h1 = VMACHI(h1, a1, b0);

    z[2] = VMACLO(z[2], a0, b2);
    h2 = VMACHI(h2, a0, b2);
    z[2] = VMACLO(z[2], a1, b1);
    h2 = VMACHI(h2, a1, b1);
    z[2] = VMACLO(z[2], a2, b0);
    h2 = VMACHI(h2, a2, b0);

    z[3] = VMACLO(z[3], a0, b3);
    h3 = VMACHI(h3, a0, b3);
    z[3] = VMACLO(z[3], a1, b2);
    h3 = VMACHI(h3, a1, b2);
    z[3] = VMACLO(z[3], a2, b1);
    h3 = VMACHI(h3, a2, b1);
    z[3] = VMACLO(z[3], a3, b0);
    h3 = VMACHI(h3, a3, b0);

    z[4] = VMACLO(z[4], a0, b4);
    h4 = VMACHI(h4, a0, b4);
    z[4] = VMACLO(z[4], a1, b3);
    h4 = VMACHI(h4, a1, b3);
    z[4] = VMACLO(z[4], a2, b2);
    h4 = VMACHI(h4, a2, b2);
    z[4] = VMACLO(z[4], a3, b1);
    h4 = VMACHI(h4, a3, b1);
    z[4] = VMACLO(z[4], a4, b0);
    h4 = VMACHI(h4, a4, b0);

    z[5] = VMACLO(z[5], a0, b5);
    h5 = VMACHI(h5, a0, b5);
    z[5] = VMACLO(z[5], a1, b4);
    h5 = VMACHI(h5, a1, b4);
    z[5] = VMACLO(z[5], a2, b3);
    h5 = VMACHI(h5, a2, b3);
    z[5] = VMACLO(z[5], a3, b2);
    h5 = VMACHI(h5, a3, b2);
    z[5] = VMACLO(z[5], a4, b1);
    h5 = VMACHI(h5, a4, b1);
    z[5] = VMACLO(z[5], a5, b0);
    h5 = VMACHI(h5, a5, b0);

    z[6] = VMACLO(z[6], a0, b6);
    h6 = VMACHI(h6, a0, b6);
    z[6] = VMACLO(z[6], a1, b5);
    h6 = VMACHI(h6, a1, b5);
    z[6] = VMACLO(z[6], a2, b4);
    h6 = VMACHI(h6, a2, b4);
    z[6] = VMACLO(z[6], a3, b3);
    h6 = VMACHI(h6, a3, b3);
    z[6] = VMACLO(z[6], a4, b2);
    h6 = VMACHI(h6, a4, b2);
    z[6] = VMACLO(z[6], a5, b1);
    h6 = VMACHI(h6, a5, b1);
    z[6] = VMACLO(z[6], a6, b0);
    h6 = VMACHI(h6, a6, b0);

    z[7] = VMACLO(z[7], a0, b7);
    h7 = VMACHI(h7, a0, b7);
    z[7] = VMACLO(z[7], a1, b6);
    h7 = VMACHI(h7, a1, b6);
    z[7] = VMACLO(z[7], a2, b5);
    h7 = VMACHI(h7, a2, b5);
    z[7] = VMACLO(z[7], a3, b4);
    h7 = VMACHI(h7, a3, b4);
    z[7] = VMACLO(z[7], a4, b3);
    h7 = VMACHI(h7, a4, b3);
    z[7] = VMACLO(z[7], a5, b2);
    h7 = VMACHI(h7, a5, b2);
    z[7] = VMACLO(z[7], a6, b1);
    h7 = VMACHI(h7, a6, b1);
    z[7] = VMACLO(z[7], a7, b0);
    h7 = VMACHI(h7, a7, b0);

    z[8] = VMACLO(z[8], a0, b8);
    h8 = VMACHI(h8, a0, b8);
    z[8] = VMACLO(z[8], a1, b7);
    h8 = VMACHI(h8, a1, b7);
    z[8] = VMACLO(z[8], a2, b6);
    h8 = VMACHI(h8, a2, b6);
    z[8] = VMACLO(z[8], a3, b5);
    h8 = VMACHI(h8, a3, b5);
    z[8] = VMACLO(z[8], a4, b4);
    h8 = VMACHI(h8, a4, b4);
    z[8] = VMACLO(z[8], a5, b3);
    h8 = VMACHI(h8, a5, b3);
    z[8] = VMACLO(z[8], a6, b2);
    h8 = VMACHI(h8, a6, b2);
    z[8] = VMACLO(z[8], a7, b1);
    h8 = VMACHI(h8, a7, b1);
    z[8] = VMACLO(z[8], a8, b0);
    h8 = VMACHI(h8, a8, b0);

    z[9] = VMACLO(z[9], a1, b8);
    h9 = VMACHI(h9, a1, b8);
    z[9] = VMACLO(z[9], a2, b7);
    h9 = VMACHI(h9, a2, b7);
    z[9] = VMACLO(z[9], a3, b6);
    h9 = VMACHI(h9, a3, b6);
    z[9] = VMACLO(z[9], a4, b5);
    h9 = VMACHI(h9, a4, b5);
    z[9] = VMACLO(z[9], a5, b4);
    h9 = VMACHI(h9, a5, b4);
    z[9] = VMACLO(z[9], a6, b3);
    h9 = VMACHI(h9, a6, b3);
    z[9] = VMACLO(z[9], a7, b2);
    h9 = VMACHI(h9, a7, b2);
    z[9] = VMACLO(z[9], a8, b1);
    h9 = VMACHI(h9, a8, b1);

    z[10] = VMACLO(z[10], a2, b8);
    h10 = VMACHI(h10, a2, b8);
    z[10] = VMACLO(z[10], a3, b7);
    h10 = VMACHI(h10, a3, b7);
    z[10] = VMACLO(z[10], a4, b6);
    h10 = VMACHI(h10, a4, b6);
    z[10] = VMACLO(z[10], a5, b5);
    h10 = VMACHI(h10, a5, b5);
    z[10] = VMACLO(z[10], a6, b4);
    h10 = VMACHI(h10, a6, b4);
    z[10] = VMACLO(z[10], a7, b3);
    h10 = VMACHI(h10, a7, b3);
    z[10] = VMACLO(z[10], a8, b2);
    h10 = VMACHI(h10, a8, b2);

    z[11] = VMACLO(z[11], a3, b8);
    h11 = VMACHI(h11, a3, b8);
    z[11] = VMACLO(z[11], a4, b7);
    h11 = VMACHI(h11, a4, b7);
    z[11] = VMACLO(z[11], a5, b6);
    h11 = VMACHI(h11, a5, b6);
    z[11] = VMACLO(z[11], a6, b5);
    h11 = VMACHI(h11, a6, b5);
    z[11] = VMACLO(z[11], a7, b4);
    h11 = VMACHI(h11, a7, b4);
    z[11] = VMACLO(z[11], a8, b3);
    h11 = VMACHI(h11, a8, b3);

    z[12] = VMACLO(z[12], a4, b8);
    h12 = VMACHI(h12, a4, b8);
    z[12] = VMACLO(z[12], a5, b7);
    h12 = VMACHI(h12, a5, b7);
    z[12] = VMACLO(z[12], a6, b6);
    h12 = VMACHI(h12, a6, b6);
    z[12] = VMACLO(z[12], a7, b5);
    h12 = VMACHI(h12, a7, b5);
    z[12] = VMACLO(z[12], a8, b4);
    h12 = VMACHI(h12, a8, b4);

    z[13] = VMACLO(z[13], a5, b8);
    h13 = VMACHI(h13, a5, b8);
    z[13] = VMACLO(z[13], a6, b7);
    h13 = VMACHI(h13, a6, b7);
    z[13] = VMACLO(z[13], a7, b6);
    h13 = VMACHI(h13, a7, b6);
    z[13] = VMACLO(z[13], a8, b5);
    h13 = VMACHI(h13, a8, b5);

    z[14] = VMACLO(z[14], a6, b8);
    h14 = VMACHI(h14, a6, b8);
    z[14] = VMACLO(z[14], a7, b7);
    h14 = VMACHI(h14, a7, b7);
    z[14] = VMACLO(z[14], a8, b6);
    h14 = VMACHI(h14, a8, b6);

    z[15] = VMACLO(z[15], a7, b8);
    h15 = VMACHI(h15, a7, b8);
    z[15] = VMACLO(z[15], a8, b7);
    h15 = VMACHI(h15, a8, b7);

    z[16] = VMACLO(z[16], a8, b8);
    h16 = VMACHI(h16, a8, b8);

    z[1] = VADD(z[1], h0);
    z[2] = VADD(z[2], h1);
    z[3] = VADD(z[3], h2);
    z[4] = VADD(z[4], h3);
    z[5] = VADD(z[5], h4);
    z[6] = VADD(z[6], h5);
    z[7] = VADD(z[7], h6);
    z[8] = VADD(z[8], h7);
    z[9] = VADD(z[9], h8);
    z[10] = VADD(z[10], h9);
    z[11] = VADD(z[11], h10);
    z[12] = VADD(z[12], h11);
    z[13] = VADD(z[13], h12);
    z[14] = VADD(z[14], h13);
    z[15] = VADD(z[15], h14);
    z[16] = VADD(z[16], h15);
    z[17] = VADD(z[17], h16);
}

static inline void
fp4_sqr_product(__m512i z[19], const fp4_52 *a)
{
    const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    __m512i a0, a1, a2, a3, a4, a5, a6, a7, a8;
    __m512i t0, t1;
    __m512i h0 = VZERO, h1 = VZERO, h2 = VZERO, h3 = VZERO, h4 = VZERO;
    __m512i h5 = VZERO, h6 = VZERO, h7 = VZERO, h8 = VZERO, h9 = VZERO;
    __m512i h10 = VZERO, h11 = VZERO, h12 = VZERO, h13 = VZERO, h14 = VZERO;
    __m512i h15 = VZERO, h16 = VZERO;

    z[0] = VZERO;           z[1] = VZERO;           z[2] = VZERO;
    z[3] = VZERO;           z[4] = VZERO;           z[5] = VZERO;
    z[6] = VZERO;           z[7] = VZERO;           z[8] = VZERO;
    z[9] = VZERO;           z[10] = VZERO;          z[11] = VZERO;
    z[12] = VZERO;          z[13] = VZERO;          z[14] = VZERO;
    z[15] = VZERO;          z[16] = VZERO;          z[17] = VZERO;
    z[18] = VZERO;

    a0 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[0]); a0 = VOR(a0, VPERMV(pair_idx, a0));
    a1 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[1]); a1 = VOR(a1, VPERMV(pair_idx, a1));
    a2 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[2]); a2 = VOR(a2, VPERMV(pair_idx, a2));
    a3 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[3]); a3 = VOR(a3, VPERMV(pair_idx, a3));
    a4 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[4]); a4 = VOR(a4, VPERMV(pair_idx, a4));
    a5 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[0]); a5 = VOR(a5, VPERMV(pair_idx, a5));
    a6 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[1]); a6 = VOR(a6, VPERMV(pair_idx, a6));
    a7 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[2]); a7 = VOR(a7, VPERMV(pair_idx, a7));
    a8 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[3]); a8 = VOR(a8, VPERMV(pair_idx, a8));

    // Logical square product. Diagonal terms use MACC52, off-diagonals use 2x.
    z[0] = VMACLO(z[0], a0, a0);
    h0 = VMACHI(h0, a0, a0);
    t0 = VMACLO(VZERO, a0, a1);
    t1 = VMACHI(VZERO, a0, a1);
    z[1] = VADD(z[1], VADD(t0, t0));
    h1 = VADD(h1, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a2);
    t1 = VMACHI(VZERO, a0, a2);
    z[2] = VADD(z[2], VADD(t0, t0));
    h2 = VADD(h2, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a3);
    t1 = VMACHI(VZERO, a0, a3);
    z[3] = VADD(z[3], VADD(t0, t0));
    h3 = VADD(h3, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a4);
    t1 = VMACHI(VZERO, a0, a4);
    z[4] = VADD(z[4], VADD(t0, t0));
    h4 = VADD(h4, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a5);
    t1 = VMACHI(VZERO, a0, a5);
    z[5] = VADD(z[5], VADD(t0, t0));
    h5 = VADD(h5, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a6);
    t1 = VMACHI(VZERO, a0, a6);
    z[6] = VADD(z[6], VADD(t0, t0));
    h6 = VADD(h6, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a7);
    t1 = VMACHI(VZERO, a0, a7);
    z[7] = VADD(z[7], VADD(t0, t0));
    h7 = VADD(h7, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a8);
    t1 = VMACHI(VZERO, a0, a8);
    z[8] = VADD(z[8], VADD(t0, t0));
    h8 = VADD(h8, VADD(t1, t1));

    z[2] = VMACLO(z[2], a1, a1);
    h2 = VMACHI(h2, a1, a1);
    t0 = VMACLO(VZERO, a1, a2);
    t1 = VMACHI(VZERO, a1, a2);
    z[3] = VADD(z[3], VADD(t0, t0));
    h3 = VADD(h3, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a3);
    t1 = VMACHI(VZERO, a1, a3);
    z[4] = VADD(z[4], VADD(t0, t0));
    h4 = VADD(h4, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a4);
    t1 = VMACHI(VZERO, a1, a4);
    z[5] = VADD(z[5], VADD(t0, t0));
    h5 = VADD(h5, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a5);
    t1 = VMACHI(VZERO, a1, a5);
    z[6] = VADD(z[6], VADD(t0, t0));
    h6 = VADD(h6, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a6);
    t1 = VMACHI(VZERO, a1, a6);
    z[7] = VADD(z[7], VADD(t0, t0));
    h7 = VADD(h7, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a7);
    t1 = VMACHI(VZERO, a1, a7);
    z[8] = VADD(z[8], VADD(t0, t0));
    h8 = VADD(h8, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a8);
    t1 = VMACHI(VZERO, a1, a8);
    z[9] = VADD(z[9], VADD(t0, t0));
    h9 = VADD(h9, VADD(t1, t1));

    z[4] = VMACLO(z[4], a2, a2);
    h4 = VMACHI(h4, a2, a2);
    t0 = VMACLO(VZERO, a2, a3);
    t1 = VMACHI(VZERO, a2, a3);
    z[5] = VADD(z[5], VADD(t0, t0));
    h5 = VADD(h5, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a4);
    t1 = VMACHI(VZERO, a2, a4);
    z[6] = VADD(z[6], VADD(t0, t0));
    h6 = VADD(h6, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a5);
    t1 = VMACHI(VZERO, a2, a5);
    z[7] = VADD(z[7], VADD(t0, t0));
    h7 = VADD(h7, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a6);
    t1 = VMACHI(VZERO, a2, a6);
    z[8] = VADD(z[8], VADD(t0, t0));
    h8 = VADD(h8, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a7);
    t1 = VMACHI(VZERO, a2, a7);
    z[9] = VADD(z[9], VADD(t0, t0));
    h9 = VADD(h9, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a8);
    t1 = VMACHI(VZERO, a2, a8);
    z[10] = VADD(z[10], VADD(t0, t0));
    h10 = VADD(h10, VADD(t1, t1));

    z[6] = VMACLO(z[6], a3, a3);
    h6 = VMACHI(h6, a3, a3);
    t0 = VMACLO(VZERO, a3, a4);
    t1 = VMACHI(VZERO, a3, a4);
    z[7] = VADD(z[7], VADD(t0, t0));
    h7 = VADD(h7, VADD(t1, t1));
    t0 = VMACLO(VZERO, a3, a5);
    t1 = VMACHI(VZERO, a3, a5);
    z[8] = VADD(z[8], VADD(t0, t0));
    h8 = VADD(h8, VADD(t1, t1));
    t0 = VMACLO(VZERO, a3, a6);
    t1 = VMACHI(VZERO, a3, a6);
    z[9] = VADD(z[9], VADD(t0, t0));
    h9 = VADD(h9, VADD(t1, t1));
    t0 = VMACLO(VZERO, a3, a7);
    t1 = VMACHI(VZERO, a3, a7);
    z[10] = VADD(z[10], VADD(t0, t0));
    h10 = VADD(h10, VADD(t1, t1));
    t0 = VMACLO(VZERO, a3, a8);
    t1 = VMACHI(VZERO, a3, a8);
    z[11] = VADD(z[11], VADD(t0, t0));
    h11 = VADD(h11, VADD(t1, t1));

    z[8] = VMACLO(z[8], a4, a4);
    h8 = VMACHI(h8, a4, a4);
    t0 = VMACLO(VZERO, a4, a5);
    t1 = VMACHI(VZERO, a4, a5);
    z[9] = VADD(z[9], VADD(t0, t0));
    h9 = VADD(h9, VADD(t1, t1));
    t0 = VMACLO(VZERO, a4, a6);
    t1 = VMACHI(VZERO, a4, a6);
    z[10] = VADD(z[10], VADD(t0, t0));
    h10 = VADD(h10, VADD(t1, t1));
    t0 = VMACLO(VZERO, a4, a7);
    t1 = VMACHI(VZERO, a4, a7);
    z[11] = VADD(z[11], VADD(t0, t0));
    h11 = VADD(h11, VADD(t1, t1));
    t0 = VMACLO(VZERO, a4, a8);
    t1 = VMACHI(VZERO, a4, a8);
    z[12] = VADD(z[12], VADD(t0, t0));
    h12 = VADD(h12, VADD(t1, t1));

    z[10] = VMACLO(z[10], a5, a5);
    h10 = VMACHI(h10, a5, a5);
    t0 = VMACLO(VZERO, a5, a6);
    t1 = VMACHI(VZERO, a5, a6);
    z[11] = VADD(z[11], VADD(t0, t0));
    h11 = VADD(h11, VADD(t1, t1));
    t0 = VMACLO(VZERO, a5, a7);
    t1 = VMACHI(VZERO, a5, a7);
    z[12] = VADD(z[12], VADD(t0, t0));
    h12 = VADD(h12, VADD(t1, t1));
    t0 = VMACLO(VZERO, a5, a8);
    t1 = VMACHI(VZERO, a5, a8);
    z[13] = VADD(z[13], VADD(t0, t0));
    h13 = VADD(h13, VADD(t1, t1));

    z[12] = VMACLO(z[12], a6, a6);
    h12 = VMACHI(h12, a6, a6);
    t0 = VMACLO(VZERO, a6, a7);
    t1 = VMACHI(VZERO, a6, a7);
    z[13] = VADD(z[13], VADD(t0, t0));
    h13 = VADD(h13, VADD(t1, t1));
    t0 = VMACLO(VZERO, a6, a8);
    t1 = VMACHI(VZERO, a6, a8);
    z[14] = VADD(z[14], VADD(t0, t0));
    h14 = VADD(h14, VADD(t1, t1));

    z[14] = VMACLO(z[14], a7, a7);
    h14 = VMACHI(h14, a7, a7);
    t0 = VMACLO(VZERO, a7, a8);
    t1 = VMACHI(VZERO, a7, a8);
    z[15] = VADD(z[15], VADD(t0, t0));
    h15 = VADD(h15, VADD(t1, t1));

    z[16] = VMACLO(z[16], a8, a8);
    h16 = VMACHI(h16, a8, a8);

    z[1] = VADD(z[1], h0);
    z[2] = VADD(z[2], h1);
    z[3] = VADD(z[3], h2);
    z[4] = VADD(z[4], h3);
    z[5] = VADD(z[5], h4);
    z[6] = VADD(z[6], h5);
    z[7] = VADD(z[7], h6);
    z[8] = VADD(z[8], h7);
    z[9] = VADD(z[9], h8);
    z[10] = VADD(z[10], h9);
    z[11] = VADD(z[11], h10);
    z[12] = VADD(z[12], h11);
    z[13] = VADD(z[13], h12);
    z[14] = VADD(z[14], h13);
    z[15] = VADD(z[15], h14);
    z[16] = VADD(z[16], h15);
    z[17] = VADD(z[17], h16);
}

static inline void
fp4_rdc_mont_fips_logical(fp4_52 *r, const __m512i in[19])
{
    __m512i z[19];
    __m512i u, fp4_h;
    const __m512i pc0 = VSET1(P52[2] + 1);
    const __m512i pc1 = VSET1(P52[3]);
    const __m512i pc2 = VSET1(P52[4]);
    const __m512i pc3 = VSET1(P52[5]);
    const __m512i pc4 = VSET1(P52[6]);
    const __m512i pc5 = VSET1(P52[7]);
    const __m512i pc6 = VSET1(P52[8]);

    z[0] = in[0];           z[1] = in[1];           z[2] = in[2];
    z[3] = in[3];           z[4] = in[4];           z[5] = in[5];
    z[6] = in[6];           z[7] = in[7];           z[8] = in[8];
    z[9] = in[9];           z[10] = in[10];         z[11] = in[11];
    z[12] = in[12];         z[13] = in[13];         z[14] = in[14];
    z[15] = in[15];         z[16] = in[16];         z[17] = in[17];
    z[18] = in[18];

    // Normalize the 18-limb logical product before Montgomery folding.
    z[1] = VADD(z[1], VSHR(z[0], FP52_RADIX));
    z[0] = VAND(z[0], FP52_VEC_MASK);
    z[2] = VADD(z[2], VSHR(z[1], FP52_RADIX));
    z[1] = VAND(z[1], FP52_VEC_MASK);
    z[3] = VADD(z[3], VSHR(z[2], FP52_RADIX));
    z[2] = VAND(z[2], FP52_VEC_MASK);
    z[4] = VADD(z[4], VSHR(z[3], FP52_RADIX));
    z[3] = VAND(z[3], FP52_VEC_MASK);
    z[5] = VADD(z[5], VSHR(z[4], FP52_RADIX));
    z[4] = VAND(z[4], FP52_VEC_MASK);
    z[6] = VADD(z[6], VSHR(z[5], FP52_RADIX));
    z[5] = VAND(z[5], FP52_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP52_RADIX));
    z[6] = VAND(z[6], FP52_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP52_RADIX));
    z[7] = VAND(z[7], FP52_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP52_RADIX));
    z[8] = VAND(z[8], FP52_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP52_RADIX));
    z[9] = VAND(z[9], FP52_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP52_RADIX));
    z[10] = VAND(z[10], FP52_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP52_RADIX));
    z[11] = VAND(z[11], FP52_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP52_RADIX));
    z[12] = VAND(z[12], FP52_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP52_RADIX));
    z[13] = VAND(z[13], FP52_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP52_RADIX));
    z[14] = VAND(z[14], FP52_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP52_RADIX));
    z[15] = VAND(z[15], FP52_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP52_RADIX));
    z[16] = VAND(z[16], FP52_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP52_RADIX));
    z[17] = VAND(z[17], FP52_VEC_MASK);
    z[18] = VAND(z[18], FP52_VEC_MASK);

    u = VAND(z[0], FP52_VEC_MASK);
    z[2] = VMACLO(z[2], u, pc0);
    fp4_h = VMACHI(VZERO, u, pc0);
    z[3] = VADD(z[3], fp4_h);
    z[3] = VMACLO(z[3], u, pc1);
    fp4_h = VMACHI(VZERO, u, pc1);
    z[4] = VADD(z[4], fp4_h);
    z[4] = VMACLO(z[4], u, pc2);
    fp4_h = VMACHI(VZERO, u, pc2);
    z[5] = VADD(z[5], fp4_h);
    z[5] = VMACLO(z[5], u, pc3);
    fp4_h = VMACHI(VZERO, u, pc3);
    z[6] = VADD(z[6], fp4_h);
    z[6] = VMACLO(z[6], u, pc4);
    fp4_h = VMACHI(VZERO, u, pc4);
    z[7] = VADD(z[7], fp4_h);
    z[7] = VMACLO(z[7], u, pc5);
    fp4_h = VMACHI(VZERO, u, pc5);
    z[8] = VADD(z[8], fp4_h);
    z[8] = VMACLO(z[8], u, pc6);
    fp4_h = VMACHI(VZERO, u, pc6);
    z[9] = VADD(z[9], fp4_h);
    z[3] = VADD(z[3], VSHR(z[2], FP52_RADIX));
    z[2] = VAND(z[2], FP52_VEC_MASK);
    z[4] = VADD(z[4], VSHR(z[3], FP52_RADIX));
    z[3] = VAND(z[3], FP52_VEC_MASK);
    z[5] = VADD(z[5], VSHR(z[4], FP52_RADIX));
    z[4] = VAND(z[4], FP52_VEC_MASK);
    z[6] = VADD(z[6], VSHR(z[5], FP52_RADIX));
    z[5] = VAND(z[5], FP52_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP52_RADIX));
    z[6] = VAND(z[6], FP52_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP52_RADIX));
    z[7] = VAND(z[7], FP52_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP52_RADIX));
    z[8] = VAND(z[8], FP52_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP52_RADIX));
    z[9] = VAND(z[9], FP52_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP52_RADIX));
    z[10] = VAND(z[10], FP52_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP52_RADIX));
    z[11] = VAND(z[11], FP52_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP52_RADIX));
    z[12] = VAND(z[12], FP52_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP52_RADIX));
    z[13] = VAND(z[13], FP52_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP52_RADIX));
    z[14] = VAND(z[14], FP52_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP52_RADIX));
    z[15] = VAND(z[15], FP52_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP52_RADIX));
    z[16] = VAND(z[16], FP52_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP52_RADIX));
    z[17] = VAND(z[17], FP52_VEC_MASK);
    z[18] = VAND(z[18], FP52_VEC_MASK);

    u = VAND(z[1], FP52_VEC_MASK);
    z[3] = VMACLO(z[3], u, pc0);
    fp4_h = VMACHI(VZERO, u, pc0);
    z[4] = VADD(z[4], fp4_h);
    z[4] = VMACLO(z[4], u, pc1);
    fp4_h = VMACHI(VZERO, u, pc1);
    z[5] = VADD(z[5], fp4_h);
    z[5] = VMACLO(z[5], u, pc2);
    fp4_h = VMACHI(VZERO, u, pc2);
    z[6] = VADD(z[6], fp4_h);
    z[6] = VMACLO(z[6], u, pc3);
    fp4_h = VMACHI(VZERO, u, pc3);
    z[7] = VADD(z[7], fp4_h);
    z[7] = VMACLO(z[7], u, pc4);
    fp4_h = VMACHI(VZERO, u, pc4);
    z[8] = VADD(z[8], fp4_h);
    z[8] = VMACLO(z[8], u, pc5);
    fp4_h = VMACHI(VZERO, u, pc5);
    z[9] = VADD(z[9], fp4_h);
    z[9] = VMACLO(z[9], u, pc6);
    fp4_h = VMACHI(VZERO, u, pc6);
    z[10] = VADD(z[10], fp4_h);
    z[4] = VADD(z[4], VSHR(z[3], FP52_RADIX));
    z[3] = VAND(z[3], FP52_VEC_MASK);
    z[5] = VADD(z[5], VSHR(z[4], FP52_RADIX));
    z[4] = VAND(z[4], FP52_VEC_MASK);
    z[6] = VADD(z[6], VSHR(z[5], FP52_RADIX));
    z[5] = VAND(z[5], FP52_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP52_RADIX));
    z[6] = VAND(z[6], FP52_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP52_RADIX));
    z[7] = VAND(z[7], FP52_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP52_RADIX));
    z[8] = VAND(z[8], FP52_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP52_RADIX));
    z[9] = VAND(z[9], FP52_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP52_RADIX));
    z[10] = VAND(z[10], FP52_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP52_RADIX));
    z[11] = VAND(z[11], FP52_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP52_RADIX));
    z[12] = VAND(z[12], FP52_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP52_RADIX));
    z[13] = VAND(z[13], FP52_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP52_RADIX));
    z[14] = VAND(z[14], FP52_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP52_RADIX));
    z[15] = VAND(z[15], FP52_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP52_RADIX));
    z[16] = VAND(z[16], FP52_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP52_RADIX));
    z[17] = VAND(z[17], FP52_VEC_MASK);
    z[18] = VAND(z[18], FP52_VEC_MASK);

    u = VAND(z[2], FP52_VEC_MASK);
    z[4] = VMACLO(z[4], u, pc0);
    fp4_h = VMACHI(VZERO, u, pc0);
    z[5] = VADD(z[5], fp4_h);
    z[5] = VMACLO(z[5], u, pc1);
    fp4_h = VMACHI(VZERO, u, pc1);
    z[6] = VADD(z[6], fp4_h);
    z[6] = VMACLO(z[6], u, pc2);
    fp4_h = VMACHI(VZERO, u, pc2);
    z[7] = VADD(z[7], fp4_h);
    z[7] = VMACLO(z[7], u, pc3);
    fp4_h = VMACHI(VZERO, u, pc3);
    z[8] = VADD(z[8], fp4_h);
    z[8] = VMACLO(z[8], u, pc4);
    fp4_h = VMACHI(VZERO, u, pc4);
    z[9] = VADD(z[9], fp4_h);
    z[9] = VMACLO(z[9], u, pc5);
    fp4_h = VMACHI(VZERO, u, pc5);
    z[10] = VADD(z[10], fp4_h);
    z[10] = VMACLO(z[10], u, pc6);
    fp4_h = VMACHI(VZERO, u, pc6);
    z[11] = VADD(z[11], fp4_h);
    z[5] = VADD(z[5], VSHR(z[4], FP52_RADIX));
    z[4] = VAND(z[4], FP52_VEC_MASK);
    z[6] = VADD(z[6], VSHR(z[5], FP52_RADIX));
    z[5] = VAND(z[5], FP52_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP52_RADIX));
    z[6] = VAND(z[6], FP52_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP52_RADIX));
    z[7] = VAND(z[7], FP52_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP52_RADIX));
    z[8] = VAND(z[8], FP52_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP52_RADIX));
    z[9] = VAND(z[9], FP52_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP52_RADIX));
    z[10] = VAND(z[10], FP52_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP52_RADIX));
    z[11] = VAND(z[11], FP52_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP52_RADIX));
    z[12] = VAND(z[12], FP52_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP52_RADIX));
    z[13] = VAND(z[13], FP52_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP52_RADIX));
    z[14] = VAND(z[14], FP52_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP52_RADIX));
    z[15] = VAND(z[15], FP52_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP52_RADIX));
    z[16] = VAND(z[16], FP52_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP52_RADIX));
    z[17] = VAND(z[17], FP52_VEC_MASK);
    z[18] = VAND(z[18], FP52_VEC_MASK);

    u = VAND(z[3], FP52_VEC_MASK);
    z[5] = VMACLO(z[5], u, pc0);
    fp4_h = VMACHI(VZERO, u, pc0);
    z[6] = VADD(z[6], fp4_h);
    z[6] = VMACLO(z[6], u, pc1);
    fp4_h = VMACHI(VZERO, u, pc1);
    z[7] = VADD(z[7], fp4_h);
    z[7] = VMACLO(z[7], u, pc2);
    fp4_h = VMACHI(VZERO, u, pc2);
    z[8] = VADD(z[8], fp4_h);
    z[8] = VMACLO(z[8], u, pc3);
    fp4_h = VMACHI(VZERO, u, pc3);
    z[9] = VADD(z[9], fp4_h);
    z[9] = VMACLO(z[9], u, pc4);
    fp4_h = VMACHI(VZERO, u, pc4);
    z[10] = VADD(z[10], fp4_h);
    z[10] = VMACLO(z[10], u, pc5);
    fp4_h = VMACHI(VZERO, u, pc5);
    z[11] = VADD(z[11], fp4_h);
    z[11] = VMACLO(z[11], u, pc6);
    fp4_h = VMACHI(VZERO, u, pc6);
    z[12] = VADD(z[12], fp4_h);
    z[6] = VADD(z[6], VSHR(z[5], FP52_RADIX));
    z[5] = VAND(z[5], FP52_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP52_RADIX));
    z[6] = VAND(z[6], FP52_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP52_RADIX));
    z[7] = VAND(z[7], FP52_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP52_RADIX));
    z[8] = VAND(z[8], FP52_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP52_RADIX));
    z[9] = VAND(z[9], FP52_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP52_RADIX));
    z[10] = VAND(z[10], FP52_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP52_RADIX));
    z[11] = VAND(z[11], FP52_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP52_RADIX));
    z[12] = VAND(z[12], FP52_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP52_RADIX));
    z[13] = VAND(z[13], FP52_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP52_RADIX));
    z[14] = VAND(z[14], FP52_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP52_RADIX));
    z[15] = VAND(z[15], FP52_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP52_RADIX));
    z[16] = VAND(z[16], FP52_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP52_RADIX));
    z[17] = VAND(z[17], FP52_VEC_MASK);
    z[18] = VAND(z[18], FP52_VEC_MASK);

    u = VAND(z[4], FP52_VEC_MASK);
    z[6] = VMACLO(z[6], u, pc0);
    fp4_h = VMACHI(VZERO, u, pc0);
    z[7] = VADD(z[7], fp4_h);
    z[7] = VMACLO(z[7], u, pc1);
    fp4_h = VMACHI(VZERO, u, pc1);
    z[8] = VADD(z[8], fp4_h);
    z[8] = VMACLO(z[8], u, pc2);
    fp4_h = VMACHI(VZERO, u, pc2);
    z[9] = VADD(z[9], fp4_h);
    z[9] = VMACLO(z[9], u, pc3);
    fp4_h = VMACHI(VZERO, u, pc3);
    z[10] = VADD(z[10], fp4_h);
    z[10] = VMACLO(z[10], u, pc4);
    fp4_h = VMACHI(VZERO, u, pc4);
    z[11] = VADD(z[11], fp4_h);
    z[11] = VMACLO(z[11], u, pc5);
    fp4_h = VMACHI(VZERO, u, pc5);
    z[12] = VADD(z[12], fp4_h);
    z[12] = VMACLO(z[12], u, pc6);
    fp4_h = VMACHI(VZERO, u, pc6);
    z[13] = VADD(z[13], fp4_h);
    z[7] = VADD(z[7], VSHR(z[6], FP52_RADIX));
    z[6] = VAND(z[6], FP52_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP52_RADIX));
    z[7] = VAND(z[7], FP52_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP52_RADIX));
    z[8] = VAND(z[8], FP52_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP52_RADIX));
    z[9] = VAND(z[9], FP52_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP52_RADIX));
    z[10] = VAND(z[10], FP52_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP52_RADIX));
    z[11] = VAND(z[11], FP52_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP52_RADIX));
    z[12] = VAND(z[12], FP52_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP52_RADIX));
    z[13] = VAND(z[13], FP52_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP52_RADIX));
    z[14] = VAND(z[14], FP52_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP52_RADIX));
    z[15] = VAND(z[15], FP52_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP52_RADIX));
    z[16] = VAND(z[16], FP52_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP52_RADIX));
    z[17] = VAND(z[17], FP52_VEC_MASK);
    z[18] = VAND(z[18], FP52_VEC_MASK);

    u = VAND(z[5], FP52_VEC_MASK);
    z[7] = VMACLO(z[7], u, pc0);
    fp4_h = VMACHI(VZERO, u, pc0);
    z[8] = VADD(z[8], fp4_h);
    z[8] = VMACLO(z[8], u, pc1);
    fp4_h = VMACHI(VZERO, u, pc1);
    z[9] = VADD(z[9], fp4_h);
    z[9] = VMACLO(z[9], u, pc2);
    fp4_h = VMACHI(VZERO, u, pc2);
    z[10] = VADD(z[10], fp4_h);
    z[10] = VMACLO(z[10], u, pc3);
    fp4_h = VMACHI(VZERO, u, pc3);
    z[11] = VADD(z[11], fp4_h);
    z[11] = VMACLO(z[11], u, pc4);
    fp4_h = VMACHI(VZERO, u, pc4);
    z[12] = VADD(z[12], fp4_h);
    z[12] = VMACLO(z[12], u, pc5);
    fp4_h = VMACHI(VZERO, u, pc5);
    z[13] = VADD(z[13], fp4_h);
    z[13] = VMACLO(z[13], u, pc6);
    fp4_h = VMACHI(VZERO, u, pc6);
    z[14] = VADD(z[14], fp4_h);
    z[8] = VADD(z[8], VSHR(z[7], FP52_RADIX));
    z[7] = VAND(z[7], FP52_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP52_RADIX));
    z[8] = VAND(z[8], FP52_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP52_RADIX));
    z[9] = VAND(z[9], FP52_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP52_RADIX));
    z[10] = VAND(z[10], FP52_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP52_RADIX));
    z[11] = VAND(z[11], FP52_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP52_RADIX));
    z[12] = VAND(z[12], FP52_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP52_RADIX));
    z[13] = VAND(z[13], FP52_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP52_RADIX));
    z[14] = VAND(z[14], FP52_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP52_RADIX));
    z[15] = VAND(z[15], FP52_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP52_RADIX));
    z[16] = VAND(z[16], FP52_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP52_RADIX));
    z[17] = VAND(z[17], FP52_VEC_MASK);
    z[18] = VAND(z[18], FP52_VEC_MASK);

    u = VAND(z[6], FP52_VEC_MASK);
    z[8] = VMACLO(z[8], u, pc0);
    fp4_h = VMACHI(VZERO, u, pc0);
    z[9] = VADD(z[9], fp4_h);
    z[9] = VMACLO(z[9], u, pc1);
    fp4_h = VMACHI(VZERO, u, pc1);
    z[10] = VADD(z[10], fp4_h);
    z[10] = VMACLO(z[10], u, pc2);
    fp4_h = VMACHI(VZERO, u, pc2);
    z[11] = VADD(z[11], fp4_h);
    z[11] = VMACLO(z[11], u, pc3);
    fp4_h = VMACHI(VZERO, u, pc3);
    z[12] = VADD(z[12], fp4_h);
    z[12] = VMACLO(z[12], u, pc4);
    fp4_h = VMACHI(VZERO, u, pc4);
    z[13] = VADD(z[13], fp4_h);
    z[13] = VMACLO(z[13], u, pc5);
    fp4_h = VMACHI(VZERO, u, pc5);
    z[14] = VADD(z[14], fp4_h);
    z[14] = VMACLO(z[14], u, pc6);
    fp4_h = VMACHI(VZERO, u, pc6);
    z[15] = VADD(z[15], fp4_h);
    z[9] = VADD(z[9], VSHR(z[8], FP52_RADIX));
    z[8] = VAND(z[8], FP52_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP52_RADIX));
    z[9] = VAND(z[9], FP52_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP52_RADIX));
    z[10] = VAND(z[10], FP52_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP52_RADIX));
    z[11] = VAND(z[11], FP52_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP52_RADIX));
    z[12] = VAND(z[12], FP52_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP52_RADIX));
    z[13] = VAND(z[13], FP52_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP52_RADIX));
    z[14] = VAND(z[14], FP52_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP52_RADIX));
    z[15] = VAND(z[15], FP52_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP52_RADIX));
    z[16] = VAND(z[16], FP52_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP52_RADIX));
    z[17] = VAND(z[17], FP52_VEC_MASK);
    z[18] = VAND(z[18], FP52_VEC_MASK);

    u = VAND(z[7], FP52_VEC_MASK);
    z[9] = VMACLO(z[9], u, pc0);
    fp4_h = VMACHI(VZERO, u, pc0);
    z[10] = VADD(z[10], fp4_h);
    z[10] = VMACLO(z[10], u, pc1);
    fp4_h = VMACHI(VZERO, u, pc1);
    z[11] = VADD(z[11], fp4_h);
    z[11] = VMACLO(z[11], u, pc2);
    fp4_h = VMACHI(VZERO, u, pc2);
    z[12] = VADD(z[12], fp4_h);
    z[12] = VMACLO(z[12], u, pc3);
    fp4_h = VMACHI(VZERO, u, pc3);
    z[13] = VADD(z[13], fp4_h);
    z[13] = VMACLO(z[13], u, pc4);
    fp4_h = VMACHI(VZERO, u, pc4);
    z[14] = VADD(z[14], fp4_h);
    z[14] = VMACLO(z[14], u, pc5);
    fp4_h = VMACHI(VZERO, u, pc5);
    z[15] = VADD(z[15], fp4_h);
    z[15] = VMACLO(z[15], u, pc6);
    fp4_h = VMACHI(VZERO, u, pc6);
    z[16] = VADD(z[16], fp4_h);
    z[10] = VADD(z[10], VSHR(z[9], FP52_RADIX));
    z[9] = VAND(z[9], FP52_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP52_RADIX));
    z[10] = VAND(z[10], FP52_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP52_RADIX));
    z[11] = VAND(z[11], FP52_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP52_RADIX));
    z[12] = VAND(z[12], FP52_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP52_RADIX));
    z[13] = VAND(z[13], FP52_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP52_RADIX));
    z[14] = VAND(z[14], FP52_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP52_RADIX));
    z[15] = VAND(z[15], FP52_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP52_RADIX));
    z[16] = VAND(z[16], FP52_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP52_RADIX));
    z[17] = VAND(z[17], FP52_VEC_MASK);
    z[18] = VAND(z[18], FP52_VEC_MASK);

    u = VAND(z[8], FP52_VEC_MASK);
    z[10] = VMACLO(z[10], u, pc0);
    fp4_h = VMACHI(VZERO, u, pc0);
    z[11] = VADD(z[11], fp4_h);
    z[11] = VMACLO(z[11], u, pc1);
    fp4_h = VMACHI(VZERO, u, pc1);
    z[12] = VADD(z[12], fp4_h);
    z[12] = VMACLO(z[12], u, pc2);
    fp4_h = VMACHI(VZERO, u, pc2);
    z[13] = VADD(z[13], fp4_h);
    z[13] = VMACLO(z[13], u, pc3);
    fp4_h = VMACHI(VZERO, u, pc3);
    z[14] = VADD(z[14], fp4_h);
    z[14] = VMACLO(z[14], u, pc4);
    fp4_h = VMACHI(VZERO, u, pc4);
    z[15] = VADD(z[15], fp4_h);
    z[15] = VMACLO(z[15], u, pc5);
    fp4_h = VMACHI(VZERO, u, pc5);
    z[16] = VADD(z[16], fp4_h);
    z[16] = VMACLO(z[16], u, pc6);
    fp4_h = VMACHI(VZERO, u, pc6);
    z[17] = VADD(z[17], fp4_h);
    z[11] = VADD(z[11], VSHR(z[10], FP52_RADIX));
    z[10] = VAND(z[10], FP52_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP52_RADIX));
    z[11] = VAND(z[11], FP52_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP52_RADIX));
    z[12] = VAND(z[12], FP52_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP52_RADIX));
    z[13] = VAND(z[13], FP52_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP52_RADIX));
    z[14] = VAND(z[14], FP52_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP52_RADIX));
    z[15] = VAND(z[15], FP52_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP52_RADIX));
    z[16] = VAND(z[16], FP52_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP52_RADIX));
    z[17] = VAND(z[17], FP52_VEC_MASK);
    z[18] = VAND(z[18], FP52_VEC_MASK);

    r->zmm[0] = VMBLEND(MASK_HI, z[9], z[14]);
    r->zmm[1] = VMBLEND(MASK_HI, z[10], z[15]);
    r->zmm[2] = VMBLEND(MASK_HI, z[11], z[16]);
    r->zmm[3] = VMBLEND(MASK_HI, z[12], z[17]);
    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, z[13]);
    fp4_cond_sub_p(r, r);
}

static inline void
fp4_mont_mul(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
    __m512i z[19];

    fp4_mul_product(z, a, b);
    fp4_rdc_mont_fips_logical(r, z);
}

static inline void
fp4_montgomery_sqr(fp4_52 *r, const fp4_52 *a)
{
    __m512i z[19];

    fp4_sqr_product(z, a);
    fp4_rdc_mont_fips_logical(r, z);
}

/* ============================================================================
 * 4x2 Modular Addition
 * r = a + b mod p
 * ============================================================================ */

// r = a + b in the 4x2 RADIX-52 layout; caller applies modular correction.
static inline void
fp4_add_raw(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
    const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    __m512i t, c = VZERO;

    r->zmm[0] = VZERO;  r->zmm[1] = VZERO;  r->zmm[2] = VZERO;
    r->zmm[3] = VZERO;  r->zmm[4] = VZERO;

    // Add limbs 0..4 in even lanes.
    t = VMADD(VZERO, MASK_LO, a->zmm[0], b->zmm[0]);
    t = VMADD(t, MASK_LO, t, c);
    r->zmm[0] = VMAND(r->zmm[0], MASK_LO, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_LO, VSHR(t, FP52_RADIX));
    t = VMADD(VZERO, MASK_LO, a->zmm[1], b->zmm[1]);
    t = VMADD(t, MASK_LO, t, c);
    r->zmm[1] = VMAND(r->zmm[1], MASK_LO, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_LO, VSHR(t, FP52_RADIX));
    t = VMADD(VZERO, MASK_LO, a->zmm[2], b->zmm[2]);
    t = VMADD(t, MASK_LO, t, c);
    r->zmm[2] = VMAND(r->zmm[2], MASK_LO, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_LO, VSHR(t, FP52_RADIX));
    t = VMADD(VZERO, MASK_LO, a->zmm[3], b->zmm[3]);
    t = VMADD(t, MASK_LO, t, c);
    r->zmm[3] = VMAND(r->zmm[3], MASK_LO, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_LO, VSHR(t, FP52_RADIX));
    t = VMADD(VZERO, MASK_LO, a->zmm[4], b->zmm[4]);
    t = VMADD(t, MASK_LO, t, c);
    r->zmm[4] = VMAND(r->zmm[4], MASK_LO, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_LO, VSHR(t, FP52_RADIX));

    // Carry from limb4 to limb5 inside each 4x2 pair.
    c = VPERMV(pair_idx, c);

    // Add limbs 5..8 in odd lanes.
    t = VMADD(r->zmm[0], MASK_HI, a->zmm[0], b->zmm[0]);
    t = VMADD(t, MASK_HI, t, c);
    r->zmm[0] = VMAND(r->zmm[0], MASK_HI, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_HI, VSHR(t, FP52_RADIX));
    t = VMADD(r->zmm[1], MASK_HI, a->zmm[1], b->zmm[1]);
    t = VMADD(t, MASK_HI, t, c);
    r->zmm[1] = VMAND(r->zmm[1], MASK_HI, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_HI, VSHR(t, FP52_RADIX));
    t = VMADD(r->zmm[2], MASK_HI, a->zmm[2], b->zmm[2]);
    t = VMADD(t, MASK_HI, t, c);
    r->zmm[2] = VMAND(r->zmm[2], MASK_HI, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_HI, VSHR(t, FP52_RADIX));
    t = VMADD(r->zmm[3], MASK_HI, a->zmm[3], b->zmm[3]);
    t = VMADD(t, MASK_HI, t, c);
    r->zmm[3] = VMAND(r->zmm[3], MASK_HI, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_HI, VSHR(t, FP52_RADIX));

    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);
}

// r = a + b mod p  (assumes a,b in [0,p), so sum < 2p and one conditional subtract suffices)
static inline void
fp4_add_mod(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
    if (r == a || r == b) {
        fp4_52 a_copy = *a;
        fp4_52 b_copy = *b;
        fp4_add_raw(r, &a_copy, &b_copy);
    } else {
        fp4_add_raw(r, a, b);
    }
    fp4_cond_sub_p(r, r);
}
// r = a - b modulo 2^(52*9); return borrow mask expanded to each 4x2 pair.
static inline __mmask8
fp4_sub_raw(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
    const __m512i one = VSET1(1);
    const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    __m512i t, s, c = VZERO;

    r->zmm[0] = VZERO;  r->zmm[1] = VZERO;  r->zmm[2] = VZERO;
    r->zmm[3] = VZERO;  r->zmm[4] = VZERO;

    // Subtract limbs 0..4 in even lanes.
    t = VMSUB(VZERO, MASK_LO, a->zmm[0], b->zmm[0]);
    t = VMSUB(t, MASK_LO, t, c);
    r->zmm[0] = VMAND(r->zmm[0], MASK_LO, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[1], b->zmm[1]);
    t = VMSUB(t, MASK_LO, t, c);
    r->zmm[1] = VMAND(r->zmm[1], MASK_LO, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[2], b->zmm[2]);
    t = VMSUB(t, MASK_LO, t, c);
    r->zmm[2] = VMAND(r->zmm[2], MASK_LO, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[3], b->zmm[3]);
    t = VMSUB(t, MASK_LO, t, c);
    r->zmm[3] = VMAND(r->zmm[3], MASK_LO, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[4], b->zmm[4]);
    t = VMSUB(t, MASK_LO, t, c);
    r->zmm[4] = VMAND(r->zmm[4], MASK_LO, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);

    // Carry the borrow from limb4 to limb5 inside each 4x2 pair.
    c = VPERMV(pair_idx, c);

    // Subtract limbs 5..8 in odd lanes.
    t = VMSUB(r->zmm[0], MASK_HI, a->zmm[0], b->zmm[0]);
    t = VMSUB(t, MASK_HI, t, c);
    r->zmm[0] = VMAND(r->zmm[0], MASK_HI, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);
    t = VMSUB(r->zmm[1], MASK_HI, a->zmm[1], b->zmm[1]);
    t = VMSUB(t, MASK_HI, t, c);
    r->zmm[1] = VMAND(r->zmm[1], MASK_HI, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);
    t = VMSUB(r->zmm[2], MASK_HI, a->zmm[2], b->zmm[2]);
    t = VMSUB(t, MASK_HI, t, c);
    r->zmm[2] = VMAND(r->zmm[2], MASK_HI, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);
    t = VMSUB(r->zmm[3], MASK_HI, a->zmm[3], b->zmm[3]);
    t = VMSUB(t, MASK_HI, t, c);
    r->zmm[3] = VMAND(r->zmm[3], MASK_HI, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);

    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);

    const __mmask8 m_hi = _mm512_test_epi64_mask(c, one);
    return (m_hi | (m_hi >> 1));
}

// r += p on lanes selected by add_mask_pair (constant-time)
static inline void
fp4_cond_add_p(fp4_52 *r, __mmask8 add_mask_pair)
{
    fp4_52 p;
    const __mmask8 k_lo = add_mask_pair & MASK_LO;
    const __mmask8 k_hi = add_mask_pair & MASK_HI;
    const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    __m512i t, c = VZERO;

    fp4_load_scalar(&p, P52);

    // Add p over limbs 0..4 in even lanes selected by k_lo.
    t = VMADD(r->zmm[0], k_lo, r->zmm[0], p.zmm[0]);
    t = VMADD(t, k_lo, t, c);
    r->zmm[0] = VMAND(r->zmm[0], k_lo, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_lo, VSHR(t, FP52_RADIX));
    t = VMADD(r->zmm[1], k_lo, r->zmm[1], p.zmm[1]);
    t = VMADD(t, k_lo, t, c);
    r->zmm[1] = VMAND(r->zmm[1], k_lo, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_lo, VSHR(t, FP52_RADIX));
    t = VMADD(r->zmm[2], k_lo, r->zmm[2], p.zmm[2]);
    t = VMADD(t, k_lo, t, c);
    r->zmm[2] = VMAND(r->zmm[2], k_lo, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_lo, VSHR(t, FP52_RADIX));
    t = VMADD(r->zmm[3], k_lo, r->zmm[3], p.zmm[3]);
    t = VMADD(t, k_lo, t, c);
    r->zmm[3] = VMAND(r->zmm[3], k_lo, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_lo, VSHR(t, FP52_RADIX));
    t = VMADD(r->zmm[4], k_lo, r->zmm[4], p.zmm[4]);
    t = VMADD(t, k_lo, t, c);
    r->zmm[4] = VMAND(r->zmm[4], k_lo, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_lo, VSHR(t, FP52_RADIX));

    // Carry from limb4 to limb5 inside each selected 4x2 pair.
    c = VPERMV(pair_idx, c);

    // Add p over limbs 5..8 in odd lanes selected by k_hi.
    t = VMADD(r->zmm[0], k_hi, r->zmm[0], p.zmm[0]);
    t = VMADD(t, k_hi, t, c);
    r->zmm[0] = VMAND(r->zmm[0], k_hi, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_hi, VSHR(t, FP52_RADIX));
    t = VMADD(r->zmm[1], k_hi, r->zmm[1], p.zmm[1]);
    t = VMADD(t, k_hi, t, c);
    r->zmm[1] = VMAND(r->zmm[1], k_hi, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_hi, VSHR(t, FP52_RADIX));
    t = VMADD(r->zmm[2], k_hi, r->zmm[2], p.zmm[2]);
    t = VMADD(t, k_hi, t, c);
    r->zmm[2] = VMAND(r->zmm[2], k_hi, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_hi, VSHR(t, FP52_RADIX));
    t = VMADD(r->zmm[3], k_hi, r->zmm[3], p.zmm[3]);
    t = VMADD(t, k_hi, t, c);
    r->zmm[3] = VMAND(r->zmm[3], k_hi, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_hi, VSHR(t, FP52_RADIX));

    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);
}

// r = a - b mod p
static inline void
fp4_sub_mod(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
    if (r == a || r == b) {
        fp4_52 a_copy = *a;
        fp4_52 b_copy = *b;
        __mmask8 borrow_pair = fp4_sub_raw(r, &a_copy, &b_copy);
        fp4_cond_add_p(r, borrow_pair);
        return;
    }

    __mmask8 borrow_pair = fp4_sub_raw(r, a, b);  // borrow_pair==1 on (lo,hi) if a<b
    fp4_cond_add_p(r, borrow_pair);               // if a<b, add p
}

static void
fp4_to_mont(fp4_52 *r, const fp4_52 *a)
{
    fp4_52 r2;

    fp4_load_scalar(&r2, R2_52);
    fp4_mont_mul(r, a, &r2);
}

static inline void
fp4_from_mont(fp4_52 *r, const fp4_52 *a)
{
    fp4_52 one;

    fp4_load_scalar(&one, ONE_52);
    fp4_mont_mul(r, a, &one);
}
#endif // FP431_VEC_H
