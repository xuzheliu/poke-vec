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

// 4x1x2 way fp2 add/sub/mul/sqr
void fp2_add_4x1x2w(vfp2_4t *r, const vfp2_4t *a, const vfp2_4t *b);
void fp2_sub_4x1x2w(vfp2_4t *r, const vfp2_4t *a, const vfp2_4t *b);
void fp2_mul_4x1x2w(vfp2_4t *r, const vfp2_4t *a, const vfp2_4t *b);
void fp2_sqr_4x1x2w(vfp2_4t *r, const vfp2_4t *a);

// 4x2x1 way fp2 add/sub/mul/sqr
void fp2_add_4x2x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sub_4x2x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_mul_4x2x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sqr_4x2x1w(fp8_52 *r, const fp8_52 *a);

// 2x4x1 way fp2 add/sub/mul/sqr
void fp2_add_2x4x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sub_2x4x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_mul_2x4x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sqr_2x4x1w(fp8_52 *r, const fp8_52 *a);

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

/* 把一个64bit的整数复制到8个lane中*/
static  __m512i fp_broadcast_u64(uint64_t c) {
    return _mm512_set1_epi64((long long)c);
}
/* 将一个9个limb的标量 放到向量的第一个lane */
static void fp8_load_scalar(fp8_52 *r, const uint64_t a[FP52_LIMBS]) {
    for (int i = 0; i < FP52_LIMBS; i++)
        r->limb[i] = _mm512_set1_epi64((long long)a[i]);  
}

// 将8个独立的 fp_t 打包到一个 fp8_52 中 //
static void fp8_pack_8elements(fp8_52 *r, const fp52_t arr[8]) {
    for (int i = 0; i < FP52_LIMBS; i++) {
        // 将第i个limb的8个值打包到一个 __m512i 中，并掩码到52位 //
        r->limb[i] = _mm512_setr_epi64(
            (long long)(arr[0][i] & FP52_MASK),  /* lane 0 */
            (long long)(arr[1][i] & FP52_MASK),  /* lane 1 */
            (long long)(arr[2][i] & FP52_MASK),  /* lane 2 */
            (long long)(arr[3][i] & FP52_MASK),  /* lane 3 */
            (long long)(arr[4][i] & FP52_MASK),  /* lane 4 */
            (long long)(arr[5][i] & FP52_MASK),  /* lane 5 */
            (long long)(arr[6][i] & FP52_MASK),  /* lane 6 */
            (long long)(arr[7][i] & FP52_MASK)   /* lane 7 */
        );
    }
}

// 将一个 fp8_52 解包到8个独立的 fp_t 中 (SoA -> AoS 转换) //
static void fp8_unpack_8elements(fp52_t arr[8], const fp8_52 *a) {
    // 临时存储，用于从 __m512i 中提取数据 //
    uint64_t temp[8];
    
    for (int i = 0; i < FP52_LIMBS; i++) {
        // 将 __m512i 存储到临时数组 //
        _mm512_storeu_si512((__m512i*)temp, a->limb[i]);
        
        // 分发到8个独立元素，并掩码到52位以清除高位垃圾数据 //
        for (int j = 0; j < 8; j++) {
            arr[j][i] = temp[j];// & FP52_MASK;
        }
    }
}
/* r = a + b  结果放在(0,2p)*/
static inline void mp8_add(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    __m512i mask = _mm512_set1_epi64((long long)FP52_MASK);
    __m512i carry = _mm512_setzero_si512();

    for (int i = 0; i < FP52_LIMBS; i++) {
        // lane-wise 的加法
        __m512i t = _mm512_add_epi64(a->limb[i], b->limb[i]);
        t = _mm512_add_epi64(t, carry);
        r->limb[i] = _mm512_and_si512(t, mask);
        // 右移高位用0填充 取高52位
        carry = _mm512_srli_epi64(t, FP52_RADIX);
    }
    
    
}

/* r = a - p if a >= p */
static inline void fp8_cond_sub_p(fp8_52 *r, const fp8_52 *a) {
    __m512i borrow = FP52_ZERO, tmp[FP52_LIMBS];
    // 先执行a-p
    for (int i = 0; i < FP52_LIMBS; i++) {
        __m512i pi = fp_broadcast_u64(P52[i]);
      
        __m512i t  = _mm512_sub_epi64(_mm512_sub_epi64(a->limb[i], pi), borrow);  // t的结果如果下溢则最高位为1 够减则最高位为0 
        
        
        __m512i sign = _mm512_srai_epi64(t, 63);  // 对每个lane执行右移 高位用符号位填充 算术右移 正数用0填充 负数用1填充 得到64位掩码 全为1则为负 全为0则为正                
        
        borrow = _mm512_and_si512(sign, _mm512_set1_epi64(1));    // 按位与 先将1广播到8lane中，最后与全0掩码或者全1掩码按位与，返回64位0或1的掩码 且有8个lane
        tmp[i] = t;
    }
    __mmask8 no_borrow = _mm512_cmpeq_epi64_mask(borrow, FP52_ZERO);// 对八个lane分别比较 返回一个8个lane的64位掩码 对应8个lane的比较结果 borrow ==0  no_borrow == 1 说明没有借位
    for (int i = 0; i < FP52_LIMBS; i++) {
        
        __m512i sel = _mm512_mask_blend_epi64(no_borrow, a->limb[i], tmp[i]); // 根据no_borrow掩码选择tmp[i]或a->limb[i] 常数时间选择 掩码为1选择第三个变量
       
        r->limb[i] = _mm512_and_si512(sel, FP52_VEC_MASK);  // 按位与取低52位
    }
}

/* a + b mod p */
static inline void fp8_add_mod(fp8_52 *r, const fp8_52 *a, const fp8_52 *b) {
    mp8_add(r, a, b);
    fp8_cond_sub_p(r, r);
}

/* a - b (lazy)  结果放在[0,2p] 连续用会有问题*/
static inline void fp8_sub_raw(fp8_52 *r, const fp8_52 *a, const fp8_52 *b) {
    // 先计算 a + p
    __m512i carry = FP52_ZERO;
    for (int i = 0; i < FP52_LIMBS; i++) {
        __m512i pi = fp_broadcast_u64(P52[i]);
        __m512i t = _mm512_add_epi64(_mm512_add_epi64(a->limb[i], pi), carry);
        r->limb[i] = _mm512_and_si512(t, FP52_VEC_MASK);
        carry = _mm512_srli_epi64(t, FP52_RADIX);
    }
    
    // 再减去 b
    __m512i borrow = FP52_ZERO;
    for (int i = 0; i < FP52_LIMBS; i++) {
        __m512i t = _mm512_sub_epi64(_mm512_sub_epi64(r->limb[i], b->limb[i]), borrow);
        // 得到t的符号位
        __m512i sign = _mm512_srai_epi64(t, 63);
        // 根据符号位判断是否借位 全为1则借位
        borrow = _mm512_and_si512(sign, _mm512_set1_epi64(1));
        r->limb[i] = _mm512_and_si512(t, FP52_VEC_MASK);
    }
    // 结果在 [0, 2p)，不需要立即归约！
    // borrow 应该总是 0（因为 a+p >= b，假设 a,b ∈ [0, p)）
}

/* a - b mod p */
static inline void fp8_sub_mod(fp8_52 *r, const fp8_52 *a, const fp8_52 *b) {
    fp8_sub_raw(r, a, b);
    fp8_cond_sub_p(r, r);  
}

#ifndef CIOS
#define CIOS 1
#endif

#ifndef FIOS
#define FIOS 2
#endif

#ifndef FIPS
#define FIPS 3
#endif

#ifndef FP8_MONTGOMERY_MUL_IMPL
#define FP8_MONTGOMERY_MUL_IMPL FIPS
#endif

#ifndef FP8_MONTGOMERY_MUL_LAZY_OUTPUT
#define FP8_MONTGOMERY_MUL_LAZY_OUTPUT 0
#endif

#ifndef FP4_MONTGOMERY_MUL_IMPL_CIOS
#define FP4_MONTGOMERY_MUL_IMPL_CIOS 1
#endif

#ifndef FP4_MONTGOMERY_MUL_IMPL_FIPS
#define FP4_MONTGOMERY_MUL_IMPL_FIPS 2
#endif

#ifndef FP4_MONTGOMERY_MUL_IMPL
#define FP4_MONTGOMERY_MUL_IMPL FP4_MONTGOMERY_MUL_IMPL_FIPS
#endif

// Montgomery multiplication: r = a * b * R^{-1} mod p 输入的a,b在mont域中 当前的输出在[0,p]
static  void fp8_montgomery_mul_cios(fp8_52 *r, const fp8_52 *a, const fp8_52 *b) {
    __m512i t[FP52_LIMBS + 1];
    #pragma unroll
    for (int k = 0; k < FP52_LIMBS + 1; k++) t[k] = FP52_ZERO;

    for (int i = 0; i < FP52_LIMBS; i++) {
        __m512i carry = FP52_ZERO;
        //逐个limb 计算t_i[j]=t_i-1[j]+a[j]*b[i] j为limb个数
        for (int j = 0; j < FP52_LIMBS; j++) {
            // IFMA 指令集的乘加
            __m512i acc = _mm512_madd52lo_epu64(t[j], a->limb[j], b->limb[i]);
            __m512i hi  = _mm512_madd52hi_epu64(FP52_ZERO, a->limb[j], b->limb[i]);


            /* 是否可以不立即处理进位？ */
            acc = _mm512_add_epi64(acc, carry);
            t[j] = _mm512_and_si512(acc, FP52_VEC_MASK);
            carry = _mm512_add_epi64(hi, _mm512_srli_epi64(acc, FP52_RADIX));
        }
        // 这里的t的设置多一位
        t[FP52_LIMBS] = _mm512_add_epi64(t[FP52_LIMBS], carry);

        // Montgomery step
        /* m = t0 * ninv mod B */
        __m512i m = _mm512_and_si512(t[0], FP52_VEC_MASK);
        carry = FP52_ZERO;
        /* t = t + mp */
        for (int j = 0; j < FP52_LIMBS; j++) {

            // IFMA 指令集的乘加
            __m512i acc = _mm512_madd52lo_epu64(t[j], m, fp_broadcast_u64(P52[j]));
            __m512i hi  = _mm512_madd52hi_epu64(FP52_ZERO, m, fp_broadcast_u64(P52[j]));

            acc = _mm512_add_epi64(acc, carry);
            /* 取低52位 modβ下的值 */
            t[j] = _mm512_and_si512(acc, FP52_VEC_MASK);
            /* 得到进位值 hi是mp的高52位 与t+mp+carry的进位值加和 */
            carry = _mm512_add_epi64(hi, _mm512_srli_epi64(acc, FP52_RADIX));
        }
        t[FP52_LIMBS] = _mm512_add_epi64(t[FP52_LIMBS], carry);

        /* t = t[0] + t[1]×β + t[2]×β² + ... + t[9]×β⁹ 除以β 这里的t[0]=0  */
        for (int k = 0; k < FP52_LIMBS; k++) t[k] = t[k + 1];
        t[FP52_LIMBS] = FP52_ZERO;
    }
    // 得到的ab*R 落在（0，2p） 最后的规约可以舍去把结果保持在[0,2P]//
    for (int i = 0; i < FP52_LIMBS; i++) r->limb[i] = t[i];
    /* 立即归约 */
#if !FP8_MONTGOMERY_MUL_LAZY_OUTPUT
    fp8_cond_sub_p(r, r);
#endif
}

static  void fp8_montgomery_mul_fios(fp8_52 *r, const fp8_52 *a, const fp8_52 *b) {
    __m512i t[FP52_LIMBS + 1];
    #pragma unroll
    for (int k = 0; k < FP52_LIMBS + 1; k++) t[k] = FP52_ZERO;

    const __m512i p0 = fp_broadcast_u64(P52[0]);

    for (int i = 0; i < FP52_LIMBS; i++) {
        __m512i bi = b->limb[i];

        __m512i acc0 = _mm512_madd52lo_epu64(t[0], a->limb[0], bi);
        __m512i m = _mm512_and_si512(acc0, FP52_VEC_MASK);

        acc0 = _mm512_madd52lo_epu64(acc0, m, p0);

        __m512i carry = _mm512_madd52hi_epu64(FP52_ZERO, a->limb[0], bi);
        carry = _mm512_add_epi64(carry, _mm512_madd52hi_epu64(FP52_ZERO, m, p0));
        carry = _mm512_add_epi64(carry, _mm512_srli_epi64(acc0, FP52_RADIX));

        for (int j = 1; j < FP52_LIMBS; j++) {
            __m512i pj = fp_broadcast_u64(P52[j]);

            __m512i acc = _mm512_madd52lo_epu64(t[j], a->limb[j], bi);
            acc = _mm512_madd52lo_epu64(acc, m, pj);
            acc = _mm512_add_epi64(acc, carry);

            t[j - 1] = _mm512_and_si512(acc, FP52_VEC_MASK);

            __m512i hi_ab = _mm512_madd52hi_epu64(FP52_ZERO, a->limb[j], bi);
            __m512i hi_mp = _mm512_madd52hi_epu64(FP52_ZERO, m, pj);
            carry = _mm512_add_epi64(hi_ab, hi_mp);
            carry = _mm512_add_epi64(carry, _mm512_srli_epi64(acc, FP52_RADIX));
        }

        t[FP52_LIMBS - 1] = _mm512_add_epi64(t[FP52_LIMBS], carry);
        t[FP52_LIMBS] = FP52_ZERO;
    }

    for (int i = 0; i < FP52_LIMBS; i++) r->limb[i] = t[i];
#if !FP8_MONTGOMERY_MUL_LAZY_OUTPUT
    fp8_cond_sub_p(r, r);
#endif
}

static void
fp8_montgomery_mul_fips(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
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

#define FP8_MACC52(ZL, ZH, X, Y) \
    do {                         \
        ZL = VMACLO(ZL, X, Y);   \
        ZH = VMACHI(ZH, X, Y);   \
    } while (0)

#define FP8_CARRY52(ZL, ZH)                   \
    do {                                      \
        ZH = VADD(ZH, VSHR(ZL, FP52_RADIX)); \
        ZL = VAND(ZL, FP52_VEC_MASK);        \
    } while (0)

#define FP8_REDC_POKE(U, Z2, Z3, Z4, Z5, Z6, Z7, Z8, Z9) \
    do {                                                 \
        FP8_MACC52(Z2, Z3, U, pc0);                      \
        FP8_MACC52(Z3, Z4, U, pc1);                      \
        FP8_MACC52(Z4, Z5, U, pc2);                      \
        FP8_MACC52(Z5, Z6, U, pc3);                      \
        FP8_MACC52(Z6, Z7, U, pc4);                      \
        FP8_MACC52(Z7, Z8, U, pc5);                      \
        FP8_MACC52(Z8, Z9, U, pc6);                      \
    } while (0)

#define FP8_CARRY_FROM_2()                     \
    do {                                       \
        FP8_CARRY52(z2, z3);                   \
        FP8_CARRY52(z3, z4);                   \
        FP8_CARRY52(z4, z5);                   \
        FP8_CARRY52(z5, z6);                   \
        FP8_CARRY52(z6, z7);                   \
        FP8_CARRY52(z7, z8);                   \
        FP8_CARRY52(z8, z9);                   \
        FP8_CARRY52(z9, z10);                  \
        FP8_CARRY52(z10, z11);                 \
        FP8_CARRY52(z11, z12);                 \
        FP8_CARRY52(z12, z13);                 \
        FP8_CARRY52(z13, z14);                 \
        FP8_CARRY52(z14, z15);                 \
        FP8_CARRY52(z15, z16);                 \
        FP8_CARRY52(z16, z17);                 \
        FP8_CARRY52(z17, z18);                 \
    } while (0)

#define FP8_CARRY_FROM_3()                     \
    do {                                       \
        FP8_CARRY52(z3, z4);                   \
        FP8_CARRY52(z4, z5);                   \
        FP8_CARRY52(z5, z6);                   \
        FP8_CARRY52(z6, z7);                   \
        FP8_CARRY52(z7, z8);                   \
        FP8_CARRY52(z8, z9);                   \
        FP8_CARRY52(z9, z10);                  \
        FP8_CARRY52(z10, z11);                 \
        FP8_CARRY52(z11, z12);                 \
        FP8_CARRY52(z12, z13);                 \
        FP8_CARRY52(z13, z14);                 \
        FP8_CARRY52(z14, z15);                 \
        FP8_CARRY52(z15, z16);                 \
        FP8_CARRY52(z16, z17);                 \
        FP8_CARRY52(z17, z18);                 \
    } while (0)

#define FP8_CARRY_FROM_4()                     \
    do {                                       \
        FP8_CARRY52(z4, z5);                   \
        FP8_CARRY52(z5, z6);                   \
        FP8_CARRY52(z6, z7);                   \
        FP8_CARRY52(z7, z8);                   \
        FP8_CARRY52(z8, z9);                   \
        FP8_CARRY52(z9, z10);                  \
        FP8_CARRY52(z10, z11);                 \
        FP8_CARRY52(z11, z12);                 \
        FP8_CARRY52(z12, z13);                 \
        FP8_CARRY52(z13, z14);                 \
        FP8_CARRY52(z14, z15);                 \
        FP8_CARRY52(z15, z16);                 \
        FP8_CARRY52(z16, z17);                 \
        FP8_CARRY52(z17, z18);                 \
    } while (0)

#define FP8_CARRY_FROM_5()                     \
    do {                                       \
        FP8_CARRY52(z5, z6);                   \
        FP8_CARRY52(z6, z7);                   \
        FP8_CARRY52(z7, z8);                   \
        FP8_CARRY52(z8, z9);                   \
        FP8_CARRY52(z9, z10);                  \
        FP8_CARRY52(z10, z11);                 \
        FP8_CARRY52(z11, z12);                 \
        FP8_CARRY52(z12, z13);                 \
        FP8_CARRY52(z13, z14);                 \
        FP8_CARRY52(z14, z15);                 \
        FP8_CARRY52(z15, z16);                 \
        FP8_CARRY52(z16, z17);                 \
        FP8_CARRY52(z17, z18);                 \
    } while (0)

#define FP8_CARRY_FROM_6()                     \
    do {                                       \
        FP8_CARRY52(z6, z7);                   \
        FP8_CARRY52(z7, z8);                   \
        FP8_CARRY52(z8, z9);                   \
        FP8_CARRY52(z9, z10);                  \
        FP8_CARRY52(z10, z11);                 \
        FP8_CARRY52(z11, z12);                 \
        FP8_CARRY52(z12, z13);                 \
        FP8_CARRY52(z13, z14);                 \
        FP8_CARRY52(z14, z15);                 \
        FP8_CARRY52(z15, z16);                 \
        FP8_CARRY52(z16, z17);                 \
        FP8_CARRY52(z17, z18);                 \
    } while (0)

#define FP8_CARRY_FROM_7()                     \
    do {                                       \
        FP8_CARRY52(z7, z8);                   \
        FP8_CARRY52(z8, z9);                   \
        FP8_CARRY52(z9, z10);                  \
        FP8_CARRY52(z10, z11);                 \
        FP8_CARRY52(z11, z12);                 \
        FP8_CARRY52(z12, z13);                 \
        FP8_CARRY52(z13, z14);                 \
        FP8_CARRY52(z14, z15);                 \
        FP8_CARRY52(z15, z16);                 \
        FP8_CARRY52(z16, z17);                 \
        FP8_CARRY52(z17, z18);                 \
    } while (0)

#define FP8_CARRY_FROM_8()                     \
    do {                                       \
        FP8_CARRY52(z8, z9);                   \
        FP8_CARRY52(z9, z10);                  \
        FP8_CARRY52(z10, z11);                 \
        FP8_CARRY52(z11, z12);                 \
        FP8_CARRY52(z12, z13);                 \
        FP8_CARRY52(z13, z14);                 \
        FP8_CARRY52(z14, z15);                 \
        FP8_CARRY52(z15, z16);                 \
        FP8_CARRY52(z16, z17);                 \
        FP8_CARRY52(z17, z18);                 \
    } while (0)

#define FP8_CARRY_FROM_9()                     \
    do {                                       \
        FP8_CARRY52(z9, z10);                  \
        FP8_CARRY52(z10, z11);                 \
        FP8_CARRY52(z11, z12);                 \
        FP8_CARRY52(z12, z13);                 \
        FP8_CARRY52(z13, z14);                 \
        FP8_CARRY52(z14, z15);                 \
        FP8_CARRY52(z15, z16);                 \
        FP8_CARRY52(z16, z17);                 \
        FP8_CARRY52(z17, z18);                 \
    } while (0)

#define FP8_CARRY_FROM_10()                    \
    do {                                       \
        FP8_CARRY52(z10, z11);                 \
        FP8_CARRY52(z11, z12);                 \
        FP8_CARRY52(z12, z13);                 \
        FP8_CARRY52(z13, z14);                 \
        FP8_CARRY52(z14, z15);                 \
        FP8_CARRY52(z15, z16);                 \
        FP8_CARRY52(z16, z17);                 \
        FP8_CARRY52(z17, z18);                 \
    } while (0)

    /* Schoolbook product, grouped by output limb. */
    FP8_MACC52(z0, z1, a0, b0);

    FP8_MACC52(z1, z2, a0, b1);
    FP8_MACC52(z1, z2, a1, b0);

    FP8_MACC52(z2, z3, a0, b2);
    FP8_MACC52(z2, z3, a1, b1);
    FP8_MACC52(z2, z3, a2, b0);

    FP8_MACC52(z3, z4, a0, b3);
    FP8_MACC52(z3, z4, a1, b2);
    FP8_MACC52(z3, z4, a2, b1);
    FP8_MACC52(z3, z4, a3, b0);

    FP8_MACC52(z4, z5, a0, b4);
    FP8_MACC52(z4, z5, a1, b3);
    FP8_MACC52(z4, z5, a2, b2);
    FP8_MACC52(z4, z5, a3, b1);
    FP8_MACC52(z4, z5, a4, b0);

    FP8_MACC52(z5, z6, a0, b5);
    FP8_MACC52(z5, z6, a1, b4);
    FP8_MACC52(z5, z6, a2, b3);
    FP8_MACC52(z5, z6, a3, b2);
    FP8_MACC52(z5, z6, a4, b1);
    FP8_MACC52(z5, z6, a5, b0);

    FP8_MACC52(z6, z7, a0, b6);
    FP8_MACC52(z6, z7, a1, b5);
    FP8_MACC52(z6, z7, a2, b4);
    FP8_MACC52(z6, z7, a3, b3);
    FP8_MACC52(z6, z7, a4, b2);
    FP8_MACC52(z6, z7, a5, b1);
    FP8_MACC52(z6, z7, a6, b0);

    FP8_MACC52(z7, z8, a0, b7);
    FP8_MACC52(z7, z8, a1, b6);
    FP8_MACC52(z7, z8, a2, b5);
    FP8_MACC52(z7, z8, a3, b4);
    FP8_MACC52(z7, z8, a4, b3);
    FP8_MACC52(z7, z8, a5, b2);
    FP8_MACC52(z7, z8, a6, b1);
    FP8_MACC52(z7, z8, a7, b0);

    FP8_MACC52(z8, z9, a0, b8);
    FP8_MACC52(z8, z9, a1, b7);
    FP8_MACC52(z8, z9, a2, b6);
    FP8_MACC52(z8, z9, a3, b5);
    FP8_MACC52(z8, z9, a4, b4);
    FP8_MACC52(z8, z9, a5, b3);
    FP8_MACC52(z8, z9, a6, b2);
    FP8_MACC52(z8, z9, a7, b1);
    FP8_MACC52(z8, z9, a8, b0);

    FP8_MACC52(z9, z10, a1, b8);
    FP8_MACC52(z9, z10, a2, b7);
    FP8_MACC52(z9, z10, a3, b6);
    FP8_MACC52(z9, z10, a4, b5);
    FP8_MACC52(z9, z10, a5, b4);
    FP8_MACC52(z9, z10, a6, b3);
    FP8_MACC52(z9, z10, a7, b2);
    FP8_MACC52(z9, z10, a8, b1);

    FP8_MACC52(z10, z11, a2, b8);
    FP8_MACC52(z10, z11, a3, b7);
    FP8_MACC52(z10, z11, a4, b6);
    FP8_MACC52(z10, z11, a5, b5);
    FP8_MACC52(z10, z11, a6, b4);
    FP8_MACC52(z10, z11, a7, b3);
    FP8_MACC52(z10, z11, a8, b2);

    FP8_MACC52(z11, z12, a3, b8);
    FP8_MACC52(z11, z12, a4, b7);
    FP8_MACC52(z11, z12, a5, b6);
    FP8_MACC52(z11, z12, a6, b5);
    FP8_MACC52(z11, z12, a7, b4);
    FP8_MACC52(z11, z12, a8, b3);

    FP8_MACC52(z12, z13, a4, b8);
    FP8_MACC52(z12, z13, a5, b7);
    FP8_MACC52(z12, z13, a6, b6);
    FP8_MACC52(z12, z13, a7, b5);
    FP8_MACC52(z12, z13, a8, b4);

    FP8_MACC52(z13, z14, a5, b8);
    FP8_MACC52(z13, z14, a6, b7);
    FP8_MACC52(z13, z14, a7, b6);
    FP8_MACC52(z13, z14, a8, b5);

    FP8_MACC52(z14, z15, a6, b8);
    FP8_MACC52(z14, z15, a7, b7);
    FP8_MACC52(z14, z15, a8, b6);

    FP8_MACC52(z15, z16, a7, b8);
    FP8_MACC52(z15, z16, a8, b7);

    FP8_MACC52(z16, z17, a8, b8);

    /* Normalize the 18-limb product before the Montgomery folds. */
    FP8_CARRY52(z0, z1);
    FP8_CARRY52(z1, z2);
    FP8_CARRY52(z2, z3);
    FP8_CARRY52(z3, z4);
    FP8_CARRY52(z4, z5);
    FP8_CARRY52(z5, z6);
    FP8_CARRY52(z6, z7);
    FP8_CARRY52(z7, z8);
    FP8_CARRY52(z8, z9);
    FP8_CARRY52(z9, z10);
    FP8_CARRY52(z10, z11);
    FP8_CARRY52(z11, z12);
    FP8_CARRY52(z12, z13);
    FP8_CARRY52(z13, z14);
    FP8_CARRY52(z14, z15);
    FP8_CARRY52(z15, z16);
    FP8_CARRY52(z16, z17);
    FP8_CARRY52(z17, z18);

    /* Nine Montgomery folds; p0 = -1 mod 2^52, so u is the active low limb. */
    u = z0;
    FP8_REDC_POKE(u, z2, z3, z4, z5, z6, z7, z8, z9);
    FP8_CARRY_FROM_2();

    u = z1;
    FP8_REDC_POKE(u, z3, z4, z5, z6, z7, z8, z9, z10);
    FP8_CARRY_FROM_3();

    u = z2;
    FP8_REDC_POKE(u, z4, z5, z6, z7, z8, z9, z10, z11);
    FP8_CARRY_FROM_4();

    u = z3;
    FP8_REDC_POKE(u, z5, z6, z7, z8, z9, z10, z11, z12);
    FP8_CARRY_FROM_5();

    u = z4;
    FP8_REDC_POKE(u, z6, z7, z8, z9, z10, z11, z12, z13);
    FP8_CARRY_FROM_6();

    u = z5;
    FP8_REDC_POKE(u, z7, z8, z9, z10, z11, z12, z13, z14);
    FP8_CARRY_FROM_7();

    u = z6;
    FP8_REDC_POKE(u, z8, z9, z10, z11, z12, z13, z14, z15);
    FP8_CARRY_FROM_8();

    u = z7;
    FP8_REDC_POKE(u, z9, z10, z11, z12, z13, z14, z15, z16);
    FP8_CARRY_FROM_9();

    u = z8;
    FP8_REDC_POKE(u, z10, z11, z12, z13, z14, z15, z16, z17);
    FP8_CARRY_FROM_10();

    r->limb[0] = z9;
    r->limb[1] = z10;
    r->limb[2] = z11;
    r->limb[3] = z12;
    r->limb[4] = z13;
    r->limb[5] = z14;
    r->limb[6] = z15;
    r->limb[7] = z16;
    r->limb[8] = z17;
#if !FP8_MONTGOMERY_MUL_LAZY_OUTPUT
    fp8_cond_sub_p(r, r);
#endif

#undef FP8_CARRY_FROM_10
#undef FP8_CARRY_FROM_9
#undef FP8_CARRY_FROM_8
#undef FP8_CARRY_FROM_7
#undef FP8_CARRY_FROM_6
#undef FP8_CARRY_FROM_5
#undef FP8_CARRY_FROM_4
#undef FP8_CARRY_FROM_3
#undef FP8_CARRY_FROM_2
#undef FP8_REDC_POKE
#undef FP8_CARRY52
#undef FP8_MACC52
}
static inline void fp8_montgomery_mul(fp8_52 *r, const fp8_52 *a, const fp8_52 *b) {
    #if FP8_MONTGOMERY_MUL_IMPL == FIPS
    fp8_montgomery_mul_fips(r, a, b);
    #elif FP8_MONTGOMERY_MUL_IMPL == FIOS
    fp8_montgomery_mul_fios(r, a, b);
    #else
    fp8_montgomery_mul_cios(r, a, b);
    #endif
}

#define FP8_PRODUCT_LIMBS ((2 * FP52_LIMBS) + 1)

#define FP8_MACC52(ZL, ZH, X, Y) \
    do {                         \
        ZL = VMACLO(ZL, X, Y);   \
        ZH = VMACHI(ZH, X, Y);   \
    } while (0)

#define FP8_MACC52X2(ZL, ZH, X, Y)                 \
    do {                                           \
        const __m512i fp8_lo = VMACLO(VZERO, X, Y); \
        const __m512i fp8_hi = VMACHI(VZERO, X, Y); \
        ZL = VADD(ZL, VADD(fp8_lo, fp8_lo));       \
        ZH = VADD(ZH, VADD(fp8_hi, fp8_hi));       \
    } while (0)

#define FP8_CARRY52(ZL, ZH)                   \
    do {                                      \
        ZH = VADD(ZH, VSHR(ZL, FP52_RADIX)); \
        ZL = VAND(ZL, FP52_VEC_MASK);        \
    } while (0)

static inline void
fp8_sqr_logical_product(__m512i z[FP8_PRODUCT_LIMBS], const fp8_52 *a)
{
    __m512i ad[FP52_LIMBS];

    z[0] = VZERO;
    z[1] = VZERO;
    z[2] = VZERO;
    z[3] = VZERO;
    z[4] = VZERO;
    z[5] = VZERO;
    z[6] = VZERO;
    z[7] = VZERO;
    z[8] = VZERO;
    z[9] = VZERO;
    z[10] = VZERO;
    z[11] = VZERO;
    z[12] = VZERO;
    z[13] = VZERO;
    z[14] = VZERO;
    z[15] = VZERO;
    z[16] = VZERO;
    z[17] = VZERO;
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
    FP8_MACC52(z[0], z[1], ad[0], ad[0]);
    FP8_MACC52X2(z[1], z[2], ad[0], ad[1]);
    FP8_MACC52X2(z[2], z[3], ad[0], ad[2]);
    FP8_MACC52X2(z[3], z[4], ad[0], ad[3]);
    FP8_MACC52X2(z[4], z[5], ad[0], ad[4]);
    FP8_MACC52X2(z[5], z[6], ad[0], ad[5]);
    FP8_MACC52X2(z[6], z[7], ad[0], ad[6]);
    FP8_MACC52X2(z[7], z[8], ad[0], ad[7]);
    FP8_MACC52X2(z[8], z[9], ad[0], ad[8]);

    FP8_MACC52(z[2], z[3], ad[1], ad[1]);
    FP8_MACC52X2(z[3], z[4], ad[1], ad[2]);
    FP8_MACC52X2(z[4], z[5], ad[1], ad[3]);
    FP8_MACC52X2(z[5], z[6], ad[1], ad[4]);
    FP8_MACC52X2(z[6], z[7], ad[1], ad[5]);
    FP8_MACC52X2(z[7], z[8], ad[1], ad[6]);
    FP8_MACC52X2(z[8], z[9], ad[1], ad[7]);
    FP8_MACC52X2(z[9], z[10], ad[1], ad[8]);

    FP8_MACC52(z[4], z[5], ad[2], ad[2]);
    FP8_MACC52X2(z[5], z[6], ad[2], ad[3]);
    FP8_MACC52X2(z[6], z[7], ad[2], ad[4]);
    FP8_MACC52X2(z[7], z[8], ad[2], ad[5]);
    FP8_MACC52X2(z[8], z[9], ad[2], ad[6]);
    FP8_MACC52X2(z[9], z[10], ad[2], ad[7]);
    FP8_MACC52X2(z[10], z[11], ad[2], ad[8]);

    FP8_MACC52(z[6], z[7], ad[3], ad[3]);
    FP8_MACC52X2(z[7], z[8], ad[3], ad[4]);
    FP8_MACC52X2(z[8], z[9], ad[3], ad[5]);
    FP8_MACC52X2(z[9], z[10], ad[3], ad[6]);
    FP8_MACC52X2(z[10], z[11], ad[3], ad[7]);
    FP8_MACC52X2(z[11], z[12], ad[3], ad[8]);

    FP8_MACC52(z[8], z[9], ad[4], ad[4]);
    FP8_MACC52X2(z[9], z[10], ad[4], ad[5]);
    FP8_MACC52X2(z[10], z[11], ad[4], ad[6]);
    FP8_MACC52X2(z[11], z[12], ad[4], ad[7]);
    FP8_MACC52X2(z[12], z[13], ad[4], ad[8]);

    FP8_MACC52(z[10], z[11], ad[5], ad[5]);
    FP8_MACC52X2(z[11], z[12], ad[5], ad[6]);
    FP8_MACC52X2(z[12], z[13], ad[5], ad[7]);
    FP8_MACC52X2(z[13], z[14], ad[5], ad[8]);

    FP8_MACC52(z[12], z[13], ad[6], ad[6]);
    FP8_MACC52X2(z[13], z[14], ad[6], ad[7]);
    FP8_MACC52X2(z[14], z[15], ad[6], ad[8]);

    FP8_MACC52(z[14], z[15], ad[7], ad[7]);
    FP8_MACC52X2(z[15], z[16], ad[7], ad[8]);

    FP8_MACC52(z[16], z[17], ad[8], ad[8]);
}

#define FP8_PRODUCT_CARRY_FROM(Z, FIRST)               \
    do {                                               \
        _Pragma("unroll")                              \
        for (int fp8_k = (FIRST);                      \
             fp8_k < (2 * FP52_LIMBS);                 \
             fp8_k++) {                                \
            FP8_CARRY52((Z)[fp8_k], (Z)[fp8_k + 1]);   \
        }                                              \
        (Z)[2 * FP52_LIMBS] =                          \
            VAND((Z)[2 * FP52_LIMBS], FP52_VEC_MASK);  \
    } while (0)

#define FP8_FOLD_P_PLUS_ONE(Z, FIRST, U)                   \
    do {                                                   \
        __m512i fp8_h = VZERO;                             \
        FP8_MACC52((Z)[(FIRST) + 2], fp8_h, (U), pc0);     \
        (Z)[(FIRST) + 3] = VADD((Z)[(FIRST) + 3], fp8_h);  \
        fp8_h = VZERO;                                     \
        FP8_MACC52((Z)[(FIRST) + 3], fp8_h, (U), pc1);     \
        (Z)[(FIRST) + 4] = VADD((Z)[(FIRST) + 4], fp8_h);  \
        fp8_h = VZERO;                                     \
        FP8_MACC52((Z)[(FIRST) + 4], fp8_h, (U), pc2);     \
        (Z)[(FIRST) + 5] = VADD((Z)[(FIRST) + 5], fp8_h);  \
        fp8_h = VZERO;                                     \
        FP8_MACC52((Z)[(FIRST) + 5], fp8_h, (U), pc3);     \
        (Z)[(FIRST) + 6] = VADD((Z)[(FIRST) + 6], fp8_h);  \
        fp8_h = VZERO;                                     \
        FP8_MACC52((Z)[(FIRST) + 6], fp8_h, (U), pc4);     \
        (Z)[(FIRST) + 7] = VADD((Z)[(FIRST) + 7], fp8_h);  \
        fp8_h = VZERO;                                     \
        FP8_MACC52((Z)[(FIRST) + 7], fp8_h, (U), pc5);     \
        (Z)[(FIRST) + 8] = VADD((Z)[(FIRST) + 8], fp8_h);  \
        fp8_h = VZERO;                                     \
        FP8_MACC52((Z)[(FIRST) + 8], fp8_h, (U), pc6);     \
        (Z)[(FIRST) + 9] = VADD((Z)[(FIRST) + 9], fp8_h);  \
    } while (0)

#define FP8_REDC_STEP(Z, FIRST)                 \
    do {                                        \
        const __m512i u =                       \
            VAND((Z)[(FIRST)], FP52_VEC_MASK);  \
        FP8_FOLD_P_PLUS_ONE((Z), (FIRST), u);   \
        FP8_PRODUCT_CARRY_FROM((Z), (FIRST) + 2); \
    } while (0)

static inline void
fp8_rdc_mont_fips_logical(fp8_52 *r, const __m512i in[FP8_PRODUCT_LIMBS])
{
    __m512i z[FP8_PRODUCT_LIMBS];
    const __m512i pc0 = VSET1(P52[2] + 1);
    const __m512i pc1 = VSET1(P52[3]);
    const __m512i pc2 = VSET1(P52[4]);
    const __m512i pc3 = VSET1(P52[5]);
    const __m512i pc4 = VSET1(P52[6]);
    const __m512i pc5 = VSET1(P52[7]);
    const __m512i pc6 = VSET1(P52[8]);

    z[0] = in[0];
    z[1] = in[1];
    z[2] = in[2];
    z[3] = in[3];
    z[4] = in[4];
    z[5] = in[5];
    z[6] = in[6];
    z[7] = in[7];
    z[8] = in[8];
    z[9] = in[9];
    z[10] = in[10];
    z[11] = in[11];
    z[12] = in[12];
    z[13] = in[13];
    z[14] = in[14];
    z[15] = in[15];
    z[16] = in[16];
    z[17] = in[17];
    z[18] = in[18];

    /* Same nine Montgomery folds as fp8_montgomery_mul_fips. */
    FP8_PRODUCT_CARRY_FROM(z, 0);
    FP8_REDC_STEP(z, 0);
    FP8_REDC_STEP(z, 1);
    FP8_REDC_STEP(z, 2);
    FP8_REDC_STEP(z, 3);
    FP8_REDC_STEP(z, 4);
    FP8_REDC_STEP(z, 5);
    FP8_REDC_STEP(z, 6);
    FP8_REDC_STEP(z, 7);
    FP8_REDC_STEP(z, 8);

    r->limb[0] = z[9];
    r->limb[1] = z[10];
    r->limb[2] = z[11];
    r->limb[3] = z[12];
    r->limb[4] = z[13];
    r->limb[5] = z[14];
    r->limb[6] = z[15];
    r->limb[7] = z[16];
    r->limb[8] = z[17];
    fp8_cond_sub_p(r, r);
}

static inline void
fp8_montgomery_sqr_fips(fp8_52 *r, const fp8_52 *a)
{
    __m512i z[FP8_PRODUCT_LIMBS];

    fp8_sqr_logical_product(z, a);
    fp8_rdc_mont_fips_logical(r, z);
}

#undef FP8_REDC_STEP
#undef FP8_FOLD_P_PLUS_ONE
#undef FP8_PRODUCT_CARRY_FROM
#undef FP8_CARRY52
#undef FP8_MACC52X2
#undef FP8_MACC52
#undef FP8_PRODUCT_LIMBS

/* Montgomery square: r = a^2 * R^{-1} mod p */

static inline void fp8_montgomery_reduce(fp8_52 *r, __m512i t[FP52_LIMBS + 1]) {
    for (int i = 0; i < FP52_LIMBS; i++) {
        /* m = (t0 * (-p^{-1} mod B)) mod B ; here p0 = 2^52-1 => ninv = 1 */
        __m512i m = _mm512_and_si512(t[0], FP52_VEC_MASK);  /* since ninv = 1 */

        /* t = t + m * p */
        __m512i carry = FP52_ZERO;
        for (int j = 0; j < FP52_LIMBS; j++) {
            __m512i pj = fp_broadcast_u64(P52[j]);
            // IFMA 指令集的乘加
            __m512i acc = _mm512_madd52lo_epu64(t[j], m, pj);
            __m512i hi  = _mm512_madd52hi_epu64(FP52_ZERO, m, pj);

            acc = _mm512_add_epi64(acc, carry);
            t[j] = _mm512_and_si512(acc, FP52_VEC_MASK);
            carry = _mm512_add_epi64(hi, _mm512_srli_epi64(acc, FP52_RADIX));
        }
        t[FP52_LIMBS] = _mm512_add_epi64(t[FP52_LIMBS], carry);

        /* shift right by one limb: drop t[0], move others down */
        for (int k = 0; k < FP52_LIMBS; k++) t[k] = t[k + 1];
        t[FP52_LIMBS] = FP52_ZERO;
    }
    for (int i = 0; i < FP52_LIMBS; i++) r->limb[i] = t[i];
    fp8_cond_sub_p(r, r);
}
static inline void fp8_montgomery_sqr(fp8_52 *r, const fp8_52 *a) {
#if FP8_MONTGOMERY_MUL_IMPL == FIPS
    fp8_montgomery_sqr_fips(r, a);
#else
    fp8_montgomery_mul(r, a, a);
#endif
}
static inline void fp8_from_mont(fp8_52 *r, const fp8_52 *a) { fp8_52 one;fp8_load_scalar(&one, ONE_52);fp8_montgomery_mul(r, a, &one); }
static inline void fp8_to_mont(fp8_52 *r, const fp8_52 *a)   { fp8_load_scalar((fp8_52 *)r, R2_52); fp8_montgomery_mul(r, a, r); }

/* 4x2的AVX-512实现 做5个512bit寄存器 每个寄存器装4个元素的2个limb 
zmm[0]=[a0.limb0,a0.limb5,a1.limb0,a1.limb5,a2.limb0,a2.limb5,a3.limb0,a3.limb5]*/

/* 把一个uint64_t 广播到fp4_52中 */
static inline void fp4_load_scalar(fp4_52 *vec, const uint64_t scalar[9]) {
    uint64_t tmp[10];
    /* 复制数据并清零高位 */
    memcpy(tmp, scalar, 9 * sizeof(uint64_t));
    tmp[9] = 0; // 第10个limb总是0，用于填充最后一个寄存器的高位
    /* 2. 填充 5 个 ZMM 寄存器 */
    for (int i = 0; i < 5; i++) {
        uint64_t lo = tmp[i];     // 低位部分: Limb 0, 1, 2, 3, 4
        uint64_t hi = tmp[i + 5]; // 高位部分: Limb 5, 6, 7, 8, 0

        /* * 使用 setr (set reverse) 按顺序填充:
         * Lane 0: Instance 0 Low  (lo)
         * Lane 1: Instance 0 High (hi)
         * Lane 2: Instance 1 Low  (lo)
         * Lane 3: Instance 1 High (hi)
         * ... 以此类推，将常数广播到 4 个并行实例
         */
        vec->zmm[i] = _mm512_setr_epi64(
            (long long)lo, (long long)hi,
            (long long)lo, (long long)hi,
            (long long)lo, (long long)hi,
            (long long)lo, (long long)hi
        );
    }
}
// 4个fp元素打包成一个mm_512中
static inline void fp4_pack_4elements(fp4_52 *r, const fp52_t arr[4]) {
    for (int i = 0; i < 4; i++) {
        /* 将第i个limb的8个值打包到一个 __m512i 中，并掩码到52位 */
        r->zmm[i] = _mm512_setr_epi64(
            (long long)(arr[0][i] & FP52_MASK),  /* lane 0 */
            (long long)(arr[0][i+5] & FP52_MASK),  /* lane 1 */
            (long long)(arr[1][i] & FP52_MASK),  /* lane 2 */
            (long long)(arr[1][i+5] & FP52_MASK),/* lane 3 */
            (long long)((arr[2][i]) &FP52_MASK),  /* lane 4 */
            (long long)((arr[2][i+5]) &FP52_MASK),  /* lane 5 */
            (long long)((arr[3][i]) &FP52_MASK),  /* lane 6 */
            (long long)((arr[3][i+5]) &FP52_MASK)   /* lane 7 */
        );
     // 第五个寄存器的处理
    r->zmm[4] = _mm512_setr_epi64(
        (long long)(arr[0][4] & FP52_MASK), 0,
        (long long)(arr[1][4] & FP52_MASK), 0,
        (long long)(arr[2][4] & FP52_MASK), 0,
        (long long)(arr[3][4] & FP52_MASK), 0
    );
    }
}
static inline void fp4_unpack_4elements(fp52_t arr[4], const fp4_52 *a) {
    
    //装第j个fp元素的limb[i] 第1个元素在前两个lane 
    for (int i = 0; i < 5; i++) {    
        /* 分发到4个独立元素，并掩码到52位以清除高位垃圾数据 */
        for (int j = 0; j < 4; j++) {
            // 
            arr[j][i] = a->zmm[i][2*j];// & FP52_MASK;
            if(i+5<9)
                arr[j][i+5] = a->zmm[i][2*j+1];// & FP52_MASK;
        }
    }
}
/* ============================================================================
 * 4x2 Layout Helper Constants
 * ============================================================================ */

// swap lane0<->1, 2<->3, 4<->5, 6<->7  (pair swap)
static __m512i zmm_swap_pairs(__m512i x) {
    const __m512i idx = _mm512_setr_epi64(1,0,3,2,5,4,7,6);
    //  按照索引重排512bit寄存器中的lane
    return _mm512_permutexvar_epi64(idx, x);
}
/* 把一个只有奇数lane或者偶数lane的值扩充为所有lane都有值的512bit寄存器
     1. x_one_lane_per_pair: 假设只有偶数位有值 [A, 0, B, 0, ...]
     2. zmm_swap_pairs:      交换位置得到       [0, A, 0, B, ...]
     3. _mm512_or_si512:     按位或运算         [A, A, B, B, ...]*/
static  __m512i zmm_dup_pair(__m512i x_one_lane_per_pair) {
    return _mm512_or_si512(x_one_lane_per_pair, zmm_swap_pairs(x_one_lane_per_pair));
}
//  从 4x2的数据中提取第 i 个 limb 并复制到对应的一对 lane 中  
static  __m512i fp4_get_bi_dup(const fp4_52 *b, int i) {
    __m512i x;
    if (i < 5) {
        // limb i is in even lanes of zmm[i]
        // 从b[i]中提取指定lane的值 提取偶数位奇数位全部清0
        x = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[i]);
    } else {
        // limb i is in odd lanes of zmm[i-5]
        // 从b[i-5]中提取指定lane的值 提取奇数位偶数位全部清0
        x = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[i - 5]);
    }
    return zmm_dup_pair(x);
}
// 右移 1 limb 在 9-limb CIOS 乘法:
// digits: [0..4] in even lanes of t[0..4], [5..9] in odd lanes of t[0..4] (digit9 is extra)
// After shift: digit9 becomes 0 (like scalar code t[n]=0).
static  void fp4_shift1(__m512i t[5]) {
    __m512i old0 = t[0], old1 = t[1], old2 = t[2], old3 = t[3], old4 = t[4];

    t[0] = old1; // (a1, a6)
    t[1] = old2; // (a2, a7)
    t[2] = old3; // (a3, a8)
    t[3] = old4; // (a4, a9)

    // 交换两个相邻lane的值这样就有 v4=[a5,a0,b5,b0,c5,c0,d5,d0]
    __m512i v4 = zmm_swap_pairs(old0);
    // v4取偶数lane的值 奇数lane置0
    v4 = _mm512_maskz_mov_epi64(MASK_LO, v4); // odd lanes cleared => digit9 := 0
    t[4] = v4;
}
// generic "t += x * k" with full carry chain across 9 limbs,
// where x is in 4x2 layout (x[j] holds limb j in even lanes, limb j+5 in odd lanes).
// digit9 (extra) is stored in odd lanes of t[4] and may temporarily exceed 52 bits.
static inline void fp4_os_muladd_9(__m512i t[5], const __m512i x[5], __m512i k_dup) {
    // -------- 低位: digits 0..4 (偶数通道) --------
    __m512i carry = FP52_ZERO; // carry lives in even lanes only
    for (int j = 0; j < 5; j++) {
        // 挑选偶数lane出来 只算低位 奇数lane置0 
        __m512i xlo = _mm512_maskz_mov_epi64(MASK_LO, x[j]);
        // acc的奇数lane为0
        __m512i acc = _mm512_madd52lo_epu64(t[j], xlo, k_dup);
        __m512i hi  = _mm512_madd52hi_epu64(FP52_ZERO, xlo, k_dup);

        acc = _mm512_add_epi64(acc, carry);

        __m512i out = _mm512_and_si512(acc, FP52_VEC_MASK);
    
        t[j] = _mm512_mask_mov_epi64(t[j], MASK_LO, out);

        carry = _mm512_add_epi64(hi, _mm512_srli_epi64(acc, FP52_RADIX));
        //只保留偶数lane的有效进位
        carry = _mm512_maskz_mov_epi64(MASK_LO, carry);
    }

    // move even-lane carry into odd lanes 把关于第四个limb产生的进位放到奇数lane中
    carry = zmm_swap_pairs(carry); // now carry in odd lanes

    // -------- high half: digits 5..8 (odd lanes) + digit9 extra --------
    for (int j = 0; j < 4; j++) {
        // 挑选奇数lane出来 只算高位[0,aj+5,0,bj+5,...]
        __m512i xhi = _mm512_maskz_mov_epi64(MASK_HI, x[j]);
        // 只加了乘积的低半部分
        __m512i acc = _mm512_madd52lo_epu64(t[j], xhi, k_dup);
        __m512i hi  = _mm512_madd52hi_epu64(FP52_ZERO, xhi, k_dup);
    
        acc = _mm512_add_epi64(acc, carry);

        __m512i out = _mm512_and_si512(acc, FP52_VEC_MASK);
        // 只取了奇数lane部分作为t[j]
        t[j] = _mm512_mask_mov_epi64(t[j], MASK_HI, out);

        carry = _mm512_add_epi64(hi, _mm512_srli_epi64(acc, FP52_RADIX));
        carry = _mm512_maskz_mov_epi64(MASK_HI, carry);
    }

    // add final carry into digit9 (odd lanes of t[4]); keep it as accumulator (no masking here)
    t[4] = _mm512_mask_add_epi64(t[4], MASK_HI, t[4], carry);
}


// r = a - p if a >= p else a   (constant-time, per-element)
static inline void fp4_cond_sub_p(fp4_52 *r, const fp4_52 *a)
{
    fp4_52 p;
    fp4_load_scalar(&p, P52);

    fp4_52 diff;
    for (int i = 0; i < 5; i++) diff.zmm[i] = FP52_ZERO;

    const __m512i ONE = _mm512_set1_epi64(1);

    __m512i t, borrow = FP52_ZERO;

    // Phase 1: limbs 0..4 in even lanes
    for (int i = 0; i < 5; i++) {
        t = _mm512_mask_sub_epi64(FP52_ZERO, MASK_LO, a->zmm[i], p.zmm[i]);
        t = _mm512_mask_sub_epi64(t,        MASK_LO, t,         borrow);

        diff.zmm[i] = _mm512_mask_and_epi64(diff.zmm[i], MASK_LO, t, FP52_VEC_MASK);

        __m512i s = _mm512_srai_epi64(t, 63);                  // all-1 if negative
        borrow = _mm512_and_si512(s, ONE);                     // 1 if underflow
        borrow = _mm512_maskz_mov_epi64(MASK_LO, borrow);      // keep only even lanes
    }

    // borrow from limb4 -> limb5 (odd lanes)
    borrow = zmm_swap_pairs(borrow);

    // Phase 2: limbs 5..8 in odd lanes of zmm[0..3]
    for (int i = 0; i < 4; i++) {
        t = _mm512_mask_sub_epi64(diff.zmm[i], MASK_HI, a->zmm[i], p.zmm[i]);
        t = _mm512_mask_sub_epi64(t,          MASK_HI, t,         borrow);

        diff.zmm[i] = _mm512_mask_and_epi64(diff.zmm[i], MASK_HI, t, FP52_VEC_MASK);

        __m512i s = _mm512_srai_epi64(t, 63);
        borrow = _mm512_and_si512(s, ONE);
        borrow = _mm512_maskz_mov_epi64(MASK_HI, borrow);      // keep only odd lanes
    }

    // borrow==1 means a < p => keep a; else use diff
    __mmask8 m_hi   = _mm512_test_epi64_mask(borrow, ONE);     // bits only on odd lanes
    __mmask8 m_pair = (m_hi | (m_hi >> 1));                    // expand to (lo,hi) pair

    for (int i = 0; i < 5; i++) {
        r->zmm[i] = _mm512_mask_blend_epi64(m_pair, diff.zmm[i], a->zmm[i]);
    }

    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);
}

#define FP4_PRODUCT_LIMBS ((2 * FP52_LIMBS) + 1)

#define FP4_MACC52(ZL, ZH, X, Y) \
    do {                         \
        ZL = VMACLO(ZL, X, Y);   \
        ZH = VMACHI(ZH, X, Y);   \
    } while (0)

#define FP4_MACC52X2(ZL, ZH, X, Y)                 \
    do {                                           \
        const __m512i fp4_lo = VMACLO(VZERO, X, Y); \
        const __m512i fp4_hi = VMACHI(VZERO, X, Y); \
        ZL = VADD(ZL, VADD(fp4_lo, fp4_lo));       \
        ZH = VADD(ZH, VADD(fp4_hi, fp4_hi));       \
    } while (0)

#define FP4_CARRY52(ZL, ZH)                   \
    do {                                      \
        ZH = VADD(ZH, VSHR(ZL, FP52_RADIX)); \
        ZL = VAND(ZL, FP52_VEC_MASK);        \
    } while (0)

static inline void
fp4_mul_logical_product(__m512i z[FP4_PRODUCT_LIMBS], const fp4_52 *a, const fp4_52 *b)
{
    __m512i ad[FP52_LIMBS];
    __m512i bd[FP52_LIMBS];
    __m512i h[2 * FP52_LIMBS];

#pragma unroll
    for (int i = 0; i < FP4_PRODUCT_LIMBS; i++) {
        z[i] = VZERO;
    }

#pragma unroll
    for (int i = 0; i < 2 * FP52_LIMBS; i++) {
        h[i] = VZERO;
    }

#pragma unroll
    for (int i = 0; i < FP52_LIMBS; i++) {
        ad[i] = fp4_get_bi_dup(a, i);
        bd[i] = fp4_get_bi_dup(b, i);
    }

#pragma unroll
    for (int i = 0; i < FP52_LIMBS; i++) {
#pragma unroll
        for (int j = 0; j < FP52_LIMBS; j++) {
            FP4_MACC52(z[i + j], h[i + j], ad[i], bd[j]);
        }
    }

#pragma unroll
    for (int i = 0; i < (2 * FP52_LIMBS) - 1; i++) {
        z[i + 1] = VADD(z[i + 1], h[i]);
    }
}

static inline void
fp4_sqr_logical_product(__m512i z[FP4_PRODUCT_LIMBS], const fp4_52 *a)
{
    __m512i ad[FP52_LIMBS];
    __m512i h[2 * FP52_LIMBS];

#pragma unroll
    for (int i = 0; i < FP4_PRODUCT_LIMBS; i++) {
        z[i] = VZERO;
    }

#pragma unroll
    for (int i = 0; i < 2 * FP52_LIMBS; i++) {
        h[i] = VZERO;
    }

#pragma unroll
    for (int i = 0; i < FP52_LIMBS; i++) {
        ad[i] = fp4_get_bi_dup(a, i);
    }

#pragma unroll
    for (int i = 0; i < FP52_LIMBS; i++) {
        FP4_MACC52(z[2 * i], h[2 * i], ad[i], ad[i]);
#pragma unroll
        for (int j = i + 1; j < FP52_LIMBS; j++) {
            FP4_MACC52X2(z[i + j], h[i + j], ad[i], ad[j]);
        }
    }

#pragma unroll
    for (int i = 0; i < (2 * FP52_LIMBS) - 1; i++) {
        z[i + 1] = VADD(z[i + 1], h[i]);
    }
}

#define FP4_PRODUCT_CARRY_FROM(Z, FIRST)               \
    do {                                               \
        _Pragma("unroll")                              \
        for (int fp4_k = (FIRST);                      \
             fp4_k < (2 * FP52_LIMBS);                 \
             fp4_k++) {                                \
            FP4_CARRY52((Z)[fp4_k], (Z)[fp4_k + 1]);   \
        }                                              \
        (Z)[2 * FP52_LIMBS] =                          \
            VAND((Z)[2 * FP52_LIMBS], FP52_VEC_MASK);  \
    } while (0)

#define FP4_FOLD_P_PLUS_ONE(Z, FIRST, U)                   \
    do {                                                   \
        __m512i fp4_h = VZERO;                             \
        FP4_MACC52((Z)[(FIRST) + 2], fp4_h, (U), pc0);     \
        (Z)[(FIRST) + 3] = VADD((Z)[(FIRST) + 3], fp4_h);  \
        fp4_h = VZERO;                                     \
        FP4_MACC52((Z)[(FIRST) + 3], fp4_h, (U), pc1);     \
        (Z)[(FIRST) + 4] = VADD((Z)[(FIRST) + 4], fp4_h);  \
        fp4_h = VZERO;                                     \
        FP4_MACC52((Z)[(FIRST) + 4], fp4_h, (U), pc2);     \
        (Z)[(FIRST) + 5] = VADD((Z)[(FIRST) + 5], fp4_h);  \
        fp4_h = VZERO;                                     \
        FP4_MACC52((Z)[(FIRST) + 5], fp4_h, (U), pc3);     \
        (Z)[(FIRST) + 6] = VADD((Z)[(FIRST) + 6], fp4_h);  \
        fp4_h = VZERO;                                     \
        FP4_MACC52((Z)[(FIRST) + 6], fp4_h, (U), pc4);     \
        (Z)[(FIRST) + 7] = VADD((Z)[(FIRST) + 7], fp4_h);  \
        fp4_h = VZERO;                                     \
        FP4_MACC52((Z)[(FIRST) + 7], fp4_h, (U), pc5);     \
        (Z)[(FIRST) + 8] = VADD((Z)[(FIRST) + 8], fp4_h);  \
        fp4_h = VZERO;                                     \
        FP4_MACC52((Z)[(FIRST) + 8], fp4_h, (U), pc6);     \
        (Z)[(FIRST) + 9] = VADD((Z)[(FIRST) + 9], fp4_h);  \
    } while (0)

#define FP4_REDC_STEP(Z, FIRST)                 \
    do {                                        \
        const __m512i u =                       \
            VAND((Z)[(FIRST)], FP52_VEC_MASK);  \
        FP4_FOLD_P_PLUS_ONE((Z), (FIRST), u);   \
        FP4_PRODUCT_CARRY_FROM((Z), (FIRST) + 2); \
    } while (0)

static inline void
fp4_pack_logical_result(fp4_52 *r, const __m512i z[FP4_PRODUCT_LIMBS])
{
    r->zmm[0] = VMBLEND(MASK_HI, z[9], z[14]);
    r->zmm[1] = VMBLEND(MASK_HI, z[10], z[15]);
    r->zmm[2] = VMBLEND(MASK_HI, z[11], z[16]);
    r->zmm[3] = VMBLEND(MASK_HI, z[12], z[17]);
    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, z[13]);
}

static inline void
fp4_rdc_mont_fips_logical(fp4_52 *r, const __m512i in[FP4_PRODUCT_LIMBS])
{
    __m512i z[FP4_PRODUCT_LIMBS];
    const __m512i pc0 = VSET1(P52[2] + 1);
    const __m512i pc1 = VSET1(P52[3]);
    const __m512i pc2 = VSET1(P52[4]);
    const __m512i pc3 = VSET1(P52[5]);
    const __m512i pc4 = VSET1(P52[6]);
    const __m512i pc5 = VSET1(P52[7]);
    const __m512i pc6 = VSET1(P52[8]);

#pragma unroll
    for (int i = 0; i < FP4_PRODUCT_LIMBS; i++) {
        z[i] = in[i];
    }

    FP4_PRODUCT_CARRY_FROM(z, 0);
    FP4_REDC_STEP(z, 0);
    FP4_REDC_STEP(z, 1);
    FP4_REDC_STEP(z, 2);
    FP4_REDC_STEP(z, 3);
    FP4_REDC_STEP(z, 4);
    FP4_REDC_STEP(z, 5);
    FP4_REDC_STEP(z, 6);
    FP4_REDC_STEP(z, 7);
    FP4_REDC_STEP(z, 8);

    fp4_pack_logical_result(r, z);
    fp4_cond_sub_p(r, r);
}

// 素数P可以提前计算好放在5个512bit寄存器中
static inline void fp4_mont_mul_cios(fp4_52 *r, const fp4_52 *a, const fp4_52 *b) {
    // 设置常数 p in 4x2 的形式 可以作为初始化不在乘法内部做
    __m512i pvec[5];
    for (int i = 0; i < 5; i++) {
        const uint64_t lo = P52[i];
        const uint64_t hi = (i + 5 < 9) ? P52[i + 5] : 0;
        pvec[i] = _mm512_setr_epi64(lo, hi, lo, hi, lo, hi, lo, hi);
    }

    __m512i t[5] = { FP52_ZERO, FP52_ZERO, FP52_ZERO, FP52_ZERO, FP52_ZERO };

    // 9-limb CIOS (operand-scanning): for i=0..8
    for (int i = 0; i < 9; i++) {
        __m512i bi = fp4_get_bi_dup(b, i);

        // t = t + a * b_i
        fp4_os_muladd_9(t, a->zmm, bi);

        // m = t0 * n0' mod beta; here n0'=1 since p0 = 2^52-1 in your params
        __m512i m = _mm512_maskz_mov_epi64(MASK_LO, t[0]);       // keep digit0 in even lanes
        m = _mm512_and_si512(m, FP52_VEC_MASK);                  // mod 2^52
        m = zmm_dup_pair(m);                                     // duplicate to both lanes per pair

        // t = t + m * p
        fp4_os_muladd_9(t, pvec, m);

        // t = t / beta  (drop digit0, shift down, digit9 := 0)
        fp4_shift1(t);
    }

    // pack result: zmm[0..3] keep both lanes; zmm[4] must have odd lanes cleared (since limb9 doesn't exist)
    r->zmm[0] = t[0];
    r->zmm[1] = t[1];
    r->zmm[2] = t[2];
    r->zmm[3] = t[3];
    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, t[4]);

    // final correction (keep same semantics as your fp8/old fp4 code)
    fp4_cond_sub_p(r, r);
}

static inline void fp4_mont_mul_fips(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
    __m512i z[FP4_PRODUCT_LIMBS];

    fp4_mul_logical_product(z, a, b);
    fp4_rdc_mont_fips_logical(r, z);
}

static inline void fp4_mont_sqr_fips(fp4_52 *r, const fp4_52 *a)
{
    __m512i z[FP4_PRODUCT_LIMBS];

    fp4_sqr_logical_product(z, a);
    fp4_rdc_mont_fips_logical(r, z);
}

static inline void fp4_mont_mul(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
#if FP4_MONTGOMERY_MUL_IMPL == FP4_MONTGOMERY_MUL_IMPL_FIPS
    fp4_mont_mul_fips(r, a, b);
#else
    fp4_mont_mul_cios(r, a, b);
#endif
}

#undef FP4_CARRY52
#undef FP4_MACC52
#undef FP4_REDC_STEP
#undef FP4_FOLD_P_PLUS_ONE
#undef FP4_PRODUCT_CARRY_FROM
#undef FP4_MACC52X2
#undef FP4_PRODUCT_LIMBS
/* ============================================================================
 * 4x2 Modular Addition
 * r = a + b mod p
 * ============================================================================ */

// r = a + b  (RADIX-52) 两段时加法 先加偶数lane的低半部分
static inline void fp4_add_raw(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
    __m512i t, carry = FP52_ZERO;

    // 防止未初始化 lane 污染
    for (int i = 0; i < 5; i++) r->zmm[i] = FP52_ZERO;

    // Phase 1: limbs 0..4 live in even lanes of zmm[0..4]
    for (int i = 0; i < 5; i++) {
        t = _mm512_mask_add_epi64(FP52_ZERO, MASK_LO, a->zmm[i], b->zmm[i]);
        t = _mm512_mask_add_epi64(t,        MASK_LO, t,         carry);

        // store even lanes
        r->zmm[i] = _mm512_mask_and_epi64(r->zmm[i], MASK_LO, t, FP52_VEC_MASK);

        // carry out of 52-bit (only even lanes)
        carry = _mm512_maskz_mov_epi64(MASK_LO, _mm512_srli_epi64(t, 52));
    }

    // carry from limb4 (even lanes) must go into limb5 (odd lanes)
    carry = zmm_swap_pairs(carry);  // swap within each (lo,hi) pair

    // Phase 2: limbs 5..8 live in odd lanes of zmm[0..3]
    for (int i = 0; i < 4; i++) {
        t = _mm512_mask_add_epi64(r->zmm[i], MASK_HI, a->zmm[i], b->zmm[i]);
        t = _mm512_mask_add_epi64(t,         MASK_HI, t,         carry);

        r->zmm[i] = _mm512_mask_and_epi64(r->zmm[i], MASK_HI, t, FP52_VEC_MASK);

        carry = _mm512_maskz_mov_epi64(MASK_HI, _mm512_srli_epi64(t, 52));
    }

    // zmm[4] odd lanes are padding -> keep them 0
    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);
}
// r = a - p if a >= p else a   (constant-time, per-element)

// r = a + b mod p  (assumes a,b in [0,p), so sum < 2p and one conditional subtract suffices)
static inline void fp4_add_mod(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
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
// r = a - b (mod 2^(52*9)), returns per-element borrow mask expanded to pairs
static inline __mmask8 fp4_sub_raw(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
    __m512i t, borrow = FP52_ZERO;
    const __m512i ONE = _mm512_set1_epi64(1);

    for (int i = 0; i < 5; i++) r->zmm[i] = FP52_ZERO;

    // Phase 1: limbs 0..4 in even lanes
    for (int i = 0; i < 5; i++) {
        t = _mm512_mask_sub_epi64(FP52_ZERO, MASK_LO, a->zmm[i], b->zmm[i]);
        t = _mm512_mask_sub_epi64(t,        MASK_LO, t,         borrow);

        r->zmm[i] = _mm512_mask_and_epi64(r->zmm[i], MASK_LO, t, FP52_VEC_MASK);

        __m512i s = _mm512_srai_epi64(t, 63);
        borrow = _mm512_and_si512(s, ONE);
        borrow = _mm512_maskz_mov_epi64(MASK_LO, borrow);
    }

    // limb4 borrow -> limb5 (odd lanes)
    borrow = zmm_swap_pairs(borrow);

    // Phase 2: limbs 5..8 in odd lanes of zmm[0..3]
    for (int i = 0; i < 4; i++) {
        t = _mm512_mask_sub_epi64(r->zmm[i], MASK_HI, a->zmm[i], b->zmm[i]);
        t = _mm512_mask_sub_epi64(t,        MASK_HI, t,         borrow);

        r->zmm[i] = _mm512_mask_and_epi64(r->zmm[i], MASK_HI, t, FP52_VEC_MASK);

        __m512i s = _mm512_srai_epi64(t, 63);
        borrow = _mm512_and_si512(s, ONE);
        borrow = _mm512_maskz_mov_epi64(MASK_HI, borrow);
    }

    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);

    // expand odd-lane borrow bits to whole pair
    __mmask8 m_hi   = _mm512_test_epi64_mask(borrow, ONE);
    __mmask8 m_pair = (m_hi | (m_hi >> 1));
    return m_pair;
}

// r += p on lanes selected by add_mask_pair (constant-time)
static inline void fp4_cond_add_p(fp4_52 *r, __mmask8 add_mask_pair)
{
    fp4_52 p;
    fp4_load_scalar(&p, P52);

    __mmask8 k_lo = add_mask_pair & MASK_LO;
    __mmask8 k_hi = add_mask_pair & MASK_HI;

    __m512i t, carry = FP52_ZERO;

    // add to limbs 0..4 (even lanes)
    for (int i = 0; i < 5; i++) {
        t = _mm512_mask_add_epi64(r->zmm[i], k_lo, r->zmm[i], p.zmm[i]);
        t = _mm512_mask_add_epi64(t,        k_lo, t,         carry);

        r->zmm[i] = _mm512_mask_and_epi64(r->zmm[i], k_lo, t, FP52_VEC_MASK);
        carry = _mm512_maskz_mov_epi64(k_lo, _mm512_srli_epi64(t, 52));
    }

    carry = zmm_swap_pairs(carry);

    // add to limbs 5..8 (odd lanes)
    for (int i = 0; i < 4; i++) {
        t = _mm512_mask_add_epi64(r->zmm[i], k_hi, r->zmm[i], p.zmm[i]);
        t = _mm512_mask_add_epi64(t,        k_hi, t,         carry);

        r->zmm[i] = _mm512_mask_and_epi64(r->zmm[i], k_hi, t, FP52_VEC_MASK);
        carry = _mm512_maskz_mov_epi64(k_hi, _mm512_srli_epi64(t, 52));
    }

    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);
}

// r = a - b mod p
static inline void fp4_sub_mod(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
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


// Montgomery square: FIPS uses the square-specialized product above; CIOS falls back to mul.
static inline void fp4_montgomery_sqr(fp4_52 *r, const fp4_52 *a) {
#if FP4_MONTGOMERY_MUL_IMPL == FP4_MONTGOMERY_MUL_IMPL_FIPS
    fp4_mont_sqr_fips(r, a);
#else
    fp4_mont_mul(r, a, a);
#endif
}
static void fp4_to_mont(fp4_52 *r, const fp4_52 *a) {
    fp4_52 r2;
    fp4_load_scalar(&r2, R2_52);
    fp4_mont_mul(r, a, &r2);
}

static inline void fp4_from_mont(fp4_52 *r, const fp4_52 *a) {
    fp4_52 one;
    fp4_load_scalar(&one, ONE_52);
    fp4_mont_mul(r, a, &one);
}
#endif // FP431_VEC_H
