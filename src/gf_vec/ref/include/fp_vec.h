/**
 * @file fp_vec.h
 * @brief Vectorized finite field arithmetic interface for GF(p)
 * 
 * This header provides the public interface for vectorized finite field
 * operations using AVX-512 SIMD instructions.
 */

#ifndef FP_VEC_H
#define FP_VEC_H

#include <immintrin.h>
#include <stdint.h>
#include <stdlib.h>
#include <stdbool.h>
#include <stddef.h>
#include <string.h>

/* ============================================================================
 * Configuration Constants (defined per variant in fp_vec_params.h)
 * ============================================================================ */

#define FP52_RADIX   52
#define FP52_MASK    ((uint64_t)((1ULL << FP52_RADIX) - 1))
#define FP52_VEC_MASK _mm512_set1_epi64((long long)FP52_MASK)
#define FP52_ZERO     _mm512_setzero_si512()

/* Lane masks for 4x2 layout */
static const __mmask8 MASK_LO = 0x55;  /* Even lanes (0, 2, 4, 6) */
static const __mmask8 MASK_HI = 0xAA;  /* Odd lanes (1, 3, 5, 7) */

/* ============================================================================
 * Type Definitions
 * ============================================================================ */

/**
 * @brief 8-way vectorized field element (SoA layout)
 * 
 * Each limb[i] contains the i-th limb of 8 independent field elements,
 * packed into a 512-bit register.
 */
typedef struct {
    __m512i limb[9];  /* 9 limbs x 52-bit radix */
} fp8_52;

/**
 * @brief 4-way vectorized field element (4x2 layout)
 * 
 * Each zmm[i] contains 4 field elements with 2 limbs each:
 * zmm[i] = [a0.limb_i, a0.limb_{i+5}, a1.limb_i, a1.limb_{i+5}, ...]
 */
typedef struct {
    __m512i zmm[5];
} fp4_52;

/**
 * @brief 8-way vectorized GF(p^2) element
 */
typedef struct vfp2_t {
    fp8_52 re;
    fp8_52 im;
} vfp2_t;

/**
 * @brief 4-way vectorized GF(p^2) element (for 2x2x2 layout)
 */
typedef struct vfp2_4t {
    fp4_52 re;
    fp4_52 im;
} vfp2_4t;

/**
 * @brief Scalar field element in 52-bit radix representation
 */
typedef uint64_t fp52_t[9];

/**
 * @brief Scalar GF(p^2) element in 52-bit radix representation
 */
typedef struct fp2_52t {
    fp52_t re, im;
} fp2_52t;

/* ============================================================================
 * AVX-512 Intrinsic Macros
 * ============================================================================ */

/* Packed 64-bit integer arithmetic (AVX-512IFMA) */
#define VADD(X, Y)            _mm512_add_epi64(X, Y)
#define VMADD(W, X, Y, Z)     _mm512_mask_add_epi64(W, X, Y, Z)
#define VSUB(X, Y)            _mm512_sub_epi64(X, Y)
#define VMSUB(W, X, Y, Z)     _mm512_mask_sub_epi64(W, X, Y, Z)
#define VMUL(X, Y)            _mm512_mul_epu32(X, Y)
#define VMACLO(X, Y, Z)       _mm512_madd52lo_epu64(X, Y, Z)
#define VMACHI(X, Y, Z)       _mm512_madd52hi_epu64(X, Y, Z)

/* Bitwise logical operations */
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

/* Broadcast operations */
#define VZERO                 _mm512_setzero_si512()
#define VSET1(X)              _mm512_set1_epi64(X)
#define VSET(X7, X6, X5, X4, X3, X2, X1, X0) \
                              _mm512_set_epi64(X7, X6, X5, X4, X3, X2, X1, X0)
#define VEXTR256(X, Y)        _mm512_extracti64x4_epi64(X, Y)
#define VEXTR64(X, Y)         _mm256_extract_epi64(X, Y)

/* Permutation & shuffle operations */
#define VPERM(X, Y)           _mm512_permutex_epi64(X, Y)
#define VZPERM(X, Y, Z)       _mm512_maskz_permutex_epi64(X, Y, Z)
#define VPERMV(X, Y)          _mm512_permutexvar_epi64(X, Y)
#define VSHUF(X, Y)           _mm512_shuffle_epi32(X, Y)
#define VZSHUF(X, Y, Z)       _mm512_maskz_shuffle_epi32(X, Y, Z)
#define VMBLEND(X, Y, Z)      _mm512_mask_blend_epi64(X, Y, Z)
#define VALIGNR(X, Y, Z)      _mm512_alignr_epi64(X, Y, Z)

/* ============================================================================
 * 8-way Fp2 Arithmetic Functions
 * ============================================================================ */

/**
 * @brief 8-way parallel Fp2 addition
 * @param r Output: r = a + b (8 independent Fp2 additions)
 */
void fp2_add_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);

/**
 * @brief 8-way parallel Fp2 subtraction
 * @param r Output: r = a - b (8 independent Fp2 subtractions)
 */
void fp2_sub_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);

/**
 * @brief 8-way parallel Fp2 multiplication
 * @param r Output: r = a * b (8 independent Fp2 multiplications)
 */
void fp2_mul_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);

/**
 * @brief 8-way parallel Fp2 squaring
 * @param r Output: r = a^2 (8 independent Fp2 squarings)
 */
void fp2_sqr_8x1x1w(vfp2_t *r, const vfp2_t *a);

/* ============================================================================
 * 4-way Fp2 Arithmetic Functions (4x1x2 layout)
 * ============================================================================ */

/**
 * @brief 4-way parallel Fp2 addition (4x1x2 layout)
 */
void fp2_add_4x1x2w(vfp2_4t *r, const vfp2_4t *a, const vfp2_4t *b);

/**
 * @brief 4-way parallel Fp2 subtraction (4x1x2 layout)
 */
void fp2_sub_4x1x2w(vfp2_4t *r, const vfp2_4t *a, const vfp2_4t *b);

/**
 * @brief 4-way parallel Fp2 multiplication (4x1x2 layout)
 */
void fp2_mul_4x1x2w(vfp2_4t *r, const vfp2_4t *a, const vfp2_4t *b);

/**
 * @brief 4-way parallel Fp2 squaring (4x1x2 layout)
 */
void fp2_sqr_4x1x2w(vfp2_4t *r, const vfp2_4t *a);

/* ============================================================================
 * 4-way Fp2 Arithmetic Functions (4x2x1 layout)
 * ============================================================================ */

/**
 * @brief 4-way parallel Fp2 multiplication (4x2x1 layout)
 * Input format: |a1|a0|b1|b0|... (4 Fp2 elements packed in 2 lanes each)
 */
void fp2_mul_4x2x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);

/**
 * @brief 4-way parallel Fp2 squaring (4x2x1 layout)
 */
void fp2_sqr_4x2x1w(fp8_52 *r, const fp8_52 *a);

/* ============================================================================
 * 2-way Fp2 Arithmetic Functions (2x4x1 layout)
 * ============================================================================ */

/**
 * @brief 2-way parallel Fp2 multiplication (2x4x1 layout)
 * Input format: <0 | a1 | 0 | a0> and <0 | b1 | 0 | b0>
 */
void fp2_mul_2x4x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);

/* ============================================================================
 * 2-way Fp2 Arithmetic Functions (2x2x2 layout)
 * ============================================================================ */

/**
 * @brief 2-way parallel Fp2 multiplication (2x2x2 layout)
 * Input format: <a1 | a0> and <b1 | b0>
 */
void fp2_mul_2x2x2w(fp4_52 *r, const fp4_52 *a, const fp4_52 *b);

/**
 * @brief 2-way parallel Fp2 squaring (2x2x2 layout)
 */
void fp2_sqr_2x2x2w(fp4_52 *r, const fp4_52 *a);

#endif /* FP_VEC_H */
