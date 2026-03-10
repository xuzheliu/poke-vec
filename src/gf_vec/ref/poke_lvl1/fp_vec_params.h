/**
 * @file fp_vec_params.h
 * @brief P431 (poke_lvl1) specific parameters for vectorized arithmetic
 * 
 * This file contains the prime-specific constants for the 52-bit radix
 * representation used in AVX-512 vectorized field arithmetic.
 */

#ifndef FP_VEC_PARAMS_H
#define FP_VEC_PARAMS_H

#include <immintrin.h>
#include <stdint.h>

/* Number of 52-bit limbs required for the field */
#define FP52_LIMBS   9
#define FP52_RADIX   52
#define FP52_MASK    ((uint64_t)((1ULL << FP52_RADIX) - 1))
#define FP52_VEC_MASK _mm512_set1_epi64((long long)FP52_MASK)
#define FP52_ZERO     _mm512_setzero_si512()

/* Lane masks for 4x2 layout */
static const __mmask8 MASK_LO = 0x55;  /* Even lanes (0, 2, 4, 6) */
static const __mmask8 MASK_HI = 0xAA;  /* Odd lanes (1, 3, 5, 7) */

/* Prime p = 2^129 * 3^164 * 5^18 - 1 in 52-bit radix (LSB first) */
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

/* Montgomery constant R = B^9 mod p (1 in Montgomery form) */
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

/* Alias for ONE_52 */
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

/* R^2 = B^18 mod p (for Montgomery conversion) */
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

/* 2p for lazy reduction (currently same as P, update if using 2p) */
static const uint64_t vp434x2[9] = {
    0x000fffffffffffffULL,
    0x000fffffffffffffULL,
    0x0005f69451ffffffULL,
    0x00099d03d346b3e6ULL,
    0x00077ef3ecff1930ULL,
    0x000ff93faead9147ULL,
    0x000673c50d17a556ULL,
    0x0000f4180690c6124ULL,
    0x000000000006a0bULL
};

/* 2^428 mod p  (= 2^428 since 2^428 < p)
 * Used by mp_52to64: fp_mul(b, repacked, montRdiv) converts
 * from R_52=2^468 Montgomery domain to R_64=2^448 Montgomery domain.
 * Algebra: (a*2^468) * 2^428 * 2^{-448} = a*2^448.
 * Previous value 2^448 was Montgomery "1" (identity) — a no-op bug. */
static const uint64_t montRdiv[7] = {
    0x0000000000000000ULL,
    0x0000000000000000ULL,
    0x0000000000000000ULL,
    0x0000000000000000ULL,
    0x0000000000000000ULL,
    0x0000000000000000ULL,
    0x0000100000000000ULL
};

/* 2^468 mod p */
static const uint64_t montRmul[7] = {
    0x000000269fdeeb47ULL,
    0x0000000000000000ULL,
    0x03f963f8d1599742ULL,
    0x2cb73c8997f2a1bcULL,
    0x3a991a20c852dbbaULL,
    0x0a88aa6c384f847eULL,
    0x00000b363c07b53cULL
};

#endif /* FP_VEC_PARAMS_H */
