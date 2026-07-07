#ifndef FP431_R51_VEC_PARAMS_H
#define FP431_R51_VEC_PARAMS_H

#include <immintrin.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#define FP51_LIMBS   9
#define FP51_RADIX   51
#define FP51_MASK    ((uint64_t)((1ULL << FP51_RADIX) - 1))
#define FP51_VEC_MASK _mm512_set1_epi64((long long)FP51_MASK)
#define FP51_PACKED_WORDS ((FP51_LIMBS + 1) / 2)
#define FP51_PRODUCT_LIMBS (2 * FP51_LIMBS + 1)
#define FP51_4Wlimbs 4

typedef struct {
    __m512i limb[FP51_LIMBS];
} fp8_51;

typedef struct {
    __m512i zmm[5];
} fp4_51;

typedef struct vfp2_51
{
    fp8_51 re;
    fp8_51 im;
} vfp2_51;
typedef vfp2_51 vfp2_t;

#define sspint int64_t
#define spint uint64_t
#define dpint __uint128_t
#define sdpint __int128_t
#define Wordlength 64
#define Nlimbs 9
#define Radix 51
#define Nbits 431
#define Nbytes 54

typedef uint64_t digit_t;
typedef digit_t fp51_t[Nlimbs];

typedef struct fp2_51t
{
    fp51_t re, im;
} fp2_51t;

/* p = 2^129*3^164*5^18-1, little-endian RADIX-51 limbs. */
static const uint64_t P51[9] = {
    0x0007ffffffffffffULL,
    0x0007ffffffffffffULL,
    0x0007da5147ffffffULL,
    0x0004e81e9a359f32ULL,
    0x0007ef3ecff19309ULL,
    0x000727f5d5b228eeULL,
    0x0004f14345e955bfULL,
    0x0000c03486309233ULL,
    0x00000000006a0bf4ULL
};

static const uint64_t P51_X2[9] = {
    0x0007fffffffffffeULL,
    0x0007ffffffffffffULL,
    0x0007b4a28fffffffULL,
    0x0001d03d346b3e65ULL,
    0x0007de7d9fe32613ULL,
    0x00064febab6451ddULL,
    0x0001e2868bd2ab7fULL,
    0x000180690c612467ULL,
    0x0000000000d417e8ULL
};

static const uint64_t P51_X4[9] = {
    0x0007fffffffffffcULL,
    0x0007ffffffffffffULL,
    0x000769451fffffffULL,
    0x0003a07a68d67ccbULL,
    0x0007bcfb3fc64c26ULL,
    0x00049fd756c8a3bbULL,
    0x0003c50d17a556ffULL,
    0x000300d218c248ceULL,
    0x0000000001a82fd0ULL
};

static const uint64_t P51_X8[9] = {
    0x0007fffffffffff8ULL,
    0x0007ffffffffffffULL,
    0x0006d28a3fffffffULL,
    0x000740f4d1acf997ULL,
    0x000779f67f8c984cULL,
    0x00013faead914777ULL,
    0x00078a1a2f4aadffULL,
    0x000601a43184919cULL,
    0x0000000003505fa0ULL
};

/* R_51 = 2^(51*9) mod p. */
static const uint64_t R51[9] = {
    0x000000000134fef75ULL,
    0x00000000000000000ULL,
    0x00021ea218000000ULL,
    0x0001c6ae8c7b982bULL,
    0x0002eab257b31628ULL,
    0x00030f1fa2c39c00ULL,
    0x0005099d8117160bULL,
    0x00041ae060a42f82ULL,
    0x000000000043c03dULL
};

static const uint64_t ONE_51[9] = {
    0x000000000134fef75ULL,
    0x00000000000000000ULL,
    0x00021ea218000000ULL,
    0x0001c6ae8c7b982bULL,
    0x0002eab257b31628ULL,
    0x00030f1fa2c39c00ULL,
    0x0005099d8117160bULL,
    0x00041ae060a42f82ULL,
    0x000000000043c03dULL
};

/* R_51^2 = 2^(2*51*9) mod p. */
static const uint64_t R2_51[9] = {
    0x00071cbdd92e8806ULL,
    0x000223c69f9831f8ULL,
    0x00042b0df86c1ecbULL,
    0x00010a23471ef3f8ULL,
    0x00028c25e24f1de2ULL,
    0x00035458e6eb15ceULL,
    0x00006a373b89d9fbULL,
    0x0006cefa1fcf4fe7ULL,
    0x00000000005e95ceULL
};

/* 2^437: converts R_51=2^459 Montgomery values to scalar R_64=2^448 via fp_mul. */
static const uint64_t montRdiv51[7] = {
    0x000000000000004dULL,
    0x0000000000000000ULL,
    0x973bbe3b54d56356ULL,
    0xd0a1b7456c61bc5dULL,
    0xd5207d875cb4d80eULL,
    0x6c80cf2dbb0fe344ULL,
    0x00001a6794c60674ULL
};

/* 2^459 mod p: converts scalar R_64=2^448 values to RADIX-51 Montgomery limbs. */
static const uint64_t montRmul51[7] = {
    0x00000000134fef75ULL,
    0x0000000000000000ULL,
    0x5d18f7305687a886ULL,
    0x2eab257b3162838dULL,
    0x582d878fd161ce00ULL,
    0x1485f0542676045cULL,
    0x000043c03d835c0cULL
};

#endif
