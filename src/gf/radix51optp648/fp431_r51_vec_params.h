#ifndef FP431_R51_VEC_PARAMS_H
#define FP431_R51_VEC_PARAMS_H

#include <immintrin.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#define FP51_LIMBS          13
#define FP51_RADIX          51
#define FP51_MASK           ((uint64_t)((1ULL << FP51_RADIX) - 1))
#define FP51_VEC_MASK       _mm512_set1_epi64((long long)FP51_MASK)
#define FP51_PACKED_WORDS   ((FP51_LIMBS + 1) / 2)
#define FP51_PRODUCT_LIMBS  (2 * FP51_LIMBS + 1)
#define FP51_FOLD_SHIFT     3
#define FP51_SCALAR_WORDS   11
#define FP51_4Wlimbs        FP51_PACKED_WORDS

typedef struct {
    __m512i limb[FP51_LIMBS];
} fp8_51;

typedef struct {
    __m512i zmm[FP51_PACKED_WORDS];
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
#define Nlimbs FP51_LIMBS
#define Radix FP51_RADIX
#define Nbits 648
#define Nbytes 81

typedef uint64_t digit_t;
typedef digit_t fp51_t[Nlimbs];

typedef struct fp2_51t
{
    fp51_t re, im;
} fp2_51t;

/* p = 2^192*3^243*5^28*7^2-1, little-endian RADIX-51 limbs. */
static const uint64_t P51[FP51_LIMBS] = {
    0x0007ffffffffffffULL, 0x0007ffffffffffffULL, 0x0007ffffffffffffULL,
    0x00010d7fffffffffULL, 0x0002b4c1ec4e9a44ULL, 0x0006a3c1fe060c95ULL,
    0x0002090caddee869ULL, 0x00051b3b9ae29c0dULL, 0x0004d474f54cc513ULL,
    0x0002a5de1803eeb9ULL, 0x00015188a81d1430ULL, 0x00037e9fc5a6d298ULL,
    0x0000000daf81dcb4ULL
};

static const uint64_t P51_X2[FP51_LIMBS] = {
    0x0007fffffffffffeULL, 0x0007ffffffffffffULL, 0x0007ffffffffffffULL,
    0x00021affffffffffULL, 0x00056983d89d3488ULL, 0x00054783fc0c192aULL,
    0x000412195bbdd0d3ULL, 0x0002367735c5381aULL, 0x0001a8e9ea998a27ULL,
    0x00054bbc3007dd73ULL, 0x0002a311503a2860ULL, 0x0006fd3f8b4da530ULL,
    0x0000001b5f03b968ULL
};

static const uint64_t P51_X4[FP51_LIMBS] = {
    0x0007fffffffffffcULL, 0x0007ffffffffffffULL, 0x0007ffffffffffffULL,
    0x000435ffffffffffULL, 0x0002d307b13a6910ULL, 0x00028f07f8183255ULL,
    0x00002432b77ba1a7ULL, 0x00046cee6b8a7035ULL, 0x000351d3d533144eULL,
    0x00029778600fbae6ULL, 0x00054622a07450c1ULL, 0x0005fa7f169b4a60ULL,
    0x00000036be0772d1ULL
};

static const uint64_t P51_X8[FP51_LIMBS] = {
    0x0007fffffffffff8ULL, 0x0007ffffffffffffULL, 0x0007ffffffffffffULL,
    0x00006bffffffffffULL, 0x0005a60f6274d221ULL, 0x00051e0ff03064aaULL,
    0x000048656ef7434eULL, 0x0000d9dcd714e06aULL, 0x0006a3a7aa66289dULL,
    0x00052ef0c01f75ccULL, 0x00028c4540e8a182ULL, 0x0003f4fe2d3694c1ULL,
    0x0000006d7c0ee5a3ULL
};

/* R_51 = 2^(51*13) mod p. */
static const uint64_t R51[FP51_LIMBS] = {
    0x00000000000095a5ULL, 0x0000000000000000ULL, 0x0000000000000000ULL,
    0x0006cc8000000000ULL, 0x0004a078f18cea7aULL, 0x00008b1dc0c6f858ULL,
    0x0003c9a1320e9b20ULL, 0x0003c16f471db48cULL, 0x0002fdd836d08c3cULL,
    0x0000d3e03b851b6aULL, 0x0001e912b881db88ULL, 0x000464fb82e7b35eULL,
    0x000000074bd7ba9dULL
};

static const uint64_t ONE_51[FP51_LIMBS] = {
    0x00000000000095a5ULL, 0x0000000000000000ULL, 0x0000000000000000ULL,
    0x0006cc8000000000ULL, 0x0004a078f18cea7aULL, 0x00008b1dc0c6f858ULL,
    0x0003c9a1320e9b20ULL, 0x0003c16f471db48cULL, 0x0002fdd836d08c3cULL,
    0x0000d3e03b851b6aULL, 0x0001e912b881db88ULL, 0x000464fb82e7b35eULL,
    0x000000074bd7ba9dULL
};

/* R_51^2 = 2^(2*51*13) mod p. */
static const uint64_t R2_51[FP51_LIMBS] = {
    0x000304e9ff1e4a6aULL, 0x00011e12441f2be2ULL, 0x0004aad801cf677dULL,
    0x000607c10157780bULL, 0x0004badb4421563bULL, 0x000779ba04e11028ULL,
    0x00049fbfc2677c6cULL, 0x0006b2a315449f26ULL, 0x0003a0a3d3e88f78ULL,
    0x00048166dd9ac25aULL, 0x0002de4ba552569cULL, 0x0003e67f1271796cULL,
    0x000000026c0d71c2ULL
};

/* 2^(2*64*11 - 51*13) mod p: converts R_51 values to scalar R_64 values. */
static const uint64_t montRdiv51[FP51_SCALAR_WORDS] = {
    0x2abc7d076958f2c7ULL, 0x00000002569621eeULL, 0x0000000000000000ULL,
    0xf9a042c04e8b1703ULL, 0x599e41ef2cadf632ULL, 0x90f2dc3f652fc715ULL,
    0x6aacb27fcacbe876ULL, 0x3f3ca59a8a245a93ULL, 0xa6aef05635883251ULL,
    0x6d06161774be998bULL, 0x0000000000000097ULL
};

/* 2^(51*13) mod p: converts scalar R_64 values to RADIX-51 Montgomery limbs. */
static const uint64_t montRmul51[FP51_SCALAR_WORDS] = {
    0x00000000000095a5ULL, 0x0000000000000000ULL, 0x0000000000000000ULL,
    0x4a078f18cea7ad99ULL, 0x6c80458ee0637c2cULL, 0xe3b6918f2684c83aULL,
    0xd836d08c3c782de8ULL, 0x069f01dc28db52fdULL, 0x66bc7a44ae2076e2ULL,
    0xbd7ba9d8c9f705cfULL, 0x0000000000000074ULL
};

#endif
