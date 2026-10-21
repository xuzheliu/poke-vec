#include <poke.h>
#include <curve.h>
#include <curve_extras.h>
#include <endomorphism_action.h>
#include <torsion_constants.h>
#include <fips202.h>
#include <intbig.h>
#include <quaternion.h>
#include <rng.h>
#include <klpt.h>
#include <hd_opt.h>
#include <bench.h>
#include <mp.h>
#include <gmp.h>
#include <x86intrin.h>
#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <sys/wait.h>

enum { PK_KEM, PK_TAIL, PK_FULL, PK_VXADD, PK_XDBMUL,
       PK_CUBICAL, PK_BATCH, PK_TATE };

static int pk_case;
int pk_kem(int, char **);
#ifdef POKE_TEST_RADIX52
#define fp2_vt fp2_52t
#define ec_point_vt ec_point_52t
#define ecvto64 ec52to64
#define ec64tov ec64to52
#define FPv_LIMBS FP52_LIMBS
#define mp_vto64 mp_52to64
#define mp_64tov mp_64to52
#define ec_curve_vt ec_curve_52t
#define ec_basis_vt ec_basis_52t
#define Pv P52
#define real_cubical __real_cubical_ladder2x_2x4x1x1w
#else
#define fp2_vt fp2_vec_t
#define ec_point_vt ec_point_51t
#define ecvto64 ec51to64
#define ec64tov ec64to51
#define FPv_LIMBS FP51_LIMBS
#define mp_vto64 mp_51to64
#define mp_64tov mp_64to51
#define ec_curve_vt ec_curve_51t
#define ec_basis_vt ec_basis_51t
#define Pv P51
#define real_cubical __real_cubical_ladder2x4x1x1w
#endif

typedef struct encrypt_fixture_t {
    const char *fixture_id;
    poke_pk_t pk;
    poke_sk_t sk;
    ec_basis_t E0_two;
    ec_basis_t E0_xy;
    ec_basis_t EA_two;
    ec_basis_t EA_xy;
    uint8_t message[32];
    uint8_t seed[32];
} encrypt_fixture_t;

typedef struct encrypt_state_t {
    digit_t beta_scalar[NWORDS_ORDER];
    digit_t omega_scalar[NWORDS_ORDER];
    digit_t omega_inv_scalar[NWORDS_ORDER];
    digit_t mask_xy_scalar[6][NWORDS_ORDER];
    ec_basis_t E0_two_after_eval;
    ec_basis_t E0_xy_after_eval;
    ec_basis_t EA_two_after_eval;
    ec_basis_t EA_xy_after_eval;
    ec_curve_t EB;
    ec_curve_t EAB;
    ec_basis_t EAB_xy;
} encrypt_state_t;

const encrypt_fixture_t *
fixture_get(void);

int
scalar_encrypt_replay(poke_ct_t *ct, encrypt_state_t *checkpoints);

int test_rand_matrix(ibz_mat_2x2_t, const ibz_t *, shake256ctx *);
int test_rand_unit(ibz_t *, const ibz_t *, shake256ctx *);

typedef enum {
    POKE_ENCRYPT_STAGE_RAND_INPUTS = 0,
    POKE_ENCRYPT_STAGE_CONVERSION_ROUNDTRIP,
    POKE_ENCRYPT_STAGE_KERNEL_E0,
    POKE_ENCRYPT_STAGE_KERNEL_EA,
    POKE_ENCRYPT_STAGE_ISOG_EB_CURVE,
    POKE_ENCRYPT_STAGE_ISOG_EAB_CURVE,
    POKE_ENCRYPT_STAGE_ISOG_EB_POINTS,
    POKE_ENCRYPT_STAGE_ISOG_EAB_POINTS,
    POKE_ENCRYPT_STAGE_XMUL_EB_PQ2,
    POKE_ENCRYPT_STAGE_XMUL_EAB_PQ2,
    POKE_ENCRYPT_STAGE_PAQ_EB,
    POKE_ENCRYPT_STAGE_PAQ_EAB,
    POKE_ENCRYPT_STAGE_TAIL_R0,
    POKE_ENCRYPT_STAGE_TAIL_R1,
    POKE_ENCRYPT_STAGE_TAIL_R2,
    POKE_ENCRYPT_STAGE_TAIL_R3,
    POKE_ENCRYPT_STAGE_TAIL_R4,
    POKE_ENCRYPT_STAGE_TAIL_R5,
    POKE_ENCRYPT_STAGE_TAIL_R6,
    POKE_ENCRYPT_STAGE_TAIL_R7,
    POKE_ENCRYPT_STAGE_CT_FIELD_EB,
    POKE_ENCRYPT_STAGE_CT_FIELD_EAB,
    POKE_ENCRYPT_STAGE_HASH_INPUT,
    POKE_ENCRYPT_STAGE_DECRYPT_PREP,
    POKE_ENCRYPT_STAGE_DIM2_EVAL,
    POKE_ENCRYPT_STAGE_COUNT
} encrypt_stage_t;

extern const char *const encrypt_stage_names[POKE_ENCRYPT_STAGE_COUNT];

const char *
encrypt_stage_name(encrypt_stage_t stage);

void
encrypt_curvev_to64(ec_curve_t *dst, const ec_point_vt *a24_src);

int
encrypt_point_equal(const ec_point_t *a, const ec_point_t *b);

int
encrypt_curve_equal(const ec_curve_t *a, const ec_curve_t *b);

int
encrypt_conversion_test(void);

#if POKE_TEST_LEVEL == 3 || POKE_TEST_LEVEL == 5
#endif

int
test_rand_matrix(ibz_mat_2x2_t mat22, const ibz_t *modulus, shake256ctx *state)
{
    ibz_t gcd, det;
    ibz_init(&gcd);
    ibz_init(&det);
    while (1) {
        if (state != NULL) {
            ibz_rand_interval_with_state(&mat22[0][0], &ibz_const_zero, modulus, state);
            ibz_rand_interval_with_state(&mat22[0][1], &ibz_const_zero, modulus, state);
            ibz_rand_interval_with_state(&mat22[1][0], &ibz_const_zero, modulus, state);
            ibz_rand_interval_with_state(&mat22[1][1], &ibz_const_zero, modulus, state);
        } else {
            ibz_rand_interval(&mat22[0][0], &ibz_const_zero, modulus);
            ibz_rand_interval(&mat22[0][1], &ibz_const_zero, modulus);
            ibz_rand_interval(&mat22[1][0], &ibz_const_zero, modulus);
            ibz_rand_interval(&mat22[1][1], &ibz_const_zero, modulus);
        }
        ibz_mul(&det, &mat22[0][0], &mat22[1][1]);
        ibz_mul(&gcd, &mat22[0][1], &mat22[1][0]);
        ibz_sub(&det, &det, &gcd);
        ibz_gcd(&gcd, &det, modulus);
        if (ibz_is_one(&gcd)) {
            break;
        }
    }
    ibz_finalize(&gcd);
    ibz_finalize(&det);
    return 1;
}

int
test_rand_unit(ibz_t *q, const ibz_t *modulus, shake256ctx *state)
{
    ibz_t gcd;
    ibz_init(&gcd);
    while (1) {
        if (state != NULL) {
            ibz_rand_interval_with_state(q, &ibz_const_zero, modulus, state);
        } else {
            ibz_rand_interval(q, &ibz_const_zero, modulus);
        }
        ibz_gcd(&gcd, q, modulus);
        if (ibz_is_one(&gcd)) {
            break;
        }
    }
    ibz_finalize(&gcd);
    return 1;
}

static const uint8_t FIXTURE_PK_BYTES[2472] = {
    0x8f, 0xdd, 0x55, 0xdf, 0x92, 0x81, 0xd6, 0xa7, 0x4c, 0x47, 0xe5, 0x58,
    0x41, 0x5a, 0xec, 0x0c, 0x21, 0x5e, 0x46, 0x23, 0xb3, 0xa3, 0x8a, 0x8b,
    0x35, 0x57, 0xfa, 0xd0, 0x2b, 0x35, 0x02, 0x1a, 0xd7, 0x7c, 0x0e, 0x5a,
    0xa9, 0x29, 0x99, 0xb5, 0x33, 0x18, 0xc5, 0x74, 0x32, 0xe0, 0xc0, 0x29,
    0x0e, 0x4d, 0x98, 0xbb, 0xd6, 0x07, 0x00, 0x00, 0x49, 0xcb, 0x79, 0x4f,
    0xa6, 0xaf, 0xef, 0x7d, 0x85, 0xdf, 0xe1, 0x87, 0x05, 0x49, 0x71, 0xa7,
    0x2c, 0xd4, 0xce, 0x8c, 0x1d, 0x8c, 0x88, 0xb4, 0x12, 0x36, 0xe1, 0x09,
    0x57, 0xbb, 0xed, 0x12, 0xce, 0x65, 0xab, 0x69, 0xcf, 0x73, 0xef, 0xb2,
    0x59, 0x33, 0x85, 0x54, 0x72, 0x9e, 0xc9, 0x4a, 0xc3, 0xb6, 0x97, 0x01,
    0x6b, 0x1f, 0x00, 0x00, 0xfd, 0x69, 0x02, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0xf6, 0xc8, 0xd5, 0xef,
    0x95, 0x9f, 0xb8, 0x2c, 0xb0, 0x19, 0x41, 0xf8, 0x2d, 0xf4, 0xbb, 0xa2,
    0xed, 0xc4, 0x22, 0xb5, 0x00, 0x01, 0xc3, 0x09, 0xeb, 0x22, 0x12, 0xb4,
    0xa9, 0x59, 0x23, 0x34, 0x8a, 0x95, 0x6e, 0xdc, 0xe1, 0x62, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x62, 0xac, 0xd6, 0xb7,
    0x64, 0xa0, 0xf5, 0x29, 0xd3, 0x51, 0x39, 0x56, 0x90, 0x16, 0x3b, 0xc3,
    0x17, 0x21, 0x3a, 0x5a, 0x87, 0x13, 0x8c, 0x88, 0x19, 0x49, 0xab, 0xb6,
    0xa1, 0x82, 0x9b, 0x77, 0xca, 0x46, 0xcb, 0x6b, 0xe9, 0xaf, 0x07, 0xc8,
    0x6b, 0x9d, 0x7d, 0x68, 0x7e, 0x76, 0x06, 0xd6, 0xac, 0x5f, 0x23, 0x9a,
    0xe9, 0x4d, 0x00, 0x00, 0xd2, 0x72, 0xde, 0x93, 0xe9, 0xeb, 0x7b, 0x5f,
    0xe1, 0x77, 0xf8, 0x61, 0x41, 0x52, 0xdc, 0xa9, 0x1f, 0x5a, 0xb1, 0xfc,
    0xd6, 0x3d, 0x6f, 0xbc, 0xf8, 0x73, 0xc4, 0x88, 0x15, 0x6a, 0x78, 0x64,
    0x91, 0x1e, 0x21, 0x95, 0xf2, 0xc1, 0x7b, 0xc2, 0xbf, 0x92, 0x64, 0x86,
    0x39, 0xf9, 0x36, 0x04, 0x55, 0xef, 0x6b, 0xbd, 0x5d, 0x22, 0x00, 0x00,
    0xfd, 0x69, 0x02, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0xf6, 0xc8, 0xd5, 0xef, 0x95, 0x9f, 0xb8, 0x2c,
    0xb0, 0x19, 0x41, 0xf8, 0x2d, 0xf4, 0xbb, 0xa2, 0xed, 0xc4, 0x22, 0xb5,
    0x00, 0x01, 0xc3, 0x09, 0xeb, 0x22, 0x12, 0xb4, 0xa9, 0x59, 0x23, 0x34,
    0x8a, 0x95, 0x6e, 0xdc, 0xe1, 0x62, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x70, 0xaf, 0x67, 0xe3, 0x5f, 0x76, 0x7b, 0xa6, 0xdd, 0x7d, 0x55, 0x55,
    0xf6, 0xfb, 0x70, 0x62, 0x26, 0x14, 0xff, 0xf6, 0x06, 0xa2, 0xa1, 0x1d,
    0xe8, 0xaf, 0x0c, 0x72, 0xe0, 0xfc, 0x09, 0x82, 0x9a, 0x7b, 0x25, 0x52,
    0x29, 0x12, 0x68, 0x3f, 0x94, 0xb1, 0x12, 0x93, 0x5b, 0x47, 0x78, 0x3f,
    0x7c, 0x2d, 0x0b, 0x60, 0x31, 0x27, 0x00, 0x00, 0x2c, 0x00, 0x5f, 0x6f,
    0x34, 0x33, 0x1a, 0x0b, 0xcb, 0x92, 0x43, 0xc1, 0xbc, 0x44, 0x75, 0x01,
    0x8b, 0x91, 0x82, 0x47, 0x53, 0x4a, 0xec, 0x3c, 0x9b, 0x18, 0x46, 0xa2,
    0xc0, 0x4b, 0x6b, 0x77, 0x93, 0xec, 0xed, 0x83, 0x0f, 0xe4, 0xf1, 0x66,
    0xb6, 0xbb, 0x19, 0x2f, 0x71, 0xcc, 0xda, 0xed, 0x23, 0xa7, 0xc9, 0xb6,
    0x90, 0x1d, 0x00, 0x00, 0x58, 0x30, 0x52, 0x0e, 0x0d, 0xc0, 0x5e, 0x20,
    0x8f, 0xae, 0xaa, 0xcd, 0x4c, 0xd3, 0x68, 0x70, 0x2b, 0x0b, 0x3d, 0x0c,
    0xe2, 0xe1, 0x48, 0x7a, 0xa8, 0x3f, 0x90, 0xe6, 0xf2, 0xe6, 0xed, 0x8b,
    0x8e, 0x95, 0x3a, 0xab, 0x25, 0x68, 0x2b, 0x56, 0xba, 0x56, 0x29, 0x44,
    0x86, 0xcc, 0xc0, 0x07, 0x7a, 0x3f, 0x41, 0x0b, 0xff, 0x5b, 0x00, 0x00,
    0x2c, 0xd1, 0xe8, 0x27, 0x4c, 0x30, 0xb3, 0x5b, 0x0e, 0xbd, 0xae, 0x57,
    0x34, 0x86, 0x6d, 0xbc, 0xbd, 0x7d, 0x7d, 0x5e, 0xce, 0xb3, 0x8b, 0x2e,
    0x6b, 0xa1, 0x5a, 0xcc, 0x05, 0xf3, 0x1f, 0x15, 0xd4, 0x3e, 0x42, 0xfb,
    0x7f, 0x11, 0xbb, 0xaa, 0x58, 0x2f, 0xf2, 0x26, 0x91, 0x0f, 0xc5, 0xe7,
    0x06, 0xb7, 0x35, 0x73, 0xf1, 0x43, 0x00, 0x00, 0xbb, 0x63, 0xff, 0x55,
    0xfd, 0xb7, 0xaa, 0x92, 0xc2, 0xe2, 0xed, 0x7c, 0x6e, 0x11, 0xf2, 0xad,
    0xb3, 0xa4, 0x28, 0x26, 0x2b, 0x1b, 0x1a, 0x0b, 0x55, 0xc2, 0xc3, 0x16,
    0xa3, 0xc6, 0x5e, 0xa2, 0x98, 0x2e, 0x7f, 0x5d, 0x69, 0x9a, 0xd6, 0x48,
    0x79, 0x55, 0x03, 0x30, 0x83, 0xa1, 0x6d, 0xb5, 0x7c, 0x8e, 0x29, 0x6b,
    0x23, 0x17, 0x00, 0x00, 0x50, 0xa4, 0xf4, 0xb4, 0x09, 0x32, 0x48, 0xf2,
    0xdd, 0x0c, 0x8d, 0x71, 0x17, 0x5c, 0x10, 0xc0, 0x01, 0xb4, 0x50, 0x7b,
    0xc9, 0x26, 0xce, 0xac, 0xb4, 0x07, 0xd8, 0x24, 0xd3, 0x70, 0x80, 0x90,
    0x2b, 0x0d, 0xd8, 0x75, 0x8f, 0x1a, 0x00, 0x1b, 0x9e, 0x5e, 0x43, 0x48,
    0x81, 0xea, 0xc1, 0xf0, 0x69, 0x5c, 0xbb, 0x55, 0x19, 0x58, 0x00, 0x00,
    0x22, 0x4a, 0x44, 0xe2, 0x72, 0x39, 0xbc, 0x26, 0x38, 0xa9, 0x1f, 0xfa,
    0xde, 0x29, 0x8c, 0x12, 0xf6, 0x81, 0x1d, 0x68, 0x81, 0x70, 0x0c, 0xef,
    0x97, 0x52, 0xa3, 0xa7, 0x8b, 0x80, 0xb5, 0xdd, 0xbe, 0xef, 0x18, 0x18,
    0x37, 0x32, 0x82, 0xa8, 0xc2, 0x9b, 0x8f, 0x94, 0x15, 0x11, 0xf2, 0xf2,
    0x70, 0xee, 0x03, 0x69, 0xdc, 0x36, 0x00, 0x00, 0xb7, 0xcd, 0x39, 0x50,
    0x09, 0x72, 0xc0, 0x2f, 0x8f, 0x11, 0xb0, 0xf3, 0x5a, 0xfe, 0x04, 0x87,
    0xd1, 0xa8, 0x2b, 0x77, 0x41, 0xdd, 0x87, 0x4f, 0x92, 0x83, 0x67, 0xb8,
    0x6f, 0xff, 0xbd, 0x29, 0xb7, 0xc8, 0x95, 0x71, 0x75, 0x0a, 0x74, 0x0a,
    0x15, 0xd7, 0x55, 0xd9, 0x42, 0x2f, 0xcd, 0xf0, 0x64, 0x68, 0x2b, 0x63,
    0x07, 0x65, 0x00, 0x00, 0x74, 0xcc, 0x45, 0x2e, 0x27, 0x07, 0x60, 0x11,
    0xce, 0x78, 0xfb, 0xec, 0x0d, 0x59, 0xcc, 0xd7, 0x14, 0x13, 0xb2, 0x87,
    0xc8, 0xee, 0xb4, 0x10, 0x62, 0xbe, 0xac, 0x1a, 0x16, 0x2f, 0x0c, 0x18,
    0xe6, 0xcb, 0x60, 0x10, 0x2d, 0xfb, 0xcf, 0xb8, 0x18, 0x6c, 0x33, 0x4b,
    0xbc, 0x08, 0x7a, 0x02, 0xd8, 0x24, 0x49, 0x73, 0x2e, 0x1d, 0x00, 0x00,
    0xb8, 0xe6, 0xb0, 0x25, 0xff, 0x09, 0x4c, 0xb5, 0x91, 0xae, 0x18, 0x0f,
    0xde, 0x79, 0x44, 0x0d, 0x1f, 0xc2, 0xbb, 0x79, 0x9e, 0x8b, 0xbb, 0x20,
    0x5c, 0x57, 0xeb, 0x44, 0x31, 0x0e, 0xfc, 0x2a, 0x7e, 0xf7, 0x93, 0x67,
    0x9b, 0xc3, 0xbd, 0x67, 0x20, 0x0b, 0x0e, 0xbb, 0x32, 0x6e, 0xf7, 0xca,
    0x2a, 0x80, 0x35, 0x90, 0x1d, 0x1a, 0x00, 0x00, 0x15, 0x30, 0x36, 0xf8,
    0x88, 0xc9, 0x3d, 0xcd, 0xf7, 0x06, 0x81, 0x0e, 0xf7, 0x92, 0xdc, 0x79,
    0x61, 0xb2, 0xc7, 0xe7, 0x37, 0xb3, 0x3e, 0x4b, 0x3a, 0xfa, 0xff, 0x7a,
    0x34, 0x13, 0xe0, 0x97, 0x1a, 0xd4, 0xaa, 0x8d, 0xfc, 0x18, 0x29, 0x53,
    0x6f, 0x10, 0x1e, 0x26, 0x42, 0x16, 0xdc, 0xbd, 0x7b, 0x5a, 0x76, 0x2a,
    0x54, 0x57, 0x00, 0x00, 0xea, 0x35, 0x5e, 0xd5, 0x2f, 0x8f, 0xcc, 0x25,
    0xfb, 0x66, 0xfb, 0xed, 0x2a, 0x75, 0x85, 0x2e, 0xd2, 0x80, 0x91, 0x2c,
    0x67, 0x9c, 0x57, 0x00, 0x09, 0x67, 0x06, 0x17, 0x84, 0xfb, 0x27, 0x58,
    0x38, 0xe8, 0x6c, 0x1f, 0x14, 0xa7, 0xed, 0xc1, 0xc7, 0x01, 0x2d, 0x1c,
    0xd5, 0xab, 0x56, 0x3a, 0x63, 0xcc, 0x00, 0x14, 0x39, 0x65, 0x00, 0x00,
    0x3d, 0x6e, 0x90, 0x7b, 0xc2, 0xaa, 0x5b, 0x25, 0x84, 0x3c, 0x5c, 0x8e,
    0xa6, 0xaa, 0x68, 0xb8, 0x51, 0xd5, 0x11, 0x36, 0xce, 0xf9, 0xa9, 0xa1,
    0x1b, 0xcc, 0x43, 0x6d, 0xe1, 0x42, 0xd4, 0xd0, 0xf2, 0x26, 0x35, 0x52,
    0xc7, 0x26, 0xcd, 0x28, 0x41, 0x2a, 0xa5, 0xa1, 0x76, 0xf9, 0xe1, 0x96,
    0x81, 0xc8, 0x9c, 0xf5, 0x8c, 0x64, 0x00, 0x00, 0xb6, 0x0e, 0x3e, 0x68,
    0x4c, 0xf3, 0x3c, 0x88, 0x9a, 0x3d, 0x0c, 0xc3, 0xd5, 0x0d, 0xde, 0x9c,
    0x8b, 0xa2, 0xdd, 0x92, 0x4d, 0xf0, 0x51, 0x9f, 0x76, 0xc0, 0xd6, 0xbd,
    0xfe, 0x86, 0xab, 0xd2, 0xf2, 0x74, 0x4b, 0x72, 0x36, 0xb6, 0xe3, 0xc4,
    0x9e, 0x4c, 0x70, 0xa2, 0x6a, 0x76, 0x17, 0x79, 0x9f, 0x18, 0xb1, 0x24,
    0xf7, 0x32, 0x00, 0x00, 0xaa, 0x95, 0x94, 0xda, 0x72, 0x37, 0xd6, 0x2d,
    0xcf, 0x89, 0x2d, 0x6c, 0x45, 0xd2, 0xce, 0xef, 0x4a, 0xe6, 0x71, 0x4d,
    0x35, 0xb5, 0x3e, 0x75, 0xe2, 0x9e, 0x01, 0x64, 0x9e, 0x14, 0x79, 0x79,
    0x35, 0xbb, 0xb5, 0xe3, 0x94, 0x43, 0xb5, 0xda, 0x8c, 0x4a, 0xa6, 0xea,
    0xfb, 0x21, 0xd1, 0x7e, 0x5d, 0x49, 0xc5, 0xb0, 0x7e, 0x4a, 0x00, 0x00,
    0x5a, 0xd8, 0x80, 0xb3, 0xfd, 0x8c, 0xd2, 0x9d, 0x47, 0xe4, 0xd5, 0xf3,
    0x7a, 0xf3, 0x50, 0x80, 0x1d, 0x9f, 0x8f, 0xd7, 0x36, 0xf1, 0x58, 0x27,
    0x1a, 0xe6, 0xbb, 0x40, 0xb6, 0xed, 0xc5, 0x0f, 0xe6, 0x16, 0xfc, 0x6c,
    0x79, 0x6e, 0x98, 0x93, 0x82, 0x34, 0xc5, 0xf2, 0x55, 0x3a, 0xe1, 0x4b,
    0x1f, 0x28, 0xb4, 0x0b, 0xd5, 0x62, 0x00, 0x00, 0x75, 0x50, 0xa2, 0x07,
    0x44, 0xfa, 0x19, 0xe8, 0xe6, 0x4b, 0x66, 0xe7, 0x39, 0xb1, 0x22, 0x73,
    0xfc, 0x88, 0xd9, 0xbc, 0x62, 0x1f, 0x4f, 0x3d, 0x3e, 0xd9, 0xca, 0x1a,
    0x9f, 0x27, 0x49, 0xb5, 0x67, 0xca, 0x5c, 0x31, 0x38, 0x79, 0x54, 0xd0,
    0x07, 0x89, 0x0e, 0x88, 0x53, 0xca, 0x44, 0x2b, 0x09, 0x96, 0x92, 0x4c,
    0xfd, 0x1e, 0x00, 0x00, 0x70, 0x71, 0xf4, 0x29, 0xc4, 0x73, 0xda, 0xde,
    0xfb, 0x31, 0x29, 0x2a, 0x88, 0xc7, 0x40, 0xe7, 0xf7, 0xed, 0xd3, 0xdd,
    0xd3, 0x5b, 0xc4, 0x1f, 0x51, 0x8a, 0xf2, 0x92, 0x12, 0xa6, 0x2c, 0x17,
    0x3d, 0x60, 0x67, 0xa1, 0xc1, 0xd9, 0x03, 0x04, 0xb6, 0x96, 0xbc, 0x9a,
    0x90, 0x8c, 0x6c, 0xf2, 0x29, 0x1b, 0xb1, 0xd4, 0x1b, 0x27, 0x00, 0x00,
    0xea, 0x19, 0x72, 0xca, 0xcd, 0x21, 0xff, 0x69, 0xb0, 0x70, 0x81, 0x9b,
    0xa9, 0xe9, 0x02, 0x47, 0xd0, 0x87, 0x8c, 0x54, 0x34, 0x5c, 0xe0, 0xeb,
    0x85, 0xaf, 0xe7, 0xe9, 0xb2, 0xfe, 0xdb, 0x64, 0xc6, 0xdc, 0xaf, 0xbc,
    0x0a, 0x9b, 0xc9, 0xaa, 0xac, 0x81, 0x9c, 0x75, 0x9a, 0xfa, 0xce, 0xb8,
    0xa6, 0xa5, 0x30, 0xa9, 0x71, 0x53, 0x00, 0x00, 0x1b, 0xb9, 0x5b, 0x0c,
    0x75, 0x65, 0x40, 0x3e, 0xf1, 0x5a, 0x1d, 0x75, 0x1b, 0xf2, 0xc5, 0xe2,
    0x71, 0xa0, 0x76, 0x3f, 0x54, 0x66, 0xed, 0xbe, 0x4e, 0x28, 0xfd, 0x27,
    0xa9, 0x75, 0x0b, 0x6f, 0xd9, 0x13, 0x25, 0xd7, 0x2c, 0x25, 0x53, 0x65,
    0x84, 0xbe, 0x69, 0x0a, 0x75, 0xf2, 0x96, 0x6f, 0xe7, 0x7d, 0x27, 0x5f,
    0x82, 0x0c, 0x00, 0x00, 0x74, 0xd5, 0x31, 0x0c, 0x40, 0x62, 0xef, 0x56,
    0xe9, 0x4c, 0x0c, 0x53, 0xe4, 0x39, 0x6b, 0x48, 0x36, 0xfb, 0xa6, 0x8d,
    0xac, 0x6f, 0x39, 0xaa, 0x00, 0x8c, 0xd7, 0x86, 0xad, 0x39, 0x28, 0xc2,
    0xc9, 0x4e, 0x3d, 0x8b, 0x14, 0xc0, 0x24, 0xe6, 0x2a, 0xaf, 0xb6, 0x82,
    0x9a, 0x41, 0xe2, 0x5d, 0xf6, 0xe5, 0x2f, 0xd8, 0xca, 0x33, 0x00, 0x00,
    0x98, 0xd5, 0x65, 0xe8, 0x69, 0x1e, 0xc8, 0xb7, 0x1f, 0x0d, 0xb1, 0xf5,
    0xae, 0x78, 0x98, 0x45, 0x72, 0x10, 0x3c, 0x37, 0x0a, 0x99, 0xc9, 0x74,
    0xba, 0x8d, 0x36, 0xc6, 0x8d, 0x69, 0xa2, 0xeb, 0x73, 0xae, 0xbc, 0xd7,
    0x62, 0x6f, 0x8f, 0x9f, 0x0a, 0x94, 0xad, 0x25, 0x24, 0x4d, 0x21, 0x80,
    0xe4, 0xd0, 0x36, 0xee, 0xf8, 0x4a, 0x00, 0x00, 0xe7, 0x96, 0xd2, 0x41,
    0x70, 0xfc, 0xb7, 0xb0, 0x3b, 0xa2, 0x85, 0x89, 0x3e, 0x99, 0xb3, 0x39,
    0x8b, 0xa7, 0xa1, 0xd1, 0x07, 0xae, 0xbd, 0xdd, 0x8e, 0xa0, 0xdb, 0x3c,
    0x0c, 0xda, 0x73, 0x49, 0x2d, 0xcc, 0x69, 0x79, 0xc9, 0x88, 0x48, 0x81,
    0x50, 0xdf, 0xad, 0x66, 0xd6, 0x32, 0x5a, 0x5f, 0xab, 0xca, 0x89, 0xde,
    0x50, 0x02, 0x00, 0x00, 0x15, 0x01, 0xdf, 0xe6, 0x60, 0x68, 0xd4, 0x52,
    0x1c, 0x57, 0x9f, 0xb6, 0xa6, 0x57, 0x8b, 0x61, 0xcd, 0xa5, 0x16, 0x2c,
    0x97, 0x1f, 0xfd, 0x6c, 0x28, 0xfb, 0xcb, 0xb1, 0x66, 0xc5, 0xce, 0x17,
    0x3f, 0x09, 0xa1, 0x62, 0x7c, 0x6b, 0x89, 0x85, 0x61, 0x63, 0x31, 0x48,
    0x84, 0x9c, 0x34, 0x25, 0x4d, 0xd7, 0x7d, 0xd9, 0xcf, 0x03, 0x00, 0x00,
    0x54, 0x74, 0x39, 0x54, 0xa4, 0x82, 0xec, 0x58, 0xdb, 0x16, 0x07, 0x5e,
    0x16, 0xef, 0x27, 0x8e, 0x8a, 0x2e, 0xf5, 0x7b, 0xc4, 0x06, 0xb5, 0xec,
    0x6f, 0x6c, 0x57, 0x60, 0x53, 0x1e, 0x3b, 0xdb, 0x64, 0xdc, 0x34, 0x6f,
    0x07, 0x61, 0xf0, 0x75, 0x3d, 0xf6, 0x81, 0xd8, 0xac, 0xd7, 0xfb, 0x27,
    0xf5, 0x62, 0x9a, 0xcf, 0xef, 0x2d, 0x00, 0x00, 0x4a, 0x27, 0xa0, 0x4d,
    0x32, 0xf7, 0x5e, 0x45, 0xec, 0x4d, 0x3d, 0x1d, 0xc6, 0x1f, 0x90, 0x22,
    0xdb, 0xbf, 0xb0, 0x8a, 0xf0, 0x06, 0x62, 0x3b, 0xde, 0x2f, 0x83, 0x97,
    0x78, 0x79, 0x4b, 0x2d, 0x6b, 0x9e, 0xfd, 0xc8, 0x49, 0x3d, 0x7b, 0x5e,
    0x8a, 0x5e, 0x35, 0xc7, 0xf8, 0x3e, 0x7f, 0xa7, 0x6c, 0xf8, 0x8b, 0xf8,
    0x28, 0x2d, 0x00, 0x00, 0x86, 0x17, 0x99, 0x82, 0x38, 0x62, 0x44, 0xd4,
    0xf4, 0xc8, 0xeb, 0x1f, 0xdc, 0x7d, 0x90, 0x38, 0xff, 0xc0, 0xc2, 0x2d,
    0xcc, 0x5a, 0x87, 0xb1, 0x06, 0x53, 0xbc, 0x1b, 0xc3, 0x0d, 0xd7, 0xe1,
    0xcd, 0x4a, 0x95, 0x9f, 0x64, 0x08, 0x33, 0xcf, 0x2c, 0x12, 0x6a, 0xd8,
    0x45, 0x2a, 0xb5, 0x7f, 0x7a, 0xe6, 0x22, 0xa0, 0xd3, 0x32, 0x00, 0x00,
    0x49, 0x7b, 0x98, 0x4f, 0x59, 0x9d, 0x32, 0xa6, 0xbf, 0x27, 0xa6, 0xa4,
    0x0f, 0xf1, 0xb9, 0xa7, 0x62, 0x32, 0x44, 0x75, 0xb6, 0x75, 0xc1, 0x4d,
    0xec, 0xa7, 0xbe, 0xb8, 0x38, 0x34, 0x56, 0x45, 0x3a, 0x46, 0x4f, 0xd9,
    0x91, 0xdc, 0x7d, 0x6b, 0x77, 0xf8, 0xe9, 0xc2, 0xdd, 0xe2, 0xa2, 0xa6,
    0xfe, 0x49, 0x67, 0x2c, 0xbe, 0x40, 0x00, 0x00, 0x25, 0xf1, 0xee, 0x63,
    0x64, 0xf1, 0xc4, 0x72, 0x5c, 0xd8, 0x05, 0x03, 0xf8, 0x82, 0x9f, 0x60,
    0x77, 0x64, 0x0d, 0xdf, 0x93, 0xb5, 0x9a, 0xed, 0x46, 0x24, 0xf2, 0xb1,
    0x85, 0x30, 0xb7, 0x32, 0x50, 0x8b, 0xb8, 0xac, 0x61, 0x18, 0xee, 0x3b,
    0x58, 0x32, 0xc2, 0x2f, 0x7f, 0x95, 0xd7, 0x17, 0x26, 0x7c, 0x77, 0x3e,
    0x28, 0x47, 0x00, 0x00, 0x0d, 0x31, 0xd1, 0xce, 0xc5, 0xec, 0xf9, 0x0d,
    0x13, 0xba, 0xf7, 0x81, 0xfe, 0x70, 0x42, 0x61, 0x14, 0xc2, 0x3c, 0x43,
    0x08, 0xd9, 0xa3, 0x7a, 0x52, 0x36, 0xbc, 0x35, 0x80, 0x0c, 0xc2, 0xc0,
    0xe7, 0xcc, 0x27, 0x63, 0xd0, 0x00, 0xff, 0xa4, 0x6e, 0x2c, 0x74, 0x0b,
    0x6a, 0xc4, 0xf3, 0xfc, 0x25, 0x2c, 0x85, 0xd0, 0x72, 0x2a, 0x00, 0x00,
    0xc5, 0x52, 0x3a, 0x55, 0xf7, 0xad, 0xdb, 0xf9, 0x9d, 0x23, 0x37, 0xb4,
    0x9b, 0x0d, 0xdf, 0xc3, 0x68, 0xb9, 0xbc, 0xc9, 0x1a, 0xa8, 0x9d, 0xcd,
    0x8c, 0xb0, 0x51, 0xa6, 0xb8, 0x1b, 0x69, 0xd5, 0x12, 0xae, 0x2e, 0x15,
    0x46, 0x96, 0x5f, 0xdd, 0x7f, 0x07, 0x09, 0x3e, 0x4d, 0x79, 0x93, 0x38,
    0xe3, 0x44, 0x97, 0x6b, 0xb3, 0x0d, 0x00, 0x00, 0x34, 0x07, 0x7e, 0x35,
    0xef, 0xd9, 0x14, 0x0f, 0xda, 0x9c, 0x99, 0xdf, 0x90, 0x69, 0xcb, 0x31,
    0x03, 0xa9, 0x34, 0xa9, 0x80, 0xfc, 0x05, 0xee, 0x9f, 0xc4, 0x19, 0x39,
    0x3b, 0x2d, 0x55, 0x43, 0x2f, 0xd0, 0xf3, 0xe5, 0x6a, 0x3b, 0xf7, 0xaa,
    0x18, 0xaf, 0x2d, 0x7c, 0x96, 0xd2, 0xd0, 0x24, 0xbe, 0xc0, 0x09, 0xb1,
    0x31, 0x2a, 0x00, 0x00, 0xce, 0x94, 0xf8, 0x25, 0xd7, 0x78, 0x99, 0x1e,
    0xf0, 0x3c, 0x13, 0x3e, 0x7b, 0xa7, 0x37, 0x28, 0x9b, 0x4b, 0x44, 0xcb,
    0xb0, 0xae, 0x3e, 0xc5, 0x8f, 0xaf, 0x1a, 0x79, 0xc4, 0x90, 0x42, 0xbf,
    0xa1, 0x39, 0x54, 0x03, 0xfb, 0x5a, 0x81, 0x1f, 0x04, 0x5b, 0x3c, 0xe0,
    0xa6, 0x41, 0xbb, 0x76, 0xf7, 0xa5, 0x77, 0xbb, 0xb3, 0x11, 0x00, 0x00,
    0xe9, 0xce, 0x57, 0xa0, 0xf8, 0x72, 0xe8, 0x99, 0x1a, 0x11, 0x87, 0x88,
    0x1b, 0x3d, 0x1f, 0x4d, 0xa1, 0x6e, 0x8f, 0xd4, 0x71, 0x39, 0xbf, 0x8e,
    0x96, 0xff, 0x78, 0x2d, 0x7c, 0x98, 0xae, 0xde, 0xbd, 0x04, 0x4f, 0x6c,
    0xb7, 0xe0, 0xc4, 0x46, 0x8c, 0x83, 0x0e, 0x68, 0x06, 0x2e, 0x1b, 0x79,
    0xed, 0x59, 0xf1, 0x9d, 0xdc, 0x4f, 0x00, 0x00, 0x2c, 0x10, 0xc9, 0xda,
    0x1f, 0x7c, 0x76, 0x27, 0xb2, 0xa4, 0x99, 0x17, 0x0b, 0x33, 0xe4, 0xc2,
    0x1f, 0xd7, 0xc2, 0xf8, 0x86, 0x85, 0x8f, 0x48, 0xec, 0x46, 0x94, 0x78,
    0x91, 0x5b, 0x08, 0x03, 0x29, 0x57, 0x6e, 0x7c, 0xa7, 0xa1, 0xaa, 0x30,
    0xc5, 0xeb, 0x95, 0x3d, 0x83, 0x90, 0xf2, 0xce, 0x85, 0xc9, 0xfd, 0x5e,
    0x27, 0x54, 0x00, 0x00, 0xbf, 0xba, 0xb0, 0xe9, 0xca, 0x41, 0x31, 0xdf,
    0x13, 0xe7, 0x7e, 0x2c, 0xcc, 0x23, 0x2f, 0x77, 0xb8, 0x61, 0xb4, 0xd8,
    0x53, 0xcc, 0x2e, 0xcc, 0x92, 0x95, 0x23, 0x89, 0xb2, 0x7f, 0xc2, 0x67,
    0xe4, 0x38, 0xe6, 0xb0, 0xd7, 0xad, 0xb7, 0xb6, 0x04, 0x39, 0x41, 0xaf,
    0xb5, 0xba, 0x09, 0x4a, 0x20, 0x33, 0xf2, 0xd8, 0xca, 0x3f, 0x00, 0x00
};

static const uint8_t FIXTURE_SK_BYTES[224] = {
    0xf5, 0xb9, 0xd7, 0x86, 0x53, 0x75, 0xb3, 0xaa, 0x8b, 0xf2, 0x13, 0x69,
    0xe9, 0xeb, 0xd6, 0x0d, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0xb7, 0x0c, 0xf7, 0x33,
    0xad, 0x6e, 0x66, 0x21, 0x87, 0xd2, 0xce, 0x67, 0x14, 0xbc, 0xd8, 0x08,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0xc7, 0x06, 0xa2, 0x8a, 0x8e, 0x34, 0xc1, 0xd4,
    0xd7, 0x09, 0x2a, 0x1f, 0x57, 0xea, 0xf4, 0x1b, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0xd5, 0x6f, 0x94, 0xee, 0x45, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00
};

static const uint8_t FIXTURE_MESSAGE[32] = {
    0x21, 0x15, 0x96, 0x47, 0xaf, 0x2d, 0xe4, 0x09,
    0x91, 0xc7, 0x5e, 0x2f, 0x77, 0x03, 0xb4, 0x88,
    0x5a, 0xd0, 0x1c, 0x6b, 0x33, 0xee, 0x80, 0x14,
    0x9b, 0x72, 0x42, 0xf5, 0x60, 0xcd, 0x18, 0xa9
};

static const uint8_t FIXTURE_SEED[32] = {
    0x7c, 0xf1, 0x22, 0x56, 0x90, 0x43, 0xba, 0x17,
    0x02, 0xe9, 0xd8, 0x6a, 0x4f, 0x31, 0x7b, 0xc2,
    0x28, 0x9d, 0x05, 0xef, 0x74, 0x13, 0x66, 0xab,
    0xde, 0x88, 0x52, 0x3f, 0x19, 0x40, 0xc7, 0x6d
};

static const encrypt_fixture_t FIXTURE_TEMPLATE = {
#if POKE_TEST_LEVEL == 1
    .fixture_id = "poke-lvl1-scalar-replay-fixture-v2-power162"
#elif POKE_TEST_LEVEL == 5
    .fixture_id = "poke-lvl5-keygen-replay-fixture"
#else
    .fixture_id = "poke-lvl3-keygen-replay-fixture"
#endif
};

static encrypt_fixture_t FIXTURE;
static int FIXTURE_READY = 0;

const encrypt_fixture_t *
fixture_get(void)
{
    if (FIXTURE_READY) {
        return &FIXTURE;
    }

    FIXTURE = FIXTURE_TEMPLATE;
#if POKE_TEST_LEVEL == 1
    memcpy(&FIXTURE.pk, FIXTURE_PK_BYTES, sizeof(FIXTURE.pk));
    memcpy(&FIXTURE.sk, FIXTURE_SK_BYTES, sizeof(FIXTURE.sk));
#else
    (void)FIXTURE_PK_BYTES;
    (void)FIXTURE_SK_BYTES;
    if (!keygen(&FIXTURE.sk, &FIXTURE.pk)) {
        fprintf(stderr, "FIXTURE_KEYGEN status=FAIL\n");
        abort();
    }
#endif
    memcpy(FIXTURE.message, FIXTURE_MESSAGE, sizeof(FIXTURE.message));
    memcpy(FIXTURE.seed, FIXTURE_SEED, sizeof(FIXTURE.seed));

    AC_to_A24(&FIXTURE.pk.EA.A24, &FIXTURE.pk.EA);
    ec_normalize_point(&FIXTURE.pk.EA.A24);
    FIXTURE.pk.EA.is_A24_computed_and_normalized = true;

    FIXTURE.E0_two = BASIS_EVEN;
    FIXTURE.E0_xy = BASIS_C;
    FIXTURE.EA_two = FIXTURE.pk.PQ2;
    FIXTURE.EA_xy = FIXTURE.pk.PQxy;

    FIXTURE_READY = 1;

    return &FIXTURE;
}

int
scalar_encrypt_replay(poke_ct_t *ct, encrypt_state_t *checkpoints)
{
    const encrypt_fixture_t *fixture = fixture_get();
    int input_ea_c_is_one;

    ibz_mat_2x2_t mask_xy;
    ec_isog_odd_t isogB, isogB_prime;
    ibz_t beta, omega, omega_inv, TT, A;
    ec_curve_t EB, EAB;
    ec_basis_t E0_two, E0_xy, EA_two, EA_xy, EAB_xy, eval_basis[2];
    ec_point_t pointT;
    shake256ctx state;

    digit_t beta_scalar[NWORDS_ORDER] = {0};
    digit_t omega_scalar[NWORDS_ORDER] = {0};
    digit_t omega_inv_scalar[NWORDS_ORDER] = {0};
    digit_t one_scalar[NWORDS_ORDER] = {1};
    digit_t mask_xy_scalar[6][NWORDS_ORDER] = {0};

    unsigned char hash_input[4 * NWORDS_FIELD * RADIX / 8] = {0};
    unsigned char hash_output[32] = {0};

    input_ea_c_is_one = fp2_is_one(&fixture->pk.EA.C);
    printf("INPUT_EA_C_CHECK status=%s\n", input_ea_c_is_one ? "PASS" : "FAIL");
    if (!input_ea_c_is_one) {
        return 0;
    }

    ibz_init(&beta);
    ibz_init(&omega);
    ibz_init(&omega_inv);
    ibz_init(&TT);
    ibz_init(&A);
    ibz_mat_2x2_init(&mask_xy);

    ibz_div_2exp(&A, &TORSION_PLUS_2POWER, 2);
    shake256_absorb(&state, fixture->seed, sizeof(fixture->seed));
    test_rand_unit(&beta, &TORSION_PLUS_3POWER, &state);
    test_rand_unit(&omega, &A, &state);
    test_rand_matrix(mask_xy, &TORSION_PLUS_CPOWER, &state);
    shake256_ctx_release(&state);

    ibz_invmod(&omega_inv, &omega, &A);
    ibz_to_digits(omega_scalar, &omega);
    ibz_to_digits(omega_inv_scalar, &omega_inv);
    ibz_to_digits(beta_scalar, &beta);

    for (int i = 0; i < 4; i++) {
        ibz_to_digits(mask_xy_scalar[i], &mask_xy[i / 2][i % 2]);
    }
    ibz_sub(&TT, &mask_xy[0][0], &mask_xy[1][0]);
    ibz_mod(&TT, &TT, &TORSION_PLUS_CPOWER);
    ibz_to_digits(mask_xy_scalar[4], &TT);
    ibz_sub(&TT, &mask_xy[0][1], &mask_xy[1][1]);
    ibz_mod(&TT, &TT, &TORSION_PLUS_CPOWER);
    ibz_to_digits(mask_xy_scalar[5], &TT);

    E0_two.P = fixture->E0_two.P;
    E0_two.Q = fixture->E0_two.Q;
    E0_two.PmQ = fixture->E0_two.PmQ;
    E0_xy.P = fixture->E0_xy.P;
    E0_xy.Q = fixture->E0_xy.Q;
    E0_xy.PmQ = fixture->E0_xy.PmQ;
    EA_two.P = fixture->EA_two.P;
    EA_two.Q = fixture->EA_two.Q;
    EA_two.PmQ = fixture->EA_two.PmQ;
    EA_xy.P = fixture->EA_xy.P;
    EA_xy.Q = fixture->EA_xy.Q;
    EA_xy.PmQ = fixture->EA_xy.PmQ;

    isogB.curve = CURVE_E0;
    isogB.degree[0] = POWER_OF_3;
    for (int i = 1; i < P_LEN + M_LEN; i++) {
        isogB.degree[i] = 0;
    }
    ec_set_zero(&isogB.ker_minus);
    xDBLMUL(&isogB.ker_plus, &BASIS_THREE.P, one_scalar, &BASIS_THREE.Q, beta_scalar, &BASIS_THREE.PmQ, &isogB.curve);

    eval_basis[0] = E0_two;
    eval_basis[1] = E0_xy;
    ec_eval_three(&EB, &isogB, (ec_point_t *)eval_basis, 6);
    E0_two = eval_basis[0];
    E0_xy = eval_basis[1];

    ct->EB = EB;

    xMUL(&ct->PQ2_B.P, &E0_two.P, omega_scalar, &EB);
    xMUL(&ct->PQ2_B.Q, &E0_two.Q, omega_inv_scalar, &EB);
    xADD(&pointT, &E0_two.P, &E0_two.Q, &E0_two.PmQ);
    xDBLMUL(&ct->PQ2_B.PmQ, &E0_two.P, omega_scalar, &E0_two.Q, omega_inv_scalar, &pointT, &EB);

    xDBLMUL(&ct->PQxy_B.P, &E0_xy.P, mask_xy_scalar[0], &E0_xy.Q, mask_xy_scalar[1], &E0_xy.PmQ, &EB);
    xDBLMUL(&ct->PQxy_B.Q, &E0_xy.P, mask_xy_scalar[2], &E0_xy.Q, mask_xy_scalar[3], &E0_xy.PmQ, &EB);
    xDBLMUL(&ct->PQxy_B.PmQ, &E0_xy.P, mask_xy_scalar[4], &E0_xy.Q, mask_xy_scalar[5], &E0_xy.PmQ, &EB);

    isogB_prime.curve = fixture->pk.EA;
    isogB_prime.degree[0] = POWER_OF_3;
    for (int i = 1; i < P_LEN + M_LEN; i++) {
        isogB_prime.degree[i] = 0;
    }
    ec_set_zero(&isogB_prime.ker_minus);
    xDBLMUL(&isogB_prime.ker_plus, &fixture->pk.PQ3.P, one_scalar, &fixture->pk.PQ3.Q, beta_scalar, &fixture->pk.PQ3.PmQ, &isogB_prime.curve);

    eval_basis[0] = EA_two;
    eval_basis[1] = EA_xy;
    ec_eval_three(&EAB, &isogB_prime, (ec_point_t *)eval_basis, 6);
    EA_two = eval_basis[0];
    EA_xy = eval_basis[1];

    ct->EAB = EAB;

    xMUL(&ct->PQ2_AB.P, &EA_two.P, omega_scalar, &EAB);
    xMUL(&ct->PQ2_AB.Q, &EA_two.Q, omega_inv_scalar, &EAB);
    xADD(&pointT, &EA_two.P, &EA_two.Q, &EA_two.PmQ);
    xDBLMUL(&ct->PQ2_AB.PmQ, &EA_two.P, omega_scalar, &EA_two.Q, omega_inv_scalar, &pointT, &EAB);

    xDBLMUL(&EAB_xy.P, &EA_xy.P, mask_xy_scalar[0], &EA_xy.Q, mask_xy_scalar[1], &EA_xy.PmQ, &EAB);
    xDBLMUL(&EAB_xy.Q, &EA_xy.P, mask_xy_scalar[2], &EA_xy.Q, mask_xy_scalar[3], &EA_xy.PmQ, &EAB);
    xDBLMUL(&EAB_xy.PmQ, &EA_xy.P, mask_xy_scalar[4], &EA_xy.Q, mask_xy_scalar[5], &EA_xy.PmQ, &EAB);

    ec_normalize_point(&EAB_xy.P);
    ec_normalize_point(&EAB_xy.Q);

    memcpy(hash_input, &EAB_xy.P.x.re[0], NWORDS_FIELD * RADIX / 8);
    memcpy(hash_input + NWORDS_FIELD * RADIX / 8, &EAB_xy.P.x.im[0], NWORDS_FIELD * RADIX / 8);
    memcpy(hash_input + 2 * NWORDS_FIELD * RADIX / 8, &EAB_xy.Q.x.re[0], NWORDS_FIELD * RADIX / 8);
    memcpy(hash_input + 3 * NWORDS_FIELD * RADIX / 8, &EAB_xy.Q.x.im[0], NWORDS_FIELD * RADIX / 8);

    SHAKE256(hash_output, sizeof(hash_output), hash_input, sizeof(hash_input));

    memset(ct->ct, 0, sizeof(ct->ct));
    for (size_t i = 0; i < 32; i++) {
        ct->ct[i] = fixture->message[i] ^ hash_output[i];
    }

    if (checkpoints != NULL) {
        memcpy(checkpoints->beta_scalar, beta_scalar, sizeof(beta_scalar));
        memcpy(checkpoints->omega_scalar, omega_scalar, sizeof(omega_scalar));
        memcpy(checkpoints->omega_inv_scalar, omega_inv_scalar, sizeof(omega_inv_scalar));
        memcpy(checkpoints->mask_xy_scalar, mask_xy_scalar, sizeof(mask_xy_scalar));
        checkpoints->E0_two_after_eval = E0_two;
        checkpoints->E0_xy_after_eval = E0_xy;
        checkpoints->EA_two_after_eval = EA_two;
        checkpoints->EA_xy_after_eval = EA_xy;
        checkpoints->EB = EB;
        checkpoints->EAB = EAB;
        checkpoints->EAB_xy = EAB_xy;
    }

    ibz_mat_2x2_finalize(&mask_xy);
    ibz_finalize(&TT);
    ibz_finalize(&A);
    ibz_finalize(&beta);
    ibz_finalize(&omega);
    ibz_finalize(&omega_inv);
    return 1;
}

const char *const encrypt_stage_names[POKE_ENCRYPT_STAGE_COUNT] = {
    [POKE_ENCRYPT_STAGE_RAND_INPUTS] = "RAND_INPUTS",
    [POKE_ENCRYPT_STAGE_CONVERSION_ROUNDTRIP] = "CONVERSION_ROUNDTRIP",
    [POKE_ENCRYPT_STAGE_KERNEL_E0] = "KERNEL_E0",
    [POKE_ENCRYPT_STAGE_KERNEL_EA] = "KERNEL_EA",
    [POKE_ENCRYPT_STAGE_ISOG_EB_CURVE] = "ISOG_EB_CURVE",
    [POKE_ENCRYPT_STAGE_ISOG_EAB_CURVE] = "ISOG_EAB_CURVE",
    [POKE_ENCRYPT_STAGE_ISOG_EB_POINTS] = "ISOG_EB_POINTS",
    [POKE_ENCRYPT_STAGE_ISOG_EAB_POINTS] = "ISOG_EAB_POINTS",
    [POKE_ENCRYPT_STAGE_XMUL_EB_PQ2] = "XMUL_EB_PQ2",
    [POKE_ENCRYPT_STAGE_XMUL_EAB_PQ2] = "XMUL_EAB_PQ2",
    [POKE_ENCRYPT_STAGE_PAQ_EB] = "PAQ_EB",
    [POKE_ENCRYPT_STAGE_PAQ_EAB] = "PAQ_EAB",
    [POKE_ENCRYPT_STAGE_TAIL_R0] = "TAIL_R0",
    [POKE_ENCRYPT_STAGE_TAIL_R1] = "TAIL_R1",
    [POKE_ENCRYPT_STAGE_TAIL_R2] = "TAIL_R2",
    [POKE_ENCRYPT_STAGE_TAIL_R3] = "TAIL_R3",
    [POKE_ENCRYPT_STAGE_TAIL_R4] = "TAIL_R4",
    [POKE_ENCRYPT_STAGE_TAIL_R5] = "TAIL_R5",
    [POKE_ENCRYPT_STAGE_TAIL_R6] = "TAIL_R6",
    [POKE_ENCRYPT_STAGE_TAIL_R7] = "TAIL_R7",
    [POKE_ENCRYPT_STAGE_CT_FIELD_EB] = "CT_FIELD_EB",
    [POKE_ENCRYPT_STAGE_CT_FIELD_EAB] = "CT_FIELD_EAB",
    [POKE_ENCRYPT_STAGE_HASH_INPUT] = "HASH_INPUT",
    [POKE_ENCRYPT_STAGE_DECRYPT_PREP] = "DECRYPT_PREP",
    [POKE_ENCRYPT_STAGE_DIM2_EVAL] = "DIM2_EVAL",
};

const char *
encrypt_stage_name(encrypt_stage_t stage)
{
    if (stage < 0 || stage >= POKE_ENCRYPT_STAGE_COUNT) {
        return "UNKNOWN_STAGE";
    }
    return encrypt_stage_names[stage];
}

void
encrypt_curvev_to64(ec_curve_t *dst, const ec_point_vt *a24_src)
{
    ec_point_t a24_64;
    ecvto64(&a24_64, a24_src);
    A24_to_AC(dst, &a24_64);
    fp2_copy(&dst->A24.x, &a24_64.x);
    fp2_copy(&dst->A24.z, &a24_64.z);
    dst->is_A24_computed_and_normalized = true;
}

int
encrypt_point_equal(const ec_point_t *a, const ec_point_t *b)
{
    int a_zero = fp2_is_zero(&a->x) && fp2_is_zero(&a->z);
    int b_zero = fp2_is_zero(&b->x) && fp2_is_zero(&b->z);
    fp2_t lhs;
    fp2_t rhs;

    if (a_zero || b_zero) {
        return a_zero && b_zero;
    }

    fp2_mul(&lhs, &a->x, &b->z);
    fp2_mul(&rhs, &b->x, &a->z);
    fp2_sub(&lhs, &lhs, &rhs);
    return fp2_is_zero(&lhs);
}

int
encrypt_curve_equal(const ec_curve_t *a, const ec_curve_t *b)
{
    int a_zero = fp2_is_zero(&a->A) && fp2_is_zero(&a->C);
    int b_zero = fp2_is_zero(&b->A) && fp2_is_zero(&b->C);
    fp2_t lhs;
    fp2_t rhs;

    if (a_zero || b_zero) {
        return a_zero && b_zero;
    }

    fp2_mul(&lhs, &a->A, &b->C);
    fp2_mul(&rhs, &b->A, &a->C);
    fp2_sub(&lhs, &lhs, &rhs);
    return fp2_is_zero(&lhs);
}

int
encrypt_conversion_test(void)
{
    ec_point_t point_start;
    ec_point_vt point_v;
    ec_point_t point_recovered;
    ec_point_t point_perturbed;
    ec_point_vt a24_v;
    ec_point_vt a24_v_perturbed;
    ec_curve_t curve_ref;
    ec_curve_t curve_recovered;
    ec_curve_t curve_perturbed;
    int canonical_point_ok;
    int canonical_point_rejects_perturb;
    int curve_ok;
    int curve_rejects_perturb;

    memset(&curve_recovered, 0, sizeof(curve_recovered));
    memset(&curve_perturbed, 0, sizeof(curve_perturbed));
    memset(&curve_ref, 0, sizeof(curve_ref));

    point_start = BASIS_EVEN.P;
    ec64tov(&point_v, &point_start);
    ecvto64(&point_recovered, &point_v);

    canonical_point_ok = encrypt_point_equal(&point_start, &point_recovered);

    point_v.X.re[0] ^= (digit_t)1;
    ecvto64(&point_perturbed, &point_v);
    canonical_point_rejects_perturb = !encrypt_point_equal(&point_start, &point_perturbed);

    if (canonical_point_ok && canonical_point_rejects_perturb) {
        printf("CANONICAL_COMPARE_PASS\n");
    } else {
        printf("CANONICAL_COMPARE_FAIL\n");
        return 0;
    }

    ec64tov(&a24_v, &CURVE_E0.A24);
    A24_to_AC(&curve_ref, &CURVE_E0.A24);
    encrypt_curvev_to64(&curve_recovered, &a24_v);
    curve_ok = encrypt_curve_equal(&curve_ref, &curve_recovered);

    a24_v_perturbed = a24_v;
    a24_v_perturbed.Z.re[0] ^= (digit_t)1;
    encrypt_curvev_to64(&curve_perturbed, &a24_v_perturbed);
    curve_rejects_perturb = !encrypt_curve_equal(&curve_ref, &curve_perturbed);

    if (curve_ok && curve_rejects_perturb) {
        printf("A24_TO_AC_PASS\n");
        return 1;
    }

    printf("A24_TO_AC_FAIL\n");
    return 0;
}

typedef struct {
    ec_curve_t EA;
    ec_basis_t PQ2;
    ec_basis_t PQxy;
    ec_basis_t PQ3;

    digit_t beta_scalar[NWORDS_ORDER];
    digit_t omega_scalar[NWORDS_ORDER];
    digit_t omega_inv_scalar[NWORDS_ORDER];
    digit_t mask_xy_scalar[6][NWORDS_ORDER];

    ec_point_vt pts[6];     // E0 points after isogeny and xMUL (slots 0-5)
    ec_point_vt pts1[6];    // EA points after isogeny and xMUL (slots 0-5)
    ec_point_vt EB_A24;
    ec_point_vt EAB_A24;

} encrypt_vec_fixture_t;

static inline void fp2_fromv(fp2_t *dst, const fp2_vt *src)
{
    mp_vto64(&dst->re, &src->re);
    mp_vto64(&dst->im, &src->im);
}

static const digit_t FIXTURE_BETA[NWORDS_ORDER] = { 0x15, 0, 0, 0, 0, 0, 0 };
static const digit_t FIXTURE_OMEGA[NWORDS_ORDER] = { 0x33, 0, 0, 0, 0, 0, 0 };
static const digit_t FIXTURE_OMEGA_INV[NWORDS_ORDER] = { 0x11, 0, 0, 0, 0, 0, 0 };

static const digit_t FIXTURE_MASK_XY[6][NWORDS_ORDER] = {
    { 0x03, 0, 0, 0, 0, 0, 0 },
    { 0x05, 0, 0, 0, 0, 0, 0 },
    { 0x07, 0, 0, 0, 0, 0, 0 },
    { 0x09, 0, 0, 0, 0, 0, 0 },
    { 0x0b, 0, 0, 0, 0, 0, 0 },
    { 0x0d, 0, 0, 0, 0, 0, 0 },
};

static int
basis_equal(const ec_basis_t *a, const ec_basis_t *b)
{
    return encrypt_point_equal(&a->P, &b->P)
        && encrypt_point_equal(&a->Q, &b->Q)
        && encrypt_point_equal(&a->PmQ, &b->PmQ);
}

static int
point64_zero(const ec_point_t *p)
{
    return fp2_is_zero(&p->x) && fp2_is_zero(&p->z);
}

static void
report_tail_zero_status(const ec_point_vt R_vec[8],
                        const poke_ct_t *ct,
                        const ec_basis_t *EAB_xy)
{
    static const char *labels[8] = {
        "ct->PQ2_B.PmQ",
        "ct->PQxy_B.P",
        "ct->PQxy_B.Q",
        "ct->PQxy_B.PmQ",
        "ct->PQ2_AB.PmQ",
        "EAB_xy.P",
        "EAB_xy.Q",
        "EAB_xy.PmQ",
    };
    const ec_point_t *mapped_points[8] = {
        &ct->PQ2_B.PmQ,
        &ct->PQxy_B.P,
        &ct->PQxy_B.Q,
        &ct->PQxy_B.PmQ,
        &ct->PQ2_AB.PmQ,
        &EAB_xy->P,
        &EAB_xy->Q,
        &EAB_xy->PmQ,
    };

    printf("TAIL_ZERO_STATUS_BEGIN\n");
    for (int i = 0; i < 8; ++i) {
        ec_point_t r64;
        int r_is_zero;
        int mapped_is_zero;

        ecvto64(&r64, &R_vec[i]);
        r_is_zero = point64_zero(&r64);
        mapped_is_zero = point64_zero(mapped_points[i]);

        printf("R[%d]=%s ; %s=%s\n",
               i,
               r_is_zero ? "ZERO" : "NONZERO",
               labels[i],
               mapped_is_zero ? "ZERO" : "NONZERO");
    }
    printf("TAIL_ZERO_STATUS_END\n");
}

static int
tail_slots_check(const ec_point_vt R_vec[8],
                                  const ec_point_t R_oracle[8])
{
    int pass = 1;
    ec_point_t converted;

    for (int i = 0; i < 8; ++i) {
        ecvto64(&converted, &R_vec[i]);
        if (!encrypt_point_equal(&converted, &R_oracle[i])) {
            printf("FAIL: R[%d] mismatch against scalar oracle\n", i);
            pass = 0;
        }
    }

    return pass;
}

static int
tail_mapping_check(const poke_ct_t *ct,
                                 const ec_basis_t *EAB_xy,
                                 const ec_point_vt pts_vec[6],
                                 const ec_point_vt pts1_vec[6],
                                 const ec_point_vt R_vec[8])
{
    int pass = 1;
    ec_point_t expected;

    ecvto64(&expected, &pts_vec[0]);
    if (!encrypt_point_equal(&ct->PQ2_B.P, &expected)) {
        printf("FAIL: production mapping mismatch ct->PQ2_B.P\n");
        pass = 0;
    }
    ecvto64(&expected, &pts_vec[1]);
    if (!encrypt_point_equal(&ct->PQ2_B.Q, &expected)) {
        printf("FAIL: production mapping mismatch ct->PQ2_B.Q\n");
        pass = 0;
    }
    ecvto64(&expected, &pts1_vec[0]);
    if (!encrypt_point_equal(&ct->PQ2_AB.P, &expected)) {
        printf("FAIL: production mapping mismatch ct->PQ2_AB.P\n");
        pass = 0;
    }
    ecvto64(&expected, &pts1_vec[1]);
    if (!encrypt_point_equal(&ct->PQ2_AB.Q, &expected)) {
        printf("FAIL: production mapping mismatch ct->PQ2_AB.Q\n");
        pass = 0;
    }

    ecvto64(&expected, &R_vec[0]);
    if (!encrypt_point_equal(&ct->PQ2_B.PmQ, &expected)) {
        printf("FAIL: production mapping mismatch ct->PQ2_B.PmQ\n");
        pass = 0;
    }
    ecvto64(&expected, &R_vec[1]);
    if (!encrypt_point_equal(&ct->PQxy_B.P, &expected)) {
        printf("FAIL: production mapping mismatch ct->PQxy_B.P\n");
        pass = 0;
    }
    ecvto64(&expected, &R_vec[2]);
    if (!encrypt_point_equal(&ct->PQxy_B.Q, &expected)) {
        printf("FAIL: production mapping mismatch ct->PQxy_B.Q\n");
        pass = 0;
    }
    ecvto64(&expected, &R_vec[3]);
    if (!encrypt_point_equal(&ct->PQxy_B.PmQ, &expected)) {
        printf("FAIL: production mapping mismatch ct->PQxy_B.PmQ\n");
        pass = 0;
    }
    ecvto64(&expected, &R_vec[4]);
    if (!encrypt_point_equal(&ct->PQ2_AB.PmQ, &expected)) {
        printf("FAIL: production mapping mismatch ct->PQ2_AB.PmQ\n");
        pass = 0;
    }
    ecvto64(&expected, &R_vec[5]);
    if (!encrypt_point_equal(&EAB_xy->P, &expected)) {
        printf("FAIL: production mapping mismatch EAB_xy.P\n");
        pass = 0;
    }
    ecvto64(&expected, &R_vec[6]);
    if (!encrypt_point_equal(&EAB_xy->Q, &expected)) {
        printf("FAIL: production mapping mismatch EAB_xy.Q\n");
        pass = 0;
    }
    ecvto64(&expected, &R_vec[7]);
    if (!encrypt_point_equal(&EAB_xy->PmQ, &expected)) {
        printf("FAIL: production mapping mismatch EAB_xy.PmQ\n");
        pass = 0;
    }

    return pass;
}

static int
build_frozen_tail_fixture(encrypt_vec_fixture_t *fixture,
                          ec_point_vt e0_two_isog[3],
                          ec_point_vt ea_two_isog[3])
{
    ec_curve_vt E0 = { 0 };
    ec_curve_vt EA = { 0 };
    ec_basis_vt E0_two = { 0 };
    ec_basis_vt E0_xy = { 0 };
    ec_basis_vt E0_three = { 0 };
    ec_basis_vt EA_two = { 0 };
    ec_basis_vt EA_xy = { 0 };
    ec_basis_vt EA_three = { 0 };
    ec_point_vt K1 = { 0 }, K2 = { 0 };
    ec_point_vt pts[6] = { 0 }, pts1[6] = { 0 };

    memset(fixture, 0, sizeof(*fixture));
    fixture->EA = CURVE_E0;
    fixture->PQ2 = BASIS_EVEN;
    fixture->PQxy = BASIS_C;
    fixture->PQ3 = BASIS_THREE;

    memcpy(fixture->beta_scalar, FIXTURE_BETA, sizeof(FIXTURE_BETA));
    memcpy(fixture->omega_scalar, FIXTURE_OMEGA, sizeof(FIXTURE_OMEGA));
    memcpy(fixture->omega_inv_scalar, FIXTURE_OMEGA_INV, sizeof(FIXTURE_OMEGA_INV));
    memcpy(fixture->mask_xy_scalar, FIXTURE_MASK_XY, sizeof(FIXTURE_MASK_XY));

    mp_64tov(&E0.A.re, &CURVE_E0.A.re);
    mp_64tov(&E0.A.im, &CURVE_E0.A.im);
    mp_64tov(&E0.C.re, &CURVE_E0.C.re);
    mp_64tov(&E0.C.im, &CURVE_E0.C.im);
    ec64tov(&E0.A24, &CURVE_E0.A24);
    E0.is_A24_computed_and_normalized = CURVE_E0.is_A24_computed_and_normalized;

    mp_64tov(&EA.A.re, &fixture->EA.A.re);
    mp_64tov(&EA.A.im, &fixture->EA.A.im);
    mp_64tov(&EA.C.re, &fixture->EA.C.re);
    mp_64tov(&EA.C.im, &fixture->EA.C.im);
    ec64tov(&EA.A24, &fixture->EA.A24);
    EA.is_A24_computed_and_normalized = fixture->EA.is_A24_computed_and_normalized;

    ec64tov(&E0_two.P, &BASIS_EVEN.P);
    ec64tov(&E0_two.Q, &BASIS_EVEN.Q);
    ec64tov(&E0_two.PmQ, &BASIS_EVEN.PmQ);
    ec64tov(&E0_xy.P, &BASIS_C.P);
    ec64tov(&E0_xy.Q, &BASIS_C.Q);
    ec64tov(&E0_xy.PmQ, &BASIS_C.PmQ);

    ec64tov(&EA_two.P, &fixture->PQ2.P);
    ec64tov(&EA_two.Q, &fixture->PQ2.Q);
    ec64tov(&EA_two.PmQ, &fixture->PQ2.PmQ);
    ec64tov(&EA_xy.P, &fixture->PQxy.P);
    ec64tov(&EA_xy.Q, &fixture->PQxy.Q);
    ec64tov(&EA_xy.PmQ, &fixture->PQxy.PmQ);

    ec64tov(&E0_three.P, &BASIS_THREE.P);
    ec64tov(&E0_three.Q, &BASIS_THREE.Q);
    ec64tov(&E0_three.PmQ, &BASIS_THREE.PmQ);
    ec64tov(&EA_three.P, &fixture->PQ3.P);
    ec64tov(&EA_three.Q, &fixture->PQ3.Q);
    ec64tov(&EA_three.PmQ, &fixture->PQ3.PmQ);

    ladder3pt_2x4x1x1w(&K1,
                       &K2,
                       &E0_three.P,
                       &E0_three.Q,
                       &E0_three.PmQ,
                       &EA_three.P,
                       &EA_three.Q,
                       &EA_three.PmQ,
                       &E0.A,
                       &EA.A,
                       fixture->beta_scalar,
                       THREEpF_bitlen);

    pts[0] = E0_two.P;
    pts[1] = E0_two.Q;
    pts[2] = E0_two.PmQ;
    pts[3] = E0_xy.P;
    pts[4] = E0_xy.Q;
    pts[5] = E0_xy.PmQ;

    pts1[0] = EA_two.P;
    pts1[1] = EA_two.Q;
    pts1[2] = EA_two.PmQ;
    pts1[3] = EA_xy.P;
    pts1[4] = EA_xy.Q;
    pts1[5] = EA_xy.PmQ;

    fixture->EB_A24 = E0.A24;
    fixture->EAB_A24 = EA.A24;

    vec_3isog(&K1, &fixture->EB_A24, pts, POWER_OF_3);
    vec_3isog(&K2, &fixture->EAB_A24, pts1, POWER_OF_3);

    e0_two_isog[0] = pts[0];
    e0_two_isog[1] = pts[1];
    e0_two_isog[2] = pts[2];
    ea_two_isog[0] = pts1[0];
    ea_two_isog[1] = pts1[1];
    ea_two_isog[2] = pts1[2];

    xMUL_4x1x2x1w(&pts[0], &pts[1], &pts1[0], &pts1[1],
        (const digit_t *const[]){fixture->omega_scalar, fixture->omega_inv_scalar, fixture->omega_scalar, fixture->omega_inv_scalar}, POWER_OF_2,
        (const fp2_vt *const[]){&fixture->EB_A24.X, &fixture->EB_A24.X, &fixture->EAB_A24.X, &fixture->EAB_A24.X},
        (const fp2_vt *const[]){&fixture->EB_A24.Z, &fixture->EB_A24.Z, &fixture->EAB_A24.Z, &fixture->EAB_A24.Z});

    for (int i = 0; i < 6; ++i) {
        fixture->pts[i] = pts[i];
        fixture->pts1[i] = pts1[i];
    }

    return 1;
}

int
encrypt_mapping_test(void)
{
    encrypt_vec_fixture_t fixture;
    ec_point_vt e0_two_isog[3] = { 0 };
    ec_point_vt ea_two_isog[3] = { 0 };

    ec_point_vt pts_vec[6] = { 0 };
    ec_point_vt pts1_vec[6] = { 0 };
    ec_point_vt PaQ1_vec = { 0 }, PaQ2_vec = { 0 };
    ec_point_vt R_vec[8] = { 0 }, X_vec[8] = { 0 }, Y_vec[8] = { 0 }, XmY_vec[8] = { 0 };
    digit_t k[8][NWORDS_ORDER] = { 0 }, l[8][NWORDS_ORDER] = { 0 };

    poke_ct_t ct_vec;
    poke_ct_t ct_oracle;
    ec_basis_t EAB_xy_vec;
    ec_basis_t EAB_xy_oracle;
    ec_point_t R_scalar_oracle[8] = { 0 };
    int pass = 1;

    memset(&ct_vec, 0, sizeof(ct_vec));
    memset(&ct_oracle, 0, sizeof(ct_oracle));
    memset(&EAB_xy_vec, 0, sizeof(EAB_xy_vec));
    memset(&EAB_xy_oracle, 0, sizeof(EAB_xy_oracle));

    if (!build_frozen_tail_fixture(&fixture, e0_two_isog, ea_two_isog)) {
        printf("FAIL: fixture setup failed\n");
        return 1;
    }

    for (int i = 0; i < 6; ++i) {
        pts_vec[i] = fixture.pts[i];
        pts1_vec[i] = fixture.pts1[i];
    }

    vxadd_2x4x1x1w(&PaQ1_vec,
                   &PaQ2_vec,
                   &e0_two_isog[0],
                   &e0_two_isog[1],
                   &e0_two_isog[2],
                   &ea_two_isog[0],
                   &ea_two_isog[1],
                   &ea_two_isog[2]);

    X_vec[0] = e0_two_isog[0];
    Y_vec[0] = e0_two_isog[1];
    XmY_vec[0] = PaQ1_vec;
    X_vec[1] = pts_vec[3];
    Y_vec[1] = pts_vec[4];
    XmY_vec[1] = pts_vec[5];
    X_vec[2] = pts_vec[3];
    Y_vec[2] = pts_vec[4];
    XmY_vec[2] = pts_vec[5];
    X_vec[3] = pts_vec[3];
    Y_vec[3] = pts_vec[4];
    XmY_vec[3] = pts_vec[5];

    X_vec[4] = ea_two_isog[0];
    Y_vec[4] = ea_two_isog[1];
    XmY_vec[4] = PaQ2_vec;
    X_vec[5] = pts1_vec[3];
    Y_vec[5] = pts1_vec[4];
    XmY_vec[5] = pts1_vec[5];
    X_vec[6] = pts1_vec[3];
    Y_vec[6] = pts1_vec[4];
    XmY_vec[6] = pts1_vec[5];
    X_vec[7] = pts1_vec[3];
    Y_vec[7] = pts1_vec[4];
    XmY_vec[7] = pts1_vec[5];

    memcpy(k[0], fixture.omega_scalar, sizeof(k[0]));
    memcpy(l[0], fixture.omega_inv_scalar, sizeof(l[0]));
    memcpy(k[4], fixture.omega_scalar, sizeof(k[4]));
    memcpy(l[4], fixture.omega_inv_scalar, sizeof(l[4]));
    for (int i = 0; i < 3; ++i) {
        memcpy(k[1 + i], fixture.mask_xy_scalar[2 * i], sizeof(k[1 + i]));
        memcpy(l[1 + i], fixture.mask_xy_scalar[2 * i + 1], sizeof(l[1 + i]));
        memcpy(k[5 + i], fixture.mask_xy_scalar[2 * i], sizeof(k[5 + i]));
        memcpy(l[5 + i], fixture.mask_xy_scalar[2 * i + 1], sizeof(l[5 + i]));
    }

    vec_biscalar_8x1w(R_vec,
                      X_vec,
                      Y_vec,
                      XmY_vec,
                      (const uint64_t *)k,
                      (const uint64_t *)l,
                      &fixture.EB_A24.X,
                      &fixture.EB_A24.Z,
                      POWER_OF_2 - 2,
                      &fixture.EAB_A24.X,
                      &fixture.EAB_A24.Z);

    ecvto64(&ct_vec.PQ2_B.P, &pts_vec[0]);
    ecvto64(&ct_vec.PQ2_B.Q, &pts_vec[1]);
    ecvto64(&ct_vec.PQ2_AB.P, &pts1_vec[0]);
    ecvto64(&ct_vec.PQ2_AB.Q, &pts1_vec[1]);
    ecvto64(&ct_vec.PQ2_B.PmQ, &R_vec[0]);
    ecvto64(&ct_vec.PQxy_B.P, &R_vec[1]);
    ecvto64(&ct_vec.PQxy_B.Q, &R_vec[2]);
    ecvto64(&ct_vec.PQxy_B.PmQ, &R_vec[3]);
    ecvto64(&ct_vec.PQ2_AB.PmQ, &R_vec[4]);
    ecvto64(&EAB_xy_vec.P, &R_vec[5]);
    ecvto64(&EAB_xy_vec.Q, &R_vec[6]);
    ecvto64(&EAB_xy_vec.PmQ, &R_vec[7]);

    {
        ec_point_t pts_scalar[6] = { 0 }, pts1_scalar[6] = { 0 };
        ec_point_t e0_two_scalar[3] = { 0 }, ea_two_scalar[3] = { 0 };
        ec_point_t PaQ1_scalar = { 0 }, PaQ2_scalar = { 0 };
        ec_point_t X_scalar[8] = { 0 }, Y_scalar[8] = { 0 }, XmY_scalar[8] = { 0 }, R_scalar[8] = { 0 };
        ec_curve_t curve_EB = { 0 }, curve_EAB = { 0 };

        for (int i = 0; i < 6; ++i) {
            ecvto64(&pts_scalar[i], &fixture.pts[i]);
            ecvto64(&pts1_scalar[i], &fixture.pts1[i]);
        }
        ecvto64(&e0_two_scalar[0], &e0_two_isog[0]);
        ecvto64(&e0_two_scalar[1], &e0_two_isog[1]);
        ecvto64(&e0_two_scalar[2], &e0_two_isog[2]);
        ecvto64(&ea_two_scalar[0], &ea_two_isog[0]);
        ecvto64(&ea_two_scalar[1], &ea_two_isog[1]);
        ecvto64(&ea_two_scalar[2], &ea_two_isog[2]);

        xADD(&PaQ1_scalar, &e0_two_scalar[0], &e0_two_scalar[1], &e0_two_scalar[2]);
        xADD(&PaQ2_scalar, &ea_two_scalar[0], &ea_two_scalar[1], &ea_two_scalar[2]);

        X_scalar[0] = e0_two_scalar[0];
        Y_scalar[0] = e0_two_scalar[1];
        XmY_scalar[0] = PaQ1_scalar;
        X_scalar[1] = pts_scalar[3];
        Y_scalar[1] = pts_scalar[4];
        XmY_scalar[1] = pts_scalar[5];
        X_scalar[2] = pts_scalar[3];
        Y_scalar[2] = pts_scalar[4];
        XmY_scalar[2] = pts_scalar[5];
        X_scalar[3] = pts_scalar[3];
        Y_scalar[3] = pts_scalar[4];
        XmY_scalar[3] = pts_scalar[5];
        X_scalar[4] = ea_two_scalar[0];
        Y_scalar[4] = ea_two_scalar[1];
        XmY_scalar[4] = PaQ2_scalar;
        X_scalar[5] = pts1_scalar[3];
        Y_scalar[5] = pts1_scalar[4];
        XmY_scalar[5] = pts1_scalar[5];
        X_scalar[6] = pts1_scalar[3];
        Y_scalar[6] = pts1_scalar[4];
        XmY_scalar[6] = pts1_scalar[5];
        X_scalar[7] = pts1_scalar[3];
        Y_scalar[7] = pts1_scalar[4];
        XmY_scalar[7] = pts1_scalar[5];

        ecvto64(&curve_EB.A24, &fixture.EB_A24);
        ecvto64(&curve_EAB.A24, &fixture.EAB_A24);
        curve_EB.is_A24_computed_and_normalized = true;
        curve_EAB.is_A24_computed_and_normalized = true;

        for (int i = 0; i < 4; ++i) {
            xDBLMUL(&R_scalar[i],
                    &X_scalar[i],
                    k[i],
                    &Y_scalar[i],
                    l[i],
                    &XmY_scalar[i],
                    &curve_EB);
        }
        for (int i = 4; i < 8; ++i) {
            xDBLMUL(&R_scalar[i],
                    &X_scalar[i],
                    k[i],
                    &Y_scalar[i],
                    l[i],
                    &XmY_scalar[i],
                    &curve_EAB);
        }

        ct_oracle.PQ2_B.P = pts_scalar[0];
        ct_oracle.PQ2_B.Q = pts_scalar[1];
        ct_oracle.PQ2_AB.P = pts1_scalar[0];
        ct_oracle.PQ2_AB.Q = pts1_scalar[1];
        ct_oracle.PQ2_B.PmQ = R_scalar[0];
        ct_oracle.PQxy_B.P = R_scalar[1];
        ct_oracle.PQxy_B.Q = R_scalar[2];
        ct_oracle.PQxy_B.PmQ = R_scalar[3];
        ct_oracle.PQ2_AB.PmQ = R_scalar[4];
        EAB_xy_oracle.P = R_scalar[5];
        EAB_xy_oracle.Q = R_scalar[6];
        EAB_xy_oracle.PmQ = R_scalar[7];

        for (int i = 0; i < 8; ++i) {
            R_scalar_oracle[i] = R_scalar[i];
        }
    }

    if (!tail_slots_check(R_vec, R_scalar_oracle)) {
        pass = 0;
    }

    if (!tail_mapping_check(&ct_vec, &EAB_xy_vec, pts_vec, pts1_vec, R_vec)) {
        pass = 0;
    }

    if (!basis_equal(&ct_vec.PQ2_B, &ct_oracle.PQ2_B)) {
        printf("FAIL: ct->PQ2_B mismatch\n");
        pass = 0;
    }
    if (!basis_equal(&ct_vec.PQxy_B, &ct_oracle.PQxy_B)) {
        printf("FAIL: ct->PQxy_B mismatch\n");
        pass = 0;
    }
    if (!basis_equal(&ct_vec.PQ2_AB, &ct_oracle.PQ2_AB)) {
        printf("FAIL: ct->PQ2_AB mismatch\n");
        pass = 0;
    }
    if (!basis_equal(&EAB_xy_vec, &EAB_xy_oracle)) {
        printf("FAIL: EAB_xy mismatch\n");
        pass = 0;
    }

    report_tail_zero_status(R_vec, &ct_vec, &EAB_xy_vec);

    if (pass) {
        printf("TAIL_MAPPING_CONFIRMED\n");
    }
    printf("[tail] post-xMUL vxadd+vec_biscalar ciphertext mapping: %s\n", pass ? "PASS" : "FAIL");
    return pass ? 0 : 1;
}

int encrypt_mapping_test(void);

typedef struct tail_scalars_t {
    digit_t beta_scalar[NWORDS_ORDER];
    digit_t omega_scalar[NWORDS_ORDER];
    digit_t omega_inv_scalar[NWORDS_ORDER];
    digit_t mask_xy_scalar[6][NWORDS_ORDER];
} tail_scalars_t;

static void
fill_case_seed(uint8_t seed[32], const uint8_t base_seed[32], int case_index)
{
    memcpy(seed, base_seed, 32);
    if (case_index == 0) {
        return;
    }

    for (size_t i = 0; i < 32; ++i) {
        seed[i] ^= (uint8_t)(0xa5u + (uint8_t)(17 * case_index) + (uint8_t)(29 * i));
    }
    seed[(size_t)case_index % 32] ^= (uint8_t)(0x3du + (uint8_t)case_index);
}

static int
tail_scalars_seed(tail_scalars_t *scalars, const uint8_t seed[32])
{
    ibz_mat_2x2_t mask_xy;
    ibz_t beta;
    ibz_t omega;
    ibz_t omega_inv;
    ibz_t tt;
    ibz_t a_mod;
    shake256ctx state;

    memset(scalars, 0, sizeof(*scalars));

    ibz_init(&beta);
    ibz_init(&omega);
    ibz_init(&omega_inv);
    ibz_init(&tt);
    ibz_init(&a_mod);
    ibz_mat_2x2_init(&mask_xy);

    ibz_div_2exp(&a_mod, &TORSION_PLUS_2POWER, 2);
    shake256_absorb(&state, seed, 32);
    test_rand_unit(&beta, &TORSION_PLUS_3POWER, &state);
    test_rand_unit(&omega, &a_mod, &state);
    test_rand_matrix(mask_xy, &TORSION_PLUS_CPOWER, &state);
    shake256_ctx_release(&state);

    ibz_invmod(&omega_inv, &omega, &a_mod);
    ibz_to_digits(scalars->beta_scalar, &beta);
    ibz_to_digits(scalars->omega_scalar, &omega);
    ibz_to_digits(scalars->omega_inv_scalar, &omega_inv);

    for (int i = 0; i < 4; ++i) {
        ibz_to_digits(scalars->mask_xy_scalar[i], &mask_xy[i / 2][i % 2]);
    }
    ibz_sub(&tt, &mask_xy[0][0], &mask_xy[1][0]);
    ibz_mod(&tt, &tt, &TORSION_PLUS_CPOWER);
    ibz_to_digits(scalars->mask_xy_scalar[4], &tt);
    ibz_sub(&tt, &mask_xy[0][1], &mask_xy[1][1]);
    ibz_mod(&tt, &tt, &TORSION_PLUS_CPOWER);
    ibz_to_digits(scalars->mask_xy_scalar[5], &tt);

    ibz_mat_2x2_finalize(&mask_xy);
    ibz_finalize(&tt);
    ibz_finalize(&a_mod);
    ibz_finalize(&beta);
    ibz_finalize(&omega);
    ibz_finalize(&omega_inv);
    return 1;
}

static void
set_tail_scalar_arrays(digit_t k[8][NWORDS_ORDER],
                       digit_t l[8][NWORDS_ORDER],
                       const tail_scalars_t *scalars)
{
    memset(k, 0, sizeof(digit_t) * 8 * NWORDS_ORDER);
    memset(l, 0, sizeof(digit_t) * 8 * NWORDS_ORDER);

    memcpy(k[0], scalars->omega_scalar, sizeof(k[0]));
    memcpy(l[0], scalars->omega_inv_scalar, sizeof(l[0]));
    memcpy(k[4], scalars->omega_scalar, sizeof(k[4]));
    memcpy(l[4], scalars->omega_inv_scalar, sizeof(l[4]));
    for (int i = 0; i < 3; ++i) {
        memcpy(k[1 + i], scalars->mask_xy_scalar[2 * i], sizeof(k[1 + i]));
        memcpy(l[1 + i], scalars->mask_xy_scalar[2 * i + 1], sizeof(l[1 + i]));
        memcpy(k[5 + i], scalars->mask_xy_scalar[2 * i], sizeof(k[5 + i]));
        memcpy(l[5 + i], scalars->mask_xy_scalar[2 * i + 1], sizeof(l[5 + i]));
    }
}

static void
tail_points_build(ec_point_t X[8],
                                     ec_point_t Y[8],
                                     ec_point_t XmY[8],
                                     const encrypt_state_t *checkpoints)
{
    X[0] = checkpoints->E0_two_after_eval.P;
    Y[0] = checkpoints->E0_two_after_eval.Q;
    xADD(&XmY[0],
         &checkpoints->E0_two_after_eval.P,
         &checkpoints->E0_two_after_eval.Q,
         &checkpoints->E0_two_after_eval.PmQ);

    for (int i = 1; i < 4; ++i) {
        X[i] = checkpoints->E0_xy_after_eval.P;
        Y[i] = checkpoints->E0_xy_after_eval.Q;
        XmY[i] = checkpoints->E0_xy_after_eval.PmQ;
    }

    X[4] = checkpoints->EA_two_after_eval.P;
    Y[4] = checkpoints->EA_two_after_eval.Q;
    xADD(&XmY[4],
         &checkpoints->EA_two_after_eval.P,
         &checkpoints->EA_two_after_eval.Q,
         &checkpoints->EA_two_after_eval.PmQ);

    for (int i = 5; i < 8; ++i) {
        X[i] = checkpoints->EA_xy_after_eval.P;
        Y[i] = checkpoints->EA_xy_after_eval.Q;
        XmY[i] = checkpoints->EA_xy_after_eval.PmQ;
    }
}

static void
convert_tail_inputs_tov(ec_point_vt Xv[8],
                         ec_point_vt Yv[8],
                         ec_point_vt XmYv[8],
                         const ec_point_t X[8],
                         const ec_point_t Y[8],
                         const ec_point_t XmY[8])
{
    for (int i = 0; i < 8; ++i) {
        ec64tov(&Xv[i], &X[i]);
        ec64tov(&Yv[i], &Y[i]);
        ec64tov(&XmYv[i], &XmY[i]);
    }
}

static int
run_biscalar_tail_case(const char *case_name,
                       const encrypt_state_t *checkpoints,
                       const tail_scalars_t *scalars)
{
    digit_t k[8][NWORDS_ORDER];
    digit_t l[8][NWORDS_ORDER];
    ec_point_t X[8] = { 0 };
    ec_point_t Y[8] = { 0 };
    ec_point_t XmY[8] = { 0 };
    ec_point_t scalar_R[8] = { 0 };
    ec_point_t vector_R_i = { 0 };
    ec_point_t eb_a24_64 = { 0 };
    ec_point_t eab_a24_64 = { 0 };
    ec_point_vt Xv[8] = { 0 };
    ec_point_vt Yv[8] = { 0 };
    ec_point_vt XmYv[8] = { 0 };
    ec_point_vt Rv[8] = { 0 };
    ec_point_vt eb_a24_v = { 0 };
    ec_point_vt eab_a24_v = { 0 };

    set_tail_scalar_arrays(k, l, scalars);
    tail_points_build(X, Y, XmY, checkpoints);

    for (int i = 0; i < 4; ++i) {
        xDBLMUL(&scalar_R[i], &X[i], k[i], &Y[i], l[i], &XmY[i], &checkpoints->EB);
    }
    for (int i = 4; i < 8; ++i) {
        xDBLMUL(&scalar_R[i], &X[i], k[i], &Y[i], l[i], &XmY[i], &checkpoints->EAB);
    }

    AC_to_A24(&eb_a24_64, &checkpoints->EB);
    AC_to_A24(&eab_a24_64, &checkpoints->EAB);
    ec64tov(&eb_a24_v, &eb_a24_64);
    ec64tov(&eab_a24_v, &eab_a24_64);
    convert_tail_inputs_tov(Xv, Yv, XmYv, X, Y, XmY);

    vec_biscalar_8x1w(Rv,
                      Xv,
                      Yv,
                      XmYv,
                      (const uint64_t *)k,
                      (const uint64_t *)l,
                      &eb_a24_v.X,
                      &eb_a24_v.Z,
                      POWER_OF_2 - 2,
                      &eab_a24_v.X,
                      &eab_a24_v.Z);

    for (int i = 0; i < 8; ++i) {
        ecvto64(&vector_R_i, &Rv[i]);
        if (!encrypt_point_equal(&scalar_R[i], &vector_R_i)) {
            printf("BISCALAR_TAIL_CASE=%s SLOT=%d status=FAIL\n", case_name, i);
            return 0;
        }
    }

    printf("BISCALAR_TAIL_CASE=%s status=PASS\n", case_name);
    return 1;
}

int
pk_tail(int argc, char **argv)
{
    if (encrypt_mapping_test()) {
        return 1;
    }

    const encrypt_fixture_t *fixture = fixture_get();
    encrypt_state_t checkpoints = { 0 };
    poke_ct_t scalar_ct = { 0 };
    int cases = 6;

    if (argc > 1) {
        cases = atoi(argv[1]);
        if (cases < 1) {
            cases = 1;
        }
    }

    if (!scalar_encrypt_replay(&scalar_ct, &checkpoints)) {
        printf("BISCALAR_TAIL_SETUP=SCALAR_REPLAY_FAIL\n");
        return 1;
    }

    if (encrypt_curve_equal(&checkpoints.EB, &checkpoints.EAB)) {
        printf("BISCALAR_TAIL_CURVE_PARAMS status=FAIL reason=EB_EQUALS_EAB\n");
        return 1;
    }
    printf("BISCALAR_TAIL_CURVE_PARAMS status=PASS count=2\n");

    for (int i = 0; i < cases; ++i) {
        uint8_t seed[32];
        tail_scalars_t scalars;
        char case_name[32];

        fill_case_seed(seed, fixture->seed, i);
        if (!tail_scalars_seed(&scalars, seed)) {
            printf("BISCALAR_TAIL_CASE=%d status=SCALAR_DERIVE_FAIL\n", i);
            return 1;
        }

        snprintf(case_name, sizeof(case_name), "seed_%02d", i);
        if (!run_biscalar_tail_case(case_name, &checkpoints, &scalars)) {
            return 1;
        }
    }

    printf("BISCALAR_TAIL_SCALAR_CASES=%d\n", cases);
    printf("BISCALAR_TAIL_MATCH=YES\n");
    return 0;
}

static int
full_basis(const ec_basis_t *scalar_basis, const ec_point_vt *vector_pts)
{
    ec_point_t vec_p = {0};
    ec_point_t vec_q = {0};
    ec_point_t vec_pmq = {0};

    ecvto64(&vec_p, &vector_pts[0]);
    ecvto64(&vec_q, &vector_pts[1]);
    ecvto64(&vec_pmq, &vector_pts[2]);

    return encrypt_point_equal(&scalar_basis->P, &vec_p)
        && encrypt_point_equal(&scalar_basis->Q, &vec_q)
        && encrypt_point_equal(&scalar_basis->PmQ, &vec_pmq);
}

static void
hash_input(unsigned char out[4 * NWORDS_FIELD * RADIX / 8], ec_basis_t basis)
{
    ec_normalize_point(&basis.P);
    ec_normalize_point(&basis.Q);
    memcpy(out, &basis.P.x.re[0], NWORDS_FIELD * RADIX / 8);
    memcpy(out + NWORDS_FIELD * RADIX / 8, &basis.P.x.im[0], NWORDS_FIELD * RADIX / 8);
    memcpy(out + 2 * NWORDS_FIELD * RADIX / 8, &basis.Q.x.re[0], NWORDS_FIELD * RADIX / 8);
    memcpy(out + 3 * NWORDS_FIELD * RADIX / 8, &basis.Q.x.im[0], NWORDS_FIELD * RADIX / 8);
}

static int
full_mismatch(encrypt_stage_t stage)
{
    printf("FIRST_MISMATCH_STAGE=%s\n", encrypt_stage_name(stage));
    return 1;
}

int
pk_full(void)
{
    if (!encrypt_conversion_test()) return 1;
    const encrypt_fixture_t *fixture = fixture_get();
    encrypt_state_t checkpoints = {0};
    poke_ct_t scalar_ct = {0};
    poke_ct_t vector_ct = {0};

    ibz_mat_2x2_t mask_xy;
    ibz_t beta;
    ibz_t omega;
    ibz_t omega_inv;
    ibz_t tt;
    ibz_t a_mod;
    shake256ctx state;

    digit_t beta_scalar[NWORDS_ORDER] = {0};
    digit_t omega_scalar[NWORDS_ORDER] = {0};
    digit_t omega_inv_scalar[NWORDS_ORDER] = {0};
    digit_t one_scalar[NWORDS_ORDER] = {1};
    digit_t mask_xy_scalar[6][NWORDS_ORDER] = {{0}};

    ec_curve_t e0_64 = CURVE_E0;
    ec_curve_vt e0 = {0};
    ec_curve_vt ea = {0};
    ec_basis_vt e0_two = {0};
    ec_basis_vt e0_xy = {0};
    ec_basis_vt e0_three = {0};
    ec_basis_vt ea_two = {0};
    ec_basis_vt ea_xy = {0};
    ec_basis_vt ea_three = {0};

    ec_point_t scalar_k1 = {0};
    ec_point_t scalar_k2 = {0};
    ec_point_vt vec_k1_v = {0};
    ec_point_vt vec_k2_v = {0};
    ec_point_t vector_k1 = {0};
    ec_point_t vector_k2 = {0};

    ec_point_vt pts[6] = {0};
    ec_point_vt pts1[6] = {0};
    ec_point_vt eb_a24 = {0};
    ec_point_vt eab_a24 = {0};
    ec_curve_t vector_eb_curve = {0};
    ec_curve_t vector_eab_curve = {0};

    ec_point_vt paq1 = {0};
    ec_point_vt paq2 = {0};
    ec_point_t paq1_64 = {0};
    ec_point_t paq2_64 = {0};
    ec_point_t scalar_paq_eb = {0};
    ec_point_t scalar_paq_eab = {0};
    ec_point_t scalar_xmul_eb_p = {0};
    ec_point_t scalar_xmul_eb_q = {0};
    ec_point_t scalar_xmul_eab_p = {0};
    ec_point_t scalar_xmul_eab_q = {0};

    ec_point_vt r_vec[8] = {0};
    ec_point_vt x_vec[8] = {0};
    ec_point_vt y_vec[8] = {0};
    ec_point_vt xmy_vec[8] = {0};
    digit_t k[8][NWORDS_ORDER] = {{0}};
    digit_t l[8][NWORDS_ORDER] = {{0}};

    ec_point_t scalar_tail_r[8] = {0};
    ec_point_t vector_tail_r_i = {0};
    ec_point_t point_t = {0};

    ec_basis_t eab_xy_vector = {0};
    unsigned char hash_input_scalar[4 * NWORDS_FIELD * RADIX / 8] = {0};
    unsigned char hash_input_vector[4 * NWORDS_FIELD * RADIX / 8] = {0};

    if (!scalar_encrypt_replay(&scalar_ct, &checkpoints)) {
        return full_mismatch(POKE_ENCRYPT_STAGE_RAND_INPUTS);
    }

    ibz_init(&beta);
    ibz_init(&omega);
    ibz_init(&omega_inv);
    ibz_init(&tt);
    ibz_init(&a_mod);
    ibz_mat_2x2_init(&mask_xy);

    ibz_div_2exp(&a_mod, &TORSION_PLUS_2POWER, 2);
    shake256_absorb(&state, fixture->seed, sizeof(fixture->seed));
    test_rand_unit(&beta, &TORSION_PLUS_3POWER, &state);
    test_rand_unit(&omega, &a_mod, &state);
    test_rand_matrix(mask_xy, &TORSION_PLUS_CPOWER, &state);
    shake256_ctx_release(&state);
    ibz_invmod(&omega_inv, &omega, &a_mod);

    ibz_to_digits(beta_scalar, &beta);
    ibz_to_digits(omega_scalar, &omega);
    ibz_to_digits(omega_inv_scalar, &omega_inv);
    for (int i = 0; i < 4; ++i) {
        ibz_to_digits(mask_xy_scalar[i], &mask_xy[i / 2][i % 2]);
    }
    ibz_sub(&tt, &mask_xy[0][0], &mask_xy[1][0]);
    ibz_mod(&tt, &tt, &TORSION_PLUS_CPOWER);
    ibz_to_digits(mask_xy_scalar[4], &tt);
    ibz_sub(&tt, &mask_xy[0][1], &mask_xy[1][1]);
    ibz_mod(&tt, &tt, &TORSION_PLUS_CPOWER);
    ibz_to_digits(mask_xy_scalar[5], &tt);

    if (memcmp(beta_scalar, checkpoints.beta_scalar, sizeof(beta_scalar)) != 0
        || memcmp(omega_scalar, checkpoints.omega_scalar, sizeof(omega_scalar)) != 0
        || memcmp(omega_inv_scalar, checkpoints.omega_inv_scalar, sizeof(omega_inv_scalar)) != 0
        || memcmp(mask_xy_scalar, checkpoints.mask_xy_scalar, sizeof(mask_xy_scalar)) != 0) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return full_mismatch(POKE_ENCRYPT_STAGE_RAND_INPUTS);
    }

    AC_to_A24(&e0_64.A24, &e0_64);

    xDBLMUL(&scalar_k1, &BASIS_THREE.P, one_scalar, &BASIS_THREE.Q, beta_scalar, &BASIS_THREE.PmQ, &e0_64);
    xDBLMUL(&scalar_k2,
            &fixture->pk.PQ3.P,
            one_scalar,
            &fixture->pk.PQ3.Q,
            beta_scalar,
            &fixture->pk.PQ3.PmQ,
            &fixture->pk.EA);

    mp_64tov(&e0.A.re, &e0_64.A.re);
    mp_64tov(&e0.A.im, &e0_64.A.im);
    mp_64tov(&e0.C.re, &e0_64.C.re);
    mp_64tov(&e0.C.im, &e0_64.C.im);
    ec64tov(&e0.A24, &e0_64.A24);
    e0.is_A24_computed_and_normalized = true;

    mp_64tov(&ea.A.re, &fixture->pk.EA.A.re);
    mp_64tov(&ea.A.im, &fixture->pk.EA.A.im);
    mp_64tov(&ea.C.re, &fixture->pk.EA.C.re);
    mp_64tov(&ea.C.im, &fixture->pk.EA.C.im);
    ec64tov(&ea.A24, &fixture->pk.EA.A24);
    ea.is_A24_computed_and_normalized = fixture->pk.EA.is_A24_computed_and_normalized;

    ec64tov(&e0_two.P, &BASIS_EVEN.P);
    ec64tov(&e0_two.Q, &BASIS_EVEN.Q);
    ec64tov(&e0_two.PmQ, &BASIS_EVEN.PmQ);
    ec64tov(&e0_xy.P, &BASIS_C.P);
    ec64tov(&e0_xy.Q, &BASIS_C.Q);
    ec64tov(&e0_xy.PmQ, &BASIS_C.PmQ);
    ec64tov(&ea_two.P, &fixture->pk.PQ2.P);
    ec64tov(&ea_two.Q, &fixture->pk.PQ2.Q);
    ec64tov(&ea_two.PmQ, &fixture->pk.PQ2.PmQ);
    ec64tov(&ea_xy.P, &fixture->pk.PQxy.P);
    ec64tov(&ea_xy.Q, &fixture->pk.PQxy.Q);
    ec64tov(&ea_xy.PmQ, &fixture->pk.PQxy.PmQ);

    ec64tov(&e0_three.P, &BASIS_THREE.P);
    ec64tov(&e0_three.Q, &BASIS_THREE.Q);
    ec64tov(&e0_three.PmQ, &BASIS_THREE.PmQ);
    ec64tov(&ea_three.P, &fixture->pk.PQ3.P);
    ec64tov(&ea_three.Q, &fixture->pk.PQ3.Q);
    ec64tov(&ea_three.PmQ, &fixture->pk.PQ3.PmQ);

    ladder3pt_2x4x1x1w(&vec_k1_v,
                       &vec_k2_v,
                       &e0_three.P,
                       &e0_three.Q,
                       &e0_three.PmQ,
                       &ea_three.P,
                       &ea_three.Q,
                       &ea_three.PmQ,
                       &e0.A,
                       &ea.A,
                       beta_scalar,
                       THREEpF_bitlen);

    ecvto64(&vector_k1, &vec_k1_v);
    ecvto64(&vector_k2, &vec_k2_v);

    if (!encrypt_point_equal(&scalar_k1, &vector_k1)) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return full_mismatch(POKE_ENCRYPT_STAGE_KERNEL_E0);
    }
    if (!encrypt_point_equal(&scalar_k2, &vector_k2)) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return full_mismatch(POKE_ENCRYPT_STAGE_KERNEL_EA);
    }

    pts[0] = e0_two.P;
    pts[1] = e0_two.Q;
    pts[2] = e0_two.PmQ;
    pts[3] = e0_xy.P;
    pts[4] = e0_xy.Q;
    pts[5] = e0_xy.PmQ;
    pts1[0] = ea_two.P;
    pts1[1] = ea_two.Q;
    pts1[2] = ea_two.PmQ;
    pts1[3] = ea_xy.P;
    pts1[4] = ea_xy.Q;
    pts1[5] = ea_xy.PmQ;
    eb_a24 = e0.A24;
    eab_a24 = ea.A24;

    vec_3isog(&vec_k1_v, &eb_a24, pts, POWER_OF_3);
    vec_3isog(&vec_k2_v, &eab_a24, pts1, POWER_OF_3);

    encrypt_curvev_to64(&vector_eb_curve, &eb_a24);
    encrypt_curvev_to64(&vector_eab_curve, &eab_a24);
    if (!encrypt_curve_equal(&checkpoints.EB, &vector_eb_curve)) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return full_mismatch(POKE_ENCRYPT_STAGE_ISOG_EB_CURVE);
    }
    if (!encrypt_curve_equal(&checkpoints.EAB, &vector_eab_curve)) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return full_mismatch(POKE_ENCRYPT_STAGE_ISOG_EAB_CURVE);
    }
    if (!full_basis(&checkpoints.E0_two_after_eval, &pts[0])
        || !full_basis(&checkpoints.E0_xy_after_eval, &pts[3])) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return full_mismatch(POKE_ENCRYPT_STAGE_ISOG_EB_POINTS);
    }
    if (!full_basis(&checkpoints.EA_two_after_eval, &pts1[0])
        || !full_basis(&checkpoints.EA_xy_after_eval, &pts1[3])) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return full_mismatch(POKE_ENCRYPT_STAGE_ISOG_EAB_POINTS);
    }

    e0_two.P = pts[0];
    e0_two.Q = pts[1];
    e0_two.PmQ = pts[2];
    e0_xy.P = pts[3];
    e0_xy.Q = pts[4];
    e0_xy.PmQ = pts[5];
    ea_two.P = pts1[0];
    ea_two.Q = pts1[1];
    ea_two.PmQ = pts1[2];
    ea_xy.P = pts1[3];
    ea_xy.Q = pts1[4];
    ea_xy.PmQ = pts1[5];

    xMUL_4x1x2x1w(&pts[0], &pts[1], &pts1[0], &pts1[1],
        (const digit_t *const[]){omega_scalar, omega_inv_scalar, omega_scalar, omega_inv_scalar}, POWER_OF_2,
        (const fp2_vt *const[]){&eb_a24.X, &eb_a24.X, &eab_a24.X, &eab_a24.X},
        (const fp2_vt *const[]){&eb_a24.Z, &eb_a24.Z, &eab_a24.Z, &eab_a24.Z});
    xMUL(&scalar_xmul_eb_p, &checkpoints.E0_two_after_eval.P, omega_scalar, &checkpoints.EB);
    xMUL(&scalar_xmul_eb_q, &checkpoints.E0_two_after_eval.Q, omega_inv_scalar, &checkpoints.EB);
    xMUL(&scalar_xmul_eab_p, &checkpoints.EA_two_after_eval.P, omega_scalar, &checkpoints.EAB);
    xMUL(&scalar_xmul_eab_q, &checkpoints.EA_two_after_eval.Q, omega_inv_scalar, &checkpoints.EAB);
    ecvto64(&vector_k1, &pts[0]);
    ecvto64(&vector_k2, &pts[1]);
    if (!encrypt_point_equal(&scalar_xmul_eb_p, &vector_k1)
        || !encrypt_point_equal(&scalar_xmul_eb_q, &vector_k2)) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return full_mismatch(POKE_ENCRYPT_STAGE_XMUL_EB_PQ2);
    }
    ecvto64(&vector_k1, &pts1[0]);
    ecvto64(&vector_k2, &pts1[1]);
    if (!encrypt_point_equal(&scalar_xmul_eab_p, &vector_k1)
        || !encrypt_point_equal(&scalar_xmul_eab_q, &vector_k2)) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return full_mismatch(POKE_ENCRYPT_STAGE_XMUL_EAB_PQ2);
    }

    vxadd_2x4x1x1w(&paq1,
                   &paq2,
                   &e0_two.P,
                   &e0_two.Q,
                   &e0_two.PmQ,
                   &ea_two.P,
                   &ea_two.Q,
                   &ea_two.PmQ);
    xADD(&scalar_paq_eb,
         &checkpoints.E0_two_after_eval.P,
         &checkpoints.E0_two_after_eval.Q,
         &checkpoints.E0_two_after_eval.PmQ);
    xADD(&scalar_paq_eab,
         &checkpoints.EA_two_after_eval.P,
         &checkpoints.EA_two_after_eval.Q,
         &checkpoints.EA_two_after_eval.PmQ);
    ecvto64(&paq1_64, &paq1);
    ecvto64(&paq2_64, &paq2);
    if (!encrypt_point_equal(&scalar_paq_eb, &paq1_64)) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return full_mismatch(POKE_ENCRYPT_STAGE_PAQ_EB);
    }
    if (!encrypt_point_equal(&scalar_paq_eab, &paq2_64)) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return full_mismatch(POKE_ENCRYPT_STAGE_PAQ_EAB);
    }

    x_vec[0] = e0_two.P;
    y_vec[0] = e0_two.Q;
    xmy_vec[0] = paq1;
    x_vec[1] = pts[3];
    y_vec[1] = pts[4];
    xmy_vec[1] = pts[5];
    x_vec[2] = pts[3];
    y_vec[2] = pts[4];
    xmy_vec[2] = pts[5];
    x_vec[3] = pts[3];
    y_vec[3] = pts[4];
    xmy_vec[3] = pts[5];
    x_vec[4] = ea_two.P;
    y_vec[4] = ea_two.Q;
    xmy_vec[4] = paq2;
    x_vec[5] = pts1[3];
    y_vec[5] = pts1[4];
    xmy_vec[5] = pts1[5];
    x_vec[6] = pts1[3];
    y_vec[6] = pts1[4];
    xmy_vec[6] = pts1[5];
    x_vec[7] = pts1[3];
    y_vec[7] = pts1[4];
    xmy_vec[7] = pts1[5];

    memcpy(k[0], omega_scalar, sizeof(k[0]));
    memcpy(l[0], omega_inv_scalar, sizeof(l[0]));
    memcpy(k[4], omega_scalar, sizeof(k[4]));
    memcpy(l[4], omega_inv_scalar, sizeof(l[4]));
    for (int i = 0; i < 3; ++i) {
        memcpy(k[1 + i], mask_xy_scalar[2 * i], sizeof(k[1 + i]));
        memcpy(l[1 + i], mask_xy_scalar[2 * i + 1], sizeof(l[1 + i]));
        memcpy(k[5 + i], mask_xy_scalar[2 * i], sizeof(k[5 + i]));
        memcpy(l[5 + i], mask_xy_scalar[2 * i + 1], sizeof(l[5 + i]));
    }

    vec_biscalar_8x1w(r_vec,
                      x_vec,
                      y_vec,
                      xmy_vec,
                      (const uint64_t *)k,
                      (const uint64_t *)l,
                      &eb_a24.X,
                      &eb_a24.Z,
                      POWER_OF_2 - 2,
                      &eab_a24.X,
                      &eab_a24.Z);

    xADD(&point_t, &checkpoints.E0_two_after_eval.P, &checkpoints.E0_two_after_eval.Q, &checkpoints.E0_two_after_eval.PmQ);
    xDBLMUL(&scalar_tail_r[0],
            &checkpoints.E0_two_after_eval.P,
            omega_scalar,
            &checkpoints.E0_two_after_eval.Q,
            omega_inv_scalar,
            &point_t,
            &checkpoints.EB);
    xDBLMUL(&scalar_tail_r[1],
            &checkpoints.E0_xy_after_eval.P,
            mask_xy_scalar[0],
            &checkpoints.E0_xy_after_eval.Q,
            mask_xy_scalar[1],
            &checkpoints.E0_xy_after_eval.PmQ,
            &checkpoints.EB);
    xDBLMUL(&scalar_tail_r[2],
            &checkpoints.E0_xy_after_eval.P,
            mask_xy_scalar[2],
            &checkpoints.E0_xy_after_eval.Q,
            mask_xy_scalar[3],
            &checkpoints.E0_xy_after_eval.PmQ,
            &checkpoints.EB);
    xDBLMUL(&scalar_tail_r[3],
            &checkpoints.E0_xy_after_eval.P,
            mask_xy_scalar[4],
            &checkpoints.E0_xy_after_eval.Q,
            mask_xy_scalar[5],
            &checkpoints.E0_xy_after_eval.PmQ,
            &checkpoints.EB);
    xADD(&point_t, &checkpoints.EA_two_after_eval.P, &checkpoints.EA_two_after_eval.Q, &checkpoints.EA_two_after_eval.PmQ);
    xDBLMUL(&scalar_tail_r[4],
            &checkpoints.EA_two_after_eval.P,
            omega_scalar,
            &checkpoints.EA_two_after_eval.Q,
            omega_inv_scalar,
            &point_t,
            &checkpoints.EAB);
    xDBLMUL(&scalar_tail_r[5],
            &checkpoints.EA_xy_after_eval.P,
            mask_xy_scalar[0],
            &checkpoints.EA_xy_after_eval.Q,
            mask_xy_scalar[1],
            &checkpoints.EA_xy_after_eval.PmQ,
            &checkpoints.EAB);
    xDBLMUL(&scalar_tail_r[6],
            &checkpoints.EA_xy_after_eval.P,
            mask_xy_scalar[2],
            &checkpoints.EA_xy_after_eval.Q,
            mask_xy_scalar[3],
            &checkpoints.EA_xy_after_eval.PmQ,
            &checkpoints.EAB);
    xDBLMUL(&scalar_tail_r[7],
            &checkpoints.EA_xy_after_eval.P,
            mask_xy_scalar[4],
            &checkpoints.EA_xy_after_eval.Q,
            mask_xy_scalar[5],
            &checkpoints.EA_xy_after_eval.PmQ,
            &checkpoints.EAB);

    for (int i = 0; i < 8; ++i) {
        ecvto64(&vector_tail_r_i, &r_vec[i]);
        if (!encrypt_point_equal(&scalar_tail_r[i], &vector_tail_r_i)) {
            ibz_mat_2x2_finalize(&mask_xy);
            ibz_finalize(&tt);
            ibz_finalize(&a_mod);
            ibz_finalize(&beta);
            ibz_finalize(&omega);
            ibz_finalize(&omega_inv);
            return full_mismatch((encrypt_stage_t)(POKE_ENCRYPT_STAGE_TAIL_R0 + i));
        }
    }

    encrypt_curvev_to64(&vector_ct.EB, &eb_a24);
    encrypt_curvev_to64(&vector_ct.EAB, &eab_a24);
    ecvto64(&vector_ct.PQ2_B.P, &pts[0]);
    ecvto64(&vector_ct.PQ2_B.Q, &pts[1]);
    ecvto64(&vector_ct.PQ2_B.PmQ, &r_vec[0]);
    ecvto64(&vector_ct.PQxy_B.P, &r_vec[1]);
    ecvto64(&vector_ct.PQxy_B.Q, &r_vec[2]);
    ecvto64(&vector_ct.PQxy_B.PmQ, &r_vec[3]);
    ecvto64(&vector_ct.PQ2_AB.P, &pts1[0]);
    ecvto64(&vector_ct.PQ2_AB.Q, &pts1[1]);
    ecvto64(&vector_ct.PQ2_AB.PmQ, &r_vec[4]);
    ecvto64(&eab_xy_vector.P, &r_vec[5]);
    ecvto64(&eab_xy_vector.Q, &r_vec[6]);
    ecvto64(&eab_xy_vector.PmQ, &r_vec[7]);

    if (!encrypt_curve_equal(&scalar_ct.EB, &vector_ct.EB)
        || !basis_equal(&scalar_ct.PQ2_B, &vector_ct.PQ2_B)
        || !basis_equal(&scalar_ct.PQxy_B, &vector_ct.PQxy_B)) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return full_mismatch(POKE_ENCRYPT_STAGE_CT_FIELD_EB);
    }

    if (!encrypt_curve_equal(&scalar_ct.EAB, &vector_ct.EAB)
        || !basis_equal(&scalar_ct.PQ2_AB, &vector_ct.PQ2_AB)) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return full_mismatch(POKE_ENCRYPT_STAGE_CT_FIELD_EAB);
    }

    hash_input(hash_input_scalar, checkpoints.EAB_xy);
    hash_input(hash_input_vector, eab_xy_vector);
    if (memcmp(hash_input_scalar, hash_input_vector, sizeof(hash_input_scalar)) != 0) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return full_mismatch(POKE_ENCRYPT_STAGE_HASH_INPUT);
    }

    ibz_mat_2x2_finalize(&mask_xy);
    ibz_finalize(&tt);
    ibz_finalize(&a_mod);
    ibz_finalize(&beta);
    ibz_finalize(&omega);
    ibz_finalize(&omega_inv);

    printf("FIRST_MISMATCH_STAGE=NONE\n");
    printf("FULL_ENCRYPT_MATCH=YES\n");
    return 0;
}

typedef struct vxadd_case_t {
    const char *name;
    const char *lane0_label;
    const ec_basis_t *lane0;
    const char *lane1_label;
    const ec_basis_t *lane1;
} vxadd_case_t;

static int
basis_zero_vxadd(const ec_basis_t *basis)
{
    return point64_zero(&basis->P)
        || point64_zero(&basis->Q)
        || point64_zero(&basis->PmQ);
}

static int
vxadd_lane(const char *case_name,
                  const char *lane_label,
                  int lane,
                  const ec_point_t *scalar_out,
                  const ec_point_t *vector_out)
{
    int scalar_zero = point64_zero(scalar_out);
    int vector_zero = point64_zero(vector_out);
    int equal = encrypt_point_equal(scalar_out, vector_out);
    int ok = equal && (!vector_zero || scalar_zero);

    printf("VXADD_XADD_CASE name=%s lane=%d label=%s scalar_zero=%d vector_zero=%d eq=%s status=%s\n",
           case_name,
           lane,
           lane_label,
           scalar_zero,
           vector_zero,
           equal ? "PASS" : "FAIL",
           ok ? "PASS" : "FAIL");

    return ok;
}

static int
vxadd_case(const vxadd_case_t *test_case)
{
    ec_point_t scalar0 = { 0 };
    ec_point_t scalar1 = { 0 };
    ec_point_t vector0 = { 0 };
    ec_point_t vector1 = { 0 };
    ec_point_vt p0 = { 0 }, q0 = { 0 }, pmq0 = { 0 };
    ec_point_vt p1 = { 0 }, q1 = { 0 }, pmq1 = { 0 };
    ec_point_vt r0 = { 0 }, r1 = { 0 };
    int ok = 1;

    if (basis_zero_vxadd(test_case->lane0)) {
        printf("VXADD_XADD_CASE name=%s lane=0 label=%s check=INPUT_NONZERO status=FAIL\n",
               test_case->name,
               test_case->lane0_label);
        ok = 0;
    }
    if (basis_zero_vxadd(test_case->lane1)) {
        printf("VXADD_XADD_CASE name=%s lane=1 label=%s check=INPUT_NONZERO status=FAIL\n",
               test_case->name,
               test_case->lane1_label);
        ok = 0;
    }
    if (!ok) {
        return 0;
    }

    xADD(&scalar0,
         &test_case->lane0->P,
         &test_case->lane0->Q,
         &test_case->lane0->PmQ);
    xADD(&scalar1,
         &test_case->lane1->P,
         &test_case->lane1->Q,
         &test_case->lane1->PmQ);

    ec64tov(&p0, &test_case->lane0->P);
    ec64tov(&q0, &test_case->lane0->Q);
    ec64tov(&pmq0, &test_case->lane0->PmQ);
    ec64tov(&p1, &test_case->lane1->P);
    ec64tov(&q1, &test_case->lane1->Q);
    ec64tov(&pmq1, &test_case->lane1->PmQ);

    vxadd_2x4x1x1w(&r0, &r1, &p0, &q0, &pmq0, &p1, &q1, &pmq1);

    ecvto64(&vector0, &r0);
    ecvto64(&vector1, &r1);

    if (!vxadd_lane(test_case->name,
                           test_case->lane0_label,
                           0,
                           &scalar0,
                           &vector0)) {
        ok = 0;
    }
    if (!vxadd_lane(test_case->name,
                           test_case->lane1_label,
                           1,
                           &scalar1,
                           &vector1)) {
        ok = 0;
    }

    return ok;
}

int
pk_vxadd(void)
{
    encrypt_state_t checkpoints = { 0 };
    poke_ct_t scalar_ct = { 0 };
    int ok = 1;
    int passed = 0;

    if (!scalar_encrypt_replay(&scalar_ct, &checkpoints)) {
        printf("VXADD_XADD_SETUP status=FAIL\n");
        return 1;
    }

    const vxadd_case_t cases[] = {
        { "e0_two_e0_xy", "E0_two", &BASIS_EVEN, "E0_xy", &BASIS_C },
        { "eb_two_eab_two", "EB_two", &checkpoints.E0_two_after_eval, "EAB_two", &checkpoints.EA_two_after_eval },
        { "eb_xy_eab_xy", "EB_xy", &checkpoints.E0_xy_after_eval, "EAB_xy", &checkpoints.EA_xy_after_eval },
        { "e0_two_eb_two", "E0_two", &BASIS_EVEN, "EB_two", &checkpoints.E0_two_after_eval },
        { "e0_xy_eab_xy", "E0_xy", &BASIS_C, "EAB_xy", &checkpoints.EA_xy_after_eval },
    };
    const int case_count = (int)(sizeof(cases) / sizeof(cases[0]));

    for (int i = 0; i < case_count; i++) {
        if (vxadd_case(&cases[i])) {
            passed++;
        } else {
            ok = 0;
        }
    }

    printf("VXADD_XADD_SUMMARY cases=%d lanes=%d passed=%d status=%s\n",
           case_count,
           2 * case_count,
           passed,
           ok ? "PASS" : "FAIL");

    return ok ? 0 : 1;
}

static unsigned xdbmul_xdbmul_1x4_packages;
static unsigned xdbmul_xdbmul_2x4_calls;
#if POKE_TEST_LEVEL == 5
static unsigned xdbmul_biscalar_8x_calls;
#endif
static unsigned xdbmul_failures;
static unsigned xdbmul_route_step, xdbmul_route_rounds;

int __real_xDBLMUL_1x4x2x1w_package(xdbmul_1x4x2x1w_package_t *pack,
                                    const ec_point_vt *P_norm,
                                    const digit_t k[NWORDS_ORDER],
                                    const ec_point_vt *Q_norm,
                                    const digit_t l[NWORDS_ORDER],
                                    const ec_point_vt *PpQ_norm,
                                    const ec_point_vt *PmQ_norm,
                                    unsigned kbits,
                                    const fp2_vt *A_affine);
int __real_xDBLMUL_2x4x1x1w(ec_point_vt S[2],
                            const ec_point_vt P_norm[2],
                            const digit_t k[2][NWORDS_ORDER],
                            const ec_point_vt Q_norm[2],
                            const digit_t l[2][NWORDS_ORDER],
                            const ec_point_vt PpQ_norm[2],
                            const ec_point_vt PmQ_norm[2],
                            const unsigned kbits[2],
                            const fp2_vt A_affine[2]);
#if POKE_TEST_LEVEL == 5
void __real_vec_biscalar_8x1w(ec_point_vt *S,
                              const ec_point_vt *P,
                              const ec_point_vt *Q,
                              const ec_point_vt *PmQ,
                              const uint64_t *k,
                              const uint64_t *l,
                              const fp2_vt *A24plus,
                              const fp2_vt *C24,
                              unsigned kbits,
                              const fp2_vt *_A24plus,
                              const fp2_vt *_C24);
#endif

static void
xdbmul_curve(ec_curve_t *curve, const fp2_vt *A_affine)
{
    fp2_set_one(&curve->C);
    mp_vto64(&curve->A.re, &A_affine->re);
    mp_vto64(&curve->A.im, &A_affine->im);
    AC_to_A24(&curve->A24, curve);
    ec_normalize_point(&curve->A24);
    curve->is_A24_computed_and_normalized = true;
}

static int
xdbmul_check(const char *label,
             const ec_point_vt *gotv,
             const ec_point_vt *P_norm,
             const digit_t k[NWORDS_ORDER],
             const ec_point_vt *Q_norm,
             const digit_t l[NWORDS_ORDER],
             const ec_point_vt *PmQ_norm,
             unsigned kbits,
             const fp2_vt *A_affine)
{
    ec_curve_t curve;
    ec_point_t P64, Q64, PmQ64, got64, want64;

    xdbmul_curve(&curve, A_affine);
    ecvto64(&P64, P_norm);
    ecvto64(&Q64, Q_norm);
    ecvto64(&PmQ64, PmQ_norm);
    ecvto64(&got64, gotv);

    if (!xDBLMUL_bounded(&want64, &P64, k, &Q64, l, &PmQ64, &curve, THREE_FIVE_bitlen)) {
        printf("%s scalar oracle rejected protocol input\n", label);
        return 0;
    }
    if (!ec_is_equal(&want64, &got64)) {
        printf("%s mismatch against scalar oracle\n", label);
        return 0;
    }
    return 1;
}

/* KeyGen endomorphism route: consecutive (2x4x1x1)- and (1x4x2x1)-way
 * calls at THREEpF_bitlen, then the same pair at POWER_OF_2. Only that
 * call site uses THREEpF_bitlen for double-scalar multiplication. */
static void
xdbmul_route(int pair, unsigned bits)
{
    static const struct { int pair; unsigned bits; } want[4] = {
        { 1, THREEpF_bitlen }, { 0, THREEpF_bitlen },
        { 1, POWER_OF_2 }, { 0, POWER_OF_2 }
    };

    if (xdbmul_route_step == 0 && !(pair && bits == THREEpF_bitlen)) return;
    if (want[xdbmul_route_step].pair != pair || want[xdbmul_route_step].bits != bits) {
        xdbmul_failures++;
        xdbmul_route_step = 0;
        return;
    }
    if (++xdbmul_route_step == 4) {
        xdbmul_route_step = 0;
        xdbmul_route_rounds++;
    }
}

int
xdbmul_package(xdbmul_1x4x2x1w_package_t *pack,
                                const ec_point_vt *P_norm,
                                const digit_t k[NWORDS_ORDER],
                                const ec_point_vt *Q_norm,
                                const digit_t l[NWORDS_ORDER],
                                const ec_point_vt *PpQ_norm,
                                const ec_point_vt *PmQ_norm,
                                unsigned kbits,
                                const fp2_vt *A_affine)
{
    ec_point_vt gotv;
    int ok;

    ok = __real_xDBLMUL_1x4x2x1w_package(pack, P_norm, k, Q_norm, l,
                                         PpQ_norm, PmQ_norm, kbits,
                                         A_affine);
    if (!ok) {
        return ok;
    }

    xdbmul_xdbmul_1x4_packages++;
    xdbmul_route(0, kbits);
    if (!xDBLMUL_1x4x2x1w(&gotv, pack) ||
        !xdbmul_check("protocol xDBLMUL_1x4x2x1w", &gotv, P_norm, k,
                      Q_norm, l, PmQ_norm, kbits, A_affine)) {
        xdbmul_failures++;
    }
    return ok;
}

int
xdbmul_pair(ec_point_vt S[2],
                        const ec_point_vt P_norm[2],
                        const digit_t k[2][NWORDS_ORDER],
                        const ec_point_vt Q_norm[2],
                        const digit_t l[2][NWORDS_ORDER],
                        const ec_point_vt PpQ_norm[2],
                        const ec_point_vt PmQ_norm[2],
                        const unsigned kbits[2],
                        const fp2_vt A_affine[2])
{
    int ok;

    ok = __real_xDBLMUL_2x4x1x1w(S, P_norm, k, Q_norm, l, PpQ_norm,
                                 PmQ_norm, kbits, A_affine);
    if (!ok) {
        return ok;
    }

    xdbmul_xdbmul_2x4_calls++;
    if (kbits[0] != kbits[1]) xdbmul_failures++;
    xdbmul_route(1, kbits[0]);
    for (int lane = 0; lane < 2; lane++) {
        char label[64];
        snprintf(label, sizeof(label), "protocol xDBLMUL_2x4x1x1w lane %d", lane);
        if (!xdbmul_check(label, &S[lane], &P_norm[lane], k[lane],
                          &Q_norm[lane], l[lane], &PmQ_norm[lane],
                          kbits[lane], &A_affine[lane])) {
            xdbmul_failures++;
        }
    }
    return ok;
}

#if POKE_TEST_LEVEL == 5
void
xdbmul_biscalar8(ec_point_vt *S,
                         const ec_point_vt *P,
                         const ec_point_vt *Q,
                         const ec_point_vt *PmQ,
                         const uint64_t *k,
                         const uint64_t *l,
                         const fp2_vt *A24plus,
                         const fp2_vt *C24,
                         unsigned kbits,
                         const fp2_vt *_A24plus,
                         const fp2_vt *_C24)
{
    xdbmul_biscalar_8x_calls++;
    __real_vec_biscalar_8x1w(S, P, Q, PmQ, k, l, A24plus, C24,
                             kbits, _A24plus, _C24);
}

#endif
static int
xdbmul_round(void)
{
    poke_sk_t sk = { 0 };
    poke_pk_t pk = { 0 };
    poke_ct_t ct = { 0 };
    unsigned char m[32];
    unsigned char dec_m[32] = { 0 };
    size_t dec_len = 0;

    randombytes(m, sizeof(m));
    if (!keygen(&sk, &pk)) {
        printf("protocol xDBLMUL input test: keygen failed\n");
        return 0;
    }
#if POKE_TEST_LEVEL == 5
    const unsigned pairs = xdbmul_xdbmul_2x4_calls;
    const unsigned singles = xdbmul_xdbmul_1x4_packages;
    const unsigned eight = xdbmul_biscalar_8x_calls;
    if (!encrypt(&ct, &pk, m, sizeof(m), NULL, 0)) {
        printf("protocol xDBLMUL input test: encrypt failed\n");
        return 0;
    }
    if (xdbmul_xdbmul_2x4_calls != pairs + 3 ||
        xdbmul_xdbmul_1x4_packages != singles + 1 ||
        xdbmul_biscalar_8x_calls != eight) {
        printf("protocol xDBLMUL input test: encrypt expected three pairs and one single\n");
#else
    if (!encrypt(&ct, &pk, m, sizeof(m), NULL, 0)) {
        printf("protocol xDBLMUL input test: encrypt failed\n");
#endif
        return 0;
    }
    if (!decrypt(dec_m, &dec_len, &ct, &sk)) {
        printf("protocol xDBLMUL input test: decrypt failed\n");
        return 0;
    }
    if (dec_len != sizeof(m) || memcmp(m, dec_m, sizeof(m)) != 0) {
        printf("protocol xDBLMUL input test: decrypt mismatch\n");
        return 0;
    }
    return 1;
}

int
pk_xdbmul(int argc, char **argv)
{
    unsigned loops = 3;

    if (argc > 1) {
        loops = (unsigned)atoi(argv[1]);
    }

    for (unsigned i = 0; i < loops; i++) {
        if (!xdbmul_round()) {
            return 1;
        }
    }

    if (xdbmul_xdbmul_1x4_packages == 0 || xdbmul_xdbmul_2x4_calls == 0) {
        printf("protocol xDBLMUL input test: no wrapped calls captured\n");
        return 1;
    }
    if (xdbmul_route_rounds != loops || xdbmul_route_step != 0) {
        printf("endomorphism 3+3 route: expected %u complete batches, got %u\n",
               loops, xdbmul_route_rounds);
        return 1;
    }
    if (xdbmul_failures != 0) {
        printf("protocol xDBLMUL input test: %u oracle failures\n", xdbmul_failures);
        return 1;
    }

#if POKE_TEST_LEVEL == 5
    printf("protocol xDBLMUL input test: PASS (%u rounds, %u 1x4 packages, %u 2x4 calls, %u biscalar8 calls)\n",
           loops, xdbmul_xdbmul_1x4_packages, xdbmul_xdbmul_2x4_calls, xdbmul_biscalar_8x_calls);
#else
    printf("protocol xDBLMUL input test: PASS (%u rounds, %u 1x4 packages, %u 2x4 calls)\n",
           loops, xdbmul_xdbmul_1x4_packages, xdbmul_xdbmul_2x4_calls);
#endif
    return 0;
}

void biext_ladder_qq4_reference(const digit_t *n,
                                const int n_bitlen,
                                ec_point_t *QnP,
                                ec_point_t *nP,
                                ec_point_t const *P,
                                ec_point_t const *Q,
                                ec_point_t const *PQ,
                                fp2_t const *ixP,
                                fp2_t const *ixQ,
                                fp2_t const *ixPQ,
                                ec_point_t const *A24);

static unsigned cubical_ladder2x_calls;
static unsigned cubical_failures;

void real_cubical(ec_point_vt *QnP,
                                         ec_point_vt *nP,
                                         ec_point_vt *PnQ,
                                         ec_point_vt *nQ,
                                         const ec_point_vt *P,
                                         const ec_point_vt *Q,
                                         const ec_point_vt *PQ,
                                         const fp2_vt *ixP,
                                         const fp2_vt *ixQ,
                                         const fp2_vt *ixPQ,
                                         const fp2_vt *A,
                                         const digit_t *m,
                                         size_t mbitlen);

static int
cubical_equal(const ec_point_t *a, const ec_point_t *b)
{
    fp2_t lhs;
    fp2_t rhs;

    if (ec_is_zero(a) || ec_is_zero(b)) {
        return ec_is_zero(a) && ec_is_zero(b);
    }

    fp2_mul(&lhs, &a->x, &b->z);
    fp2_mul(&rhs, &b->x, &a->z);
    fp2_sub(&lhs, &lhs, &rhs);
    return fp2_is_zero(&lhs);
}

static void
cubical_a24(ec_point_t *A24, const fp2_vt *A)
{
    ec_curve_t curve;

    fp2_fromv(&curve.A, A);
    fp2_set_one(&curve.C);
    AC_to_A24(A24, &curve);
    ec_normalize_point(A24);
}

static int
cubical_outputs(const ec_point_vt *QnPv,
                           const ec_point_vt *nPv,
                           const ec_point_vt *PnQv,
                           const ec_point_vt *nQv,
                           const ec_point_vt *Pv,
                           const ec_point_vt *Qv,
                           const ec_point_vt *PQv,
                           const fp2_vt *ixPv,
                           const fp2_vt *ixQv,
                           const fp2_vt *ixPQv,
                           const fp2_vt *Av,
                           const digit_t *m,
                           size_t mbitlen)
{
    ec_point_t P, Q, PQ, QnP, nP, PnQ, nQ;
    ec_point_t ref_QnP, ref_nP, ref_PnQ, ref_nQ, A24;
    fp2_t ixP, ixQ, ixPQ;

    ecvto64(&P, Pv);
    ecvto64(&Q, Qv);
    ecvto64(&PQ, PQv);
    ecvto64(&QnP, QnPv);
    ecvto64(&nP, nPv);
    ecvto64(&PnQ, PnQv);
    ecvto64(&nQ, nQv);
    fp2_fromv(&ixP, ixPv);
    fp2_fromv(&ixQ, ixQv);
    fp2_fromv(&ixPQ, ixPQv);
    cubical_a24(&A24, Av);

    biext_ladder_qq4_reference(m, (int)mbitlen, &ref_QnP, &ref_nP,
                               &P, &Q, &PQ, &ixP, &ixQ, &ixPQ, &A24);
    biext_ladder_qq4_reference(m, (int)mbitlen, &ref_PnQ, &ref_nQ,
                               &Q, &P, &PQ, &ixQ, &ixP, &ixPQ, &A24);

    if (!cubical_equal(&QnP, &ref_QnP) ||
        !cubical_equal(&nP, &ref_nP) ||
        !cubical_equal(&PnQ, &ref_PnQ) ||
        !cubical_equal(&nQ, &ref_nQ)) {
        printf("protocol cubical ladder2x mismatch: QnP=%s nP=%s PnQ=%s nQ=%s\n",
               cubical_equal(&QnP, &ref_QnP) ? "PASS" : "FAIL",
               cubical_equal(&nP, &ref_nP) ? "PASS" : "FAIL",
               cubical_equal(&PnQ, &ref_PnQ) ? "PASS" : "FAIL",
               cubical_equal(&nQ, &ref_nQ) ? "PASS" : "FAIL");
        return 0;
    }
    return 1;
}

void
cubical_check(ec_point_vt *QnP,
                                    ec_point_vt *nP,
                                    ec_point_vt *PnQ,
                                    ec_point_vt *nQ,
                                    const ec_point_vt *P,
                                    const ec_point_vt *Q,
                                    const ec_point_vt *PQ,
                                    const fp2_vt *ixP,
                                    const fp2_vt *ixQ,
                                    const fp2_vt *ixPQ,
                                    const fp2_vt *A,
                                    const digit_t *m,
                                    size_t mbitlen)
{
    real_cubical(QnP, nP, PnQ, nQ,
                                        P, Q, PQ,
                                        ixP, ixQ, ixPQ,
                                        A, m, mbitlen);
    cubical_ladder2x_calls++;
    if (!cubical_outputs(QnP, nP, PnQ, nQ, P, Q, PQ,
                                   ixP, ixQ, ixPQ, A, m, mbitlen)) {
        cubical_failures++;
    }
}

static int
cubical_round(void)
{
    poke_sk_t sk = { 0 };
    poke_pk_t pk = { 0 };
    poke_ct_t ct = { 0 };
    unsigned char m[32];
    unsigned char dec_m[32] = { 0 };
    size_t dec_len = 0;

    randombytes(m, sizeof(m));
    if (!keygen(&sk, &pk)) {
        printf("protocol cubical postmix input test: keygen failed\n");
        return 0;
    }
    if (!encrypt(&ct, &pk, m, sizeof(m), NULL, 0)) {
        printf("protocol cubical postmix input test: encrypt failed\n");
        return 0;
    }
    if (!decrypt(dec_m, &dec_len, &ct, &sk)) {
        printf("protocol cubical postmix input test: decrypt failed\n");
        return 0;
    }
    if (dec_len != sizeof(m) || memcmp(m, dec_m, sizeof(m)) != 0) {
        printf("protocol cubical postmix input test: decrypt mismatch\n");
        return 0;
    }
    return 1;
}

int
pk_cubical(int argc, char **argv)
{
    unsigned loops = 2;

    if (argc > 1) {
        loops = (unsigned)atoi(argv[1]);
    }

    for (unsigned i = 0; i < loops; i++) {
        if (!cubical_round()) {
            return 1;
        }
    }

    if (cubical_ladder2x_calls == 0) {
        printf("protocol cubical postmix input test: no ladder2x calls captured\n");
        return 1;
    }
    if (cubical_failures != 0) {
        printf("protocol cubical postmix input test: %u oracle failures\n", cubical_failures);
        return 1;
    }

    printf("protocol cubical postmix input test: PASS (%u rounds, %u ladder2x calls)\n",
           loops, cubical_ladder2x_calls);
    return 0;
}

#ifndef POKE_TEST_RADIX52
static int batch_point_equal(const ec_point_51t *, const ec_point_t *);

typedef struct {
    ec_point_51t P[8];
    digit_t k[8][NWORDS_ORDER];
    fp2_vec_t A24[8], C24[8];
    unsigned bits;
} keygen_job_t;

typedef struct {
    ec_point_t P[3];
    digit_t k[NWORDS_ORDER];
    fp2_vec_t A;
    unsigned bits;
} decrypt_job_t;

typedef struct {
    keygen_job_t keygen;
    decrypt_job_t decrypt;
} fixture_t;

static fixture_t batch_fixtures[3];
static int batch_phase, batch_candidate, batch_capture = -1;
static unsigned batch_keygen_calls, batch_decrypt_calls, batch_decrypt_calls4, batch_failures;
static unsigned batch_keygen4, batch_keygen2;
static int batch_keygen_tail;
static ec_point_t batch_keygen_pq2[2];
static digit_t batch_keygen_scalars[2][NWORDS_ORDER];
static const poke_ct_t *batch_ciphertext;
static const digit_t *batch_degree;

void __real_xMUL_8x1x1x1w(ec_point_51t Q[8], const ec_point_51t P[8],
    const digit_t k[8][NWORDS_ORDER], unsigned bits,
    const fp2_vec_t A[8], const fp2_vec_t C[8]);
void __real_xMUL_2x4x1x1w(ec_point_51t *, ec_point_51t *,
    const ec_point_51t *, const ec_point_51t *, const digit_t *, const digit_t *,
    unsigned, const fp2_vec_t *, const fp2_vec_t *);
void __real_xMUL_4x2x1x1w(ec_point_51t *, ec_point_51t *, ec_point_51t *, ec_point_51t *,
    const digit_t *const[4], unsigned, const fp2_vec_t *const[4], const fp2_vec_t *const[4]);

static void
batch_keygen_4x(ec_point_51t out[8], const keygen_job_t *job)
{
    memcpy(out, job->P, 8 * sizeof(*out));
    for (int base = 0; base < 8; base += 4) {
        __real_xMUL_4x2x1x1w(&out[base], &out[base+1], &out[base+2], &out[base+3],
            (const digit_t *const[]){job->k[base], job->k[base+1], job->k[base+2], job->k[base+3]},
            job->bits,
            (const fp2_vec_t *const[]){&job->A24[base], &job->A24[base+1], &job->A24[base+2], &job->A24[base+3]},
            (const fp2_vec_t *const[]){&job->C24[base], &job->C24[base+1], &job->C24[base+2], &job->C24[base+3]});
    }
}

static void
batch_decrypt_curve(fp2_vec_t *A24, fp2_vec_t *C24, const fp2_vec_t *A)
{
    fp8_t a, one, two, four;
    for (int i = 0; i < FP51_LIMBS; i++) {
        a.limb[i] = VSET(A->im[i],A->re[i],A->im[i],A->re[i],
                         A->im[i],A->re[i],A->im[i],A->re[i]);
        one.limb[i] = VSET(0,ONE_51[i],0,ONE_51[i],0,ONE_51[i],0,ONE_51[i]);
    }
    /* ONE<p, A<2p: two<2p, four<4p and A+two<4p.
     * Two boundary contractions give carried A24=A+2, C24=4, both <2p. */
    mp_add8x1w(&two, &one, &one);
    mp_add8x1w(&four, &two, &two);
    fp_condsub_8x1w(&four, &four, P51_X2);
    mp_add8x1w(&a, &a, &two);
    fp_condsub_8x1w(&a, &a, P51_X2);
    get_channel_8x1w(A24->re, &a, 0); get_channel_8x1w(A24->im, &a, 1);
    get_channel_8x1w(C24->re, &four, 0); get_channel_8x1w(C24->im, &four, 1);
}

static void
batch_decrypt_2x(ec_point_51t out[3], const decrypt_job_t *job)
{
    ec_point_51t P[3], tail[2];
    ec64to51(&P[0], &job->P[0]);
    ec64to51(&P[1], &job->P[1]);
    __real_xMUL_2x4x1x1w(&out[0], &out[1], &P[0], &P[1],
        job->k, job->k, job->bits, &job->A, &job->A);
    ec64to51(&P[2], &job->P[2]);
    __real_xMUL_2x4x1x1w(&tail[0], &tail[1], &P[2], &P[2],
        job->k, job->k, job->bits, &job->A, &job->A);
    out[2] = tail[0];
}

static void
batch_decrypt_4x(ec_point_51t out[3], const decrypt_job_t *job)
{
    ec_point_51t P[4];
    fp2_vec_t A24, C24;
    for (int i = 0; i < 3; i++) ec64to51(&P[i], &job->P[i]);
    P[3] = P[2];
    batch_decrypt_curve(&A24, &C24, &job->A);
    xMUL_4x2x1x1w(&P[0], &P[1], &P[2], &P[3],
        (const digit_t *const[]){job->k, job->k, job->k, job->k}, job->bits,
        (const fp2_vec_t *const[]){&A24, &A24, &A24, &A24},
        (const fp2_vec_t *const[]){&C24, &C24, &C24, &C24});
    memcpy(out, P, 3 * sizeof(*out));
}

void
batch_mul8(ec_point_51t Q[8], const ec_point_51t P[8],
    const digit_t k[8][NWORDS_ORDER], unsigned bits,
    const fp2_vec_t A[8], const fp2_vec_t C[8])
{
    keygen_job_t job = {0};
    memcpy(job.P, P, sizeof(job.P)); memcpy(job.k, k, sizeof(job.k));
    memcpy(job.A24, A, sizeof(job.A24)); memcpy(job.C24, C, sizeof(job.C24));
    job.bits = bits;
    if (batch_phase == 1) {
        batch_keygen_calls++;
        if (batch_capture >= 0) batch_fixtures[batch_capture].keygen = job;
    }
    if (batch_phase == 1 && batch_candidate) batch_keygen_4x(Q, &job);
    else __real_xMUL_8x1x1x1w(Q, P, k, bits, A, C);
    if (batch_phase == 1) for (int i = 0; i < 2; i++) {
        ec51to64(&batch_keygen_pq2[i], &Q[6+i]);
        memcpy(batch_keygen_scalars[i], k[6+i], sizeof(batch_keygen_scalars[i]));
    }
}

void
batch_mul2(ec_point_51t *Q0, ec_point_51t *Q1,
    const ec_point_51t *P0, const ec_point_51t *P1,
    const digit_t *k0, const digit_t *k1, unsigned bits,
    const fp2_vec_t *A0, const fp2_vec_t *A1)
{
    ec_point_t want[2];
    int first_tail = batch_phase == 1 && batch_keygen_tail;
    if (first_tail) {
        batch_keygen2++; batch_keygen_tail = 0;
        const ec_point_51t *p[2] = {P0, P1};
        const digit_t *k[2] = {k0, k1};
        const fp2_vec_t *a[2] = {A0, A1};
        for (int i = 0; i < 2; i++) {
            ec_point_t x, a24; ec_curve_t curve = {0};
            ec51to64(&x, p[i]); fp2_51to64(&curve.A, a[i]);
            fp2_set_one(&curve.C); AC_to_A24(&a24, &curve);
            xMULv2(&want[i], &x, k[i], NWORDS_ORDER * RADIX, &a24);
        }
    }
    if (batch_phase == 2) batch_decrypt_calls++;
    __real_xMUL_2x4x1x1w(Q0, Q1, P0, P1, k0, k1, bits, A0, A1);
    if (first_tail) batch_failures += !batch_point_equal(Q0, &want[0]) || !batch_point_equal(Q1, &want[1]);
}

static int
batch_range_ok(const uint64_t x[FP51_LIMBS])
{
    for (int i = 0; i < FP51_LIMBS; i++) if (x[i] >> 51) return 0;
    for (int i = FP51_LIMBS - 1; i >= 0; i--)
        if (x[i] != P51_X2[i]) return x[i] < P51_X2[i];
    return 0;
}

static int
batch_field_range(const fp2_vec_t *x)
{
    return batch_range_ok(x->re) && batch_range_ok(x->im);
}

static int
batch_point_range(const ec_point_51t *P)
{
    return batch_field_range(&P->X) && batch_field_range(&P->Z);
}

static int
batch_point_equal(const ec_point_51t *got, const ec_point_t *want)
{
    ec_point_t P;
    ec51to64(&P, got);
    int z = fp2_is_zero(&P.x) && fp2_is_zero(&P.z);
    int w = fp2_is_zero(&want->x) && fp2_is_zero(&want->z);
    return (z || w) ? z == w : ec_is_equal(&P, want);
}

void
batch_mul4(ec_point_51t *P0, ec_point_51t *P1,
    ec_point_51t *P2, ec_point_51t *P3, const digit_t *const k[4], unsigned bits,
    const fp2_vec_t *const A[4], const fp2_vec_t *const C[4])
{
    ec_point_51t *P[4] = {P0, P1, P2, P3};
    ec_point_t want[4];
    int first_batch = batch_phase == 1 && bits == (POWER_OF_2 == 128 ? 126 : POWER_OF_2 == 192 ? 189 : 256);
    if (first_batch) {
        batch_keygen4++; batch_keygen_tail = 1;
        for (int i = 0; i < 4; i++) {
            ec_point_t p, a24; ec51to64(&p, P[i]);
            fp2_51to64(&a24.x, A[i]); fp2_51to64(&a24.z, C[i]);
            xMULv2(&want[i], &p, k[i], NWORDS_ORDER * RADIX, &a24);
        }
    }
    if (batch_phase == 2) {
        batch_decrypt_calls4++;
        decrypt_job_t job = {0};
        ec_curve_t curve = batch_ciphertext->EB;
        fp2_t inverse = curve.C;
        fp2_inv(&inverse);
        fp2_mul(&curve.A, &curve.A, &inverse);
        fp2_set_one(&curve.C); AC_to_A24(&curve.A24, &curve);
        job.P[0] = batch_ciphertext->PQ2_B.P; job.P[1] = batch_ciphertext->PQ2_B.Q;
        job.P[2] = batch_ciphertext->PQ2_B.PmQ;
        memcpy(job.k, batch_degree, sizeof(job.k));
        fp2_64to51(&job.A, &curve.A); job.bits = POWER_OF_2 - 4;
        if (batch_capture >= 0) batch_fixtures[batch_capture].decrypt = job;
        batch_failures += bits != job.bits;
        for (int i = 0; i < 4; i++) {
            int lane = i < 3 ? i : 2;
            ec_point_t a24;
            fp2_51to64(&a24.x, A[i]); fp2_51to64(&a24.z, C[i]);
            batch_failures += !batch_point_range(P[i]) || !batch_field_range(A[i]) || !batch_field_range(C[i]) ||
                !batch_point_equal(P[i], &job.P[lane]) || !ec_is_equal(&a24, &curve.A24) ||
                memcmp(k[i], batch_degree, sizeof(job.k)) != 0;
            for (int j = 0; j < i; j++) batch_failures += P[i] == P[j];
            xMULv2(&want[i], &job.P[lane], batch_degree, job.bits, &curve.A24);
        }
    }
    __real_xMUL_4x2x1x1w(P0, P1, P2, P3, k, bits, A, C);
    if (batch_phase == 2 || first_batch) {
        for (int i = 0; i < 4; i++)
            batch_failures += !batch_point_range(P[i]) || !batch_point_equal(P[i], &want[i]);
    }
}

static int
batch_check_fixture(const fixture_t *fixture)
{
    ec_point_51t old[8], next[8];
    const keygen_job_t *job = &fixture->keygen;
    __real_xMUL_8x1x1x1w(old, job->P, job->k, job->bits, job->A24, job->C24); batch_keygen_4x(next, job);
    for (int i = 0; i < 8; i++) {
        ec_point_t P, A24, want;
        if (!batch_point_range(&job->P[i]) || !batch_field_range(&job->A24[i]) ||
            !batch_field_range(&job->C24[i])) return 1;
        ec51to64(&P, &job->P[i]);
        fp2_51to64(&A24.x, &job->A24[i]); fp2_51to64(&A24.z, &job->C24[i]);
        unsigned bits = job->bits > 64*NWORDS_ORDER ? 64*NWORDS_ORDER : job->bits;
        xMULv2(&want, &P, job->k[i], bits, &A24);
        if (!batch_point_range(&old[i]) || !batch_point_range(&next[i]) ||
            !batch_point_equal(&old[i], &want) || !batch_point_equal(&next[i], &want)) {
            printf("keygen batch oracle/range FAIL lane=%d bits=%u\n", i, job->bits);
            return 1;
        }
    }
    const decrypt_job_t *dec = &fixture->decrypt;
    ec_curve_t curve = {0};
    fp2_vec_t A24, C24;
    batch_decrypt_curve(&A24, &C24, &dec->A);
    if (!batch_field_range(&dec->A) || !batch_field_range(&A24) || !batch_field_range(&C24)) return 1;
    fp2_51to64(&curve.A, &dec->A); fp2_set_one(&curve.C);
    AC_to_A24(&curve.A24, &curve);
    batch_decrypt_2x(old, dec); batch_decrypt_4x(next, dec);
    for (int i = 0; i < 3; i++) {
        ec_point_51t input;
        ec64to51(&input, &dec->P[i]);
        if (!batch_point_range(&input)) return 1;
        ec_point_t want;
        unsigned bits = dec->bits > 64*NWORDS_ORDER ? 64*NWORDS_ORDER : dec->bits;
        xMULv2(&want, &dec->P[i], dec->k, bits, &curve.A24);
        if (!batch_point_range(&old[i]) || !batch_point_range(&next[i]) ||
            !batch_point_equal(&old[i], &want) || !batch_point_equal(&next[i], &want)) {
            printf("decrypt batch oracle/range FAIL lane=%d bits=%u\n", i, dec->bits);
            return 1;
        }
    }
    return 0;
}

static void
batch_load(mpz_t r, const uint64_t x[FP51_LIMBS])
{
    mpz_set_ui(r, 0);
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        mpz_mul_2exp(r, r, 51); mpz_add_ui(r, r, x[i]);
    }
}

static void
batch_store(uint64_t x[FP51_LIMBS], const mpz_t a)
{
    mpz_t t;
    mpz_init_set(t, a);
    for (int i = 0; i < FP51_LIMBS; i++) {
        x[i] = mpz_get_ui(t) & FP51_MASK; mpz_fdiv_q_2exp(t, t, 51);
    }
    mpz_clear(t);
}

static int
batch_check_curve(void)
{
    mpz_t p, one, edge[6], expected, got;
    mpz_inits(p, one, expected, got, NULL); batch_load(p, P51); batch_load(one, ONE_51);
    for (int i = 0; i < 6; i++) mpz_init(edge[i]);
    mpz_set_ui(edge[0], 0); mpz_set_ui(edge[1], 1);
    mpz_sub_ui(edge[2], p, 1); mpz_set(edge[3], p); mpz_add_ui(edge[4], p, 1);
    mpz_mul_ui(edge[5], p, 2); mpz_sub_ui(edge[5], edge[5], 1);
    int failed = 0;
    for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) {
        fp2_vec_t A, A24, C24;
        batch_store(A.re, edge[i]); batch_store(A.im, edge[j]);
        batch_decrypt_curve(&A24, &C24, &A);
        failed |= !batch_field_range(&A24) || !batch_field_range(&C24);
        mpz_mul_ui(expected, one, 2); mpz_add(expected, expected, edge[i]);
        mpz_mod(expected, expected, p); batch_load(got, A24.re); mpz_mod(got, got, p);
        failed |= mpz_cmp(got, expected) != 0;
        mpz_mod(expected, edge[j], p); batch_load(got, A24.im); mpz_mod(got, got, p);
        failed |= mpz_cmp(got, expected) != 0;
        mpz_mul_ui(expected, one, 4); mpz_mod(expected, expected, p);
        batch_load(got, C24.re); mpz_mod(got, got, p);
        failed |= mpz_cmp(got, expected) != 0;
        batch_load(got, C24.im); failed |= mpz_sgn(got) != 0;
    }
    for (int i = 0; i < 6; i++) mpz_clear(edge[i]);
    mpz_clears(p, one, expected, got, NULL);
    if (failed) puts("decrypt A24 preparation GMP/range FAIL");
    return failed;
}

static void
batch_make_lazy(fp2_vec_t *a)
{
    fp2_vec_normalize(a);
    uint64_t *x[2] = {a->re, a->im};
    for (int j = 0; j < 2; j++) {
        uint64_t carry = 0;
        for (int i = 0; i < FP51_LIMBS; i++) {
            uint64_t t = x[j][i] + P51[i] + carry;
            x[j][i] = t & FP51_MASK; carry = t >> 51;
        }
    }
}

static int
batch_check_all(void)
{
    if (batch_check_curve()) return 1;
    const unsigned widths[] = {0, 1, 63, 64, 65, POWER_OF_2,
                              THREE_FIVE_bitlen, 64*NWORDS_ORDER, 64*NWORDS_ORDER+1};
    for (int f = 0; f < 3; f++) {
        if (batch_check_fixture(&batch_fixtures[f])) return 1;
        for (int test = 0; test < 18; test++) {
            fixture_t job = batch_fixtures[f];
            job.keygen.bits = job.decrypt.bits = widths[test % 9];
            for (int i = 0; i < NWORDS_ORDER; i++) {
                job.decrypt.k[i] = UINT64_MAX;
                for (int lane = 0; lane < 8; lane++)
                    job.keygen.k[lane][i] = UINT64_C(0x917ab135dca209e8) ^
                        (UINT64_C(0x102030405060708) * (lane + 1)) ^ (uint64_t)i;
            }
            for (int lane = 0; lane < 8; lane++) {
                ec_point_t P;
                fp2_t scale, a, c;
                ec51to64(&P, &job.keygen.P[lane]);
                fp2_set_small(&scale, 2 + lane); fp_set_small(&scale.im, 1 + lane);
                fp2_mul(&P.x, &P.x, &scale); fp2_mul(&P.z, &P.z, &scale);
                ec64to51(&job.keygen.P[lane], &P);
                fp2_51to64(&a, &job.keygen.A24[lane]); fp2_51to64(&c, &job.keygen.C24[lane]);
                fp2_mul(&a, &a, &scale); fp2_mul(&c, &c, &scale);
                fp2_64to51(&job.keygen.A24[lane], &a); fp2_64to51(&job.keygen.C24[lane], &c);
                if (test >= 9) {
                    batch_make_lazy(&job.keygen.P[lane].X); batch_make_lazy(&job.keygen.P[lane].Z);
                    batch_make_lazy(&job.keygen.A24[lane]); batch_make_lazy(&job.keygen.C24[lane]);
                }
            }
            for (int i = 0; i < 3; i++) {
                fp2_t scale;
                fp2_set_small(&scale, i+2); fp_set_small(&scale.im, i+1);
                fp2_mul(&job.decrypt.P[i].x, &job.decrypt.P[i].x, &scale);
                fp2_mul(&job.decrypt.P[i].z, &job.decrypt.P[i].z, &scale);
            }
            if (test >= 9) batch_make_lazy(&job.decrypt.A);
            if (batch_check_fixture(&job)) return 1;
        }
    }
    puts("batch oracle/range PASS: 57 fixture cases, 627 outputs, 36 GMP curve boundaries");
    return 0;
}

static int
batch_protocol_round(int alternative, int index)
{
    poke_sk_t sk = {0}; poke_pk_t pk = {0}; poke_ct_t ct = {0};
    unsigned char msg[32] = {1,2,3}, out[32] = {0};
    size_t len = 0;
    batch_candidate = alternative; batch_capture = index;
    batch_keygen_calls = batch_decrypt_calls = batch_decrypt_calls4 = batch_failures = 0;
    batch_keygen4 = batch_keygen2 = 0; batch_keygen_tail = 0;
    batch_phase = 1;
    if (!keygen(&sk, &pk) || batch_keygen_calls != 1 || batch_keygen4 != 1 || batch_keygen2 != 1) return 1;
    if (memcmp(batch_keygen_scalars[0], sk.alpha, sizeof(sk.alpha)) ||
        memcmp(batch_keygen_scalars[1], sk.beta, sizeof(sk.beta)) ||
        !ec_is_equal(&batch_keygen_pq2[0], &pk.PQ2.P) || !ec_is_equal(&batch_keygen_pq2[1], &pk.PQ2.Q)) return 1;
    batch_phase = 0;
    if (!encrypt(&ct, &pk, msg, sizeof(msg), NULL, 0)) return 1;
    batch_phase = 2; batch_ciphertext = &ct; batch_degree = sk.deg;
    int ok = decrypt(out, &len, &ct, &sk);
    if (batch_decrypt_calls != 2 || batch_decrypt_calls4 != 1 || batch_failures) {
        printf("production Decrypt: expected one four-way and two later two-way calls, got %u/%u; oracle/range batch_failures=%u\n",
            batch_decrypt_calls4, batch_decrypt_calls, batch_failures);
        return 1;
    }
    if (!ok ||
        len != sizeof(msg) || memcmp(out, msg, len)) return 1;
    batch_phase = 0;
    return 0;
}

static uint64_t
batch_ticks(void)
{
    unsigned aux;
    _mm_lfence(); uint64_t t = __rdtscp(&aux); _mm_lfence();
    return t;
}

static void
batch_bench(unsigned pairs, unsigned warmup)
{
    const char *value = getenv("POKE_BENCH_PHASE");
    unsigned order_phase = value ? (unsigned)strtoul(value, NULL, 10) & 1u : 0;
    for (int f = 0; f < 3; f++) for (int family_index = 0; family_index < 2; family_index++) {
        int family = family_index ^ order_phase;
        for (int n = -(int)warmup; n < (int)pairs; n++) {
            uint64_t elapsed[2];
            for (int order = 0; order < 2; order++) {
                int path = (n & 1) ^ order ^ order_phase;
                ec_point_51t out[8];
                uint64_t begin = batch_ticks();
                if (family == 0) {
                    ec_point_t result[8];
                    if (path) batch_keygen_4x(out, &batch_fixtures[f].keygen);
                    else {
                        const keygen_job_t *job = &batch_fixtures[f].keygen;
                        __real_xMUL_8x1x1x1w(out, job->P, job->k, job->bits, job->A24, job->C24);
                    }
                    for (int i = 0; i < 8; i++) ec51to64(&result[i], &out[i]);
                    __asm__ volatile("" : : "m"(result) : "memory");
                } else {
                    if (path) batch_decrypt_4x(out, &batch_fixtures[f].decrypt);
                    else batch_decrypt_2x(out, &batch_fixtures[f].decrypt);
                    __asm__ volatile("" : : "m"(*(ec_point_51t (*)[3])out) : "memory");
                }
                elapsed[path] = batch_ticks() - begin;
            }
            if (n >= 0) printf("sample family=%s fixture=%d pair=%d first=%d old=%" PRIu64 " new=%" PRIu64 "\n",
                family == 0 ? "keygen8" : "decrypt3", f, n, (n&1)^order_phase, elapsed[0], elapsed[1]);
        }
    }
}

int
pk_batch(int argc, char **argv)
{
    if (argc >= 3 && (!strcmp(argv[1], "--batch_bench") || !strcmp(argv[1], "--check"))) {
        FILE *in = fopen(argv[2], "rb");
        if (!in || fread(batch_fixtures, sizeof(batch_fixtures), 1, in) != 1) return 2;
        fclose(in);
        if (!strcmp(argv[1], "--check")) return batch_check_all();
        printf("batch metadata power2=%u keygen_bits=%u decrypt_bits=%u effective_outputs=8,3\n",
            POWER_OF_2, batch_fixtures[0].keygen.bits, batch_fixtures[0].decrypt.bits);
        batch_bench(argc > 3 ? (unsigned)strtoul(argv[3], NULL, 10) : 31,
              argc > 4 ? (unsigned)strtoul(argv[4], NULL, 10) : 8);
        return 0;
    }
    for (int i = 0; i < 3; i++) if (batch_protocol_round(0, i)) return 1;
    if (batch_check_all()) return 1;
    for (int i = 0; i < 3; i++) if (batch_protocol_round(1, -1)) return 1;
    puts("production Decrypt four-way PASS: 6 roundtrips; alternate KeyGen grouping also checked");
    if (argc == 3 && !strcmp(argv[1], "--batch_capture")) {
        FILE *out = fopen(argv[2], "wb");
        if (!out || fwrite(batch_fixtures, sizeof(batch_fixtures), 1, out) != 1) return 2;
        fclose(out);
    }
    return 0;
}

#endif

#if !defined(POKE_TEST_RADIX52) && POKE_TEST_LEVEL != 5

/*
 * Capture the native RADIX-51 pairing-DLOG arguments from deterministic
 * KeyGen and Decrypt calls.  Timed replay starts at the production DLOG API
 * boundary and ends after four full-order coordinates are available.  The
 * complete Tate rows include small-subgroup recovery; core and stage rows are
 * diagnostics only.
 */

#if POWER_OF_2 == 128
#define TATE_BENCH_VARIANT "poke_lvl1"
#elif POWER_OF_2 == 192
#define TATE_BENCH_VARIANT "poke_lvl3"
#else
#error "The Tate DLOG experiment supports only POKE level I and level III"
#endif

enum {
    DEFAULT_SAMPLES = 101,
    MAX_SAMPLES = 1001,
    WARMUP_ROUNDS = 3,
    CANDIDATE_WEIL = 0,
    CANDIDATE_TATE_8X,
    CANDIDATE_TATE_4X2X,
    CANDIDATE_COUNT,
    TATE_STAGE_COUNT = 8
};

typedef struct dlog_fixture_t
{
    ec_basis_51t source;
    ec_basis_51t target;
    ec_point_51t curve;
    unsigned calls;
    bool captured;
} dlog_fixture_t;

typedef struct cycle_summary_t
{
    uint64_t minimum;
    uint64_t median;
    uint64_t maximum;
} cycle_summary_t;

static dlog_fixture_t fixture_5;
static dlog_fixture_t fixture_35;
static bool use_tate_in_protocol;
static bool wrapper_failed;
static volatile uint64_t benchmark_checksum;

void __real_ec_dlog_weil_5_pairing_parallel_51(digit_t *scalarP1,
                                                digit_t *scalarQ1,
                                                digit_t *scalarP2,
                                                digit_t *scalarQ2,
                                                ec_basis_51t *PQ,
                                                ec_basis_51t *basis,
                                                ec_point_51t *curve);
void __real_ec_dlog_weil_35_pairing_parallel_51(digit_t *scalarP1,
                                                 digit_t *scalarQ1,
                                                 digit_t *scalarP2,
                                                 digit_t *scalarQ2,
                                                 ec_basis_51t *PQ,
                                                 ec_basis_51t *basis,
                                                 ec_point_51t *curve);

void
tate_weil5(digit_t *scalarP1,
                                           digit_t *scalarQ1,
                                           digit_t *scalarP2,
                                           digit_t *scalarQ2,
                                           ec_basis_51t *PQ,
                                           ec_basis_51t *basis,
                                           ec_point_51t *curve)
{
    fixture_5.calls++;
    if (!fixture_5.captured) {
        fixture_5.source = *PQ;
        fixture_5.target = *basis;
        fixture_5.curve = *curve;
        fixture_5.captured = true;
    }

    if (use_tate_in_protocol) {
        if (!ec_dlog_tate_5_51(scalarP1,
                               scalarQ1,
                               scalarP2,
                               scalarQ2,
                               PQ,
                               basis,
                               curve,
                               TATE_LADDER_4X2X,
                               NULL)) {
            wrapper_failed = true;
        }
        return;
    }

    __real_ec_dlog_weil_5_pairing_parallel_51(scalarP1,
                                               scalarQ1,
                                               scalarP2,
                                               scalarQ2,
                                               PQ,
                                               basis,
                                               curve);
}

void
tate_weil35(digit_t *scalarP1,
                                            digit_t *scalarQ1,
                                            digit_t *scalarP2,
                                            digit_t *scalarQ2,
                                            ec_basis_51t *PQ,
                                            ec_basis_51t *basis,
                                            ec_point_51t *curve)
{
    fixture_35.calls++;
    if (!fixture_35.captured) {
        fixture_35.source = *PQ;
        fixture_35.target = *basis;
        fixture_35.curve = *curve;
        fixture_35.captured = true;
    }

    if (use_tate_in_protocol) {
        if (!ec_dlog_tate_35_51(scalarP1,
                                scalarQ1,
                                scalarP2,
                                scalarQ2,
                                PQ,
                                basis,
                                curve,
                                TATE_LADDER_4X2X,
                                NULL)) {
            wrapper_failed = true;
        }
        return;
    }

    __real_ec_dlog_weil_35_pairing_parallel_51(scalarP1,
                                                scalarQ1,
                                                scalarP2,
                                                scalarQ2,
                                                PQ,
                                                basis,
                                                curve);
}

static cycle_summary_t
summarize_cycles(uint64_t *samples, int sample_count)
{
    cycle_summary_t summary;

    summary.median = (uint64_t)bench_median(samples, sample_count);
    summary.minimum = samples[0];
    summary.maximum = samples[sample_count - 1];
    return summary;
}

static void
subtract_mod_order(digit_t result[NWORDS_ORDER],
                   const digit_t left[NWORDS_ORDER],
                   const digit_t right[NWORDS_ORDER],
                   const digit_t order[NWORDS_ORDER])
{
    digit_t extended[NWORDS_ORDER];
    int comparison = 0;

    for (int word = NWORDS_ORDER - 1; word >= 0; word--) {
        if (left[word] != right[word]) {
            comparison = left[word] > right[word] ? 1 : -1;
            break;
        }
    }
    if (comparison >= 0) {
        mp_sub(result, left, right, NWORDS_ORDER);
        return;
    }
    mp_add(extended, left, order, NWORDS_ORDER);
    mp_sub(result, extended, right, NWORDS_ORDER);
}

static bool
coordinates_match(const dlog_fixture_t *fixture,
                  const digit_t scalarP1[NWORDS_ORDER],
                  const digit_t scalarQ1[NWORDS_ORDER],
                  const digit_t scalarP2[NWORDS_ORDER],
                  const digit_t scalarQ2[NWORDS_ORDER],
                  const digit_t order[NWORDS_ORDER])
{
    digit_t difference_p[NWORDS_ORDER];
    digit_t difference_q[NWORDS_ORDER];
    ec_basis_t source;
    ec_basis_t target;
    ec_point_t curve_point;
    ec_point_t reconstructed;
    ec_curve_t curve = { 0 };

    ec51to64(&source.P, &fixture->source.P);
    ec51to64(&source.Q, &fixture->source.Q);
    ec51to64(&source.PmQ, &fixture->source.PmQ);
    ec51to64(&target.P, &fixture->target.P);
    ec51to64(&target.Q, &fixture->target.Q);
    ec51to64(&target.PmQ, &fixture->target.PmQ);
    ec51to64(&curve_point, &fixture->curve);
    curve.A = curve_point.x;
    curve.C = curve_point.z;

    ec_biscalar_mul(&reconstructed, &curve, scalarP1, scalarQ1, &source);
    if (!ec_is_equal(&reconstructed, &target.P)) {
        return false;
    }
    ec_biscalar_mul(&reconstructed, &curve, scalarP2, scalarQ2, &source);
    if (!ec_is_equal(&reconstructed, &target.Q)) {
        return false;
    }

    subtract_mod_order(difference_p, scalarP1, scalarP2, order);
    subtract_mod_order(difference_q, scalarQ1, scalarQ2, order);
    ec_biscalar_mul(&reconstructed,
                    &curve,
                    difference_p,
                    difference_q,
                    &source);
    return ec_is_equal(&reconstructed, &target.PmQ);
}

static bool
run_protocol(bool use_tate)
{
    unsigned char rng_seed[48];
    unsigned char message[32];
    unsigned char encryption_seed[32];
    unsigned char decrypted[32] = { 0 };
    poke_sk_t secret_key = { 0 };
    poke_pk_t public_key = { 0 };
    poke_ct_t ciphertext = { 0 };
    size_t decrypted_len = 0;

    for (size_t i = 0; i < sizeof(rng_seed); i++) {
        rng_seed[i] = (unsigned char)(0x41u + 13u * i);
    }
    for (size_t i = 0; i < sizeof(message); i++) {
        message[i] = (unsigned char)(0x23u + 7u * i);
        encryption_seed[i] = (unsigned char)(0x91u - 3u * i);
    }

    use_tate_in_protocol = use_tate;
    wrapper_failed = false;
    randombytes_init(rng_seed, NULL, 256);
    if (!keygen(&secret_key, &public_key)) {
        return false;
    }
    if (!encrypt(&ciphertext,
                 &public_key,
                 message,
                 sizeof(message),
                 encryption_seed,
                 sizeof(encryption_seed))) {
        return false;
    }
    if (!decrypt(decrypted,
                 &decrypted_len,
                 &ciphertext,
                 &secret_key)) {
        return false;
    }
    return !wrapper_failed &&
           decrypted_len == sizeof(message) &&
           memcmp(message, decrypted, sizeof(message)) == 0;
}

static bool
validate_fixture(const dlog_fixture_t *fixture,
                 const digit_t order[NWORDS_ORDER],
                 bool five_only)
{
    const tate_ladder_layout_t layouts[2] = {
        TATE_LADDER_8X,
        TATE_LADDER_4X2X
    };
    digit_t scalarP1[NWORDS_ORDER] = { 0 };
    digit_t scalarQ1[NWORDS_ORDER] = { 0 };
    digit_t scalarP2[NWORDS_ORDER] = { 0 };
    digit_t scalarQ2[NWORDS_ORDER] = { 0 };
    ec_basis_51t source = fixture->source;
    ec_basis_51t target = fixture->target;
    ec_point_51t curve = fixture->curve;

    if (five_only) {
        __real_ec_dlog_weil_5_pairing_parallel_51(scalarP1,
                                                   scalarQ1,
                                                   scalarP2,
                                                   scalarQ2,
                                                   &source,
                                                   &target,
                                                   &curve);
    } else {
        __real_ec_dlog_weil_35_pairing_parallel_51(scalarP1,
                                                    scalarQ1,
                                                    scalarP2,
                                                    scalarQ2,
                                                    &source,
                                                    &target,
                                                    &curve);
    }
    if (!coordinates_match(fixture,
                           scalarP1,
                           scalarQ1,
                           scalarP2,
                           scalarQ2,
                           order)) {
        return false;
    }

    for (size_t layout = 0; layout < 2; layout++) {
        bool ok;

        memset(scalarP1, 0, sizeof(scalarP1));
        memset(scalarQ1, 0, sizeof(scalarQ1));
        memset(scalarP2, 0, sizeof(scalarP2));
        memset(scalarQ2, 0, sizeof(scalarQ2));
        source = fixture->source;
        target = fixture->target;
        curve = fixture->curve;

        if (five_only) {
            ok = ec_dlog_tate_5_51(scalarP1,
                                    scalarQ1,
                                    scalarP2,
                                    scalarQ2,
                                    &source,
                                    &target,
                                    &curve,
                                    layouts[layout],
                                    NULL);
        } else {
            ok = ec_dlog_tate_35_51(scalarP1,
                                     scalarQ1,
                                     scalarP2,
                                     scalarQ2,
                                     &source,
                                     &target,
                                     &curve,
                                     layouts[layout],
                                     NULL);
        }
        if (!ok ||
            !coordinates_match(fixture,
                               scalarP1,
                               scalarQ1,
                               scalarP2,
                               scalarQ2,
                               order)) {
            return false;
        }
    }
    return true;
}

static bool
benchmark_fixture(const char *order_name,
                  const dlog_fixture_t *fixture,
                  bool five_only,
                  int sample_count)
{
    static const char *stage_name[TATE_STAGE_COUNT] = {
        "prepare",
        "ladder",
        "final-exponent",
        "field-dlog",
        "recovery",
        "recovery-anchor",
        "recovery-steps",
        "recovery-solve"
    };
    static const tate_ladder_layout_t layout_value[2] = {
        TATE_LADDER_8X,
        TATE_LADDER_4X2X
    };
    static const char *layout_name[2] = { "8x", "4x+2x" };
    uint64_t complete[CANDIDATE_COUNT][MAX_SAMPLES];
    uint64_t stages[2][TATE_STAGE_COUNT][MAX_SAMPLES];
    uint64_t core[2][MAX_SAMPLES];
    cycle_summary_t complete_summary[CANDIDATE_COUNT];

    for (int warmup = 0; warmup < WARMUP_ROUNDS; warmup++) {
        for (int candidate = 0; candidate < CANDIDATE_COUNT; candidate++) {
            digit_t scalarP1[NWORDS_ORDER] = { 0 };
            digit_t scalarQ1[NWORDS_ORDER] = { 0 };
            digit_t scalarP2[NWORDS_ORDER] = { 0 };
            digit_t scalarQ2[NWORDS_ORDER] = { 0 };
            ec_basis_51t source = fixture->source;
            ec_basis_51t target = fixture->target;
            ec_point_51t curve = fixture->curve;
            bool ok = true;

            if (candidate == CANDIDATE_WEIL) {
                if (five_only) {
                    __real_ec_dlog_weil_5_pairing_parallel_51(scalarP1,
                                                               scalarQ1,
                                                               scalarP2,
                                                               scalarQ2,
                                                               &source,
                                                               &target,
                                                               &curve);
                } else {
                    __real_ec_dlog_weil_35_pairing_parallel_51(scalarP1,
                                                                scalarQ1,
                                                                scalarP2,
                                                                scalarQ2,
                                                                &source,
                                                                &target,
                                                                &curve);
                }
            } else if (five_only) {
                ok = ec_dlog_tate_5_51(scalarP1,
                                        scalarQ1,
                                        scalarP2,
                                        scalarQ2,
                                        &source,
                                        &target,
                                        &curve,
                                        layout_value[candidate - 1],
                                        NULL);
            } else {
                ok = ec_dlog_tate_35_51(scalarP1,
                                         scalarQ1,
                                         scalarP2,
                                         scalarQ2,
                                         &source,
                                         &target,
                                         &curve,
                                         layout_value[candidate - 1],
                                         NULL);
            }
            if (!ok) {
                return false;
            }
            benchmark_checksum += scalarP1[0] ^ scalarQ1[0] ^
                                  scalarP2[0] ^ scalarQ2[0];
        }
    }

    // Copies are prepared before cpucycles(); forward/reverse order alternates
    // to reduce candidate-order bias without timing unrelated protocol work.
    for (int sample = 0; sample < sample_count; sample++) {
        const int forward[CANDIDATE_COUNT] = {
            CANDIDATE_WEIL,
            CANDIDATE_TATE_8X,
            CANDIDATE_TATE_4X2X
        };
        const int reverse[CANDIDATE_COUNT] = {
            CANDIDATE_TATE_4X2X,
            CANDIDATE_TATE_8X,
            CANDIDATE_WEIL
        };
        const int *candidate_order = (sample & 1) == 0 ? forward : reverse;

        for (int position = 0; position < CANDIDATE_COUNT; position++) {
            const int candidate = candidate_order[position];
            digit_t scalarP1[NWORDS_ORDER] = { 0 };
            digit_t scalarQ1[NWORDS_ORDER] = { 0 };
            digit_t scalarP2[NWORDS_ORDER] = { 0 };
            digit_t scalarQ2[NWORDS_ORDER] = { 0 };
            ec_basis_51t source = fixture->source;
            ec_basis_51t target = fixture->target;
            ec_point_51t curve = fixture->curve;
            uint64_t start = (uint64_t)cpucycles();
            bool ok = true;

            if (candidate == CANDIDATE_WEIL) {
                if (five_only) {
                    __real_ec_dlog_weil_5_pairing_parallel_51(scalarP1,
                                                               scalarQ1,
                                                               scalarP2,
                                                               scalarQ2,
                                                               &source,
                                                               &target,
                                                               &curve);
                } else {
                    __real_ec_dlog_weil_35_pairing_parallel_51(scalarP1,
                                                                scalarQ1,
                                                                scalarP2,
                                                                scalarQ2,
                                                                &source,
                                                                &target,
                                                                &curve);
                }
            } else if (five_only) {
                ok = ec_dlog_tate_5_51(scalarP1,
                                        scalarQ1,
                                        scalarP2,
                                        scalarQ2,
                                        &source,
                                        &target,
                                        &curve,
                                        layout_value[candidate - 1],
                                        NULL);
            } else {
                ok = ec_dlog_tate_35_51(scalarP1,
                                         scalarQ1,
                                         scalarP2,
                                         scalarQ2,
                                         &source,
                                         &target,
                                         &curve,
                                         layout_value[candidate - 1],
                                         NULL);
            }
            complete[candidate][sample] = (uint64_t)cpucycles() - start;
            if (!ok) {
                return false;
            }
            benchmark_checksum += scalarP1[0] ^ scalarQ1[0] ^
                                  scalarP2[0] ^ scalarQ2[0];
        }
    }

    // Stage profiling is a separate replay so its timers cannot perturb the
    // complete-call comparison above.
    for (int layout = 0; layout < 2; layout++) {
        for (int sample = 0; sample < sample_count; sample++) {
            digit_t scalarP1[NWORDS_ORDER] = { 0 };
            digit_t scalarQ1[NWORDS_ORDER] = { 0 };
            digit_t scalarP2[NWORDS_ORDER] = { 0 };
            digit_t scalarQ2[NWORDS_ORDER] = { 0 };
            ec_basis_51t source = fixture->source;
            ec_basis_51t target = fixture->target;
            ec_point_51t curve = fixture->curve;
            tate_dlog_profile_t profile;
            bool ok;

            if (five_only) {
                ok = ec_dlog_tate_5_51(scalarP1,
                                        scalarQ1,
                                        scalarP2,
                                        scalarQ2,
                                        &source,
                                        &target,
                                        &curve,
                                        layout_value[layout],
                                        &profile);
            } else {
                ok = ec_dlog_tate_35_51(scalarP1,
                                         scalarQ1,
                                         scalarP2,
                                         scalarQ2,
                                         &source,
                                         &target,
                                         &curve,
                                         layout_value[layout],
                                         &profile);
            }
            if (!ok) {
                return false;
            }
            stages[layout][0][sample] = profile.prepare;
            stages[layout][1][sample] = profile.ladder;
            stages[layout][2][sample] = profile.final_exponent;
            stages[layout][3][sample] = profile.field_dlog;
            stages[layout][4][sample] = profile.recovery;
            stages[layout][5][sample] = profile.recovery_anchor;
            stages[layout][6][sample] = profile.recovery_steps;
            stages[layout][7][sample] = profile.recovery_solve;
            core[layout][sample] = profile.prepare +
                                   profile.ladder +
                                   profile.final_exponent +
                                   profile.field_dlog;
            benchmark_checksum += scalarP1[0] ^ scalarQ1[0] ^
                                  scalarP2[0] ^ scalarQ2[0];
        }
    }

    char name[80];
    for (int candidate = 0; candidate < CANDIDATE_COUNT; candidate++) {
        snprintf(name, sizeof(name), "tate.%s.%s.complete", order_name,
                 candidate ? layout_name[candidate - 1] : "weil");
        bench_samples_ex(name, complete[candidate], sample_count, 1, WARMUP_ROUNDS);
        complete_summary[candidate] = summarize_cycles(complete[candidate],
                                                        sample_count);
    }
    printf("TATE_DLOG_RESULT variant=%s order=%s candidate=weil schedule=10-jobs "
           "samples=%d median=%" PRIu64 " min=%" PRIu64 " max=%" PRIu64
           " delta=0 ratio=1.000000\n",
           TATE_BENCH_VARIANT,
           order_name,
           sample_count,
           complete_summary[CANDIDATE_WEIL].median,
           complete_summary[CANDIDATE_WEIL].minimum,
           complete_summary[CANDIDATE_WEIL].maximum);

    for (int layout = 0; layout < 2; layout++) {
        const int candidate = layout + 1;
        const int64_t delta =
            (int64_t)complete_summary[candidate].median -
            (int64_t)complete_summary[CANDIDATE_WEIL].median;
        const double ratio =
            (double)complete_summary[candidate].median /
            (double)complete_summary[CANDIDATE_WEIL].median;
        snprintf(name, sizeof(name), "tate.%s.%s.core", order_name, layout_name[layout]);
        bench_samples_ex(name, core[layout], sample_count, 1, 0);
        cycle_summary_t core_summary = summarize_cycles(core[layout], sample_count);

        printf("TATE_DLOG_RESULT variant=%s order=%s candidate=tate "
               "schedule=%s samples=%d median=%" PRIu64 " min=%" PRIu64
               " max=%" PRIu64 " delta=%" PRId64 " ratio=%.6f\n",
               TATE_BENCH_VARIANT,
               order_name,
               layout_name[layout],
               sample_count,
               complete_summary[candidate].median,
               complete_summary[candidate].minimum,
               complete_summary[candidate].maximum,
               delta,
               ratio);
        printf("TATE_DLOG_CORE variant=%s order=%s schedule=%s diagnostic=1 warmup=0 "
               "samples=%d median=%" PRIu64 " min=%" PRIu64 " max=%" PRIu64
               "\n",
               TATE_BENCH_VARIANT,
               order_name,
               layout_name[layout],
               sample_count,
               core_summary.median,
               core_summary.minimum,
               core_summary.maximum);

        for (int stage = 0; stage < TATE_STAGE_COUNT; stage++) {
            snprintf(name, sizeof(name), "tate.%s.%s.%s", order_name,
                     layout_name[layout], stage_name[stage]);
            bench_samples_ex(name, stages[layout][stage], sample_count, 1, 0);
            cycle_summary_t stage_summary =
                summarize_cycles(stages[layout][stage], sample_count);

            printf("TATE_DLOG_STAGE variant=%s order=%s schedule=%s stage=%s warmup=0 "
                   "samples=%d median=%" PRIu64 " min=%" PRIu64
                   " max=%" PRIu64 "\n",
                   TATE_BENCH_VARIANT,
                   order_name,
                   layout_name[layout],
                   stage_name[stage],
                   sample_count,
                   stage_summary.median,
                   stage_summary.minimum,
                   stage_summary.maximum);
        }
    }
    return true;
}

int
pk_tate(int argc, char **argv)
{
    int sample_count = DEFAULT_SAMPLES;

    if (argc > 1) {
        sample_count = atoi(argv[1]);
    }
    if (sample_count < 3 || sample_count > MAX_SAMPLES ||
        (sample_count & 1) == 0) {
        printf("sample count must be an odd integer in [3, %d]\n", MAX_SAMPLES);
        return 1;
    }

    printf("benchmark case=tate impl=%s level=%s samples=%d warmup=%d "
           "statistic=median unit=%s\n",
           POKE_BENCH_IMPL, POKE_BENCH_LEVEL, sample_count, WARMUP_ROUNDS, BENCH_UNITS);
    use_tate_in_protocol = false;
    if (!run_protocol(false)) {
        printf("TATE_DLOG_STATUS variant=%s status=FAIL gate=production-protocol\n",
               TATE_BENCH_VARIANT);
        return 1;
    }
    if (!fixture_35.captured || !fixture_5.captured) {
        printf("TATE_DLOG_STATUS variant=%s status=FAIL gate=fixture-capture "
               "captured35=%u captured5=%u\n",
               TATE_BENCH_VARIANT,
               fixture_35.captured,
               fixture_5.captured);
        return 1;
    }
    if (!validate_fixture(&fixture_35, THREE_FIVE_pF, false) ||
        !validate_fixture(&fixture_5, FIVEpF, true)) {
        printf("TATE_DLOG_STATUS variant=%s status=FAIL gate=coordinate-replay\n",
               TATE_BENCH_VARIANT);
        return 1;
    }

    if (!run_protocol(true)) {
        printf("TATE_DLOG_STATUS variant=%s status=FAIL gate=tate-protocol\n",
               TATE_BENCH_VARIANT);
        return 1;
    }
    printf("TATE_DLOG_FIXTURE variant=%s order=35 source=keygen calls=%u status=PASS\n",
           TATE_BENCH_VARIANT,
           fixture_35.calls);
    printf("TATE_DLOG_FIXTURE variant=%s order=5 source=decrypt calls=%u status=PASS\n",
           TATE_BENCH_VARIANT,
           fixture_5.calls);
    printf("TATE_DLOG_PROTOCOL variant=%s replacement=tate-4x+2x status=PASS\n",
           TATE_BENCH_VARIANT);

    use_tate_in_protocol = false;
    if (!benchmark_fixture("35",
                           &fixture_35,
                           false,
                           sample_count) ||
        !benchmark_fixture("5",
                           &fixture_5,
                           true,
                           sample_count)) {
        printf("TATE_DLOG_STATUS variant=%s status=FAIL gate=benchmark-replay\n",
               TATE_BENCH_VARIANT);
        return 1;
    }

    printf("TATE_DLOG_STATUS variant=%s status=PASS checksum=%" PRIu64 "\n",
           TATE_BENCH_VARIANT,
           benchmark_checksum);
    return 0;
}

#endif

/* Only the selected case intercepts calls; all other calls keep their
 * production bindings. */
#if defined(POKE_TEST_RADIX52)
int __real_xDBLMUL_1x4x2x1w_package(
    xdbmul_1x4x2x1w_package_t *pack, const ec_point_52t *P_norm, const uint64_t *k,
    const ec_point_52t *Q_norm, const uint64_t *l, const ec_point_52t *PpQ_norm,
    const ec_point_52t *PmQ_norm, unsigned int kbits, const fp2_52t *A_affine);
int xdbmul_package(
    xdbmul_1x4x2x1w_package_t *pack, const ec_point_52t *P_norm, const uint64_t *k,
    const ec_point_52t *Q_norm, const uint64_t *l, const ec_point_52t *PpQ_norm,
    const ec_point_52t *PmQ_norm, unsigned int kbits, const fp2_52t *A_affine);

int
__wrap_xDBLMUL_1x4x2x1w_package(
    xdbmul_1x4x2x1w_package_t *pack, const ec_point_52t *P_norm, const uint64_t *k,
    const ec_point_52t *Q_norm, const uint64_t *l, const ec_point_52t *PpQ_norm,
    const ec_point_52t *PmQ_norm, unsigned int kbits, const fp2_52t *A_affine)
{
    if (pk_case == PK_XDBMUL) return xdbmul_package(pack, P_norm, k, Q_norm, l, PpQ_norm, PmQ_norm, kbits, A_affine);
    return __real_xDBLMUL_1x4x2x1w_package(pack, P_norm, k, Q_norm, l, PpQ_norm, PmQ_norm, kbits, A_affine);
}
#endif

#if defined(POKE_TEST_RADIX52)
int __real_xDBLMUL_2x4x1x1w(
    ec_point_52t *S, const ec_point_52t *P_norm, const uint64_t (*k)[NWORDS_ORDER],
    const ec_point_52t *Q_norm, const uint64_t (*l)[NWORDS_ORDER], const ec_point_52t *PpQ_norm,
    const ec_point_52t *PmQ_norm, const unsigned int *kbits, const fp2_52t *A_affine);
int xdbmul_pair(
    ec_point_52t *S, const ec_point_52t *P_norm, const uint64_t (*k)[NWORDS_ORDER],
    const ec_point_52t *Q_norm, const uint64_t (*l)[NWORDS_ORDER], const ec_point_52t *PpQ_norm,
    const ec_point_52t *PmQ_norm, const unsigned int *kbits, const fp2_52t *A_affine);

int
__wrap_xDBLMUL_2x4x1x1w(
    ec_point_52t *S, const ec_point_52t *P_norm, const uint64_t (*k)[NWORDS_ORDER],
    const ec_point_52t *Q_norm, const uint64_t (*l)[NWORDS_ORDER], const ec_point_52t *PpQ_norm,
    const ec_point_52t *PmQ_norm, const unsigned int *kbits, const fp2_52t *A_affine)
{
    if (pk_case == PK_XDBMUL) return xdbmul_pair(S, P_norm, k, Q_norm, l, PpQ_norm, PmQ_norm, kbits, A_affine);
    return __real_xDBLMUL_2x4x1x1w(S, P_norm, k, Q_norm, l, PpQ_norm, PmQ_norm, kbits, A_affine);
}
#endif

#if defined(POKE_TEST_RADIX52)
void __real_cubical_ladder2x_2x4x1x1w(
    ec_point_52t *QnP, ec_point_52t *nP, ec_point_52t *PnQ, ec_point_52t *nQ, const ec_point_52t *P,
    const ec_point_52t *Q, const ec_point_52t *PQ, const fp2_52t *ixP, const fp2_52t *ixQ,
    const fp2_52t *ixPQ, const fp2_52t *A, const uint64_t *m, size_t mbitlen);
void cubical_check(
    ec_point_52t *QnP, ec_point_52t *nP, ec_point_52t *PnQ, ec_point_52t *nQ, const ec_point_52t *P,
    const ec_point_52t *Q, const ec_point_52t *PQ, const fp2_52t *ixP, const fp2_52t *ixQ,
    const fp2_52t *ixPQ, const fp2_52t *A, const uint64_t *m, size_t mbitlen);

void
__wrap_cubical_ladder2x_2x4x1x1w(
    ec_point_52t *QnP, ec_point_52t *nP, ec_point_52t *PnQ, ec_point_52t *nQ, const ec_point_52t *P,
    const ec_point_52t *Q, const ec_point_52t *PQ, const fp2_52t *ixP, const fp2_52t *ixQ,
    const fp2_52t *ixPQ, const fp2_52t *A, const uint64_t *m, size_t mbitlen)
{
    if (pk_case == PK_CUBICAL) {
        cubical_check(QnP, nP, PnQ, nQ, P, Q, PQ, ixP, ixQ, ixPQ, A, m, mbitlen);
        return;
    }
    __real_cubical_ladder2x_2x4x1x1w(QnP, nP, PnQ, nQ, P, Q, PQ, ixP, ixQ, ixPQ, A, m, mbitlen);
}
#endif

#if !defined(POKE_TEST_RADIX52)
int __real_xDBLMUL_1x4x2x1w_package(
    xdbmul_1x4x2x1w_package_t *pack, const ec_point_51t *P_norm, const uint64_t *k,
    const ec_point_51t *Q_norm, const uint64_t *l, const ec_point_51t *PpQ_norm,
    const ec_point_51t *PmQ_norm, unsigned int kbits, const fp2_vec_t *A_affine);
int xdbmul_package(
    xdbmul_1x4x2x1w_package_t *pack, const ec_point_51t *P_norm, const uint64_t *k,
    const ec_point_51t *Q_norm, const uint64_t *l, const ec_point_51t *PpQ_norm,
    const ec_point_51t *PmQ_norm, unsigned int kbits, const fp2_vec_t *A_affine);

int
__wrap_xDBLMUL_1x4x2x1w_package(
    xdbmul_1x4x2x1w_package_t *pack, const ec_point_51t *P_norm, const uint64_t *k,
    const ec_point_51t *Q_norm, const uint64_t *l, const ec_point_51t *PpQ_norm,
    const ec_point_51t *PmQ_norm, unsigned int kbits, const fp2_vec_t *A_affine)
{
    if (pk_case == PK_XDBMUL) return xdbmul_package(pack, P_norm, k, Q_norm, l, PpQ_norm, PmQ_norm, kbits, A_affine);
    return __real_xDBLMUL_1x4x2x1w_package(pack, P_norm, k, Q_norm, l, PpQ_norm, PmQ_norm, kbits, A_affine);
}
#endif

#if !defined(POKE_TEST_RADIX52)
int __real_xDBLMUL_2x4x1x1w(
    ec_point_51t *S, const ec_point_51t *P_norm, const uint64_t (*k)[NWORDS_ORDER],
    const ec_point_51t *Q_norm, const uint64_t (*l)[NWORDS_ORDER], const ec_point_51t *PpQ_norm,
    const ec_point_51t *PmQ_norm, const unsigned int *kbits, const fp2_vec_t *A_affine);
int xdbmul_pair(
    ec_point_51t *S, const ec_point_51t *P_norm, const uint64_t (*k)[NWORDS_ORDER],
    const ec_point_51t *Q_norm, const uint64_t (*l)[NWORDS_ORDER], const ec_point_51t *PpQ_norm,
    const ec_point_51t *PmQ_norm, const unsigned int *kbits, const fp2_vec_t *A_affine);

int
__wrap_xDBLMUL_2x4x1x1w(
    ec_point_51t *S, const ec_point_51t *P_norm, const uint64_t (*k)[NWORDS_ORDER],
    const ec_point_51t *Q_norm, const uint64_t (*l)[NWORDS_ORDER], const ec_point_51t *PpQ_norm,
    const ec_point_51t *PmQ_norm, const unsigned int *kbits, const fp2_vec_t *A_affine)
{
    if (pk_case == PK_XDBMUL) return xdbmul_pair(S, P_norm, k, Q_norm, l, PpQ_norm, PmQ_norm, kbits, A_affine);
    return __real_xDBLMUL_2x4x1x1w(S, P_norm, k, Q_norm, l, PpQ_norm, PmQ_norm, kbits, A_affine);
}
#endif

#if !defined(POKE_TEST_RADIX52)
void __real_cubical_ladder2x4x1x1w(
    ec_point_51t *QnP, ec_point_51t *nP, ec_point_51t *PnQ, ec_point_51t *nQ, const ec_point_51t *P,
    const ec_point_51t *Q, const ec_point_51t *PQ, const fp2_vec_t *ixP, const fp2_vec_t *ixQ,
    const fp2_vec_t *ixPQ, const fp2_vec_t *A, const uint64_t *m, size_t mbitlen);
void cubical_check(
    ec_point_51t *QnP, ec_point_51t *nP, ec_point_51t *PnQ, ec_point_51t *nQ, const ec_point_51t *P,
    const ec_point_51t *Q, const ec_point_51t *PQ, const fp2_vec_t *ixP, const fp2_vec_t *ixQ,
    const fp2_vec_t *ixPQ, const fp2_vec_t *A, const uint64_t *m, size_t mbitlen);

void
__wrap_cubical_ladder2x4x1x1w(
    ec_point_51t *QnP, ec_point_51t *nP, ec_point_51t *PnQ, ec_point_51t *nQ, const ec_point_51t *P,
    const ec_point_51t *Q, const ec_point_51t *PQ, const fp2_vec_t *ixP, const fp2_vec_t *ixQ,
    const fp2_vec_t *ixPQ, const fp2_vec_t *A, const uint64_t *m, size_t mbitlen)
{
    if (pk_case == PK_CUBICAL) {
        cubical_check(QnP, nP, PnQ, nQ, P, Q, PQ, ixP, ixQ, ixPQ, A, m, mbitlen);
        return;
    }
    __real_cubical_ladder2x4x1x1w(QnP, nP, PnQ, nQ, P, Q, PQ, ixP, ixQ, ixPQ, A, m, mbitlen);
}
#endif

#if !defined(POKE_TEST_RADIX52)
void __real_xMUL_8x1x1x1w(
    ec_point_51t *Q, const ec_point_51t *P, const uint64_t (*k)[NWORDS_ORDER], unsigned int bits,
    const fp2_vec_t *a, const fp2_vec_t *c);
void batch_mul8(
    ec_point_51t *Q, const ec_point_51t *P, const uint64_t (*k)[NWORDS_ORDER], unsigned int bits,
    const fp2_vec_t *a, const fp2_vec_t *c);

void
__wrap_xMUL_8x1x1x1w(
    ec_point_51t *Q, const ec_point_51t *P, const uint64_t (*k)[NWORDS_ORDER], unsigned int bits,
    const fp2_vec_t *a, const fp2_vec_t *c)
{
    if (pk_case == PK_BATCH) {
        batch_mul8(Q, P, k, bits, a, c);
        return;
    }
    __real_xMUL_8x1x1x1w(Q, P, k, bits, a, c);
}
#endif

#if !defined(POKE_TEST_RADIX52)
void __real_xMUL_4x2x1x1w(
    ec_point_51t *p0, ec_point_51t *p1, ec_point_51t *p2, ec_point_51t *p3,
    const uint64_t *const *k, unsigned int bits, const fp2_vec_t *const *a,
    const fp2_vec_t *const *c);
void batch_mul4(
    ec_point_51t *p0, ec_point_51t *p1, ec_point_51t *p2, ec_point_51t *p3,
    const uint64_t *const *k, unsigned int bits, const fp2_vec_t *const *a,
    const fp2_vec_t *const *c);

void
__wrap_xMUL_4x2x1x1w(
    ec_point_51t *p0, ec_point_51t *p1, ec_point_51t *p2, ec_point_51t *p3,
    const uint64_t *const *k, unsigned int bits, const fp2_vec_t *const *a,
    const fp2_vec_t *const *c)
{
    if (pk_case == PK_BATCH) {
        batch_mul4(p0, p1, p2, p3, k, bits, a, c);
        return;
    }
    __real_xMUL_4x2x1x1w(p0, p1, p2, p3, k, bits, a, c);
}
#endif

#if !defined(POKE_TEST_RADIX52)
void __real_xMUL_2x4x1x1w(
    ec_point_51t *q0, ec_point_51t *q1, const ec_point_51t *p0, const ec_point_51t *p1,
    const uint64_t *k0, const uint64_t *k1, unsigned int bits, const fp2_vec_t *a0,
    const fp2_vec_t *a1);
void batch_mul2(
    ec_point_51t *q0, ec_point_51t *q1, const ec_point_51t *p0, const ec_point_51t *p1,
    const uint64_t *k0, const uint64_t *k1, unsigned int bits, const fp2_vec_t *a0,
    const fp2_vec_t *a1);

void
__wrap_xMUL_2x4x1x1w(
    ec_point_51t *q0, ec_point_51t *q1, const ec_point_51t *p0, const ec_point_51t *p1,
    const uint64_t *k0, const uint64_t *k1, unsigned int bits, const fp2_vec_t *a0,
    const fp2_vec_t *a1)
{
    if (pk_case == PK_BATCH) {
        batch_mul2(q0, q1, p0, p1, k0, k1, bits, a0, a1);
        return;
    }
    __real_xMUL_2x4x1x1w(q0, q1, p0, p1, k0, k1, bits, a0, a1);
}
#endif

#if !defined(POKE_TEST_RADIX52) && POKE_TEST_LEVEL == 5
void __real_vec_biscalar_8x1w(
    ec_point_51t *S, const ec_point_51t *P, const ec_point_51t *Q, const ec_point_51t *PmQ,
    const uint64_t *k, const uint64_t *l, const fp2_vec_t *A24plus, const fp2_vec_t *C24,
    unsigned int kbits, const fp2_vec_t *_A24plus, const fp2_vec_t *_C24);
void xdbmul_biscalar8(
    ec_point_51t *S, const ec_point_51t *P, const ec_point_51t *Q, const ec_point_51t *PmQ,
    const uint64_t *k, const uint64_t *l, const fp2_vec_t *A24plus, const fp2_vec_t *C24,
    unsigned int kbits, const fp2_vec_t *_A24plus, const fp2_vec_t *_C24);

void
__wrap_vec_biscalar_8x1w(
    ec_point_51t *S, const ec_point_51t *P, const ec_point_51t *Q, const ec_point_51t *PmQ,
    const uint64_t *k, const uint64_t *l, const fp2_vec_t *A24plus, const fp2_vec_t *C24,
    unsigned int kbits, const fp2_vec_t *_A24plus, const fp2_vec_t *_C24)
{
    if (pk_case == PK_XDBMUL) {
        xdbmul_biscalar8(S, P, Q, PmQ, k, l, A24plus, C24, kbits, _A24plus, _C24);
        return;
    }
    __real_vec_biscalar_8x1w(S, P, Q, PmQ, k, l, A24plus, C24, kbits, _A24plus, _C24);
}
#endif

#if !defined(POKE_TEST_RADIX52) && POKE_TEST_LEVEL != 5
void __real_ec_dlog_weil_5_pairing_parallel_51(
    uint64_t *scalarP1, uint64_t *scalarQ1, uint64_t *scalarP2, uint64_t *scalarQ2,
    ec_basis_51t *PQ, ec_basis_51t *basis, ec_point_51t *curve);
#if !defined(POKE_TEST_RADIX52) && POKE_TEST_LEVEL != 5
void tate_weil5(
    uint64_t *scalarP1, uint64_t *scalarQ1, uint64_t *scalarP2, uint64_t *scalarQ2,
    ec_basis_51t *PQ, ec_basis_51t *basis, ec_point_51t *curve);
#endif

void
__wrap_ec_dlog_weil_5_pairing_parallel_51(
    uint64_t *scalarP1, uint64_t *scalarQ1, uint64_t *scalarP2, uint64_t *scalarQ2,
    ec_basis_51t *PQ, ec_basis_51t *basis, ec_point_51t *curve)
{
#if !defined(POKE_TEST_RADIX52) && POKE_TEST_LEVEL != 5
    if (pk_case == PK_TATE) {
        tate_weil5(scalarP1, scalarQ1, scalarP2, scalarQ2, PQ, basis, curve);
        return;
    }
#endif
    __real_ec_dlog_weil_5_pairing_parallel_51(scalarP1, scalarQ1, scalarP2, scalarQ2, PQ, basis, curve);
}
#endif

#if !defined(POKE_TEST_RADIX52) && POKE_TEST_LEVEL != 5
void __real_ec_dlog_weil_35_pairing_parallel_51(
    uint64_t *scalarP1, uint64_t *scalarQ1, uint64_t *scalarP2, uint64_t *scalarQ2,
    ec_basis_51t *PQ, ec_basis_51t *basis, ec_point_51t *curve);
#if !defined(POKE_TEST_RADIX52) && POKE_TEST_LEVEL != 5
void tate_weil35(
    uint64_t *scalarP1, uint64_t *scalarQ1, uint64_t *scalarP2, uint64_t *scalarQ2,
    ec_basis_51t *PQ, ec_basis_51t *basis, ec_point_51t *curve);
#endif

void
__wrap_ec_dlog_weil_35_pairing_parallel_51(
    uint64_t *scalarP1, uint64_t *scalarQ1, uint64_t *scalarP2, uint64_t *scalarQ2,
    ec_basis_51t *PQ, ec_basis_51t *basis, ec_point_51t *curve)
{
#if !defined(POKE_TEST_RADIX52) && POKE_TEST_LEVEL != 5
    if (pk_case == PK_TATE) {
        tate_weil35(scalarP1, scalarQ1, scalarP2, scalarQ2, PQ, basis, curve);
        return;
    }
#endif
    __real_ec_dlog_weil_35_pairing_parallel_51(scalarP1, scalarQ1, scalarP2, scalarQ2, PQ, basis, curve);
}
#endif

static int
run_case(int id, int argc, char **argv)
{
    switch (id) {
    case PK_KEM: return pk_kem(argc, argv);
    case PK_TAIL: return pk_tail(argc, argv);
    case PK_FULL: return pk_full();
    case PK_VXADD: return pk_vxadd();
    case PK_XDBMUL: return pk_xdbmul(argc, argv);
    case PK_CUBICAL: return pk_cubical(argc, argv);
#ifndef POKE_TEST_RADIX52
    case PK_BATCH: return pk_batch(argc, argv);
#if POKE_TEST_LEVEL != 5
    case PK_TATE: return pk_tate(argc, argv);
#endif
#endif
    default: return 2;
    }
}

int
main(int argc, char **argv)
{
    const char *selected = "correctness";
    int first = 1;
    if (argc > 1 && !strcmp(argv[1], "--case")) {
        if (argc < 3) return 2;
        selected = argv[2]; first = 3;
    }
    const struct { const char *name; int id, correctness; const char *count; } cases[] = {
        { "kem", PK_KEM, 1, "1" },
        { "tail", PK_TAIL, 1, "6" },
        { "full", PK_FULL, 1, NULL },
        { "vxadd", PK_VXADD, 1, NULL },
        { "xdbmul", PK_XDBMUL, 1, "1" },
        { "cubical", PK_CUBICAL, 1, "1" },
#ifndef POKE_TEST_RADIX52
        { "batch", PK_BATCH, 1, NULL },
#if POKE_TEST_LEVEL != 5
        { "tate", PK_TATE, 0, "3" },
#endif
#endif
    };
    int all = !strcmp(selected, "correctness"), found = 0, failed = 0;
    for (unsigned i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        if (all ? !cases[i].correctness : strcmp(selected, cases[i].name)) continue;
        found = 1;
        fflush(NULL);
        pid_t pid = fork();
        if (pid < 0) { perror("fork"); return 1; }
        if (!pid) {
            unsigned char seed[48] = "poke-test-v1";
            randombytes_init(seed, NULL, 256);
            pk_case = cases[i].id;
            char *args[] = { (char *)cases[i].name, (char *)cases[i].count, NULL };
            int count = args[1] ? 2 : 1;
            int status = first < argc && !all ? run_case(pk_case, argc - first + 1, argv + first - 1) :
                                               run_case(pk_case, count, args);
            fflush(NULL);
            _exit(status ? 1 : 0);
        }
        int status;
        if (waitpid(pid, &status, 0) != pid || !WIFEXITED(status) || WEXITSTATUS(status)) {
            fprintf(stderr, "POKE test failed: %s\n", cases[i].name);
            failed = 1;
        }
    }
    if (!found) fprintf(stderr, "unknown POKE test case: %s\n", selected);
    return found ? failed : 2;
}
