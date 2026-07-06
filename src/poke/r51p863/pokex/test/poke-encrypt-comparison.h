#ifndef POKE_ENCRYPT_COMPARISON_H
#define POKE_ENCRYPT_COMPARISON_H

#include <ec.h>
#include <curve.h>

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
} poke_encrypt_stage_t;

extern const char *const poke_encrypt_stage_names[POKE_ENCRYPT_STAGE_COUNT];

const char *
poke_encrypt_stage_name(poke_encrypt_stage_t stage);

void
poke_encrypt_point51_to64_canonical(ec_point_t *dst, const ec_point_51t *src);

void
poke_encrypt_curve_a24_51_to64_canonical(ec_curve_t *dst, const ec_point_51t *a24_src);

int
poke_encrypt_projective_point_equal(const ec_point_t *a, const ec_point_t *b);

int
poke_encrypt_curve_equal(const ec_curve_t *a, const ec_curve_t *b);

int
poke_encrypt_conversion_roundtrip_self_test(void);

#endif
