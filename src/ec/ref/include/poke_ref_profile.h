#ifndef POKE_REF_PROFILE_H
#define POKE_REF_PROFILE_H

#include <stdint.h>

#ifndef POKE_REF_PROFILE
#define POKE_REF_PROFILE 0
#endif

typedef enum {
    POKE_REF_PROFILE_OP_NONE = -1,
    POKE_REF_PROFILE_OP_KEYGEN = 0,
    POKE_REF_PROFILE_OP_ENCRYPT,
    POKE_REF_PROFILE_OP_DECRYPT,
    POKE_REF_PROFILE_OP_COUNT
} poke_ref_profile_op_t;

typedef enum {
    POKE_REF_PROFILE_STAGE_REPRESENT_INTEGER = 0,
    POKE_REF_PROFILE_STAGE_ENDOMORPHISM_THREE_BASIS,
    POKE_REF_PROFILE_STAGE_ENDOMORPHISM_EVEN_BASIS,
    POKE_REF_PROFILE_STAGE_THREE_ISOG_CHAIN,
    POKE_REF_PROFILE_STAGE_THETA_CHAIN_STRATEGY,
    POKE_REF_PROFILE_STAGE_THETA_EVAL_SPECIAL,
    POKE_REF_PROFILE_STAGE_TORSION_BASIS_5,
    POKE_REF_PROFILE_STAGE_TORSION_BASIS_35,
    POKE_REF_PROFILE_STAGE_DLOG_WEIL_35,
    POKE_REF_PROFILE_STAGE_DLOG_WEIL_5,
    POKE_REF_PROFILE_STAGE_BISCALAR_DIMTWO,
    POKE_REF_PROFILE_STAGE_BISCALAR_2TORSION,
    POKE_REF_PROFILE_STAGE_SCALAR_MUL_IBZ,
    POKE_REF_PROFILE_STAGE_SCALAR_MUL_DIGIT,
    POKE_REF_PROFILE_STAGE_LIFT_BASIS_23C,
    POKE_REF_PROFILE_STAGE_PUBKEY_PROJECTIONS,
    POKE_REF_PROFILE_STAGE_DELTA_HASH,
    POKE_REF_PROFILE_STAGE_ENCRYPT_SCALAR_MASKS,
    POKE_REF_PROFILE_STAGE_ENCRYPT_BOUNDED_BISCALAR,
    POKE_REF_PROFILE_STAGE_ENCRYPT_HASH_FINALIZE,
    POKE_REF_PROFILE_STAGE_DLOG_LIFT_BASIS,
    POKE_REF_PROFILE_STAGE_DLOG_DIFFERENCES,
    POKE_REF_PROFILE_STAGE_DLOG_WEIL_ODD,
    POKE_REF_PROFILE_STAGE_DLOG_MONODROMY,
    POKE_REF_PROFILE_STAGE_DLOG_BIEXT_LADDER,
    POKE_REF_PROFILE_STAGE_DLOG_RATIO_INV,
    POKE_REF_PROFILE_STAGE_DLOG_FP2_DLOG,
    POKE_REF_PROFILE_STAGE_EC_BISCALAR_XDBLMUL,
    POKE_REF_PROFILE_STAGE_EC_BISCALAR_BOUNDED_XDBLMUL,
    POKE_REF_PROFILE_STAGE_EC_LADDER3PT,
    POKE_REF_PROFILE_STAGE_EC_LIFT_BASIS,
    POKE_REF_PROFILE_STAGE_EC_MUL_XMUL,
    POKE_REF_PROFILE_STAGE_COUNT
} poke_ref_profile_stage_t;

#if POKE_REF_PROFILE

#include <bench.h>

void poke_ref_profile_begin(poke_ref_profile_op_t op);
void poke_ref_profile_end(poke_ref_profile_op_t op);
void poke_ref_profile_cancel(void);
int poke_ref_profile_is_active(void);
void poke_ref_profile_add(poke_ref_profile_stage_t stage, uint64_t cycles);

#define POKE_REF_PROFILE_BEGIN(op) poke_ref_profile_begin((op))
#define POKE_REF_PROFILE_END(op) poke_ref_profile_end((op))
#define POKE_REF_PROFILE_CANCEL() poke_ref_profile_cancel()

#define POKE_REF_PROFILE_TIME(stage, ...) \
    do { \
        if (poke_ref_profile_is_active()) { \
            uint64_t poke_ref_profile_stage_start = (uint64_t)cpucycles(); \
            __VA_ARGS__; \
            poke_ref_profile_add((stage), (uint64_t)cpucycles() - poke_ref_profile_stage_start); \
        } else { \
            __VA_ARGS__; \
        } \
    } while (0)

#else

#define POKE_REF_PROFILE_BEGIN(op) do { } while (0)
#define POKE_REF_PROFILE_END(op) do { } while (0)
#define POKE_REF_PROFILE_CANCEL() do { } while (0)
#define POKE_REF_PROFILE_TIME(stage, ...) \
    do { \
        __VA_ARGS__; \
    } while (0)

#endif

#endif
