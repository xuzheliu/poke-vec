#ifndef POKE_REF_PROFILE_H
#define POKE_REF_PROFILE_H

#include <stddef.h>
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
    POKE_REF_PROFILE_STAGE_INTEGER_REPRESENTATION = 0,
    POKE_REF_PROFILE_STAGE_THREE_ISOGENY_CHAIN,
    POKE_REF_PROFILE_STAGE_TWO_TWO_ISOGENY_CHAIN,
    POKE_REF_PROFILE_STAGE_TORSION_BASIS,
    POKE_REF_PROFILE_STAGE_WEIL_DLOG,
    POKE_REF_PROFILE_STAGE_TATE_DLOG,
    POKE_REF_PROFILE_STAGE_DOUBLE_SCALAR,
    POKE_REF_PROFILE_STAGE_SCALAR,
    POKE_REF_PROFILE_STAGE_LIFT_BASIS,
    POKE_REF_PROFILE_STAGE_POINT_NORMALIZATION,
    POKE_REF_PROFILE_STAGE_INTEGER_INVERSION,
    POKE_REF_PROFILE_STAGE_HASH_XOF,
    POKE_REF_PROFILE_STAGE_DLOG_LIFT_BASIS,
    POKE_REF_PROFILE_STAGE_DLOG_DIFFERENCES,
    POKE_REF_PROFILE_STAGE_DLOG_WEIL_ODD,
    POKE_REF_PROFILE_STAGE_DLOG_TATE_ODD,
    POKE_REF_PROFILE_STAGE_DLOG_MONODROMY,
    POKE_REF_PROFILE_STAGE_DLOG_BIEXT_LADDER,
    POKE_REF_PROFILE_STAGE_DLOG_RATIO_INV,
    POKE_REF_PROFILE_STAGE_DLOG_FP2_DLOG,
    POKE_REF_PROFILE_STAGE_COUNT
} poke_ref_profile_stage_t;

#if POKE_REF_PROFILE

#include <bench.h>

void poke_ref_profile_begin(poke_ref_profile_op_t op);
void poke_ref_profile_end(poke_ref_profile_op_t op);
void poke_ref_profile_cancel(void);
int poke_ref_profile_is_active(void);
void poke_ref_profile_add(poke_ref_profile_stage_t stage, uint64_t cycles);
size_t poke_ref_profile_lower_median_index(const uint64_t *samples, size_t count);
int poke_ref_profile_select_operation_medians(
    const uint64_t *const samples[POKE_REF_PROFILE_OP_COUNT],
    const size_t counts[POKE_REF_PROFILE_OP_COUNT],
    size_t selected[POKE_REF_PROFILE_OP_COUNT]);
double poke_ref_profile_median(const uint64_t *samples, size_t count);
double poke_ref_profile_share_median(const uint64_t *numerators,
                                     const uint64_t *denominators,
                                     size_t count);
double poke_ref_profile_row_sum_median(const uint64_t *samples,
                                       size_t rows,
                                       size_t columns,
                                       size_t stride);
int poke_ref_profile_accounting_other(uint64_t total,
                                      uint64_t covered,
                                      uint64_t *other);

#define POKE_REF_PROFILE_STAGE_IS_PROTOCOL(stage) \
    ((stage) < POKE_REF_PROFILE_STAGE_DLOG_LIFT_BASIS && \
     (stage) != POKE_REF_PROFILE_STAGE_LIFT_BASIS && \
     (stage) != POKE_REF_PROFILE_STAGE_POINT_NORMALIZATION)

#define POKE_REF_PROFILE_BEGIN(op) poke_ref_profile_begin((op))
#define POKE_REF_PROFILE_END(op) poke_ref_profile_end((op))
#define POKE_REF_PROFILE_CANCEL() poke_ref_profile_cancel()

#define POKE_REF_PROFILE_TIME(stage, ...) \
    do { \
        if (POKE_REF_PROFILE_STAGE_IS_PROTOCOL(stage) && \
            poke_ref_profile_is_active()) { \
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
