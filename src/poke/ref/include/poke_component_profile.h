#ifndef POKE_COMPONENT_PROFILE_H
#define POKE_COMPONENT_PROFILE_H

#include <stddef.h>
#include <stdint.h>

#ifndef POKE_COMPONENT_PROFILE
#define POKE_COMPONENT_PROFILE 0
#endif

typedef enum {
    POKE_COMPONENT_OP_NONE = -1,
    POKE_COMPONENT_OP_KEYGEN = 0,
    POKE_COMPONENT_OP_ENCRYPT,
    POKE_COMPONENT_OP_DECRYPT,
    POKE_COMPONENT_OP_COUNT
} poke_component_profile_op_t;

typedef enum {
    POKE_COMPONENT_STAGE_INTEGER_REPRESENTATION = 0,
    POKE_COMPONENT_STAGE_THREE_ISOGENY_CHAIN,
    POKE_COMPONENT_STAGE_TWO_TWO_ISOGENY_CHAIN,
    POKE_COMPONENT_STAGE_TORSION_BASIS,
    POKE_COMPONENT_STAGE_WEIL_DLOG,
    POKE_COMPONENT_STAGE_DOUBLE_SCALAR,
    POKE_COMPONENT_STAGE_SCALAR,
    POKE_COMPONENT_STAGE_INTEGER_INVERSION,
    POKE_COMPONENT_STAGE_HASH_XOF,
    POKE_COMPONENT_STAGE_COUNT
} poke_component_profile_stage_t;

typedef struct {
    uint64_t total;
    uint64_t stages[POKE_COMPONENT_STAGE_COUNT];
    uint64_t calls[POKE_COMPONENT_STAGE_COUNT];
} poke_component_profile_sample_t;

typedef struct {
    double total;
    double adjusted;
    double covered;
    double other;
    double stages[POKE_COMPONENT_STAGE_COUNT];
    double calls[POKE_COMPONENT_STAGE_COUNT];
} poke_component_profile_run_mean_t;

int poke_component_profile_summarize(
    const poke_component_profile_sample_t *samples,
    size_t count,
    poke_component_profile_run_mean_t *mean);

#if POKE_COMPONENT_PROFILE

void poke_component_profile_reset(void);
void poke_component_profile_begin(poke_component_profile_op_t op);
int poke_component_profile_end(poke_component_profile_op_t op);
void poke_component_profile_cancel(void);
int poke_component_profile_try_stage(uint64_t *start);
void poke_component_profile_end_stage(poke_component_profile_stage_t stage,
                                      uint64_t start);
const poke_component_profile_sample_t *poke_component_profile_samples(
    poke_component_profile_op_t op,
    size_t *count);

#define POKE_COMPONENT_PROFILE_SCOPE_BEGIN(name) \
    uint64_t name##_start = 0; \
    int name##_active = poke_component_profile_try_stage(&name##_start)

#define POKE_COMPONENT_PROFILE_SCOPE_END(name, stage) \
    do { \
        if (name##_active) { \
            poke_component_profile_end_stage((stage), name##_start); \
        } \
    } while (0)

#define POKE_COMPONENT_PROFILE_CALL(stage, result, call) \
    do { \
        uint64_t poke_component_call_start = 0; \
        int poke_component_call_active = \
            poke_component_profile_try_stage(&poke_component_call_start); \
        (result) = (call); \
        if (poke_component_call_active) { \
            poke_component_profile_end_stage((stage), \
                                             poke_component_call_start); \
        } \
    } while (0)

#else

#define POKE_COMPONENT_PROFILE_SCOPE_BEGIN(name) do { } while (0)
#define POKE_COMPONENT_PROFILE_SCOPE_END(name, stage) do { } while (0)
#define POKE_COMPONENT_PROFILE_CALL(stage, result, call) \
    do { \
        (result) = (call); \
    } while (0)

#endif

#endif
