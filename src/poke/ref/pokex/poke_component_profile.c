#include <poke_component_profile.h>

#include <stdlib.h>
#include <string.h>

int
poke_component_profile_summarize(
    const poke_component_profile_sample_t *samples,
    size_t count,
    poke_component_profile_run_mean_t *mean)
{
    if (samples == NULL || count == 0 || mean == NULL) {
        return 0;
    }

    memset(mean, 0, sizeof(*mean));
    for (size_t i = 0; i < count; i++) {
        uint64_t covered = 0;
        uint64_t shared;

        for (int stage = 0; stage < POKE_COMPONENT_STAGE_COUNT; stage++) {
            covered += samples[i].stages[stage];
            mean->stages[stage] += (double)samples[i].stages[stage];
            mean->calls[stage] += (double)samples[i].calls[stage];
        }
        shared = samples[i].stages[POKE_COMPONENT_STAGE_INTEGER_REPRESENTATION] +
                 samples[i].stages[POKE_COMPONENT_STAGE_TORSION_BASIS];
        if (covered > samples[i].total || shared > samples[i].total) {
            return 0;
        }
        mean->total += (double)samples[i].total;
        mean->adjusted += (double)(samples[i].total - shared);
        mean->covered += (double)covered;
        mean->other += (double)(samples[i].total - covered);
    }

    mean->total /= (double)count;
    mean->adjusted /= (double)count;
    mean->covered /= (double)count;
    mean->other /= (double)count;
    for (int stage = 0; stage < POKE_COMPONENT_STAGE_COUNT; stage++) {
        mean->stages[stage] /= (double)count;
        mean->calls[stage] /= (double)count;
    }
    return 1;
}

#if POKE_COMPONENT_PROFILE

#include <bench.h>

static poke_component_profile_sample_t
    *profile_samples[POKE_COMPONENT_OP_COUNT];
static size_t profile_counts[POKE_COMPONENT_OP_COUNT];
static size_t profile_capacities[POKE_COMPONENT_OP_COUNT];
static poke_component_profile_sample_t profile_current;
static poke_component_profile_op_t profile_active_op = POKE_COMPONENT_OP_NONE;
static uint64_t profile_operation_start;
static int profile_stage_active;

static int
profile_reserve(poke_component_profile_op_t op)
{
    poke_component_profile_sample_t *samples;
    size_t capacity;

    if (profile_counts[op] < profile_capacities[op]) {
        return 1;
    }
    capacity = profile_capacities[op] == 0
                   ? 16
                   : 2 * profile_capacities[op];
    samples = realloc(profile_samples[op], capacity * sizeof(*samples));
    if (samples == NULL) {
        return 0;
    }
    profile_samples[op] = samples;
    profile_capacities[op] = capacity;
    return 1;
}

void
poke_component_profile_reset(void)
{
    for (int op = 0; op < POKE_COMPONENT_OP_COUNT; op++) {
        free(profile_samples[op]);
        profile_samples[op] = NULL;
        profile_counts[op] = 0;
        profile_capacities[op] = 0;
    }
    memset(&profile_current, 0, sizeof(profile_current));
    profile_active_op = POKE_COMPONENT_OP_NONE;
    profile_stage_active = 0;
}

void
poke_component_profile_begin(poke_component_profile_op_t op)
{
    if (op < 0 || op >= POKE_COMPONENT_OP_COUNT) {
        poke_component_profile_cancel();
        return;
    }
    memset(&profile_current, 0, sizeof(profile_current));
    profile_active_op = op;
    profile_stage_active = 0;
    profile_operation_start = (uint64_t)cpucycles();
}

int
poke_component_profile_end(poke_component_profile_op_t op)
{
    poke_component_profile_run_mean_t checked;

    if (op < 0 || op >= POKE_COMPONENT_OP_COUNT ||
        profile_active_op != op || profile_stage_active) {
        poke_component_profile_cancel();
        return 0;
    }
    profile_current.total = (uint64_t)cpucycles() - profile_operation_start;
    profile_active_op = POKE_COMPONENT_OP_NONE;
    if (!poke_component_profile_summarize(&profile_current, 1, &checked) ||
        !profile_reserve(op)) {
        return 0;
    }
    profile_samples[op][profile_counts[op]++] = profile_current;
    return 1;
}

void
poke_component_profile_cancel(void)
{
    profile_active_op = POKE_COMPONENT_OP_NONE;
    profile_stage_active = 0;
}

int
poke_component_profile_try_stage(uint64_t *start)
{
    if (profile_active_op == POKE_COMPONENT_OP_NONE || profile_stage_active) {
        return 0;
    }
    profile_stage_active = 1;
    *start = (uint64_t)cpucycles();
    return 1;
}

void
poke_component_profile_end_stage(poke_component_profile_stage_t stage,
                                 uint64_t start)
{
    uint64_t elapsed = (uint64_t)cpucycles() - start;

    if (!profile_stage_active || stage < 0 ||
        stage >= POKE_COMPONENT_STAGE_COUNT) {
        return;
    }
    profile_current.stages[stage] += elapsed;
    profile_current.calls[stage]++;
    profile_stage_active = 0;
}

const poke_component_profile_sample_t *
poke_component_profile_samples(poke_component_profile_op_t op, size_t *count)
{
    if (op < 0 || op >= POKE_COMPONENT_OP_COUNT || count == NULL) {
        return NULL;
    }
    *count = profile_counts[op];
    return profile_samples[op];
}

#endif
