#include <poke_component_profile.h>

#include <math.h>
#include <stdio.h>
#include <string.h>

static int
close_enough(double actual, double expected)
{
    return fabs(actual - expected) < 0.001;
}

int
main(void)
{
    poke_component_profile_sample_t samples[2];
    poke_component_profile_run_mean_t mean;

    memset(samples, 0, sizeof(samples));
    samples[0].total = 100;
    samples[0].stages[POKE_COMPONENT_STAGE_INTEGER_REPRESENTATION] = 10;
    samples[0].stages[POKE_COMPONENT_STAGE_TORSION_BASIS] = 20;
    samples[0].stages[POKE_COMPONENT_STAGE_SCALAR] = 30;
    samples[0].calls[POKE_COMPONENT_STAGE_SCALAR] = 3;
    samples[1].total = 200;
    samples[1].stages[POKE_COMPONENT_STAGE_INTEGER_REPRESENTATION] = 20;
    samples[1].stages[POKE_COMPONENT_STAGE_TORSION_BASIS] = 40;
    samples[1].stages[POKE_COMPONENT_STAGE_SCALAR] = 60;
    samples[1].calls[POKE_COMPONENT_STAGE_SCALAR] = 5;

    if (!poke_component_profile_summarize(samples, 2, &mean)) {
        fprintf(stderr, "valid samples were rejected\n");
        return 1;
    }
    if (!close_enough(mean.total, 150.0) ||
        !close_enough(mean.adjusted, 105.0) ||
        !close_enough(mean.covered, 90.0) ||
        !close_enough(mean.other, 60.0) ||
        !close_enough(mean.stages[POKE_COMPONENT_STAGE_SCALAR], 45.0) ||
        !close_enough(mean.calls[POKE_COMPONENT_STAGE_SCALAR], 4.0)) {
        fprintf(stderr, "unexpected run-mean summary\n");
        return 1;
    }

    samples[0].stages[POKE_COMPONENT_STAGE_HASH_XOF] = 41;
    if (poke_component_profile_summarize(samples, 2, &mean)) {
        fprintf(stderr, "overlapping/overfull categories were accepted\n");
        return 1;
    }
    if (poke_component_profile_summarize(samples, 0, &mean)) {
        fprintf(stderr, "empty sample set was accepted\n");
        return 1;
    }

#if POKE_COMPONENT_PROFILE
    poke_component_profile_reset();
    poke_component_profile_begin(POKE_COMPONENT_OP_NONE);
    if (poke_component_profile_end(POKE_COMPONENT_OP_NONE)) {
        fprintf(stderr, "invalid operation was accepted\n");
        return 1;
    }
    poke_component_profile_begin(
        (poke_component_profile_op_t)POKE_COMPONENT_OP_COUNT);
    if (poke_component_profile_end(
            (poke_component_profile_op_t)POKE_COMPONENT_OP_COUNT)) {
        fprintf(stderr, "out-of-range operation was accepted\n");
        return 1;
    }
    poke_component_profile_reset();
#endif
    return 0;
}
