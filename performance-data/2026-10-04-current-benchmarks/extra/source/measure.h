/* Full GluingEval from common ADDComponents outputs; eight-way on both sides. */
#include "inputs.h"

static const gluing_core_fn gluing_methods[2] = {gluing_eval_components_sqisign_2x, gluing_eval_components_2x};

static int
gluing_check(void)
{
    for (int round = 0; round < 6; round++) {
        gluing_compare_inputs_t in, saved;
        theta_point_t want[2], got[2];
        if (!make_gluing_compare_inputs(&in, want, round)) return 0;
        saved = in;
        for (int method = 0; method < 2; method++) {
            theta_point_2x51_t out;
#ifdef GLUING_COUNT
            extern unsigned audit_counts[4];
            const unsigned expected[2][4] = {{10, 2, 0, 0}, {11, 0, 0, 0}};
            memset(audit_counts, 0, sizeof(unsigned) * 4);
#endif
            gluing_methods[method](&out, &in.U, &in.V, &in.W, &in.yyxx, in.N);
#ifdef GLUING_NEGATIVE_CONTROL
            if (method == 1) memset(&out, 0, sizeof(out));
#endif
#ifdef GLUING_COUNT
            if (memcmp(audit_counts, expected[method], sizeof(expected[method]))) {
                printf("COUNT FAIL method=%d M8=%u S8=%u M4=%u S4=%u\n", method,
                    audit_counts[0], audit_counts[1], audit_counts[2], audit_counts[3]);
                return 0;
            }
            printf("COUNT PASS round=%d method=%d M8=%u S8=%u M4=%u S4=%u\n", round,
                method, audit_counts[0], audit_counts[1], audit_counts[2], audit_counts[3]);
#endif
            int raw = audit_raw(&out);
            unpack_2x(got, &out);
            if (!raw || !compare_theta_pair(got, want) || memcmp(&in, &saved, sizeof(in))) {
                printf("FULL oracle FAIL round=%d method=%d raw=%d\n", round, method, raw);
                return 0;
            }
        }
    }
    puts("FULL oracle PASS fixtures=6 methods=2 exact_field_values=all raw_lt2p=yes limbs=51 inputs_unchanged=yes");
    return 1;
}

static uint64_t
gluing_time(gluing_core_fn core, const gluing_compare_inputs_t *in)
{
    theta_point_2x51_t out;
    int64_t start = cpucycles();
    core(&out, &in->U, &in->V, &in->W, &in->yyxx, in->N);
    __asm__ __volatile__("" : : "m"(out) : "memory");
    uint64_t elapsed = (uint64_t)(cpucycles() - start);
    bench_sink ^= ((uint64_t *)&out.c.re.limb[0])[0];
    bench_sink ^= ((uint64_t *)&out.c.im.limb[0])[0];
    return elapsed;
}

static int
gluing_bench(int reps)
{
    if (!gluing_check()) return 0;
#ifdef GLUING_COUNT
    return 1;
#endif
    gluing_compare_inputs_t in;
    theta_point_t want[2];
    if (!make_gluing_compare_inputs(&in, want, 0) || reps < 1) return 0;
    double *samples = malloc(3 * (size_t)reps * sizeof(double));
    if (!samples) return 0;
    /* AB/BA plus identical-function controls, in the same executable. */
    const int pairs[3][2] = {{0, 1}, {0, 0}, {1, 1}};
    const char *labels[3] = {"reference_vs_rewrite", "reference_vs_reference", "rewrite_vs_rewrite"};
    for (int test = 0; test < 3; test++) {
        double *a = samples, *b = samples + reps, *ratios = samples + 2 * reps;
        for (int pair = -32; pair < reps; pair++) {
            uint64_t ticks[2];
            for (int position = 0; position < 2; position++) {
                int slot = (pair + 32 + position) & 1;
                ticks[slot] = gluing_time(gluing_methods[pairs[test][slot]], &in);
            }
            if (pair >= 0) {
                a[pair] = (double)ticks[0]; b[pair] = (double)ticks[1];
                ratios[pair] = a[pair] / b[pair];
            }
        }
        /* Archive every pair outside the measured intervals. */
        for (int pair = 0; pair < reps; pair++)
            printf("SAMPLE test=%s pair=%d a=%.0f b=%.0f\n", labels[test], pair, a[pair], b[pair]);
        double am = gluing_compare_median(a, reps), bm = gluing_compare_median(b, reps);
        double rm = gluing_compare_median(ratios, reps);
        printf("FULL test=%s a=%.2f b=%.2f ratio=%.6f paired_ratio=%.6f pairs=%d unit=TSC_ticks\n",
            labels[test], am, bm, am / bm, rm, reps);
    }
    free(samples);
    return 1;
}
