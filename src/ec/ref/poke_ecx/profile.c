#include <poke_ref_profile.h>

#if POKE_REF_PROFILE

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    uint64_t total;
    uint64_t stages[POKE_REF_PROFILE_STAGE_COUNT];
} poke_ref_profile_sample_t;

static const char *const poke_ref_profile_op_names[POKE_REF_PROFILE_OP_COUNT] = {
    "keygen",
    "encrypt",
    "decrypt"
};

static const char *const poke_ref_profile_stage_names[POKE_REF_PROFILE_STAGE_COUNT] = {
    "integer representation",
    "3-isogeny chain",
    "(2,2)-isogeny chain",
    "torsion-basis generation",
    "Weil-pairing discrete logarithms",
    "double-scalar multiplication",
    "scalar multiplication",
    "lift-basis computation",
    "point normalization/inversion",
    "integer modular inversion",
    "hash/XOF",
    "dlog lift-basis computation",
    "dlog difference points",
    "5 Weil pairings",
    "10 monodromy calls",
    "10 biextension ladders",
    "ratio/inversion",
    "finite-field discrete logarithms"
};

static poke_ref_profile_sample_t *poke_ref_profile_samples[POKE_REF_PROFILE_OP_COUNT];
static size_t poke_ref_profile_counts[POKE_REF_PROFILE_OP_COUNT];
static size_t poke_ref_profile_capacities[POKE_REF_PROFILE_OP_COUNT];
static poke_ref_profile_sample_t poke_ref_profile_current;
static poke_ref_profile_op_t poke_ref_profile_active_op = POKE_REF_PROFILE_OP_NONE;
static uint64_t poke_ref_profile_op_start;
static int poke_ref_profile_registered;

static int
poke_ref_profile_compare_u64(const void *left, const void *right)
{
    const uint64_t a = *(const uint64_t *)left;
    const uint64_t b = *(const uint64_t *)right;

    return (a > b) - (a < b);
}

double
poke_ref_profile_median(const uint64_t *samples, size_t count)
{
    uint64_t *sorted;
    double median;

    if (count == 0) {
        return 0.0;
    }

    sorted = malloc(count * sizeof(*sorted));
    if (sorted == NULL) {
        return 0.0;
    }
    memcpy(sorted, samples, count * sizeof(*sorted));
    qsort(sorted, count, sizeof(*sorted), poke_ref_profile_compare_u64);

    if (count & 1) {
        median = (double)sorted[count / 2];
    } else {
        median = ((double)sorted[count / 2 - 1] + (double)sorted[count / 2]) / 2.0;
    }
    free(sorted);
    return median;
}

double
poke_ref_profile_row_sum_median(const uint64_t *samples,
                                size_t rows,
                                size_t columns,
                                size_t stride)
{
    uint64_t *sums = malloc(rows * sizeof(*sums));
    double median;

    if (sums == NULL) {
        return 0.0;
    }
    for (size_t row = 0; row < rows; row++) {
        sums[row] = 0;
        for (size_t column = 0; column < columns; column++) {
            sums[row] += samples[row * stride + column];
        }
    }
    median = poke_ref_profile_median(sums, rows);
    free(sums);
    return median;
}

static double
poke_ref_profile_field_median(poke_ref_profile_op_t op, int stage)
{
    const size_t count = poke_ref_profile_counts[op];
    uint64_t *values = malloc(count * sizeof(*values));
    double median;

    if (values == NULL) {
        return 0.0;
    }
    for (size_t i = 0; i < count; i++) {
        values[i] = stage < 0 ? poke_ref_profile_samples[op][i].total
                              : poke_ref_profile_samples[op][i].stages[stage];
    }
    median = poke_ref_profile_median(values, count);
    free(values);
    return median;
}

static double
poke_ref_profile_uncovered_median(poke_ref_profile_op_t op)
{
    const size_t count = poke_ref_profile_counts[op];
    uint64_t *values = malloc(count * sizeof(*values));
    double median;

    if (values == NULL) {
        return 0.0;
    }
    for (size_t i = 0; i < count; i++) {
        uint64_t covered = 0;
        for (int stage = 0; stage < POKE_REF_PROFILE_STAGE_DLOG_LIFT_BASIS; stage++) {
            covered += poke_ref_profile_samples[op][i].stages[stage];
        }
        values[i] = poke_ref_profile_samples[op][i].total > covered
                        ? poke_ref_profile_samples[op][i].total - covered
                        : 0;
    }
    median = poke_ref_profile_median(values, count);
    free(values);
    return median;
}

static void
poke_ref_profile_print_line(const char *name, double cycles, double op_total)
{
    const double share = op_total == 0.0 ? 0.0 : cycles * 100.0 / op_total;

    printf("  %-38s %14.2f %s %6.2f%%\n", name, cycles, BENCH_UNITS, share);
}

static void
poke_ref_profile_report_one(poke_ref_profile_op_t op)
{
    const size_t count = poke_ref_profile_counts[op];
    double stage_medians[POKE_REF_PROFILE_STAGE_COUNT] = { 0 };
    double covered = 0.0;
    double total;

    if (count == 0) {
        return;
    }

    total = poke_ref_profile_field_median(op, -1);
    for (int stage = 0; stage < POKE_REF_PROFILE_STAGE_COUNT; stage++) {
        stage_medians[stage] = poke_ref_profile_field_median(op, stage);
    }

    printf("poke_ref_profile %s samples: %zu\n", poke_ref_profile_op_names[op], count);
    poke_ref_profile_print_line("operation total median", total, total);
    printf("  protocol helper categories (disjoint)\n");
    for (int stage = 0; stage < POKE_REF_PROFILE_STAGE_DLOG_LIFT_BASIS; stage++) {
        if (stage_medians[stage] == 0.0) {
            continue;
        }
        poke_ref_profile_print_line(poke_ref_profile_stage_names[stage], stage_medians[stage], total);
    }
    covered = poke_ref_profile_row_sum_median(
        poke_ref_profile_samples[op][0].stages,
        count,
        POKE_REF_PROFILE_STAGE_DLOG_LIFT_BASIS,
        sizeof(poke_ref_profile_sample_t) / sizeof(uint64_t));
    poke_ref_profile_print_line("covered subtotal", covered, total);
    poke_ref_profile_print_line("other/uninstrumented median",
                                poke_ref_profile_uncovered_median(op),
                                total);

    if (stage_medians[POKE_REF_PROFILE_STAGE_DLOG_LIFT_BASIS] != 0.0) {
        printf("  EC Weil-DLog internal medians (nested, not additive)\n");
        for (int stage = POKE_REF_PROFILE_STAGE_DLOG_LIFT_BASIS;
             stage < POKE_REF_PROFILE_STAGE_COUNT;
             stage++) {
            if (stage_medians[stage] != 0.0) {
                poke_ref_profile_print_line(poke_ref_profile_stage_names[stage],
                                            stage_medians[stage],
                                            total);
            }
        }
    }
}

static void
poke_ref_profile_report(void)
{
    for (int op = 0; op < POKE_REF_PROFILE_OP_COUNT; op++) {
        poke_ref_profile_report_one((poke_ref_profile_op_t)op);
    }
}

static void
poke_ref_profile_register_once(void)
{
    if (!poke_ref_profile_registered) {
        atexit(poke_ref_profile_report);
        poke_ref_profile_registered = 1;
    }
}

static int
poke_ref_profile_reserve(poke_ref_profile_op_t op)
{
    poke_ref_profile_sample_t *samples;
    size_t capacity;

    if (poke_ref_profile_counts[op] < poke_ref_profile_capacities[op]) {
        return 1;
    }
    capacity = poke_ref_profile_capacities[op] == 0
                   ? 16
                   : 2 * poke_ref_profile_capacities[op];
    samples = realloc(poke_ref_profile_samples[op], capacity * sizeof(*samples));
    if (samples == NULL) {
        return 0;
    }
    poke_ref_profile_samples[op] = samples;
    poke_ref_profile_capacities[op] = capacity;
    return 1;
}

void
poke_ref_profile_begin(poke_ref_profile_op_t op)
{
    poke_ref_profile_register_once();
    memset(&poke_ref_profile_current, 0, sizeof(poke_ref_profile_current));
    poke_ref_profile_active_op = op;
    poke_ref_profile_op_start = (uint64_t)cpucycles();
}

void
poke_ref_profile_end(poke_ref_profile_op_t op)
{
    poke_ref_profile_current.total = (uint64_t)cpucycles() - poke_ref_profile_op_start;
    poke_ref_profile_active_op = POKE_REF_PROFILE_OP_NONE;
    if (!poke_ref_profile_reserve(op)) {
        fprintf(stderr, "poke_ref_profile: unable to store sample\n");
        return;
    }
    poke_ref_profile_samples[op][poke_ref_profile_counts[op]++] = poke_ref_profile_current;
}

void
poke_ref_profile_cancel(void)
{
    poke_ref_profile_active_op = POKE_REF_PROFILE_OP_NONE;
}

int
poke_ref_profile_is_active(void)
{
    return poke_ref_profile_active_op != POKE_REF_PROFILE_OP_NONE;
}

void
poke_ref_profile_add(poke_ref_profile_stage_t stage, uint64_t cycles)
{
    if (poke_ref_profile_active_op != POKE_REF_PROFILE_OP_NONE) {
        poke_ref_profile_current.stages[stage] += cycles;
    }
}

#endif
