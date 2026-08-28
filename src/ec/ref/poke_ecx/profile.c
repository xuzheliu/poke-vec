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

typedef struct {
    uint64_t cycles;
    size_t index;
} poke_ref_profile_ranked_sample_t;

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
    "Tate-pairing discrete logarithms",
    "double-scalar multiplication",
    "scalar multiplication",
    "lift-basis computation",
    "point normalization/inversion",
    "integer modular inversion",
    "hash/XOF",
    "dlog lift-basis computation",
    "dlog difference points",
    "5 Weil pairings",
    "5 reduced Tate pairings",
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

static int
poke_ref_profile_compare_double(const void *left, const void *right)
{
    const double a = *(const double *)left;
    const double b = *(const double *)right;

    return (a > b) - (a < b);
}

static int
poke_ref_profile_compare_ranked_sample(const void *left, const void *right)
{
    const poke_ref_profile_ranked_sample_t *a = left;
    const poke_ref_profile_ranked_sample_t *b = right;

    if (a->cycles != b->cycles) {
        return (a->cycles > b->cycles) - (a->cycles < b->cycles);
    }
    return (a->index > b->index) - (a->index < b->index);
}

size_t
poke_ref_profile_lower_median_index(const uint64_t *samples, size_t count)
{
    poke_ref_profile_ranked_sample_t *ranked;
    size_t selected;

    if (count == 0) {
        return SIZE_MAX;
    }
    ranked = malloc(count * sizeof(*ranked));
    if (ranked == NULL) {
        return SIZE_MAX;
    }
    for (size_t i = 0; i < count; i++) {
        ranked[i].cycles = samples[i];
        ranked[i].index = i;
    }
    qsort(ranked, count, sizeof(*ranked), poke_ref_profile_compare_ranked_sample);
    selected = ranked[(count - 1) / 2].index;
    free(ranked);
    return selected;
}

int
poke_ref_profile_select_operation_medians(
    const uint64_t *const samples[POKE_REF_PROFILE_OP_COUNT],
    const size_t counts[POKE_REF_PROFILE_OP_COUNT],
    size_t selected[POKE_REF_PROFILE_OP_COUNT])
{
    for (int op = 0; op < POKE_REF_PROFILE_OP_COUNT; op++) {
        selected[op] = poke_ref_profile_lower_median_index(samples[op], counts[op]);
        if (selected[op] == SIZE_MAX) {
            return 0;
        }
    }
    return 1;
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
poke_ref_profile_share_median(const uint64_t *numerators,
                              const uint64_t *denominators,
                              size_t count)
{
    double *shares;
    double median;

    if (count == 0) {
        return 0.0;
    }
    shares = malloc(count * sizeof(*shares));
    if (shares == NULL) {
        return 0.0;
    }
    for (size_t i = 0; i < count; i++) {
        shares[i] = denominators[i] == 0
                        ? 0.0
                        : 100.0 * (double)numerators[i] / (double)denominators[i];
    }
    qsort(shares, count, sizeof(*shares), poke_ref_profile_compare_double);
    if (count & 1) {
        median = shares[count / 2];
    } else {
        median = (shares[count / 2 - 1] + shares[count / 2]) / 2.0;
    }
    free(shares);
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

int
poke_ref_profile_accounting_other(uint64_t total,
                                  uint64_t covered,
                                  uint64_t *other)
{
    if (covered > total) {
        return 0;
    }
    *other = total - covered;
    return 1;
}

static double
poke_ref_profile_share(uint64_t cycles, uint64_t total)
{
    return total == 0 ? 0.0 : 100.0 * (double)cycles / (double)total;
}

static void
poke_ref_profile_print_line(const char *name, double cycles, double share)
{
    printf("  %-38s %14.2f %s %6.2f%%\n", name, cycles, BENCH_UNITS, share);
}

static void
poke_ref_profile_report_one(poke_ref_profile_op_t op, size_t selected)
{
    const size_t count = poke_ref_profile_counts[op];
    const poke_ref_profile_sample_t *sample;
    uint64_t covered = 0;
    uint64_t uncovered;

    if (selected >= count) {
        return;
    }
    sample = &poke_ref_profile_samples[op][selected];

    printf("poke_ref_profile %s samples: %zu\n", poke_ref_profile_op_names[op], count);
    poke_ref_profile_print_line("operation total (selected sample)", sample->total, 100.0);
    printf("  protocol helper categories (disjoint)\n");
    for (int stage = 0; stage < POKE_REF_PROFILE_STAGE_DLOG_LIFT_BASIS; stage++) {
        const uint64_t cycles = sample->stages[stage];

        if (!POKE_REF_PROFILE_STAGE_IS_PROTOCOL(stage)) {
            continue;
        }
        covered += cycles;
        if (cycles == 0) {
            continue;
        }
        poke_ref_profile_print_line(poke_ref_profile_stage_names[stage],
                                    cycles,
                                    poke_ref_profile_share(cycles, sample->total));
    }
    if (!poke_ref_profile_accounting_other(sample->total, covered, &uncovered)) {
        return;
    }
    poke_ref_profile_print_line("covered subtotal",
                                covered,
                                poke_ref_profile_share(covered, sample->total));
    poke_ref_profile_print_line("other/uninstrumented",
                                uncovered,
                                poke_ref_profile_share(uncovered, sample->total));

}

static int
poke_ref_profile_report_phase_totals(
    size_t selected[POKE_REF_PROFILE_OP_COUNT])
{
    uint64_t *operation_cycles[POKE_REF_PROFILE_OP_COUNT] = { NULL };
    const uint64_t *operation_samples[POKE_REF_PROFILE_OP_COUNT];
    uint64_t aggregate = 0;
    int ok = 0;

    for (int op = 0; op < POKE_REF_PROFILE_OP_COUNT; op++) {
        const size_t count = poke_ref_profile_counts[op];

        if (count == 0) {
            goto cleanup;
        }
        operation_cycles[op] = malloc(count * sizeof(*operation_cycles[op]));
        if (operation_cycles[op] == NULL) {
            goto cleanup;
        }
        for (size_t i = 0; i < count; i++) {
            operation_cycles[op][i] = poke_ref_profile_samples[op][i].total;
        }
        operation_samples[op] = operation_cycles[op];
    }
    if (!poke_ref_profile_select_operation_medians(operation_samples,
                                                   poke_ref_profile_counts,
                                                   selected)) {
        goto cleanup;
    }
    for (int op = 0; op < POKE_REF_PROFILE_OP_COUNT; op++) {
        aggregate += poke_ref_profile_samples[op][selected[op]].total;
        printf("poke_ref_profile %s selection: lower-median sample %zu/%zu\n",
               poke_ref_profile_op_names[op], selected[op] + 1,
               poke_ref_profile_counts[op]);
    }
    for (int op = 0; op < POKE_REF_PROFILE_OP_COUNT; op++) {
        const uint64_t cycles = poke_ref_profile_samples[op][selected[op]].total;

        poke_ref_profile_print_line(poke_ref_profile_op_names[op],
                                    cycles,
                                    poke_ref_profile_share(cycles, aggregate));
    }
    poke_ref_profile_print_line("keygen+encrypt+decrypt independent selections",
                                aggregate, 100.0);
    ok = 1;

cleanup:
    for (int op = 0; op < POKE_REF_PROFILE_OP_COUNT; op++) {
        free(operation_cycles[op]);
    }
    return ok;
}

static void
poke_ref_profile_report(void)
{
    size_t selected[POKE_REF_PROFILE_OP_COUNT];

    printf("poke_ref_profile note: each operation uses its own lower-median sample.\n");
    printf("poke_ref_profile note: aggregate total is the sum of independently selected operation totals.\n");
    printf("poke_ref_profile note: covered subtotal plus other/uninstrumented equals each operation total.\n");
    printf("poke_ref_profile note: category shares use the selected operation total.\n");
    if (!poke_ref_profile_report_phase_totals(selected)) {
        return;
    }
    for (int op = 0; op < POKE_REF_PROFILE_OP_COUNT; op++) {
        poke_ref_profile_report_one((poke_ref_profile_op_t)op, selected[op]);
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
    uint64_t covered = 0;
    uint64_t other;

    poke_ref_profile_current.total = (uint64_t)cpucycles() - poke_ref_profile_op_start;
    poke_ref_profile_active_op = POKE_REF_PROFILE_OP_NONE;
    for (int stage = 0; stage < POKE_REF_PROFILE_STAGE_COUNT; stage++) {
        if (POKE_REF_PROFILE_STAGE_IS_PROTOCOL(stage)) {
            covered += poke_ref_profile_current.stages[stage];
        }
    }
    if (!poke_ref_profile_accounting_other(poke_ref_profile_current.total,
                                           covered,
                                           &other)) {
        fprintf(stderr,
                "poke_ref_profile: %s accounting exceeds total: covered=%" PRIu64
                " total=%" PRIu64 "\n",
                poke_ref_profile_op_names[op],
                covered,
                poke_ref_profile_current.total);
        exit(EXIT_FAILURE);
    }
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
    if (poke_ref_profile_active_op != POKE_REF_PROFILE_OP_NONE &&
        POKE_REF_PROFILE_STAGE_IS_PROTOCOL(stage)) {
        poke_ref_profile_current.stages[stage] += cycles;
    }
}

#endif
