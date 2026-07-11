#include "poke_profile_stats.h"

#include <stdlib.h>
#include <string.h>

static int
compare_u64(const void *left, const void *right)
{
    const uint64_t a = *(const uint64_t *)left;
    const uint64_t b = *(const uint64_t *)right;

    return (a > b) - (a < b);
}

static int
compare_double(const void *left, const void *right)
{
    const double a = *(const double *)left;
    const double b = *(const double *)right;

    return (a > b) - (a < b);
}

double
poke_r51_profile_median(const uint64_t *samples, size_t count)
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
    qsort(sorted, count, sizeof(*sorted), compare_u64);

    if (count & 1) {
        median = (double)sorted[count / 2];
    } else {
        median = ((double)sorted[count / 2 - 1] +
                  (double)sorted[count / 2]) / 2.0;
    }

    free(sorted);
    return median;
}

double
poke_r51_profile_share_median(const uint64_t *numerators,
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
    qsort(shares, count, sizeof(*shares), compare_double);
    if (count & 1) {
        median = shares[count / 2];
    } else {
        median = (shares[count / 2 - 1] + shares[count / 2]) / 2.0;
    }
    free(shares);
    return median;
}

uint64_t
poke_r51_profile_disjoint_cycles(uint64_t total, uint64_t nested)
{
    return total > nested ? total - nested : 0;
}

uint64_t
poke_r51_profile_scalar_cycles(uint64_t xmul_2x4,
                               uint64_t xmul_4x,
                               uint64_t xmul_8x,
                               uint64_t ladder3pt_2x)
{
    return xmul_2x4 + xmul_4x + xmul_8x + ladder3pt_2x;
}

double
poke_r51_profile_row_sum_median(const uint64_t *samples,
                                size_t rows,
                                size_t columns,
                                size_t stride)
{
    uint64_t *sums;
    double median;

    if (rows == 0) {
        return 0.0;
    }

    sums = malloc(rows * sizeof(*sums));
    if (sums == NULL) {
        return 0.0;
    }
    for (size_t row = 0; row < rows; row++) {
        sums[row] = 0;
        for (size_t column = 0; column < columns; column++) {
            sums[row] += samples[row * stride + column];
        }
    }

    median = poke_r51_profile_median(sums, rows);
    free(sums);
    return median;
}
