#include "poke_profile_stats.h"

#include <stdint.h>
#include <stdio.h>

int poke_r51_profile_accounting_other(uint64_t total,
                                      uint64_t covered,
                                      uint64_t *other);

static int
expect_median(const char *name, const uint64_t *samples, size_t count, double expected)
{
    const double got = poke_r51_profile_median(samples, count);

    if (got != expected) {
        printf("%s: expected %.2f, got %.2f\n", name, expected, got);
        return 0;
    }
    return 1;
}

int
main(void)
{
    const uint64_t odd[] = { 9, 1, 5, 3, 7 };
    const uint64_t even[] = { 8, 2, 6, 4 };
    const uint64_t one[] = { 11 };
    const uint64_t rows[] = {
        10, 0, 0,
        0, 10, 0,
        0, 0, 10
    };
    const uint64_t stage_cycles[] = { 1, 2, 100 };
    const uint64_t operation_cycles[] = { 2, 100, 101 };
    const uint64_t theta_full[] = { 100, 200, 1000 };
    const uint64_t theta_core[] = { 90, 0, 990 };
    const uint64_t odd_rounds[] = { 50, 10, 30, 20, 40 };
    const uint64_t even_rounds[] = { 40, 10, 30, 20 };
    const uint64_t tied_rounds[] = { 20, 10, 20, 30 };
    uint64_t hundred_rounds[100];
    uint64_t other = 0;

    for (size_t i = 0; i < 100; i++) {
        hundred_rounds[i] = 100 - i;
    }

    if (!expect_median("odd", odd, 5, 5.0) ||
        !expect_median("even", even, 4, 5.0) ||
        !expect_median("one", one, 1, 11.0) ||
        poke_r51_profile_lower_median_index(odd_rounds, 5) != 2 ||
        poke_r51_profile_lower_median_index(even_rounds, 4) != 3 ||
        poke_r51_profile_lower_median_index(tied_rounds, 4) != 0 ||
        poke_r51_profile_lower_median_index(hundred_rounds, 100) != 50 ||
        poke_r51_profile_lower_median_index(NULL, 0) != SIZE_MAX ||
        poke_r51_profile_row_sum_median(rows, 3, 3, 3) != 10.0 ||
        poke_r51_profile_share_median(stage_cycles, operation_cycles, 3) != 50.0 ||
        poke_r51_profile_difference_median(theta_full, theta_core, 3) != 10.0 ||
        poke_r51_profile_disjoint_cycles(100, 30) != 70 ||
        poke_r51_profile_disjoint_cycles(30, 100) != 0 ||
        !poke_r51_profile_accounting_other(100, 73, &other) ||
        other != 27 ||
        poke_r51_profile_accounting_other(100, 101, &other) ||
        poke_r51_profile_scalar_cycles(1, 2, 3, 4) != 10) {
        return 1;
    }

    puts("r51 profile median test: PASS");
    return 0;
}
