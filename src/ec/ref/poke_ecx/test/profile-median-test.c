#include <poke_ref_profile.h>

#include <stdint.h>
#include <stdio.h>

static int
expect_median(const char *name, const uint64_t *samples, size_t count, double expected)
{
    const double got = poke_ref_profile_median(samples, count);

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
    const uint64_t disjoint_rows[] = {
        10, 0, 0,
        0, 10, 0,
        0, 0, 10
    };
    const uint64_t stage_cycles[] = { 1, 2, 100 };
    const uint64_t operation_cycles[] = { 2, 100, 101 };

    if (!expect_median("odd", odd, 5, 5.0) ||
        !expect_median("even", even, 4, 5.0) ||
        !expect_median("one", one, 1, 11.0) ||
        poke_ref_profile_row_sum_median(disjoint_rows, 3, 3, 3) != 10.0 ||
        poke_ref_profile_share_median(stage_cycles, operation_cycles, 3) != 50.0) {
        return 1;
    }

    printf("profile median test: PASS\n");
    return 0;
}
