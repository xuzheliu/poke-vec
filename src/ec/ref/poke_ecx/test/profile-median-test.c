#include <poke_ref_profile.h>

#include <stdint.h>
#include <stdio.h>

int poke_ref_profile_accounting_other(uint64_t total,
                                      uint64_t covered,
                                      uint64_t *other);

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
    const uint64_t odd_rounds[] = { 50, 10, 30, 20, 40 };
    const uint64_t even_rounds[] = { 40, 10, 30, 20 };
    const uint64_t tied_rounds[] = { 20, 10, 20, 30 };
    const uint64_t keygen_rounds[] = { 40, 10, 30, 20 };
    const uint64_t encrypt_rounds[] = { 10, 40, 20, 30 };
    const uint64_t decrypt_rounds[] = { 30, 20, 10, 40 };
    const uint64_t *const operation_rounds[POKE_REF_PROFILE_OP_COUNT] = {
        keygen_rounds,
        encrypt_rounds,
        decrypt_rounds
    };
    const size_t operation_counts[POKE_REF_PROFILE_OP_COUNT] = { 4, 4, 4 };
    uint64_t hundred_rounds[100];
    uint64_t other = 0;
    size_t selected_operations[POKE_REF_PROFILE_OP_COUNT];

    for (size_t i = 0; i < 100; i++) {
        hundred_rounds[i] = 100 - i;
    }

    if (!expect_median("odd", odd, 5, 5.0) ||
        !expect_median("even", even, 4, 5.0) ||
        !expect_median("one", one, 1, 11.0) ||
        poke_ref_profile_lower_median_index(odd_rounds, 5) != 2 ||
        poke_ref_profile_lower_median_index(even_rounds, 4) != 3 ||
        poke_ref_profile_lower_median_index(tied_rounds, 4) != 0 ||
        poke_ref_profile_lower_median_index(hundred_rounds, 100) != 50 ||
        poke_ref_profile_lower_median_index(NULL, 0) != SIZE_MAX ||
        !poke_ref_profile_select_operation_medians(operation_rounds,
                                                   operation_counts,
                                                   selected_operations) ||
        selected_operations[POKE_REF_PROFILE_OP_KEYGEN] != 3 ||
        selected_operations[POKE_REF_PROFILE_OP_ENCRYPT] != 2 ||
        selected_operations[POKE_REF_PROFILE_OP_DECRYPT] != 1 ||
        poke_ref_profile_row_sum_median(disjoint_rows, 3, 3, 3) != 10.0 ||
        poke_ref_profile_share_median(stage_cycles, operation_cycles, 3) != 50.0 ||
        !poke_ref_profile_accounting_other(100, 73, &other) ||
        other != 27 ||
        poke_ref_profile_accounting_other(100, 101, &other)) {
        return 1;
    }

    printf("profile median test: PASS\n");
    return 0;
}
