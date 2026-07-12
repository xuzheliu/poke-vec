#ifndef POKE_R51_PROFILE_STATS_H
#define POKE_R51_PROFILE_STATS_H

#include <stddef.h>
#include <stdint.h>

size_t poke_r51_profile_lower_median_index(const uint64_t *samples, size_t count);
double poke_r51_profile_median(const uint64_t *samples, size_t count);
double poke_r51_profile_share_median(const uint64_t *numerators,
                                     const uint64_t *denominators,
                                     size_t count);
double poke_r51_profile_difference_median(const uint64_t *totals,
                                          const uint64_t *nested,
                                          size_t count);
uint64_t poke_r51_profile_disjoint_cycles(uint64_t total, uint64_t nested);
int poke_r51_profile_accounting_other(uint64_t total,
                                      uint64_t covered,
                                      uint64_t *other);
uint64_t poke_r51_profile_scalar_cycles(uint64_t xmul_2x4,
                                        uint64_t xmul_4x,
                                        uint64_t xmul_8x,
                                        uint64_t ladder3pt_2x);
double poke_r51_profile_row_sum_median(const uint64_t *samples,
                                       size_t rows,
                                       size_t columns,
                                       size_t stride);

#endif
