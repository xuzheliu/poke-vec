#ifndef POKE_R51_PROFILE_STATS_H
#define POKE_R51_PROFILE_STATS_H

#include <stddef.h>
#include <stdint.h>

double poke_r51_profile_median(const uint64_t *samples, size_t count);
double poke_r51_profile_row_sum_median(const uint64_t *samples,
                                       size_t rows,
                                       size_t columns,
                                       size_t stride);

#endif
