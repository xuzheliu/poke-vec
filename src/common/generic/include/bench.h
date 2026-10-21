// SPDX-License-Identifier: Apache-2.0

#ifndef POKE_BENCH_H
#define POKE_BENCH_H

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <inttypes.h>
#include <stdint.h>

#if defined(TARGET_AMD64) || defined(TARGET_X86)
#define BENCH_UNITS "tsc_ticks"
#else
#define BENCH_UNITS "nsec"
#endif
#define print_bench_unit printf("%s\n", BENCH_UNITS);

#define BENCH_WARMUP 8

/* Dump unsorted observations after timing; batch averages retain their divisor. */
static inline void
bench_samples_ex(const char *name, const uint64_t *samples, int count, int inner, int warmup)
{
    static unsigned series;

    if (getenv("POKE_BENCH_RAW") == NULL) {
        return;
    }
    printf("bench_samples name=%s series=%u count=%d inner=%d warmup=%d units=%s values=",
           name, series++, count, inner, warmup, BENCH_UNITS);
    for (int i = 0; i < count; i++) {
        printf("%s%" PRIu64, i ? "," : "", samples[i]);
    }
    printf("\n");
}

static inline void
bench_samples(const char *name, const uint64_t *samples, int count, int inner)
{
    bench_samples_ex(name, samples, count, inner, BENCH_WARMUP);
}

static inline int
bench_cmp(const void *a, const void *b)
{
    const uint64_t x = *(const uint64_t *)a;
    const uint64_t y = *(const uint64_t *)b;
    return (x > y) - (x < y);
}

static inline double
bench_median(uint64_t *samples, int count)
{
    qsort(samples, count, sizeof(*samples), bench_cmp);
    if (count & 1) return (double)samples[count / 2];
    return ((double)samples[count / 2 - 1] + (double)samples[count / 2]) / 2.0;
}

static inline double
bench_mean(const uint64_t *samples, int count)
{
    double sum = 0;
    for (int i = 0; i < count; i++) sum += (double)samples[i];
    return sum / count;
}

#if (defined(TARGET_OS_UNIX) &&                                                                    \
     (defined(TARGET_ARM) || defined(TARGET_ARM64) || defined(TARGET_OTHER))) ||                   \
    defined(TARGET_OTHER)
#include <time.h>
#endif

static inline int64_t
cpucycles(void)
{
#if (defined(TARGET_AMD64) || defined(TARGET_X86))
    unsigned int hi, lo;

    asm volatile("lfence\n\t"
                 "rdtsc"
                 : "=a"(lo), "=d"(hi)
                 :
                 : "memory");
    return ((int64_t)lo) | (((int64_t)hi) << 32);
#elif (defined(TARGET_S390X))
    uint64_t tod;
    asm volatile("stckf %0\n" : "=Q"(tod) : : "cc");
    return (tod * 1000 / 4096);
#else
    struct timespec time;
    clock_gettime(CLOCK_REALTIME, &time);
    return (int64_t)(time.tv_sec * 1e9 + time.tv_nsec);
#endif
}

static inline int
cmpfunc(const void *a, const void *b)
{
    return bench_cmp(a, b);
}

#define BENCH_CODE_1(r)                                                                            \
    cycles = 0;                                                                                    \
    for (i = 0; i < (r); ++i) {                                                                    \
        cycles1 = cpucycles();

#define BENCH_CODE_2(name, csv)                                                                    \
    cycles2 = cpucycles();                                                                         \
    if (i < LIST_SIZE)                                                                             \
        cycles_list[i] = (cycles2 - cycles1);                                                      \
    cycles = cycles + (cycles2 - cycles1);                                                         \
    }                                                                                              \
    qsort(cycles_list, (runs < LIST_SIZE) ? runs : LIST_SIZE, sizeof(uint64_t), cmpfunc);          \
    if (csv)                                                                                       \
        printf("%2" PRId64 ",", cycles_list[(runs < LIST_SIZE) ? runs / 2 : LIST_SIZE / 2]);       \
    else {                                                                                         \
        printf("  %-20s-> median: %2" PRId64 ", average: %2" PRId64 " ",                           \
               name,                                                                               \
               cycles_list[(runs < LIST_SIZE) ? runs / 2 : LIST_SIZE / 2],                         \
               (cycles / runs));                                                                   \
        printf("%s\n", BENCH_UNITS);                                                               \
    }

#endif
