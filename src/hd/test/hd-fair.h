#ifndef POKE_HD_FAIR_H
#define POKE_HD_FAIR_H

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>

/* Native x86 TSC ticks, not core cycles. The fences bracket execution;
 * memory clobbers also prevent the compiler moving work past the clock. */
static inline uint64_t
hd_fair_clock(void)
{
    uint32_t lo, hi;
    __asm__ volatile("lfence\n\trdtsc\n\tlfence"
                     : "=a"(lo), "=d"(hi) : : "memory");
    return ((uint64_t)hi << 32) | lo;
}

#define HD_FAIR_BEGIN() hd_fair_clock()
#define HD_FAIR_END(start) (hd_fair_clock() - (start))
/* Observe every output byte, without instructions or volatile sink traffic.
 * The clobber prevents repeated calls on identical inputs being hoisted. */
#define HD_FAIR_KEEP(object) __asm__ volatile("" : : "m"(object) : "memory")

static inline void
hd_fair_row(const char *name, const char *backend, const char *frame,
            const char *cache, const char *fixture, int sample,
            const char *order, uint64_t ticks, int reps, int outputs)
{
    printf("{\"kind\":\"hd_sample\",\"level\":%d,\"case\":\"%s\","
           "\"backend\":\"%s\",\"frame\":\"%s\",\"cache\":\"%s\","
           "\"fixture\":\"%s\",\"sample\":%d,\"order\":\"%s\","
           "\"ticks\":%" PRIu64 ",\"reps\":%d,\"outputs\":%d,"
           "\"unit\":\"tsc_ticks\"}\n",
           HD_FAIR_LEVEL, name, backend, frame, cache, fixture,
           sample, order, ticks, reps, outputs);
}

#endif
