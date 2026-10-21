#ifndef POKE_TEST_BENCH_H
#define POKE_TEST_BENCH_H

#if POWER_OF_2 <= 128
#define PK_BENCH_LOOPS 100
#elif POWER_OF_2 <= 192
#define PK_BENCH_LOOPS 50
#else
#define PK_BENCH_LOOPS 20
#endif

#ifndef POKE_BENCH_IMPL
#define POKE_BENCH_IMPL "unknown"
#endif
#ifndef POKE_BENCH_LEVEL
#define POKE_BENCH_LEVEL "unknown"
#endif

#endif
