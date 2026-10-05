#include "poke.h"
#include <time.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <rng.h>
#include <bench.h>

#if POWER_OF_2 <= 128
#define POKE_TEST_DEFAULT_LOOPS 100
#elif POWER_OF_2 <= 192
#define POKE_TEST_DEFAULT_LOOPS 50
#else
#define POKE_TEST_DEFAULT_LOOPS 20
#endif

static int
bytes_all_zero(const unsigned char *buf, size_t len)
{
    unsigned char acc = 0;

    for (size_t i = 0; i < len; i++) {
        acc |= buf[i];
    }

    return acc == 0;
}

static int
compare_cycles(const void *a, const void *b)
{
    uint64_t x = *(const uint64_t *)a;
    uint64_t y = *(const uint64_t *)b;

    return (x > y) - (x < y);
}

static double
median_cycles(uint64_t *cycles, int len)
{
    qsort(cycles, len, sizeof(cycles[0]), compare_cycles);

    if (len & 1) {
        return (double)cycles[len / 2];
    }

    return ((double)cycles[len / 2 - 1] + (double)cycles[len / 2]) / 2.0;
}

int
test_poke(int bench_loops)
{
    poke_sk_t sk = {0};
    poke_pk_t pk = {0};
    poke_ct_t ct = {0};
    unsigned char encoded_ct[NWORDS_FIELD * 16 * RADIX / 8] = {0};
    unsigned char m[32] = {0};
    unsigned char dec_m[32] = {0};
    size_t m_len = 0;
    uint64_t cycles1, cycles2;
    uint64_t cycle_runs[3] = {0};

    if (bench_loops <= 0) {
        printf("invalid test loops: %d\n", bench_loops);
        return 1;
    }

    uint64_t keygen_cycles[bench_loops];
    uint64_t encrypt_cycles[bench_loops];
    uint64_t decrypt_cycles[bench_loops];

    for (int i = -BENCH_WARMUP; i < bench_loops; i++) {
        randombytes(m, 32);
        cycles1 = cpucycles();
        if (!keygen(&sk, &pk)) {
            printf("keygen failed at loop %d\n", i);
            return 1;
        }
        cycles2 = cpucycles();
        if (i >= 0) {
            keygen_cycles[i] = cycles2 - cycles1;
            cycle_runs[0] += keygen_cycles[i];
        }

        memset(&ct, 0, sizeof(ct));
        cycles1 = cpucycles();
        if (!encrypt(&ct, &pk, m, 32, NULL, 0)) {
            printf("encrypt failed at loop %d\n", i);
            return 1;
        }
        cycles2 = cpucycles();
        if (i >= 0) {
            encrypt_cycles[i] = cycles2 - cycles1;
            cycle_runs[1] += encrypt_cycles[i];
        }

        if (bytes_all_zero(ct.ct, sizeof(ct.ct))) {
            printf("ciphertext payload is all zero at loop %d\n", i);
            return 1;
        }
        memset(encoded_ct, 0, sizeof(encoded_ct));
        if (!ct_encode(encoded_ct, &ct)) {
            printf("ct_encode failed at loop %d\n", i);
            return 1;
        }
        if (bytes_all_zero(encoded_ct, sizeof(encoded_ct))) {
            printf("encoded ciphertext geometry is all zero at loop %d\n", i);
            return 1;
        }

        cycles1 = cpucycles();
        if (!decrypt(dec_m, &m_len, &ct, &sk)) {
            printf("decrypt failed at loop %d\n", i);
            return 1;
        }
        cycles2 = cpucycles();
        if (i >= 0) {
            decrypt_cycles[i] = cycles2 - cycles1;
            cycle_runs[2] += decrypt_cycles[i];
        }

        if (m_len != sizeof(m)) {
            printf("decrypt length mismatch at loop %d: got %zu\n", i, m_len);
            return 1;
        }
        for (int j = 0; j < sizeof(m); j++) {
            if (m[j] != dec_m[j]) {
                printf("decrypt mismatch at loop %d byte %d\n", i, j);
                return 1;
            }
        }
    }

    printf("benchmark samples=%d warmup=%d\n", bench_loops, BENCH_WARMUP);
    if (getenv("POKE_BENCH_RAW") != NULL) {
        for (int i = 0; i < bench_loops; i++) {
            printf("bench_sample name=keygen index=%d ticks=%" PRIu64 "\n", i, keygen_cycles[i]);
            printf("bench_sample name=encrypt index=%d ticks=%" PRIu64 "\n", i, encrypt_cycles[i]);
            printf("bench_sample name=decrypt index=%d ticks=%" PRIu64 "\n", i, decrypt_cycles[i]);
        }
    }
    printf("test loops : %d\n", bench_loops);
    printf("  keygen takes .................................... %.6f %s\n",
            (double)(cycle_runs[0])/(bench_loops), BENCH_UNITS);
    printf("  encrypt takes .................................... %.6f %s\n",
            (double)(cycle_runs[1])/(bench_loops), BENCH_UNITS);
    printf("  decrypt takes .................................... %.6f %s\n",
            (double)(cycle_runs[2])/(bench_loops), BENCH_UNITS);
    printf("  keygen median ................................... %.6f %s\n",
            median_cycles(keygen_cycles, bench_loops), BENCH_UNITS);
    printf("  encrypt median ................................... %.6f %s\n",
            median_cycles(encrypt_cycles, bench_loops), BENCH_UNITS);
    printf("  decrypt median ................................... %.6f %s\n",
            median_cycles(decrypt_cycles, bench_loops), BENCH_UNITS);

    return 0;
}

int
main(int argc, char* argv[])
{
    int loops = POKE_TEST_DEFAULT_LOOPS;
    if (argc > 1) {
        loops = atoi(argv[1]);
    }
    return test_poke(loops);
}
