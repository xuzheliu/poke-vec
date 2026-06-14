#include "poke.h"
#include <time.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <rng.h>
#include <bench.h>

static int
bytes_all_zero(const unsigned char *buf, size_t len)
{
    unsigned char acc = 0;

    for (size_t i = 0; i < len; i++) {
        acc |= buf[i];
    }

    return acc == 0;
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

    for (int i = 0; i < bench_loops; i++) {
        randombytes(m, 32);
        cycles1 = cpucycles();
        if (!keygen(&sk, &pk)) {
            printf("keygen failed at loop %d\n", i);
            return 1;
        }
        cycles2 = cpucycles();
        cycle_runs[0] += cycles2 - cycles1;

        memset(&ct, 0, sizeof(ct));
        cycles1 = cpucycles();
        if (!encrypt(&ct, &pk, m, 32, NULL, 0)) {
            printf("encrypt failed at loop %d\n", i);
            return 1;
        }
        cycles2 = cpucycles();
        cycle_runs[1] += cycles2 - cycles1;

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
        cycle_runs[2] += cycles2 - cycles1;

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

    printf("test loops : %d\n", bench_loops);
    printf("  keygen takes .................................... %.6f %s\n",
            (double)(cycle_runs[0])/(bench_loops), BENCH_UNITS);
    printf("  encrypt takes .................................... %.6f %s\n",
            (double)(cycle_runs[1])/(bench_loops), BENCH_UNITS);
    printf("  decrypt takes .................................... %.6f %s\n",
            (double)(cycle_runs[2])/(bench_loops), BENCH_UNITS);

    return 0;
}

int
main(int argc, char* argv[])
{
    int loops = 10;
    if (argc > 1) {
        loops = atoi(argv[1]);
    }
    return test_poke(loops);
}
