#include "poke.h"
#include "poke-bench.h"
#include <bench.h>
#include <rng.h>
#include <inttypes.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int
bytes_zero(const unsigned char *buf, size_t len)
{
    unsigned char acc = 0;

    for (size_t i = 0; i < len; i++) {
        acc |= buf[i];
    }

    return acc == 0;
}

int
main(int argc, char **argv)
{
    int bench_loops = PK_BENCH_LOOPS;
    if (argc > 1) {
        bench_loops = atoi(argv[1]);
    }

    poke_sk_t sk = {0};
    poke_pk_t pk = {0};
    poke_ct_t ct = {0};
    unsigned char encoded_ct[NWORDS_FIELD * 16 * RADIX / 8] = {0};
    unsigned char m[32] = {0};
    unsigned char dec_m[32] = {0};
    size_t m_len = 0;
    uint64_t cycles1, cycles2;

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
        }

        if (bytes_zero(ct.ct, sizeof(ct.ct))) {
            printf("ciphertext payload is all zero at loop %d\n", i);
            return 1;
        }
        memset(encoded_ct, 0, sizeof(encoded_ct));
        if (!ct_encode(encoded_ct, &ct)) {
            printf("ct_encode failed at loop %d\n", i);
            return 1;
        }
        if (bytes_zero(encoded_ct, sizeof(encoded_ct))) {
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

    printf("benchmark case=warmup impl=%s level=%s samples=%d warmup=%d "
           "statistic=mean,median unit=%s\n",
           POKE_BENCH_IMPL, POKE_BENCH_LEVEL, bench_loops, BENCH_WARMUP, BENCH_UNITS);
    bench_samples("keygen", keygen_cycles, bench_loops, 1);
    bench_samples("encrypt", encrypt_cycles, bench_loops, 1);
    bench_samples("decrypt", decrypt_cycles, bench_loops, 1);
    printf("test loops : %d\n", bench_loops);
    printf("  keygen takes .................................... %.6f %s\n",
            bench_mean(keygen_cycles, bench_loops), BENCH_UNITS);
    printf("  encrypt takes .................................... %.6f %s\n",
            bench_mean(encrypt_cycles, bench_loops), BENCH_UNITS);
    printf("  decrypt takes .................................... %.6f %s\n",
            bench_mean(decrypt_cycles, bench_loops), BENCH_UNITS);
    printf("  keygen median ................................... %.6f %s\n",
            bench_median(keygen_cycles, bench_loops), BENCH_UNITS);
    printf("  encrypt median ................................... %.6f %s\n",
            bench_median(encrypt_cycles, bench_loops), BENCH_UNITS);
    printf("  decrypt median ................................... %.6f %s\n",
            bench_median(decrypt_cycles, bench_loops), BENCH_UNITS);

    return 0;
}

