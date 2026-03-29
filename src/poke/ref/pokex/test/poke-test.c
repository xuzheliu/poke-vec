#include "poke.h"
#include <time.h>
#include <stdlib.h>
#include <string.h>
#include <rng.h>
#include <bench.h>

int test_poke(int bench_loops) {
    poke_sk_t sk = {0};
    poke_pk_t pk = {0};
    poke_ct_t ct = {0};
    unsigned char m[32] = {0};
    unsigned char dec_m[32] = {0};
    size_t m_len = 0;
    uint64_t cycles1, cycles2;
    uint64_t cycle_runs[3] = {0};

    for(int i = 0; i < bench_loops; i++) {
        randombytes(m, 32);
        cycles1 = cpucycles();
        keygen(&sk, &pk);
        cycles2 = cpucycles();
        cycle_runs[0] += cycles2 - cycles1;
        
        cycles1 = cpucycles();
        encrypt(&ct, &pk, m, 32, NULL, 0);
        cycles2 = cpucycles();
        cycle_runs[1] += cycles2 - cycles1;

        cycles1 = cpucycles();
        decrypt(dec_m, &m_len, &ct, &sk);
        cycles2 = cpucycles();
        cycle_runs[2] += cycles2 - cycles1;

        for (int j = 0; j < sizeof(m); j++) {
            if (m[j] != dec_m[j]) {
                printf("mismatch at loop=%d byte=%d m=0x%02x dec=0x%02x m_len=%zu\n",
                       i,
                       j,
                       (unsigned int)m[j],
                       (unsigned int)dec_m[j],
                       m_len);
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

int main(int argc, char* argv[]) {
    int loops = 10;
    const char* profile_report_path = NULL;
    const char* baseline_out_path = NULL;
    int debug_snapshot = 0;
    
    int i = 1;
    while (i < argc) {
        if (strcmp(argv[i], "--profile-report") == 0) {
            if (i + 1 < argc) {
                profile_report_path = argv[i + 1];
                i += 2;
            } else {
                fprintf(stderr, "Error: --profile-report requires a path argument\n");
                return 1;
            }
        } else if (strcmp(argv[i], "--baseline-out") == 0) {
            if (i + 1 < argc) {
                baseline_out_path = argv[i + 1];
                i += 2;
            } else {
                fprintf(stderr, "Error: --baseline-out requires a path argument\n");
                return 1;
            }
        } else if (strcmp(argv[i], "--debug-snapshot") == 0) {
            debug_snapshot = 1;
            i++;
        } else if (loops == 10 && argv[i][0] != '-') {
            loops = atoi(argv[i]);
            i++;
        } else {
            i++;
        }
    }
    
    if (debug_snapshot && (!profile_report_path || !baseline_out_path)) {
        fprintf(stderr, "Error: --debug-snapshot requires both --profile-report and --baseline-out\n");
        return 1;
    }
    
    (void)profile_report_path;
    (void)baseline_out_path;
    
    return test_poke(loops);
}
