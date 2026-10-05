#include <fp2.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <x86intrin.h>

/* Pin externally. These are serialized TSC ticks, not core-clock cycles. */
int
main(int argc, char **argv)
{
    unsigned int aux;
    unsigned long loops = argc > 1 ? strtoul(argv[1], NULL, 10) : 20000;
    fp_t a, b;
    fp2_t x, y;
    if (!loops)
        return 1;
    fp_set_small(&a, 1234567);
    fp_set_small(&b, 7654321);
    fp_set_small(&x.re, 12345); fp_set_small(&x.im, 67890);
    fp_set_small(&y.re, 54321); fp_set_small(&y.im, 9876);
    const char *names[] = { "fp_mul", "fp_sqr", "fp2_mul", "fp2_sqr" };
    for (int op = 0; op < 4; op++) {
        for (unsigned long i = 0; i < 1000; i++) {
            switch (op) {
            case 0: fp_mul(&a, &a, &b); break;
            case 1: fp_sqr(&a, &a); break;
            case 2: fp2_mul(&x, &x, &y); break;
            case 3: fp2_sqr(&x, &x); break;
            }
        }
        _mm_lfence();
        uint64_t start = __rdtsc();
        _mm_lfence();
        switch (op) {
        case 0: for (unsigned long i = 0; i < loops; i++) fp_mul(&a, &a, &b); break;
        case 1: for (unsigned long i = 0; i < loops; i++) fp_sqr(&a, &a); break;
        case 2: for (unsigned long i = 0; i < loops; i++) fp2_mul(&x, &x, &y); break;
        case 3: for (unsigned long i = 0; i < loops; i++) fp2_sqr(&x, &x); break;
        }
        uint64_t end = __rdtscp(&aux);
        _mm_lfence();
        printf("%s %.3f TSC_ticks/call\n", names[op], (double)(end - start) / loops);
    }
    /* Consume the results even in builds using link-time optimization. */
    printf("checksum %016" PRIx64 "\n", a[0] ^ x.re[0] ^ x.im[0]);
    return 0;
}
