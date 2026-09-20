#include <errno.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#include <poke.h>
#include <rng.h>

int
main(int argc, char **argv)
{
    uint32_t index = 1669;
    if (argc > 2) {
        fprintf(stderr, "usage: %s [case-index]\n", argv[0]);
        return 2;
    }
    if (argc == 2) {
        char *end;
        errno = 0;
        unsigned long value = strtoul(argv[1], &end, 10);
        if (errno != 0 || end == argv[1] || *end != '\0' ||
            argv[1][0] == '-' || value > UINT32_MAX) {
            fprintf(stderr, "invalid case index\n");
            return 2;
        }
        index = (uint32_t)value;
    }

    // Same deterministic seed mapping as the p863 Debug validation sweep.
    unsigned char seed[48];
    for (unsigned j = 0; j < sizeof(seed); j++) {
        seed[j] = (unsigned char)((index >> (8 * (j % 4))) ^ (0x91u + 13u * j));
    }
    printf("case %lu seed=", (unsigned long)index);
    for (unsigned j = 0; j < sizeof(seed); j++) {
        printf("%02x", seed[j]);
    }
    printf("\n");
    fflush(stdout);
    randombytes_init(seed, NULL, 256);

    poke_sk_t sk = { 0 };
    poke_pk_t pk = { 0 };
    int ok = keygen(&sk, &pk);
    printf("case %lu keygen=%d\n", (unsigned long)index, ok);
    return ok ? 0 : 1;
}
