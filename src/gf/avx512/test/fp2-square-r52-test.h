#ifndef POKE_FP2_SQUARE_R52_TEST_H
#define POKE_FP2_SQUARE_R52_TEST_H

#include <fp2_vec.h>
#include <gmp.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

/* Raw Montgomery integers: compare against GMP before any scalar conversion
 * can hide an overflowing limb or an output outside [0,2p). */
static int
check_fp2_square_r52_range(void)
{
    const unsigned multiple[] = {0, 0, 1, 1, 1, 2, 2, 4, 4, 4, 6, 8, 8};
    const int delta[] = {0, 1, -1, 0, 1, -1, 0, -1, 0, 1, 0, -2, -1};
    const unsigned edges = sizeof(multiple) / sizeof(multiple[0]);
    mpz_t p, limit, rinv, input[8][2], want, tmp, got;
    uint64_t state = UINT64_C(0x618f09dc2473ab51);
    int ok = 1;

    mpz_inits(p, limit, rinv, want, tmp, got, NULL);
    for (int limb = FP52_LIMBS - 1; limb >= 0; limb--) {
        mpz_mul_2exp(p, p, FP52_RADIX);
        mpz_add_ui(p, p, P52[limb]);
    }
    mpz_mul_ui(limit, p, 8);
    mpz_set_ui(rinv, 1);
    mpz_mul_2exp(rinv, rinv, FP52_RADIX * FP52_LIMBS);
    mpz_invert(rinv, rinv, p);
    for (int lane = 0; lane < 8; lane++) {
        mpz_inits(input[lane][0], input[lane][1], NULL);
    }

    for (unsigned round = 0; round < 4096 && ok; round++) {
        uint64_t words[2][FP52_LIMBS][8], result[2][FP52_LIMBS][8];
        uint64_t packed[FP52_LIMBS][8], result4[FP52_LIMBS][8];
        vfp2_t a, out, alias;
        fp8_52 a4, out4, alias4;
        for (int lane = 0; lane < 8; lane++) {
            const unsigned sample = 8 * round + lane;
            for (int part = 0; part < 2; part++) {
                if (sample < edges * edges) {
                    unsigned edge = part ? sample % edges : sample / edges;
                    mpz_mul_ui(tmp, p, multiple[edge]);
                    if (delta[edge] < 0) {
                        mpz_sub_ui(tmp, tmp, -delta[edge]);
                    } else {
                        mpz_add_ui(tmp, tmp, delta[edge]);
                    }
                } else {
                    mpz_set_ui(tmp, 0);
                    for (int limb = 0; limb < FP52_LIMBS; limb++) {
                        state ^= state << 13;
                        state ^= state >> 7;
                        state ^= state << 17;
                        mpz_mul_2exp(tmp, tmp, FP52_RADIX);
                        mpz_add_ui(tmp, tmp, state & FP52_MASK);
                    }
                    mpz_mod(tmp, tmp, limit);
                }
                mpz_set(input[lane][part], tmp);
                for (int limb = 0; limb < FP52_LIMBS; limb++) {
                    words[part][limb][lane] = mpz_get_ui(tmp) & FP52_MASK;
                    if (lane < 4) {
                        packed[limb][2 * lane + part] = words[part][limb][lane];
                    }
                    mpz_fdiv_q_2exp(tmp, tmp, FP52_RADIX);
                }
            }
        }
        for (int limb = 0; limb < FP52_LIMBS; limb++) {
            a.re.limb[limb] = _mm512_loadu_si512(words[0][limb]);
            a.im.limb[limb] = _mm512_loadu_si512(words[1][limb]);
            a4.limb[limb] = _mm512_loadu_si512(packed[limb]);
        }
        fp2_sqr_8x1x1w(&out, &a);
        alias = a;
        fp2_sqr_8x1x1w(&alias, &alias);
        fp2_sqr_4x2x1w(&out4, &a4);
        alias4 = a4;
        fp2_sqr_4x2x1w(&alias4, &alias4);
        ok = memcmp(&out, &alias, sizeof(out)) == 0 &&
             memcmp(&out4, &alias4, sizeof(out4)) == 0;
        for (int limb = 0; limb < FP52_LIMBS; limb++) {
            _mm512_storeu_si512(result[0][limb], out.re.limb[limb]);
            _mm512_storeu_si512(result[1][limb], out.im.limb[limb]);
            _mm512_storeu_si512(result4[limb], out4.limb[limb]);
        }
        for (int lane = 0; lane < 8 && ok; lane++) {
            for (int part = 0; part < 2; part++) {
                if (part) {
                    mpz_mul(want, input[lane][0], input[lane][1]);
                    mpz_mul_ui(want, want, 2);
                } else {
                    mpz_mul(want, input[lane][0], input[lane][0]);
                    mpz_mul(tmp, input[lane][1], input[lane][1]);
                    mpz_sub(want, want, tmp);
                }
                mpz_mul(want, want, rinv);
                mpz_mod(want, want, p);
                mpz_set_ui(got, 0);
                for (int limb = FP52_LIMBS - 1; limb >= 0; limb--) {
                    uint64_t word = result[part][limb][lane];
                    ok &= word <= FP52_MASK;
                    if (lane < 4) {
                        ok &= word == result4[limb][2 * lane + part];
                    }
                    mpz_mul_2exp(got, got, FP52_RADIX);
                    mpz_add_ui(got, got, word);
                }
                mpz_mul_ui(tmp, p, 2);
                ok &= mpz_cmp(got, tmp) < 0;
                mpz_mod(got, got, p);
                ok &= mpz_cmp(got, want) == 0;
            }
        }
        if (!ok) {
            printf("RADIX-52 square GMP/range/alias mismatch round=%u\n", round);
        }
    }
    for (int lane = 0; lane < 8; lane++) {
        mpz_clears(input[lane][0], input[lane][1], NULL);
    }
    mpz_clears(p, limit, rinv, want, tmp, got, NULL);
    return ok;
}
#endif
