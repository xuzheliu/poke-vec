#include <gmp.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#ifdef POKE_TEST_RADIX52
#include "fp431_vec.h"
typedef fp8_52 fp8_t;
typedef fp4_52 fp4_t;
#define TEST_LIMBS FP52_LIMBS
#define TEST_RADIX FP52_RADIX
#define TEST_PACKED_WORDS 5
#define TEST_PRIME P52
#define TEST_PRIME2 P52_X2
#define TEST_PRIME4 P52_X4
#else
#include "fpx.h"
#define TEST_LIMBS FP51_LIMBS
#define TEST_RADIX FP51_RADIX
#define TEST_PACKED_WORDS FP51_PACKED_WORDS
#define TEST_PRIME P51
#define TEST_PRIME2 P51_X2
#define TEST_PRIME4 P51_X4
#endif

/* The integer REDC oracle retains the representative, so a hidden mod-2p
 * finish cannot pass merely by producing the same field element. */
static void
redc(mpz_t r, const mpz_t a, const mpz_t b, const mpz_t p,
     const mpz_t radix, const mpz_t inverse)
{
    mpz_t product, q;
    mpz_inits(product, q, NULL);
    mpz_mul(product, a, b);
    mpz_mul(q, product, inverse);
    mpz_neg(q, q);
    mpz_mod(q, q, radix);
    mpz_mul(q, q, p);
    mpz_add(r, product, q);
    mpz_divexact(r, r, radix);
    mpz_clears(product, q, NULL);
}

int
main(void)
{
    static const unsigned bounds[][3] = {{4, 4, 0}, {8, 2, 0}, {6, 4, 0}, {12, 2, 0},
                                         {2, 2, 1}, {4, 4, 1},
#if defined(POKE_TEST_RADIX52) || FP51_LIMBS != 17
                                         {12, 12, 0}, {8, 8, 1}, {12, 12, 1},
#endif
    };
    mpz_t p, radix, inverse, limit, got, expected[4], input[2][4], product[4];
    gmp_randstate_t random;
    int ok = 1;

    mpz_inits(p, radix, inverse, limit, got, NULL);
    for (int j = 0; j < 4; j++) {
        mpz_inits(expected[j], input[0][j], input[1][j], product[j], NULL);
    }
    gmp_randinit_default(random);
    gmp_randseed_ui(random, 0x51a52);
    mpz_import(p, TEST_LIMBS, -1, sizeof(uint64_t), 0, 64 - TEST_RADIX, TEST_PRIME);
    mpz_set_ui(radix, 1);
    mpz_mul_2exp(radix, radix, TEST_RADIX * TEST_LIMBS);
    mpz_invert(inverse, p, radix);

    for (unsigned operation = 0; operation < sizeof(bounds) / sizeof(bounds[0]) && ok; operation++) {
        const int square = bounds[operation][2];
        for (unsigned edge = 0; edge < 64 && ok; edge++) {
            fp8_t a[2], result;
            uint64_t raw[2][4][TEST_LIMBS], words[8];
            for (int operand = 0; operand < 2; operand++) {
                const unsigned cap = bounds[operation][operand];
                mpz_mul_ui(limit, p, cap);
                for (int component = 0; component < 4; component++) {
                    if (edge < 16) {
                        unsigned k = edge ? (edge + component + operand) % (cap + 1) : cap;
                        mpz_mul_ui(input[operand][component], p, k);
                        if (k) mpz_sub_ui(input[operand][component], input[operand][component], 1 + edge % 5);
                    } else {
                        mpz_urandomm(input[operand][component], random, limit);
                    }
                    memset(raw[operand][component], 0, sizeof(raw[operand][component]));
                    mpz_export(raw[operand][component], NULL, -1, sizeof(uint64_t),
                               0, 64 - TEST_RADIX, input[operand][component]);
                }
                for (int limb = 0; limb < TEST_LIMBS; limb++) {
                    for (int component = 0; component < 4; component++) {
                        words[2 * component] = raw[operand][component][limb];
                        words[2 * component + 1] = edge & 1 ? TEST_PRIME2[limb] : 0;
                    }
                    a[operand].limb[limb] = _mm512_loadu_si512((void *)words);
                }
            }
            for (int lane = 0; lane < 2; lane++) {
                const int re = 2 * lane, im = re + 1, b = square ? 0 : 1;
                redc(product[0], input[0][re], input[b][re], p, radix, inverse);
                redc(product[1], input[0][im], input[b][im], p, radix, inverse);
                redc(product[2], input[0][re], input[b][im], p, radix, inverse);
                redc(product[3], input[0][im], input[b][re], p, radix, inverse);
                mpz_sub(expected[re], product[0], product[1]);
                mpz_addmul_ui(expected[re], p, 2);
                mpz_add(expected[im], product[2], product[3]);
            }
            for (int alias = 0; alias < 3 && ok; alias++) {
                result = a[alias == 2];
                if (square) {
                    result = a[0];
                    if (alias == 2) fp2_mul_2x4x1w(&result, &result, &result);
                    else fp2_sqr_2x4x1w(&result, alias ? &result : &a[0]);
                } else {
                    fp2_mul_2x4x1w(&result, alias == 1 ? &result : &a[0],
                                  alias == 2 ? &result : &a[1]);
                }
                for (int limb = 0; limb < TEST_LIMBS; limb++) {
                    _mm512_storeu_si512((void *)words, result.limb[limb]);
                    for (int component = 0; component < 4; component++) {
                        raw[0][component][limb] = words[2 * component];
                        if (words[2 * component] >> TEST_RADIX || words[2 * component + 1]) ok = 0;
                    }
                }
                mpz_mul_ui(limit, p, 4);
                for (int component = 0; component < 4; component++) {
                    mpz_import(got, TEST_LIMBS, -1, sizeof(uint64_t), 0, 64 - TEST_RADIX, raw[0][component]);
                    if (mpz_cmp(got, expected[component]) || mpz_cmp(got, limit) >= 0) ok = 0;
                }
                if (!ok) printf("[FAIL] sparse raw finish: operation=%u edge=%u alias=%d\n", operation, edge, alias);
            }
            if (!square && ok) {
                fp4_t packed[2], packed_result;
                for (int operand = 0; operand < 2; operand++) {
                    for (int component = 0; component < 4; component++) {
                        memset(raw[operand][component], 0, sizeof(raw[operand][component]));
                        mpz_export(raw[operand][component], NULL, -1, sizeof(uint64_t),
                                   0, 64 - TEST_RADIX, input[operand][component]);
                    }
                    for (int limb = 0; limb < TEST_PACKED_WORDS; limb++) {
                        for (int component = 0; component < 4; component++) {
                            words[2 * component] = raw[operand][component][limb];
                            words[2 * component + 1] = limb + TEST_PACKED_WORDS < TEST_LIMBS
                                ? raw[operand][component][limb + TEST_PACKED_WORDS] : 0;
                        }
                        packed[operand].zmm[limb] = _mm512_loadu_si512((void *)words);
                    }
                }
                for (int lane = 0; lane < 2; lane++) {
                    const int re = 2 * lane, im = re + 1;
                    mpz_mul(product[0], input[0][re], input[1][re]);
                    mpz_submul(product[0], input[0][im], input[1][im]);
                    if (mpz_sgn(product[0]) < 0) mpz_addmul(product[0], p, radix);
                    mpz_mul(product[1], input[0][re], input[1][im]);
                    mpz_addmul(product[1], input[0][im], input[1][re]);
                    mpz_set_ui(limit, 1);
                    redc(expected[re], product[0], limit, p, radix, inverse);
                    redc(expected[im], product[1], limit, p, radix, inverse);
                }
                for (int alias = 0; alias < 3 && ok; alias++) {
                    packed_result = packed[alias == 2];
                    fp2_mul_2x2x2w(&packed_result, alias == 1 ? &packed_result : &packed[0],
                                  alias == 2 ? &packed_result : &packed[1]);
                    for (int limb = 0; limb < TEST_PACKED_WORDS; limb++) {
                        _mm512_storeu_si512((void *)words, packed_result.zmm[limb]);
                        for (int component = 0; component < 4; component++) {
                            raw[0][component][limb] = words[2 * component];
                            if (limb + TEST_PACKED_WORDS < TEST_LIMBS) {
                                raw[0][component][limb + TEST_PACKED_WORDS] = words[2 * component + 1];
                            } else if (words[2 * component + 1]) ok = 0;
                            if (words[2 * component] >> TEST_RADIX || words[2 * component + 1] >> TEST_RADIX) ok = 0;
                        }
                    }
                    for (int component = 0; component < 4; component++) {
                        mpz_import(got, TEST_LIMBS, -1, sizeof(uint64_t), 0, 64 - TEST_RADIX, raw[0][component]);
                        mpz_mul_ui(limit, p, (TEST_LIMBS == 17 && (component & 1)) ? 3 : 2);
                        if (mpz_cmp(got, expected[component]) || mpz_cmp(got, limit) >= 0) ok = 0;
                    }
                    if (!ok) printf("[FAIL] packed product: operation=%u edge=%u alias=%d\n", operation, edge, alias);
                }
            }
        }
    }

    /* These integer operations serve both 4x2 and sparse callers. Exercise
     * every lane, carry/borrow direction, and output alias before reduction. */
    for (unsigned edge = 0; edge < 32 && ok; edge++) {
        fp8_t a, b, result;
        uint64_t raw[2][TEST_LIMBS], words[8];
        for (int operand = 0; operand < 2; operand++) {
            mpz_mul_ui(input[operand][0], p, 4);
            mpz_sub_ui(input[operand][0], input[operand][0], 1 + edge + operand);
            if ((edge + operand) & 1) mpz_set_ui(input[operand][0], edge + operand);
            memset(raw[operand], 0, sizeof(raw[operand]));
            mpz_export(raw[operand], NULL, -1, sizeof(uint64_t), 0, 64 - TEST_RADIX, input[operand][0]);
        }
        for (int limb = 0; limb < TEST_LIMBS; limb++) {
            a.limb[limb] = VSET1(raw[0][limb]); b.limb[limb] = VSET1(raw[1][limb]);
        }
        for (int subtract = 0; subtract < 2; subtract++) {
            if (subtract) {
                mpz_sub(expected[0], input[0][0], input[1][0]);
                mpz_addmul_ui(expected[0], p, 4);
            } else mpz_add(expected[0], input[0][0], input[1][0]);
            for (int alias = 0; alias < 3; alias++) {
                result = alias == 2 ? b : a;
                if (subtract) mp_subadd8x1w(&result, alias == 1 ? &result : &a,
                                            alias == 2 ? &result : &b, TEST_PRIME4);
                else mp_add8x1w(&result, alias == 1 ? &result : &a, alias == 2 ? &result : &b);
                for (int lane = 0; lane < 8; lane++) {
                    for (int limb = 0; limb < TEST_LIMBS; limb++) {
                        _mm512_storeu_si512((void *)words, result.limb[limb]);
                        raw[0][limb] = words[lane];
                        if (words[lane] >> TEST_RADIX) ok = 0;
                    }
                    mpz_import(got, TEST_LIMBS, -1, sizeof(uint64_t), 0, 64 - TEST_RADIX, raw[0]);
                    if (mpz_cmp(got, expected[0])) ok = 0;
                }
                if (!ok) printf("[FAIL] integer linear: subtract=%d edge=%u alias=%d\n", subtract, edge, alias);
            }
        }
    }
    for (int j = 0; j < 4; j++) mpz_clears(expected[j], input[0][j], input[1][j], product[j], NULL);
    mpz_clears(p, radix, inverse, limit, got, NULL);
    gmp_randclear(random);
    if (ok) puts("Fp2 raw representatives, bounds, carries, padding and aliases passed");
    return !ok;
}
