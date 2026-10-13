#ifndef POKE_TEST_BIASED_SUB_H
#define POKE_TEST_BIASED_SUB_H

/* Exact representatives are checked before any modular reduction or unpacker
 * can hide a dropped signed carry. The scalar oracle uses separate unsigned
 * addition and subtraction, independently of the vector carry schedule. */
static int
test_biased_sub_carries(void)
{
    uint64_t state = UINT64_C(0xc9401d03f925837a);
    const uint64_t *biases[] = {P51_X2, P51_X4, P51_X8};
    for (int bias_index = 0; bias_index < 3; bias_index++) {
        const uint64_t *bias = biases[bias_index];
        for (int sample = 0; sample < 256; sample++) {
            fp8_t a, b, result;
            uint64_t av[FP51_LIMBS][8], bv[FP51_LIMBS][8];
            uint64_t expected[FP51_LIMBS][8];
            for (int lane = 0; lane < 8; lane++) {
                for (int i = 0; i < FP51_LIMBS; i++) {
                    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
                    av[i][lane] = state & FP51_MASK;
                    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
                    bv[i][lane] = state & FP51_MASK;
                }
                av[FP51_LIMBS - 1][lane] %= bias[FP51_LIMBS - 1];
                bv[FP51_LIMBS - 1][lane] %= bias[FP51_LIMBS - 1];
                if (sample < 4) {
                    for (int i = 0; i < FP51_LIMBS; i++) {
                        av[i][lane] = sample & 1 ? bias[i] - (i == 0) : 0;
                        bv[i][lane] = lane & 1 ? P51[i] : bias[i] - (i == 0);
                    }
                    if (sample & 2) {
                        for (int i = 0; i < FP51_LIMBS; i++) {
                            const uint64_t t = av[i][lane];
                            av[i][lane] = bv[i][lane]; bv[i][lane] = t;
                        }
                    }
                }
                uint64_t carry = 0, borrow = 0;
                for (int i = 0; i < FP51_LIMBS; i++) {
                    const uint64_t sum = av[i][lane] + bias[i] + carry;
                    expected[i][lane] = sum & FP51_MASK;
                    carry = sum >> FP51_RADIX;
                }
                for (int i = 0; i < FP51_LIMBS; i++) {
                    const uint64_t sub = bv[i][lane] + borrow;
                    const uint64_t word = expected[i][lane];
                    expected[i][lane] = (word - sub) & FP51_MASK;
                    borrow = word < sub;
                }
            }
            for (int i = 0; i < FP51_LIMBS; i++) {
                a.limb[i] = _mm512_loadu_si512(av[i]);
                b.limb[i] = _mm512_loadu_si512(bv[i]);
            }
            for (int alias = 0; alias < 4; alias++) {
                result = alias == 2 ? b : a;
                const fp8_t *left = alias == 1 || alias == 3 ? &result : &a;
                const fp8_t *right = alias == 2 || alias == 3 ? &result : &b;
                if (bias_index == 0) {
                    mp_subadd8x1w(&result, left, right, P51_X2);
                } else {
                    mp_subadd8x1w(&result, left, right, bias);
                }
                for (int i = 0; i < FP51_LIMBS; i++) {
                    uint64_t words[8];
                    _mm512_storeu_si512(words, result.limb[i]);
                    for (int lane = 0; lane < 8; lane++) {
                        const uint64_t want = alias == 3 ? bias[i] : expected[i][lane];
                        if (words[lane] != want) {
                            printf("[FAIL] biased subtraction bias=%d sample=%d alias=%d limb=%d lane=%d\n",
                                   2 << bias_index, sample, alias, i, lane);
                            return 0;
                        }
                    }
                }
            }
        }
    }
    return 1;
}
#endif
