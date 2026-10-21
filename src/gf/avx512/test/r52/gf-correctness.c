#include <gmp.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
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
#define TEST_LIMBS FP51_LIMBS
#define TEST_RADIX FP51_RADIX
#define TEST_PACKED_WORDS FP51_PACKED_WORDS
#define TEST_PRIME P51
#define TEST_PRIME2 P51_X2
#define TEST_PRIME4 P51_X4
#endif

#ifndef POKE_TEST_RADIX52
#include "gf-test.h"

/* Exact representatives are checked before any modular reduction or unpacker
 * can hide a dropped signed carry. The scalar oracle uses separate unsigned
 * addition and subtraction, independently of the vector carry schedule. */
static int
fp_sub_check(void)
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

/* Compare the raw Montgomery representative, before scalar conversion can
 * hide a conditional subtraction of p. Exercise all lanes and aliases. */
static int
fp_mont_check(size_t loops)
{
    fp_vec_t a[8], b[8], out[8];
    fp8_t va, vb, vr;
    mpz_t p, radix, inverse, t, u, expected, got;
    int ok = 1;
    static const unsigned multiple[8] = {0, 1, 2, 4, 8, 12, 12, 1};

    memset(&vr, 0, sizeof(vr));
    vr.limb[0] = VSET1(UINT64_C(1) << FP51_RADIX);
    fp_unpack8(out, &vr);
    for (int lane = 0; lane < 8; lane++) {
        if (out[lane][0] != (UINT64_C(1) << FP51_RADIX)) {
            puts("[FAIL] raw extraction discarded a carry bit");
            return 0;
        }
    }

    mpz_inits(p, radix, inverse, t, u, expected, got, NULL);
    mpz_import(p, FP51_LIMBS, -1, sizeof(uint64_t), 0, 64 - FP51_RADIX, P51);
    mpz_set_ui(radix, 1);
    mpz_mul_2exp(radix, radix, FP51_RADIX * FP51_LIMBS);
    mpz_invert(inverse, p, radix);
    for (size_t round = 0; round < loops + 2; round++) {
        for (int lane = 0; lane < 8; lane++) {
            /* Each operand is <=12p, so its product is <=144p^2. */
            for (int operand = 0; operand < 2; operand++) {
                fp_vec_t *x = operand ? &b[lane] : &a[lane];
                if (round) {
                    fp_t value;
                    if (round == 1 && lane == 0) fp_set_zero(&value);
                    else if (round == 1 && lane == 1) fp_set_one(&value);
                    else if (round == 1 && lane == 2) fp_sub(&value, &ZERO, &ONE);
                    else {
                        uint64_t index = round == 1 ? (uint64_t)lane : 8 * (round - 2) + lane;
                        gf_seed(&value, operand ? UINT64_C(0xbf58476d1ce4e5b9) * (index + 3) :
                                                 UINT64_C(0x9e3779b97f4a7c15) * (index + 1));
                    }
                    gf_from64(x, &value);
                    continue;
                }
                mpz_mul_ui(t, p, multiple[(lane + operand) % 8]);
                if (mpz_sgn(t)) mpz_sub_ui(t, t, 1);
                for (int i = 0; i < FP51_LIMBS; i++) {
                    (*x)[i] = mpz_get_ui(t) & FP51_MASK;
                    mpz_fdiv_q_2exp(t, t, FP51_RADIX);
                }
            }
        }
        fp_pack8(&va, a);
        fp_pack8(&vb, b);
        if (round) {
            for (int subtract = 0; subtract < 2; subtract++) {
                for (int alias = 0; alias < 3; alias++) {
                    vr = alias == 2 ? vb : va;
                    const fp8_t *left = alias == 1 ? &vr : &va;
                    const fp8_t *right = alias == 2 ? &vr : &vb;
                    if (subtract) mp_subadd8x1w(&vr, left, right, P51_X2);
                    else mp_add8x1w(&vr, left, right);
                    fp_condsub_8x1w(&vr, &vr, P51_X2);
                    fp_condsub_8x1w(&vr, &vr, P51);
                    fp_unpack8(out, &vr);
                    for (int lane = 0; lane < 8; lane++) {
                        mpz_import(t, FP51_LIMBS, -1, sizeof(uint64_t), 0, 64 - FP51_RADIX, a[lane]);
                        mpz_import(u, FP51_LIMBS, -1, sizeof(uint64_t), 0, 64 - FP51_RADIX, b[lane]);
                        if (subtract) mpz_sub(expected, t, u);
                        else mpz_add(expected, t, u);
                        mpz_mod(expected, expected, p);
                        mpz_import(got, FP51_LIMBS, -1, sizeof(uint64_t), 0, 64 - FP51_RADIX, out[lane]);
                        for (int i = 0; i < FP51_LIMBS; i++) if (out[lane][i] > FP51_MASK) ok = 0;
                        if (mpz_cmp(got, expected)) {
                            printf("[FAIL] canonical finish subtract=%d alias=%d lane=%d\n",
                                   subtract, alias, lane);
                            ok = 0;
                        }
                    }
                }
            }
        }
        for (int square = 0; square < 2; square++) {
            for (int alias = 0; alias < (square ? 2 : 3); alias++) {
                vr = alias == 2 ? vb : va;
                const fp8_t *left = alias == 1 ? &vr : &va;
                const fp8_t *right = square ? left : (alias == 2 ? &vr : &vb);
                fpmul_mont_8x1w(&vr, left, right);
                fp_unpack8(out, &vr);
                for (int lane = 0; lane < 8; lane++) {
                    mpz_import(t, FP51_LIMBS, -1, sizeof(uint64_t), 0,
                               64 - FP51_RADIX, a[lane]);
                    mpz_import(u, FP51_LIMBS, -1, sizeof(uint64_t), 0,
                               64 - FP51_RADIX, square ? a[lane] : b[lane]);
                    mpz_mul(t, t, u);
                    /* REDC(T) = (T + ((-T/p) mod R)*p) / R. */
                    mpz_mul(u, t, inverse);
                    mpz_neg(u, u);
                    mpz_mod(u, u, radix);
                    mpz_mul(expected, u, p);
                    mpz_add(expected, expected, t);
                    mpz_fdiv_q_2exp(expected, expected, FP51_RADIX * FP51_LIMBS);
                    mpz_import(got, FP51_LIMBS, -1, sizeof(uint64_t), 0,
                               64 - FP51_RADIX, out[lane]);
                    for (int i = 0; i < FP51_LIMBS; i++) {
                        if (out[lane][i] > FP51_MASK) ok = 0;
                    }
                    if (mpz_cmp(got, expected)) {
                        printf("[FAIL] raw Montgomery square=%d alias=%d lane=%d\n",
                               square, alias, lane);
                        ok = 0;
                    }
                }
            }
        }
    }
    mpz_clears(p, radix, inverse, t, u, expected, got, NULL);
    return ok;
}

static int
fp_test(int argc, char **argv)
{
    size_t loops = argc > 1 ? (size_t)strtoul(argv[1], NULL, 10) : 32;
    if (!loops) loops = 32;
    int ok = fp_sub_check() && fp_mont_check(loops);
    printf("Fp raw arithmetic and canonical finishes: %s (%zu vectors)\n",
           ok ? "PASS" : "FAIL", loops);
    return !ok;
}

static void
fp_add_p(fp_vec_t x)
{
    __uint128_t carry = 0;

    for (size_t i = 0; i < FP51_LIMBS; i++) {
        carry += (__uint128_t)x[i] + P51[i];
        x[i] = (uint64_t)carry & FP51_MASK;
        carry >>= FP51_RADIX;
    }
}

static void
fp2_lift(fp2_vec_t *x, unsigned count)
{
    for (unsigned i = 0; i < count; i++) {
        fp_add_p(x->re);
        fp_add_p(x->im);
    }
}

static int
fp_range(const fp_vec_t raw, const char *label, int component, unsigned bound)
{
    int ok = 1, below_bound = 0;
    uint64_t limit[FP51_LIMBS], carry = 0;
    for (int i = 0; i < FP51_LIMBS; i++) {
        carry += bound * P51[i];
        limit[i] = carry & FP51_MASK;
        carry >>= FP51_RADIX;
    }

    for (int i = 0; i < FP51_LIMBS; i++) {
        if (raw[i] > FP51_MASK) {
            printf("[FAIL] %s component %d limb %d: exceeds radix-51\n",
                   label, component, i);
            ok = 0;
        }
    }
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        if (raw[i] != limit[i]) {
            below_bound = raw[i] < limit[i];
            break;
        }
    }
    if (!below_bound) {
        printf("[FAIL] %s component %d: outside [0, %up)\n", label, component, bound);
        ok = 0;
    }
    return ok;
}

static int
packed_range(const fp4_t *packed, const char *label, unsigned bound)
{
    uint64_t raw[4][FP51_LIMBS], words[8];
    int ok = 1;

    /* Inspect padding and raw ranges before scalar conversion. */
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        const int hi = i + FP51_PACKED_WORDS;
        _mm512_storeu_si512((void *)words, packed->zmm[i]);
        for (int component = 0; component < 4; component++) {
            raw[component][i] = words[2 * component];
            if (hi < FP51_LIMBS) {
                raw[component][hi] = words[2 * component + 1];
            } else if (words[2 * component + 1] != 0) {
                printf("[FAIL] %s component %d: nonzero padding\n", label, component);
                ok = 0;
            }
        }
    }
    for (int component = 0; component < 4; component++) {
        ok &= fp_range(raw[component], label, component, bound);
    }
    return ok;
}


static int
fp2_case(const fp2_t a64[8], const fp2_t b64[8], const char *label, int lazy)
{
    fp2_t expected;
    fp2_vec_t a[8], b[8], out[8];
    vfp2_t a8, b8, r8;
    fp8_t a4, b4, r4;
    fp4_t a2, b2, r2;
    int ok = 1;

    for (int lane = 0; lane < 8; lane++) {
        gf_from2(&a[lane], &a64[lane]);
        gf_from2(&b[lane], &b64[lane]);
        if (lazy) {
            fp2_lift(&a[lane], (unsigned)lane);
            fp2_lift(&b[lane], (unsigned)(lane + 1));
        }
    }
    gf_pack8(&a8, a); gf_pack8(&b8, b);
    gf_pack4(&a4, a); gf_pack4(&b4, b);
    gf_pack2(&a2, &a[1], &a[0]); gf_pack2(&b2, &b[1], &b[0]);
    for (int op = 0; op < (FP51_LIMBS == 17 ? 5 : 3); op++) {
        if (lazy && (op == 1 || op > 2)) continue;
        for (int layout = 0; layout < 3; layout++) {
            if (layout == 2 && (op == 1 || op > 2)) continue;
            if (layout == 0) {
                r8 = a8;
                if (op == 0) fp2_mul_8x1x1w(&r8, &r8, &b8);
                else if (op == 1) fp2_mul_8x1x1w_2rdc(&r8, &r8, &b8);
                else if (op == 2) fp2_sqr_8x1x1w(&r8, &r8);
#if FP51_LIMBS == 17
                else if (op == 3) fp2_sqr2p_8x1x1w(&r8, &r8);
                else fp2_sqr4p_8x1x1w(&r8, &r8);
#endif
                gf_unpack8(out, &r8);
            } else if (layout == 1) {
                r4 = a4;
                if (op == 0) fp2_mul_4x2x1w(&r4, &r4, &b4);
                else if (op == 1) fp2_mul_4x2x1w_1rdc(&r4, &r4, &b4);
                else if (op == 2) fp2_sqr_4x2x1w(&r4, &r4);
#if FP51_LIMBS == 17
                else if (op == 3) fp2_sqr2p_4x2x1w(&r4, &r4);
                else fp2_sqr4p_4x2x1w(&r4, &r4);
#endif
                gf_unpack4(out, &r4);
            } else {
                r2 = a2;
                if (op == 0) fp2_mul_2x2x2w(&r2, &r2, &b2);
                else fp2_sqr_2x2x2w(&r2, &r2);
                gf_unpack2(&out[1], &out[0], &r2);
            }
            for (int lane = 0; lane < (8 >> layout); lane++) {
                if (op < 2) fp2_mul(&expected, &a64[lane], &b64[lane]);
                else fp2_sqr(&expected, &a64[lane]);
                ok &= gf_check2(&expected, &out[lane], label);
            }
        }
    }
    return ok;
}

int
gf_check(const fp2_t a[8], const fp2_t b[8])
{
    int ok = fp2_case(a, b, "benchmark Fp2 fixture", 0);
    fp2_vec_t av[4], bv[4], out[4];
    fp8_t a8, b8, r8;
    fp4_t a4, b4, r4;
    __m512i product[FP51_PRODUCT_LIMBS], high[FP51_PRODUCT_HIGH_LIMBS];
    fp2_t want;

    /* The Fp rows use the real/imaginary components as independent lanes. */
    for (int lane = 0; lane < 4; lane++) {
        gf_from2(&av[lane], &a[lane]);
        gf_from2(&bv[lane], &b[lane]);
    }
    gf_pack4(&a8, av); gf_pack4(&b8, bv);
    gf_pack2(&a4, &av[1], &av[0]); gf_pack2(&b4, &bv[1], &bv[0]);
    for (int op = 0; op < 3; op++) {
        r8 = a8;
        if (op == 0) fpmul_mont_8x1w(&r8, &r8, &b8);
        else if (op == 1) fpmul_mont_8x1w(&r8, &r8, &r8);
        else {
            fp8_mul_product(product, &a8, &b8);
            fp8_rdc(&r8, product);
        }
        gf_unpack4(out, &r8);
        for (int lane = 0; lane < 4; lane++) {
            fp_mul(&want.re, &a[lane].re, op == 1 ? &a[lane].re : &b[lane].re);
            fp_mul(&want.im, &a[lane].im, op == 1 ? &a[lane].im : &b[lane].im);
            ok &= gf_check2(&want, &out[lane], op == 0 ? "bench Fp8 mul" :
                           op == 1 ? "bench Fp8 self-mul" : "bench Fp8 REDC");
        }
        if (op == 1) continue;
        r4 = a4;
        if (op == 0) fp4_mont_mul(&r4, &r4, &b4);
        else {
            fp4_product_raw(product, high, &a4, &b4);
            for (int i = 0; i < FP51_PRODUCT_HIGH_LIMBS; i++) {
                product[i + 1] = VADD(product[i + 1], high[i]);
            }
            fp4_redc(&r4, product);
        }
        gf_unpack2(&out[1], &out[0], &r4);
        for (int lane = 0; lane < 2; lane++) {
            fp_mul(&want.re, &a[lane].re, &b[lane].re);
            fp_mul(&want.im, &a[lane].im, &b[lane].im);
            ok &= gf_check2(&want, &out[lane], op == 0 ? "bench Fp4 mul" : "bench Fp4 REDC");
        }
    }
    return ok;
}

/* These are raw Montgomery representatives k*p + delta. Derive the scalar
 * oracle from the canonical representative before adding the lazy multiples. */
static void
fp_boundary(fp_vec_t *raw, fp_t *scalar, unsigned multiple, int delta)
{
    if (delta < 0) {
        memcpy(*raw, P51, sizeof(fp_vec_t));
        (*raw)[0] -= (uint64_t)-delta;
        multiple--;
    } else {
        memset(*raw, 0, sizeof(fp_vec_t));
        (*raw)[0] = (uint64_t)delta;
    }
    gf_to64(scalar, raw);
    for (unsigned i = 0; i < multiple; i++) {
        fp_add_p(*raw);
    }
}

#if FP51_LIMBS == 17
static int
packed_contract(const fp2_vec_t input[2])
{
    fp4_t a, result;
    fp2_vec_t output[2];
    mpz_t limit, expected, got;
    int ok = 1;

    mpz_inits(limit, expected, got, NULL);
    mpz_import(limit, FP51_LIMBS, -1, sizeof(uint64_t), 0, 64 - FP51_RADIX, P51_X2);
    gf_pack2(&a, &input[1], &input[0]);
    for (int alias = 0; alias < 2; alias++) {
        result = a;
        fp_condsub_4x2w(&result, alias ? &result : &a, P51_X2);
        ok &= packed_range(&result, "packed-contraction", 2);
        gf_unpack2(&output[1], &output[0], &result);
        for (int lane = 0; lane < 2; lane++) {
            for (int component = 0; component < 2; component++) {
                const uint64_t *raw = component ? input[lane].im : input[lane].re;
                /* The source may contain 52-bit partial carries. */
                mpz_set_ui(expected, 0);
                for (int i = FP51_LIMBS - 1; i >= 0; i--) {
                    mpz_mul_2exp(expected, expected, FP51_RADIX);
                    mpz_add_ui(expected, expected, raw[i]);
                }
                mpz_mod(expected, expected, limit);
                raw = component ? output[lane].im : output[lane].re;
                mpz_import(got, FP51_LIMBS, -1, sizeof(uint64_t), 0, 64 - FP51_RADIX, raw);
                if (mpz_cmp(got, expected)) {
                    printf("[FAIL] packed contraction alias=%d lane=%d component=%d\n", alias, lane, component);
                    ok = 0;
                }
            }
        }
    }
    mpz_clears(limit, expected, got, NULL);
    return ok;
}
#endif

static int
packed_case(const fp2_vec_t input[2][2], const fp2_t scalar[2][2], const char *case_label)
{
    fp2_vec_t output[2];
    fp2_t expected;
    fp4_t packed[2], result;
    char label[120];
    int ok = 1;

    for (int operand = 0; operand < 2; operand++) {
#if FP51_LIMBS == 17
        ok &= packed_contract(input[operand]);
#endif
        gf_pack2(&packed[operand], &input[operand][1], &input[operand][0]);
    }
    for (int alias = 0; alias < 3; alias++) {
        result = packed[alias == 2];
        fp2_mul_2x2x2w(&result, alias == 1 ? &result : &packed[0],
                      alias == 2 ? &result : &packed[1]);
        snprintf(label, sizeof(label), "%s mul-alias-%d", case_label, alias);
        ok &= packed_range(&result, label, FP51_LIMBS == 17 ? 3 : 2);
        gf_unpack2(&output[1], &output[0], &result);
        for (int lane = 0; lane < 2; lane++) {
            fp2_mul(&expected, &scalar[0][lane], &scalar[1][lane]);
            ok &= gf_check2(&expected, &output[lane], label);
        }
    }
    for (int alias = 0; alias < 3; alias++) {
        result = packed[0];
        if (alias == 2) {
            fp2_mul_2x2x2w(&result, &result, &result);
        } else {
            fp2_sqr_2x2x2w(&result, alias ? &result : &packed[0]);
        }
        snprintf(label, sizeof(label), "%s square-alias-%d", case_label, alias);
        ok &= packed_range(&result, label, FP51_LIMBS == 17 ? 3 : 2);
        gf_unpack2(&output[1], &output[0], &result);
        for (int lane = 0; lane < 2; lane++) {
            fp2_sqr(&expected, &scalar[0][lane]);
            ok &= gf_check2(&expected, &output[lane], label);
        }
    }
    return ok;
}

static int
packed_product(void)
{
    static const struct {
        unsigned multiple;
        int delta;
    } cases[][2][4] = {
        /* The low imaginary result naturally exceeds 2p at lvl5. Keep the
         * high Fp2 different to exercise component selection at contraction. */
        {{{4, -5}, {4, -5}, {2, 1}, {2, 1}},
         {{4, -5}, {4, -5}, {2, 1}, {2, 1}}},
        {{{2, 1}, {2, 1}, {4, -5}, {4, -5}},
         {{2, 1}, {2, 1}, {4, -5}, {4, -5}}},
        /* Opposite signs of the unreduced real product, including zero. */
        {{{4, -1}, {0, 0}, {0, 0}, {4, -1}},
         {{4, -1}, {0, 1}, {0, 1}, {4, -1}}},
        /* Distinct components close to 4p exercise both signed reductions. */
        {{{4, -1}, {4, -5}, {4, -5}, {4, -1}},
         {{4, -1}, {4, -5}, {4, -1}, {4, -5}}},
        {{{2, -1}, {2, 1}, {1, -1}, {1, 1}},
         {{2, 1}, {2, -1}, {3, 1}, {3, -1}}},
        {{{0, 0}, {0, 0}, {1, 0}, {3, 0}},
         {{4, -1}, {4, -1}, {2, 0}, {0, 1}}},
    };
    int ok = 1;

    const size_t boundaries = sizeof(cases) / sizeof(cases[0]);
    for (size_t edge = 0; edge < boundaries + 48; edge++) {
        fp2_vec_t input[2][2];
        fp2_t scalar[2][2];
        char label[80];

        if (edge < boundaries) {
            for (int operand = 0; operand < 2; operand++) {
                for (int lane = 0; lane < 2; lane++) {
                    fp_boundary(&input[operand][lane].re, &scalar[operand][lane].re,
                                cases[edge][operand][2 * lane].multiple,
                                cases[edge][operand][2 * lane].delta);
                    fp_boundary(&input[operand][lane].im, &scalar[operand][lane].im,
                                cases[edge][operand][2 * lane + 1].multiple,
                                cases[edge][operand][2 * lane + 1].delta);
                }
            }
        } else {
            unsigned n = (unsigned)(edge - boundaries);
            unsigned re_bias = n / 4 % 4, im_bias = n % 4;
            for (int lane = 0; lane < 2; lane++) {
                fp_set_zero(&scalar[0][lane].re);
                fp_set_one(&scalar[0][lane].im);
                if (n / 16 == 1) fp_sub(&scalar[0][lane].re, &ZERO, &ONE);
                else if (n / 16 == 2) {
                    fp_set_one(&scalar[0][lane].re);
                    fp_set_zero(&scalar[0][lane].im);
                }
                fp2_64to51(&input[0][lane], &scalar[0][lane]);
                for (unsigned k = 0; k < (lane ? im_bias : re_bias); k++) fp_add_p(input[0][lane].re);
                for (unsigned k = 0; k < (lane ? re_bias : im_bias); k++) fp_add_p(input[0][lane].im);
                input[1][lane] = input[0][lane];
                scalar[1][lane] = scalar[0][lane];
            }
        }

        snprintf(label, sizeof(label), "packed-boundary-%zu", edge);
        ok &= packed_case(input, scalar, label);
        if (edge >= boundaries) continue;
        /* Curve carry chains can leave a 52nd bit at the packed block edge
         * or in the first high limb. Move one radix unit back from the next
         * limb; the represented integer and scalar oracle stay unchanged. */
        for (int k = FP51_PACKED_WORDS - 1; k <= FP51_PACKED_WORDS; k++) {
            fp2_vec_t partial[2][2];
            memcpy(partial, input, sizeof(partial));
            for (int operand = 0; operand < 2; operand++) {
                for (int lane = 0; lane < 2; lane++) {
                    fp2_vec_t *x = &partial[operand][lane];
                    if (x->re[k + 1] != 0) {
                        x->re[k] += UINT64_C(1) << FP51_RADIX;
                        x->re[k + 1]--;
                    }
                    if (x->im[k + 1] != 0) {
                        x->im[k] += UINT64_C(1) << FP51_RADIX;
                        x->im[k + 1]--;
                    }
                }
            }
            snprintf(label, sizeof(label), "packed-boundary-%zu-partial-limb-%d", edge, k);
            ok &= packed_case(partial, scalar, label);
        }
    }
    return ok;
}

#if FP51_LIMBS != 17
static int
vector_check(const vfp2_t *v8, const fp8_t *v4,
                    const fp2_t expected[8], const char *label, unsigned re_bound, unsigned im_bound)
{
    fp2_vec_t out;
    uint64_t re[8], im[8], words[8];
    int ok = 1;
    for (int lane = 0; lane < 8; lane++) {
        for (int i = 0; i < FP51_LIMBS; i++) {
            _mm512_storeu_si512(re, v8->re.limb[i]);
            _mm512_storeu_si512(im, v8->im.limb[i]);
            out.re[i] = re[lane]; out.im[i] = im[lane];
        }
        ok &= fp_range(out.re, label, 2 * lane, re_bound);
        ok &= fp_range(out.im, label, 2 * lane + 1, im_bound);
        ok &= gf_check2(&expected[lane], &out, label);
    }
    for (int lane = 0; lane < 4; lane++) {
        for (int i = 0; i < FP51_LIMBS; i++) {
            _mm512_storeu_si512(words, v4->limb[i]);
            out.re[i] = words[2 * lane]; out.im[i] = words[2 * lane + 1];
        }
        ok &= fp_range(out.re, label, 2 * lane, re_bound);
        ok &= fp_range(out.im, label, 2 * lane + 1, im_bound);
        ok &= gf_check2(&expected[lane], &out, label);
    }
    return ok;
}

/* Check the square bias at x=0, y near 12p, and signed
 * products of either sign. Compare all layouts with the scalar oracle. */
static int
fp2_wide(void)
{
    int ok = 1;
    for (unsigned edge = 0; edge < 128 + 72; edge++) {
        fp2_vec_t input[2][8], packed[2][2];
        fp2_t scalar[2][8], expected[8], packed_scalar[2][2];
        vfp2_t a8[2], r8;
        fp8_t a4[2], r4;
        for (int op = 0; op < 2; op++) {
            for (int lane = 0; lane < 8; lane++) {
                unsigned kr = (edge + lane + op) % 13;
                unsigned ki = (3 * edge + 2 * lane + op + 12) % 13;
                int dr = kr == 12 ? -1 : 0, di = ki == 12 ? -5 : 1;
                if (edge >= 128) {
                    unsigned n = edge - 128, k = 2u << (n / 24), e = n % 24;
                    kr = (e + lane) % (k + 1); ki = (3 * e + 2 * lane) % (k + 1);
                    dr = kr == k ? -1 - (int)(e % 7) : (int)(e % 3);
                    di = ki == k ? -1 - (int)((e + lane) % 11) : (int)((e + lane) % 3);
                }
                fp_boundary(&input[op][lane].re, &scalar[op][lane].re, kr, dr);
                fp_boundary(&input[op][lane].im, &scalar[op][lane].im, ki, di);
                if (edge >= 64 && edge < 128) {
                    gf_seed2(&scalar[op][lane], UINT64_C(0x3141592653589793)
                                + 97 * edge + 13 * lane + op);
                    gf_from2(&input[op][lane], &scalar[op][lane]);
                    for (unsigned j = 0; j < kr % 12; j++)
                        fp_add_p(input[op][lane].re);
                    for (unsigned j = 0; j < ki % 12; j++)
                        fp_add_p(input[op][lane].im);
                }
            }
            gf_pack8(&a8[op], input[op]);
            gf_pack4(&a4[op], input[op]);
            for (int lane = 0; lane < 2; lane++) {
                packed[op][lane] = input[op][lane];
                packed_scalar[op][lane] = scalar[op][lane];
                /* Preserve the value while exercising 52-bit partial carries
                 * on either side of the packed low/high boundary. */
                const int limb = FP51_PACKED_WORDS - 1 + (edge & 1);
                uint64_t *parts[] = {packed[op][lane].re, packed[op][lane].im};
                for (int c = 0; c < 2; c++) {
                    if (parts[c][limb + 1]) {
                        parts[c][limb] += UINT64_C(1) << FP51_RADIX;
                        parts[c][limb + 1]--;
                    }
                }
            }
        }
        for (int square = 0; square < 2; square++) {
            for (int lane = 0; lane < 8; lane++) {
                if (square) fp2_sqr(&expected[lane], &scalar[0][lane]);
                else fp2_mul(&expected[lane], &scalar[0][lane], &scalar[1][lane]);
            }
            for (int alias = 0; alias < (square ? 2 : 3); alias++) {
                r8 = a8[alias == 2]; r4 = a4[alias == 2];
                if (square) {
                    fp2_sqr_8x1x1w(&r8, alias ? &r8 : &a8[0]);
                    fp2_sqr_4x2x1w(&r4, alias ? &r4 : &a4[0]);
                } else {
                    fp2_mul_8x1x1w(&r8, alias == 1 ? &r8 : &a8[0], alias == 2 ? &r8 : &a8[1]);
                    fp2_mul_4x2x1w(&r4, alias == 1 ? &r4 : &a4[0], alias == 2 ? &r4 : &a4[1]);
                }
                ok &= vector_check(&r8, &r4, expected, "12p-vector", 2, 2);
            }
        }
        ok &= packed_case(packed, packed_scalar, "12p-packed-partial");

    }
    return ok;
}
#endif


static int
redc_columns(void)
{
    __m512i signed_cols[FP51_PRODUCT_LIMBS], carried[FP51_PRODUCT_LIMBS];
    fp8_t a, b;
    for (int k = FP51_LIMBS; k < FP51_LIMBS + 3; k++) {
        for (int j = 0; j < FP51_PRODUCT_LIMBS; j++) signed_cols[j] = carried[j] = VZERO;
        /* B^(k+1)-B^k: positive integer, with a negative high column. */
        signed_cols[k] = VSET1(-1); signed_cols[k + 1] = VSET1(1);
        carried[k] = VSET1(FP51_MASK);
        fp8_rdc(&a, signed_cols); fp8_rdc(&b, carried);
        if (memcmp(&a, &b, sizeof a)) {
            printf("nonnegative REDC signed column failed at %d\n", k);
            return 0;
        }
    }
    return 1;
}

#if FP51_LIMBS == 17
/* The independent integer oracle catches an unintended conditional reduction,
 * a wrong square bias, signed-product loss, or an alias overwrite. Keep the
 * raw representative so later formula tests can exercise values above 2p. */
static int
fp2_outputs(size_t rounds)
{
    static const unsigned bounds[][2] = {{4, 4}, {8, 2}, {6, 4}, {12, 2},
                                         {2, 2}, {4, 4}, {8, 8}, {4, 4},
                                         {6, 2}, {6, 3}, {4, 3}, {2, 4}, {2, 6}};
    mpz_t p, radix, inverse, ar, ai, br, bi, t, u, expected, got, limit;
    int ok = 1;

    mpz_inits(p, radix, inverse, ar, ai, br, bi, t, u, expected, got, limit, NULL);
    mpz_import(p, FP51_LIMBS, -1, sizeof(uint64_t), 0, 64 - FP51_RADIX, P51);
    mpz_set_ui(radix, 1);
    mpz_mul_2exp(radix, radix, FP51_RADIX * FP51_LIMBS);
    mpz_invert(inverse, p, radix);
    /* Keep every component combination; only the random tail follows rounds. */
    static const unsigned mul_k[] = {0, 0, 1, 1, 1, 2, 2, 3, 3, 4, 4};
    static const int mul_d[] = {0, 1, -1, 0, 1, -1, 0, -1, 0, -5, -1};
    static const unsigned sqr_k[] = {0, 0, 1, 1, 1, 2, 2, 4, 4, 4, 6, 8, 8};
    static const int sqr_d[] = {0, 1, -1, 0, 1, -1, 0, -1, 0, 1, 0, -2, -1};
    gmp_randstate_t random;
    gmp_randinit_mt(random);
    const char *seed = getenv("POKE_TEST_SEED");
    gmp_randseed_ui(random, seed ? strtoul(seed, NULL, 0) : 0x51a52);
    for (unsigned operation = 0; operation < sizeof(bounds) / sizeof(bounds[0]); operation++) {
        const unsigned k = bounds[operation][0];
        const int square = operation >= 4 && operation < 7;
        const int comparison = operation == 7;
        const unsigned samples = operation == 0 || comparison ? 11 * 11 * 11 * 11 :
                                 operation == 6 ? 13 * 13 : 0;
        const unsigned batches = (samples + 3) / 4 + (operation >= 9 ? 4 : 0);
        const size_t regular = 32 + batches + rounds;
        const unsigned extra = square ? 24 : operation == 1 || operation == 2 ||
                                       operation == 3 || operation >= 11 ? 32 : 0;
        for (size_t edge = 0; edge < regular + extra; edge++) {
            const int ranged = edge >= regular;
            const unsigned e = ranged ? (unsigned)(edge - regular) : 0;
            fp2_vec_t input[2][8], packed[2][2], output[8];
            fp_t ignored;
            vfp2_t a8[2], r8;
            fp8_t a4[2], r4;
            fp4_t a2[2], r2;
            for (int operand = 0; operand < 2; operand++) {
                for (int lane = 0; lane < 8; lane++) {
                    unsigned cap = bounds[operation][operand];
                    unsigned kr = edge ? (edge + lane + operand) % (cap + 1) : cap;
                    unsigned ki = edge ? (3 * edge + 2 * lane + operand) % (cap + 1) : cap;
                    int dr = kr ? -5 : 0, di = ki ? -5 : 0;
                    if (ranged && square) {
                        kr = (e + lane) % (cap + 1); ki = (3 * e + 2 * lane) % (cap + 1);
                        dr = kr == cap ? -1 - (int)(e % 7) : (int)(e % 3);
                        di = ki == cap ? -1 - (int)((e + lane) % 11) : (int)((e + lane) % 3);
                    } else if (ranged) {
                        kr = (e + lane + operand) % (cap + 1);
                        ki = (3 * e + lane + 2 * operand) % (cap + 1);
                        dr = kr == cap ? -5 : 0; di = ki == cap ? -1 : 1;
                    }
                    fp_boundary(&input[operand][lane].re, &ignored, kr, dr);
                    fp_boundary(&input[operand][lane].im, &ignored, ki, di);
                    if (!ranged && edge >= 32) {
                        unsigned sample = (unsigned)((edge - 32) * 4 + lane);
                        for (int component = 0; component < 2; component++) {
                            uint64_t *raw = component ? input[operand][lane].im : input[operand][lane].re;
                            if (sample < samples) {
                                unsigned index = sample;
                                unsigned base = square ? 13 : 11;
                                unsigned part = square ? (unsigned)component : (unsigned)(2 * operand + component);
                                for (unsigned i = 0; i < part; i++) index /= base;
                                index %= base;
                                unsigned multiple = square ? sqr_k[index] : mul_k[index];
                                int delta = square ? sqr_d[index] : mul_d[index];
                                mpz_mul_ui(t, p, multiple);
                                if (delta < 0) mpz_sub_ui(t, t, -delta);
                                else mpz_add_ui(t, t, delta);
                            } else if (operation >= 9 && edge < 36) {
                                mpz_mul_ui(t, p, cap);
                                mpz_sub_ui(t, t, 2 + (edge - 32) + 17 * lane +
                                                   100 * operand + 211 * component);
                            } else if (square) {
                                mpz_mul_ui(limit, p, cap);
                                mpz_urandomm(t, random, limit);
                            } else {
                                mpz_urandomm(t, random, p);
                                mpz_addmul_ui(t, p, cap - 1);
                            }
                            for (int i = 0; i < FP51_LIMBS; i++) {
                                raw[i] = mpz_get_ui(t) & FP51_MASK;
                                mpz_fdiv_q_2exp(t, t, FP51_RADIX);
                            }
                        }
                    }
                }
                gf_pack8(&a8[operand], input[operand]);
                gf_pack4(&a4[operand], input[operand]);
                memcpy(packed[operand], input[operand], sizeof(packed[operand]));
                if (ranged && !square) {
                    const int limb = FP51_PACKED_WORDS - 1 + (e & 1);
                    for (int lane = 0; lane < 2; lane++) {
                        uint64_t *part[] = {packed[operand][lane].re, packed[operand][lane].im};
                        for (int c = 0; c < 2; c++) {
                            if (part[c][limb + 1]) {
                                part[c][limb] += UINT64_C(1) << FP51_RADIX;
                                part[c][limb + 1]--;
                            }
                        }
                    }
                }
                gf_pack2(&a2[operand], &packed[operand][1], &packed[operand][0]);
            }
            for (int layout = 0; layout < 3; layout++) {
                if (layout == 2 && ((square && k != 4) || comparison || (!ranged && edge >= 32))) continue;
                for (int alias = 0; alias < (square ? 2 : 3); alias++) {
                    r8 = a8[alias == 2]; r4 = a4[alias == 2]; r2 = a2[alias == 2];
                    if (layout == 0) {
                        if (square) {
                            if (k == 2) fp2_sqr2p_8x1x1w(&r8, alias ? &r8 : &a8[0]);
                            if (k == 4) fp2_sqr4p_8x1x1w(&r8, alias ? &r8 : &a8[0]);
                            if (k == 8) fp2_sqr_8x1x1w(&r8, alias ? &r8 : &a8[0]);
                        } else if (comparison) {
                            fp2_mul_8x1x1w_2rdc(&r8, alias == 1 ? &r8 : &a8[0], alias == 2 ? &r8 : &a8[1]);
                        } else {
                            fp2_mul_8x1x1w(&r8, alias == 1 ? &r8 : &a8[0], alias == 2 ? &r8 : &a8[1]);
                        }
                        gf_unpack8(output, &r8);
                    } else if (layout == 1) {
                        if (square) {
                            if (k == 2) fp2_sqr2p_4x2x1w(&r4, alias ? &r4 : &a4[0]);
                            if (k == 4) fp2_sqr4p_4x2x1w(&r4, alias ? &r4 : &a4[0]);
                            if (k == 8) fp2_sqr_4x2x1w(&r4, alias ? &r4 : &a4[0]);
                        } else if (comparison) {
                            fp2_mul_4x2x1w_1rdc(&r4, alias == 1 ? &r4 : &a4[0], alias == 2 ? &r4 : &a4[1]);
                        } else {
                            fp2_mul_4x2x1w(&r4, alias == 1 ? &r4 : &a4[0], alias == 2 ? &r4 : &a4[1]);
                        }
                        gf_unpack4(output, &r4);
                    } else {
                        if (square) fp2_sqr_2x2x2w(&r2, alias ? &r2 : &a2[0]);
                        else fp2_mul_2x2x2w(&r2, alias == 1 ? &r2 : &a2[0], alias == 2 ? &r2 : &a2[1]);
                        for (int i = 0; i < FP51_PACKED_WORDS; i++) {
                            uint64_t words[8];
                            _mm512_storeu_si512(words, r2.zmm[i]);
                            for (int component = 0; component < 4; component++) {
                                uint64_t *raw = component & 1 ? output[component / 2].im : output[component / 2].re;
                                raw[i] = words[2 * component];
                                if (i + FP51_PACKED_WORDS < FP51_LIMBS) raw[i + FP51_PACKED_WORDS] = words[2 * component + 1];
                                else if (words[2 * component + 1]) ok = 0;
                            }
                        }
                    }
                    for (int lane = 0; lane < (8 >> layout); lane++) {
                        mpz_import(ar, FP51_LIMBS, -1, sizeof(uint64_t), 0, 64 - FP51_RADIX, input[0][lane].re);
                        mpz_import(ai, FP51_LIMBS, -1, sizeof(uint64_t), 0, 64 - FP51_RADIX, input[0][lane].im);
                        mpz_import(br, FP51_LIMBS, -1, sizeof(uint64_t), 0, 64 - FP51_RADIX, input[1][lane].re);
                        mpz_import(bi, FP51_LIMBS, -1, sizeof(uint64_t), 0, 64 - FP51_RADIX, input[1][lane].im);
                        for (int component = 0; component < 2; component++) {
                            const uint64_t *raw = component ? output[lane].im : output[lane].re;
                            if (square && component) {
                                mpz_mul(t, ar, ai); mpz_mul_ui(t, t, 2);
                            } else if (square) {
                                mpz_add(t, ar, ai); mpz_sub(u, ar, ai);
                                mpz_addmul_ui(u, p, k); mpz_mul(t, t, u);
                            } else if (component) {
                                mpz_mul(t, ar, bi); mpz_addmul(t, ai, br);
                            } else {
                                mpz_mul(t, ar, br); mpz_submul(t, ai, bi);
                                if (mpz_sgn(t) < 0) mpz_addmul(t, p, radix);
                            }
                            mpz_mul(u, t, inverse); mpz_neg(u, u); mpz_mod(u, u, radix);
                            mpz_mul(expected, u, p); mpz_add(expected, expected, t);
                            mpz_fdiv_q_2exp(expected, expected, FP51_RADIX * FP51_LIMBS);
                            mpz_import(got, FP51_LIMBS, -1, sizeof(uint64_t), 0, 64 - FP51_RADIX, raw);
                            unsigned bound = square ? (k == 8 ? (component ? 6 : 7) : k == 4 ? 3 : 2) :
                                             component && bounds[operation][0] * bounds[operation][1] > 12 ? 3 : 2;
                            mpz_mul_ui(limit, p, bound);
                            for (int i = 0; i < FP51_LIMBS; i++) if (raw[i] > FP51_MASK) ok = 0;
                            if (mpz_cmp(got, expected) || mpz_cmp(got, limit) >= 0) {
                                printf("[FAIL] natural REDC operation=%u edge=%zu layout=%d alias=%d lane=%d component=%d\n",
                                       operation, edge, layout, alias, lane, component);
                                ok = 0;
                                goto done;
                            }
                        }
                    }
                    if (edge >= 32) continue;
                    /* Consume the wide result directly: S8->M2 and M->M2
                     * must naturally return below 2p without an intervening
                     * contraction. Compare against an integer field oracle. */
                    fp2_vec_t first[8], factor[8];
                    memcpy(first, output, sizeof(first));
                    for (int lane = 0; lane < 8; lane++) {
                        fp_boundary(&factor[lane].re, &ignored, 2, -5);
                        fp_boundary(&factor[lane].im, &ignored, 2, -1);
                    }
                    if (layout == 0) {
                        gf_pack8(&a8[1], factor);
                        fp2_mul_8x1x1w(&r8, &r8, &a8[1]);
                        gf_unpack8(output, &r8);
                    } else if (layout == 1) {
                        gf_pack4(&a4[1], factor);
                        fp2_mul_4x2x1w(&r4, &r4, &a4[1]);
                        gf_unpack4(output, &r4);
                    } else {
                        gf_pack2(&a2[1], &factor[1], &factor[0]);
                        fp2_mul_2x2x2w(&r2, &r2, &a2[1]);
                        ok &= packed_range(&r2, "natural-chain", 2);
                        gf_unpack2(&output[1], &output[0], &r2);
                    }
                    for (int lane = 0; lane < (8 >> layout); lane++) {
                        mpz_import(ar, FP51_LIMBS, -1, sizeof(uint64_t), 0, 64 - FP51_RADIX, first[lane].re);
                        mpz_import(ai, FP51_LIMBS, -1, sizeof(uint64_t), 0, 64 - FP51_RADIX, first[lane].im);
                        mpz_mul_ui(br, p, 2); mpz_sub_ui(br, br, 5);
                        mpz_mul_ui(bi, p, 2); mpz_sub_ui(bi, bi, 1);
                        for (int component = 0; component < 2; component++) {
                            const uint64_t *raw = component ? output[lane].im : output[lane].re;
                            if (component) { mpz_mul(t, ar, bi); mpz_addmul(t, ai, br); }
                            else { mpz_mul(t, ar, br); mpz_submul(t, ai, bi); }
                            mpz_invert(u, radix, p); mpz_mul(expected, t, u); mpz_mod(expected, expected, p);
                            mpz_import(got, FP51_LIMBS, -1, sizeof(uint64_t), 0, 64 - FP51_RADIX, raw);
                            ok &= fp_range(raw, "natural-chain", component, 2);
                            mpz_mod(got, got, p);
                            if (mpz_cmp(got, expected)) {
                                printf("[FAIL] natural chain operation=%u layout=%d lane=%d component=%d\n",
                                       operation, layout, lane, component);
                                ok = 0;
                            }
                        }
                    }
                    /* Restore the original right operand before the next
                     * alias case. The factor above is local to the consumer. */
                    gf_pack8(&a8[1], input[1]);
                    gf_pack4(&a4[1], input[1]);
                    gf_pack2(&a2[1], &packed[1][1], &packed[1][0]);
                }
            }
        }
    }
done:
    gmp_randclear(random);
    mpz_clears(p, radix, inverse, ar, ai, br, bi, t, u, expected, got, limit, NULL);
    return ok;
}
#endif

static int
fp2_test(int argc, char **argv)
{
    size_t loops = 32;
    size_t mismatches = !redc_columns();
    fp2_t a[8], b[8];

    mismatches += !packed_product();
#if FP51_LIMBS != 17
    mismatches += !fp2_wide();
#endif

    if (argc > 1) {
        loops = (size_t)strtoul(argv[1], NULL, 10);
        if (loops == 0) {
            loops = 32;
        }
    }

#if FP51_LIMBS == 17
    if (!fp2_outputs(loops)) return 1;
#endif

    for (size_t i = 0; i < loops; i++) {
        char label[80];
        for (int lane = 0; lane < 8; lane++) {
            gf_seed2(&a[lane], 0x243f6a8885a308d3ULL + i * 17 + lane);
            gf_seed2(&b[lane], 0x13198a2e03707344ULL + i * 19 + lane);
        }
        /* The ASM boundary must consume lazy residues and unpropagated
         * radix-51 carries without changing their Montgomery value. */
        fp2_vec_t packed;
        fp2_t restored;
        fp2_64to51(&packed, &a[0]);
        fp2_lift(&packed, 7);
        if (packed.re[1] != 0) {
            packed.re[0] += UINT64_C(1) << FP51_RADIX;
            packed.re[1]--;
        }
        if (packed.im[1] != 0) {
            packed.im[0] += UINT64_C(1) << FP51_RADIX;
            packed.im[1]--;
        }
        fp2_51to64(&restored, &packed);
        if (!fp2_is_equal(&restored, &a[0])) {
            printf("ASM conversion boundary mismatch at %zu\n", i);
            mismatches++;
        }
        snprintf(label, sizeof(label), "fp2 deterministic-%zu", i);
        mismatches += !fp2_case(a, b, label, 0);
        snprintf(label, sizeof(label), "dirty-fp2 deterministic-%zu", i);
        mismatches += !fp2_case(a, b, label, 1);
    }

    if (mismatches != 0) {
        printf("fp2_vec_vec_scalar mismatch count: %zu\n", mismatches);
        return 1;
    }
    printf("fp2_vec_vec_scalar: all checks passed (%zu deterministic vectors)\n", loops);
    return 0;
}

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

static int
sparse_test(void)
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

#ifdef POKE_TEST_RADIX52
#include "curve.h"

static int
gf_equal52(const fp52_t *a, const fp_t *want)
{
    fp_t got;
    for (int i = 0; i < FP52_LIMBS; i++) {
        if ((*a)[i] > FP52_MASK) return 0;
    }
    mp_52to64(&got, a);
    return fp_is_equal(&got, want);
}

int
gf_check(const fp2_t a[8], const fp2_t b[8])
{
    fp52_t ar[8], ai[8], br[8], bi[8], out[8], small[4];
    fp2_52t result[8];
    fp8_52 a8, b8, r8;
    fp4_52 a4, b4, r4;
    vfp2_t av, bv, rv;
    fp_t want;
    fp2_t want2;
    __m512i product[19];
    int ok = 1;

    for (int i = 0; i < 8; i++) {
        mp_64to52(&ar[i], &a[i].re);
        mp_64to52(&ai[i], &a[i].im);
        mp_64to52(&br[i], &b[i].re);
        mp_64to52(&bi[i], &b[i].im);
    }
    fp8_pack_8elements(&a8, ar);
    fp8_pack_8elements(&b8, br);
    fp4_pack_4elements(&a4, ar);
    fp4_pack_4elements(&b4, br);

    /* Match the benchmark's in-place Fp multiplication/squaring and fixed REDC input. */
    for (int op = 0; op < 4; op++) {
        r8 = a8;
        if (op == 0) fpmul_mont_8x1w(&r8, &r8, &b8);
        else if (op == 1) {
            fp8_mul_product(product, &a8, &b8);
            fp8_rdc(&r8, product);
        } else if (op == 2) fpmul_mont_8x1w(&r8, &r8, &r8);
        else fp8_montgomery_sqr(&r8, &r8);
        fp8_unpack_8elements(out, &r8);
        for (int i = 0; i < 8; i++) {
            if (op < 2) fp_mul(&want, &a[i].re, &b[i].re);
            else fp_sqr(&want, &a[i].re);
            ok &= gf_equal52(&out[i], &want);
        }
        if (op == 2) continue;
        r4 = a4;
        if (op == 0) fp4_mont_mul(&r4, &r4, &b4);
        else if (op == 1) {
            fp4_mul_product(product, &a4, &b4);
            fp4_rdc(&r4, product);
        } else fp4_montgomery_sqr(&r4, &r4);
        fp4_unpack_4elements(out, &r4);
        for (int i = 0; i < 4; i++) {
            if (op < 2) fp_mul(&want, &a[i].re, &b[i].re);
            else fp_sqr(&want, &a[i].re);
            ok &= gf_equal52(&out[i], &want);
        }
    }

    fp8_pack_8elements(&av.re, ar);
    fp8_pack_8elements(&av.im, ai);
    fp8_pack_8elements(&bv.re, br);
    fp8_pack_8elements(&bv.im, bi);
    for (int layout = 0; layout < 4; layout++) {
        int lanes = layout == 0 ? 8 : layout == 1 ? 4 : 2;
        if (layout == 1 || layout == 2) {
            for (int i = 0; i < FP52_LIMBS; i++) {
                if (layout == 1) {
                    /* Four Fp2 values: input 0 occupies lanes 6/7. */
                    a8.limb[i] = VSET(ai[0][i], ar[0][i], ai[1][i], ar[1][i],
                                     ai[2][i], ar[2][i], ai[3][i], ar[3][i]);
                    b8.limb[i] = VSET(bi[0][i], br[0][i], bi[1][i], br[1][i],
                                     bi[2][i], br[2][i], bi[3][i], br[3][i]);
                } else {
                    /* Two sparse Fp2 values: real/imaginary lanes 0/2 and 4/6. */
                    a8.limb[i] = VSET(0, ai[1][i], 0, ar[1][i], 0, ai[0][i], 0, ar[0][i]);
                    b8.limb[i] = VSET(0, bi[1][i], 0, br[1][i], 0, bi[0][i], 0, br[0][i]);
                }
            }
        } else if (layout == 3) {
            memcpy(small[0], ar[0], sizeof(fp52_t));
            memcpy(small[1], ai[0], sizeof(fp52_t));
            memcpy(small[2], ar[1], sizeof(fp52_t));
            memcpy(small[3], ai[1], sizeof(fp52_t));
            fp4_pack_4elements(&a4, small);
            memcpy(small[0], br[0], sizeof(fp52_t));
            memcpy(small[1], bi[0], sizeof(fp52_t));
            memcpy(small[2], br[1], sizeof(fp52_t));
            memcpy(small[3], bi[1], sizeof(fp52_t));
            fp4_pack_4elements(&b4, small);
        }
        for (int op = 0; op < 3; op++) {
            if (op == 1 && layout >= 2) continue;
            if (layout == 0) {
                rv = av;
                if (op == 0) fp2_mul_8x1x1w(&rv, &rv, &bv);
                else if (op == 1) fp2_mul_8x1x1w_2rdc(&rv, &rv, &bv);
                else fp2_sqr_8x1x1w(&rv, &rv);
                fp8_unpack_8elements(out, &rv.re);
                for (int i = 0; i < 8; i++) memcpy(result[i].re, out[i], sizeof(fp52_t));
                fp8_unpack_8elements(out, &rv.im);
                for (int i = 0; i < 8; i++) memcpy(result[i].im, out[i], sizeof(fp52_t));
            } else if (layout == 1 || layout == 2) {
                r8 = a8;
                if (layout == 1) {
                    if (op == 0) fp2_mul_4x2x1w(&r8, &r8, &b8);
                    else if (op == 1) fp2_mul_4x2x1w_1rdc(&r8, &r8, &b8);
                    else fp2_sqr_4x2x1w(&r8, &r8);
                } else {
                    if (op == 0) fp2_mul_2x4x1w(&r8, &r8, &b8);
                    else fp2_sqr_2x4x1w(&r8, &r8);
                }
                for (int i = 0; i < FP52_LIMBS; i++) {
                    uint64_t words[8];
                    _mm512_storeu_si512(words, r8.limb[i]);
                    for (int lane = 0; lane < lanes; lane++) {
                        int re = layout == 1 ? 6 - 2 * lane : 4 * lane;
                        int im = re + (layout == 1 ? 1 : 2);
                        result[lane].re[i] = words[re];
                        result[lane].im[i] = words[im];
                    }
                }
            } else {
                r4 = a4;
                if (op == 0) fp2_mul_2x2x2w(&r4, &r4, &b4);
                else fp2_sqr_2x2x2w(&r4, &r4);
                fp4_unpack_4elements(out, &r4);
                for (int i = 0; i < 2; i++) {
                    memcpy(result[i].re, out[2 * i], sizeof(fp52_t));
                    memcpy(result[i].im, out[2 * i + 1], sizeof(fp52_t));
                }
            }
            for (int lane = 0; lane < lanes; lane++) {
                if (op < 2) fp2_mul(&want2, &a[lane], &b[lane]);
                else fp2_sqr(&want2, &a[lane]);
                if (!gf_equal52(&result[lane].re, &want2.re) ||
                    !gf_equal52(&result[lane].im, &want2.im)) {
                    printf("[FAIL] RADIX-52 benchmark fixture layout=%d op=%d lane=%d\n",
                           layout, op, lane);
                    ok = 0;
                }
            }
        }
    }
    if (!ok) printf("[FAIL] RADIX-52 benchmark fixture arithmetic\n");
    return ok;
}
#endif

#ifdef POKE_TEST_RADIX52
/* Raw Montgomery integers: compare against GMP before any scalar conversion
 * can hide an overflowing limb or an output outside [0,2p). */
static int
fp2_test(int argc, char **argv)
{
    const unsigned multiple[] = {0, 0, 1, 1, 1, 2, 2, 4, 4, 4, 6, 8, 8};
    const int delta[] = {0, 1, -1, 0, 1, -1, 0, -1, 0, 1, 0, -2, -1};
    const unsigned edges = sizeof(multiple) / sizeof(multiple[0]);
    mpz_t p, limit, rinv, input[8][2], want, tmp, got;
    uint64_t state = UINT64_C(0x618f09dc2473ab51);
    unsigned rounds = argc > 1 ? (unsigned)strtoul(argv[1], NULL, 10) : 32;
    const unsigned boundary_rounds = (edges * edges + 7) / 8;
    if (rounds < boundary_rounds) rounds = boundary_rounds;
    int ok = 1;

    fp2_t a64[8], b64[8];
    for (int lane = 0; lane < 8; lane++) {
        fp_set_small(&a64[lane].re, 17 + lane);
        fp_set_small(&a64[lane].im, 31 + 3 * lane);
        fp_set_small(&b64[lane].re, 43 + 5 * lane);
        fp_set_small(&b64[lane].im, 59 + 7 * lane);
    }
    if (!gf_check(a64, b64)) return 1;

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

    for (unsigned round = 0; round < rounds && ok; round++) {
        uint64_t words[2][FP52_LIMBS][8], result[2][FP52_LIMBS][8];
        vfp2_t a, out, alias;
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
                    mpz_fdiv_q_2exp(tmp, tmp, FP52_RADIX);
                }
            }
        }
        for (int limb = 0; limb < FP52_LIMBS; limb++) {
            a.re.limb[limb] = _mm512_loadu_si512(words[0][limb]);
            a.im.limb[limb] = _mm512_loadu_si512(words[1][limb]);
        }
        fp2_sqr_8x1x1w(&out, &a);
        alias = a;
        fp2_sqr_8x1x1w(&alias, &alias);
        ok = memcmp(&out, &alias, sizeof(out)) == 0;
        for (int limb = 0; limb < FP52_LIMBS; limb++) {
            _mm512_storeu_si512(result[0][limb], out.re.limb[limb]);
            _mm512_storeu_si512(result[1][limb], out.im.limb[limb]);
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
                    mpz_mul_2exp(got, got, FP52_RADIX);
                    mpz_add_ui(got, got, word);
                }
                mpz_mul_ui(tmp, p, 2);
                ok &= mpz_cmp(got, tmp) < 0;
                mpz_mod(got, got, p);
                ok &= mpz_cmp(got, want) == 0;
            }
        }
        /* Run both four-lane halves so every boundary pair reaches both layouts. */
        for (int half = 0; half < 2 && ok; half++) {
            fp8_52 packed, out4, alias4;
            uint64_t lanes[8];
            for (int limb = 0; limb < FP52_LIMBS; limb++) {
                for (int lane = 0; lane < 4; lane++) {
                    lanes[2 * lane] = words[0][limb][4 * half + lane];
                    lanes[2 * lane + 1] = words[1][limb][4 * half + lane];
                }
                packed.limb[limb] = _mm512_loadu_si512(lanes);
            }
            fp2_sqr_4x2x1w(&out4, &packed);
            alias4 = packed;
            fp2_sqr_4x2x1w(&alias4, &alias4);
            ok &= memcmp(&out4, &alias4, sizeof(out4)) == 0;
            for (int limb = 0; limb < FP52_LIMBS; limb++) {
                _mm512_storeu_si512(lanes, out4.limb[limb]);
                for (int lane = 0; lane < 4; lane++) {
                    ok &= lanes[2 * lane] == result[0][limb][4 * half + lane];
                    ok &= lanes[2 * lane + 1] == result[1][limb][4 * half + lane];
                }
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
    if (ok) {
        printf("RADIX-52 square: %u boundary pairs and %u random samples per layout passed\n",
               edges * edges, 8 * rounds - edges * edges);
    }
    return !ok;
}
#endif

#ifndef GF_BENCH_CHECK
int
main(int argc, char **argv)
{
    const char *selected = NULL;
    int failed = 0, found = 0;
    char *count = "32";
    if (argc > 1) {
        if (argc < 3 || strcmp(argv[1], "--case")) return 2;
        selected = argv[2];
        if (argc > 4) return 2;
        if (argc == 4) {
            char *end;
            unsigned long loops = strtoul(argv[3], &end, 10);
            if (end == argv[3] || *end || !loops || loops > UINT_MAX) return 2;
            count = argv[3];
        }
    }
#ifndef POKE_TEST_RADIX52
    if (!selected || !strcmp(selected, "fp")) {
        char *args[] = { "fp", count, NULL };
        failed |= fp_test(2, args); found = 1;
    }
#endif
    if (!selected || !strcmp(selected, "fp2")) {
        char *args[] = { "fp2", count, NULL };
        failed |= fp2_test(2, args); found = 1;
    }
    if (!selected || !strcmp(selected, "sparse")) {
        failed |= sparse_test(); found = 1;
    }
    if (!found) fprintf(stderr, "unknown field test: %s\n", selected);
    return found ? !!failed : 2;
}

#endif
