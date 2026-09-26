#include "test_radix51_common.h"
#include "fpx.h"

#include <stdlib.h>

static void
fp2_mul_ref(fp2_t *out, const fp2_t *a, const fp2_t *b)
{
    fp2_mul(out, a, b);
}

static void
fp2_sqr_ref(fp2_t *out, const fp2_t *a)
{
    fp2_sqr(out, a);
}

static void
fp51_add_p_inplace(fp_vec_t x)
{
    __uint128_t carry = 0;

    for (size_t i = 0; i < FP51_LIMBS; i++) {
        carry += (__uint128_t)x[i] + P51[i];
        x[i] = (uint64_t)carry & FP51_MASK;
        carry >>= FP51_RADIX;
    }
}

static void
fp2_vec_add_p_times(fp2_vec_t *x, unsigned count)
{
    for (unsigned i = 0; i < count; i++) {
        fp51_add_p_inplace(x->re);
        fp51_add_p_inplace(x->im);
    }
}

static int
check_component_2p_range(const fp_vec_t raw, const char *label, int component)
{
    int ok = 1, below_2p = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        if (raw[i] > FP51_MASK) {
            printf("[FAIL] %s component %d limb %d: exceeds radix-51\n",
                   label, component, i);
            ok = 0;
        }
    }
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        if (raw[i] != P51_X2[i]) {
            below_2p = raw[i] < P51_X2[i];
            break;
        }
    }
    if (!below_2p) {
        printf("[FAIL] %s component %d: outside [0, 2p)\n", label, component);
        ok = 0;
    }
    return ok;
}

static int
check_packed_2p_range(const fp4_t *packed, const char *label)
{
    uint64_t raw[4][FP51_LIMBS], words[8];
    int ok = 1;

    /* Inspect the stored limbs before unpacking: the lvl3/lvl5 test unpacker
     * masks them, and conversion to the scalar domain hides multiples of p. */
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
        ok &= check_component_2p_range(raw[component], label, component);
    }
    return ok;
}

static void
pack_sparse_fp2(fp8_t *packed, const fp2_vec_t input[2])
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        packed->limb[i] = _SET(0, input[1].im[i], 0, input[1].re[i],
                                0, input[0].im[i], 0, input[0].re[i]);
    }
}

static int
check_sparse_fp2(const fp8_t *packed, const fp2_t expected[2], const char *label)
{
    fp2_vec_t output[2];
    uint64_t words[8];
    int ok = 1;

    for (int i = 0; i < FP51_LIMBS; i++) {
        _mm512_storeu_si512((void *)words, packed->limb[i]);
        for (int lane = 0; lane < 2; lane++) {
            output[lane].re[i] = words[4 * lane];
            output[lane].im[i] = words[4 * lane + 2];
            if (words[4 * lane + 1] != 0 || words[4 * lane + 3] != 0) {
                printf("[FAIL] %s Fp2 lane %d limb %d: nonzero inactive lane\n", label, lane, i);
                ok = 0;
            }
        }
    }
    for (int lane = 0; lane < 2; lane++) {
        ok &= check_component_2p_range(output[lane].re, label, 2 * lane);
        ok &= check_component_2p_range(output[lane].im, label, 2 * lane + 1);
        ok &= r51_check_fp2(&expected[lane], &output[lane], label);
    }
    return ok;
}

static int
check_sparse_case(const fp2_vec_t a51[2], const fp2_vec_t b51[2],
                  const fp2_t a64[2], const fp2_t b64[2], const char *label)
{
    fp8_t a, b, result;
    fp2_t expected[2];
    char operation[120];
    int ok = 1;

    for (int padding = 0; padding < 2; padding++) {
        pack_sparse_fp2(&a, a51);
        pack_sparse_fp2(&b, b51);
        /* Raw biased subtraction may put 2p in inactive lanes. Products must
         * ignore them and restore zero padding, including for aliased output. */
        if (padding) {
            for (int i = 0; i < FP51_LIMBS; i++) {
                a.limb[i] = _mm512_mask_mov_epi64(a.limb[i], 0xaa, VSET1(P51_X2[i]));
                b.limb[i] = _mm512_mask_mov_epi64(b.limb[i], 0xaa, VSET1(P51_X2[i]));
            }
        }
        for (int lane = 0; lane < 2; lane++) {
            fp2_mul(&expected[lane], &a64[lane], &b64[lane]);
        }
        for (int alias = 0; alias < 3; alias++) {
            result = alias == 2 ? b : a;
            fp2_mul_2x4x1w(&result, alias == 1 ? &result : &a, alias == 2 ? &result : &b);
            snprintf(operation, sizeof(operation), "%s mul2x4x1-alias-%d", label, alias);
            ok &= check_sparse_fp2(&result, expected, operation);
        }
        for (int lane = 0; lane < 2; lane++) {
            fp2_sqr(&expected[lane], &a64[lane]);
        }
        for (int alias = 0; alias < 3; alias++) {
            result = a;
            if (alias == 2) {
                fp2_mul_2x4x1w(&result, &result, &result);
            } else {
                fp2_sqr_2x4x1w(&result, alias ? &result : &a);
            }
            snprintf(operation, sizeof(operation), "%s sqr2x4x1-alias-%d", label, alias);
            ok &= check_sparse_fp2(&result, expected, operation);
        }
    }
    return ok;
}

static int
run_case(const fp2_t a64[8], const fp2_t b64[8], const char *label)
{
    fp2_t expected;
    fp2_vec_t a51[8], b51[8], out51[8];
    vfp2_t va8, vb8, vr8;
    fp8_t va4, vb4, vr4;
    fp4_t va2, vb2, vr2;
    int ok = 1;

    for (int i = 0; i < 8; i++) {
        r51_fp2_from64(&a51[i], &a64[i]);
        r51_fp2_from64(&b51[i], &b64[i]);
    }
    ok &= check_sparse_case(a51, b51, a64, b64, label);

    r51_pack_vfp2(&va8, a51);
    r51_pack_vfp2(&vb8, b51);
    fp2_mul_8x1x1w(&vr8, &va8, &vb8);
    r51_unpack_vfp2(out51, &vr8);
    fp2_mul_ref(&expected, &a64[0], &b64[0]);
    ok &= r51_check_fp2(&expected, &out51[0], label);

    fp2_sqr_8x1x1w(&vr8, &va8);
    r51_unpack_vfp2(out51, &vr8);
    fp2_sqr_ref(&expected, &a64[0]);
    ok &= r51_check_fp2(&expected, &out51[0], "sqr8x1x1");

    r51_pack_fp2_4x2(&va4, a51);
    r51_pack_fp2_4x2(&vb4, b51);
    fp2_mul_4x2x1w(&vr4, &va4, &vb4);
    r51_unpack_fp2_4x2(out51, &vr4);
    for (int lane = 0; lane < 4; lane++) {
        fp2_mul_ref(&expected, &a64[lane], &b64[lane]);
        ok &= r51_check_fp2(&expected, &out51[lane], "mul4x2x1");
    }

    fp2_sqr_4x2x1w(&vr4, &va4);
    r51_unpack_fp2_4x2(out51, &vr4);
    for (int lane = 0; lane < 4; lane++) {
        fp2_sqr_ref(&expected, &a64[lane]);
        ok &= r51_check_fp2(&expected, &out51[lane], "sqr4x2x1");
    }

    r51_pack_fp2_2x2(&va2, &a51[1], &a51[0]);
    r51_pack_fp2_2x2(&vb2, &b51[1], &b51[0]);
    fp2_mul_2x2x2w(&vr2, &va2, &vb2);
    r51_unpack_fp2_2x2(&out51[1], &out51[0], &vr2);
    fp2_mul_ref(&expected, &a64[0], &b64[0]);
    ok &= r51_check_fp2(&expected, &out51[0], "mul2x2x2-low");
    fp2_mul_ref(&expected, &a64[1], &b64[1]);
    ok &= r51_check_fp2(&expected, &out51[1], "mul2x2x2-high");

    fp2_sqr_2x2x2w(&vr2, &va2);
    r51_unpack_fp2_2x2(&out51[1], &out51[0], &vr2);
    fp2_sqr_ref(&expected, &a64[0]);
    ok &= r51_check_fp2(&expected, &out51[0], "sqr2x2x2-low");
    fp2_sqr_ref(&expected, &a64[1]);
    ok &= r51_check_fp2(&expected, &out51[1], "sqr2x2x2-high");

    return ok;
}

static int
run_dirty_case(const fp2_t a64[8], const fp2_t b64[8], const char *label)
{
    fp2_t expected;
    fp2_vec_t a51[8], b51[8], out51[8];
    vfp2_t va8, vb8, vr8;
    fp8_t va4, vb4, vr4;
    fp4_t va2, vb2, vr2;
    int ok = 1;

    for (int i = 0; i < 8; i++) {
        r51_fp2_from64(&a51[i], &a64[i]);
        r51_fp2_from64(&b51[i], &b64[i]);
        fp2_vec_add_p_times(&a51[i], (unsigned)(i % 16));
        fp2_vec_add_p_times(&b51[i], (unsigned)((i + 1) % 16));
    }
    ok &= check_sparse_case(a51, b51, a64, b64, label);

    r51_pack_vfp2(&va8, a51);
    r51_pack_vfp2(&vb8, b51);
    fp2_mul_8x1x1w(&vr8, &va8, &vb8);
    r51_unpack_vfp2(out51, &vr8);
    for (int lane = 0; lane < 8; lane++) {
        fp2_mul_ref(&expected, &a64[lane], &b64[lane]);
        ok &= r51_check_fp2(&expected, &out51[lane], label);
    }

    fp2_sqr_8x1x1w(&vr8, &va8);
    r51_unpack_vfp2(out51, &vr8);
    for (int lane = 0; lane < 8; lane++) {
        fp2_sqr_ref(&expected, &a64[lane]);
        ok &= r51_check_fp2(&expected, &out51[lane], "dirty-sqr8x1x1");
    }

    r51_pack_fp2_4x2(&va4, a51);
    r51_pack_fp2_4x2(&vb4, b51);
    fp2_mul_4x2x1w(&vr4, &va4, &vb4);
    r51_unpack_fp2_4x2(out51, &vr4);
    for (int lane = 0; lane < 4; lane++) {
        fp2_mul_ref(&expected, &a64[lane], &b64[lane]);
        ok &= r51_check_fp2(&expected, &out51[lane], "dirty-mul4x2x1");
    }

    fp2_sqr_4x2x1w(&vr4, &va4);
    r51_unpack_fp2_4x2(out51, &vr4);
    for (int lane = 0; lane < 4; lane++) {
        fp2_sqr_ref(&expected, &a64[lane]);
        ok &= r51_check_fp2(&expected, &out51[lane], "dirty-sqr4x2x1");
    }

    r51_pack_fp2_2x2(&va2, &a51[1], &a51[0]);
    r51_pack_fp2_2x2(&vb2, &b51[1], &b51[0]);
    fp2_mul_2x2x2w(&vr2, &va2, &vb2);
    r51_unpack_fp2_2x2(&out51[1], &out51[0], &vr2);
    fp2_mul_ref(&expected, &a64[0], &b64[0]);
    ok &= r51_check_fp2(&expected, &out51[0], "dirty-mul2x2x2-low");
    fp2_mul_ref(&expected, &a64[1], &b64[1]);
    ok &= r51_check_fp2(&expected, &out51[1], "dirty-mul2x2x2-high");

    fp2_sqr_2x2x2w(&vr2, &va2);
    r51_unpack_fp2_2x2(&out51[1], &out51[0], &vr2);
    fp2_sqr_ref(&expected, &a64[0]);
    ok &= r51_check_fp2(&expected, &out51[0], "dirty-sqr2x2x2-low");
    fp2_sqr_ref(&expected, &a64[1]);
    ok &= r51_check_fp2(&expected, &out51[1], "dirty-sqr2x2x2-high");

    return ok;
}

/* These are raw Montgomery representatives k*p + delta. Derive the scalar
 * oracle from the canonical representative before adding the lazy multiples. */
static void
set_packed_boundary(fp_vec_t *raw, fp_t *scalar, unsigned multiple, int delta)
{
    if (delta < 0) {
        memcpy(*raw, P51, sizeof(fp_vec_t));
        (*raw)[0] -= (uint64_t)-delta;
        multiple--;
    } else {
        memset(*raw, 0, sizeof(fp_vec_t));
        (*raw)[0] = (uint64_t)delta;
    }
    r51_to64(scalar, raw);
    for (unsigned i = 0; i < multiple; i++) {
        fp51_add_p_inplace(*raw);
    }
}

static int
check_packed_case(const fp2_vec_t input[2][2], const fp2_t scalar[2][2], const char *case_label)
{
    fp2_vec_t output[2];
    fp2_t expected;
    fp4_t packed[2], result;
    char label[120];
    int ok = 1;

    for (int operand = 0; operand < 2; operand++) {
        r51_pack_fp2_2x2(&packed[operand], &input[operand][1], &input[operand][0]);
    }
    for (int alias = 0; alias < 3; alias++) {
        result = packed[alias == 2];
        fp2_mul_2x2x2w(&result, alias == 1 ? &result : &packed[0],
                      alias == 2 ? &result : &packed[1]);
        snprintf(label, sizeof(label), "%s mul-alias-%d", case_label, alias);
        ok &= check_packed_2p_range(&result, label);
        r51_unpack_fp2_2x2(&output[1], &output[0], &result);
        for (int lane = 0; lane < 2; lane++) {
            fp2_mul(&expected, &scalar[0][lane], &scalar[1][lane]);
            ok &= r51_check_fp2(&expected, &output[lane], label);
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
        ok &= check_packed_2p_range(&result, label);
        r51_unpack_fp2_2x2(&output[1], &output[0], &result);
        for (int lane = 0; lane < 2; lane++) {
            fp2_sqr(&expected, &scalar[0][lane]);
            ok &= r51_check_fp2(&expected, &output[lane], label);
        }
    }
    return ok;
}

static int
check_packed_product_boundaries(void)
{
    static const struct {
        unsigned multiple;
        int delta;
    } cases[][2][4] = {
        /* The low imaginary result used to exceed 2p at lvl5. Keep the high
         * Fp2 different so a correction must select each component itself. */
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

    for (size_t edge = 0; edge < sizeof(cases) / sizeof(cases[0]); edge++) {
        fp2_vec_t input[2][2];
        fp2_t scalar[2][2];
        char label[80];

        for (int operand = 0; operand < 2; operand++) {
            for (int lane = 0; lane < 2; lane++) {
                set_packed_boundary(&input[operand][lane].re, &scalar[operand][lane].re,
                                    cases[edge][operand][2 * lane].multiple,
                                    cases[edge][operand][2 * lane].delta);
                set_packed_boundary(&input[operand][lane].im, &scalar[operand][lane].im,
                                    cases[edge][operand][2 * lane + 1].multiple,
                                    cases[edge][operand][2 * lane + 1].delta);
            }
        }
        snprintf(label, sizeof(label), "sparse-boundary-%zu", edge);
        ok &= check_sparse_case(input[0], input[1], scalar[0], scalar[1], label);
        snprintf(label, sizeof(label), "packed-boundary-%zu", edge);
        ok &= check_packed_case(input, scalar, label);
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
            ok &= check_packed_case(partial, scalar, label);
        }
    }
    return ok;
}


/* Exercise both borrow outcomes, radix carries, and in-place squaring with
 * independent real/imaginary representatives throughout [0, 4p). */
static int
check_packed_square_boundaries(void)
{
    fp2_t input[2], expected;
    fp2_vec_t lanes[2], out[2];
    fp4_t packed, result;
    int ok = 1;

    for (unsigned edge = 0; edge < 3; edge++) {
        for (unsigned re_bias = 0; re_bias < 4; re_bias++) {
            for (unsigned im_bias = 0; im_bias < 4; im_bias++) {
                for (int lane = 0; lane < 2; lane++) {
                    fp_set_zero(&input[lane].re);
                    fp_set_one(&input[lane].im);
                    if (edge == 1) {
                        fp_sub(&input[lane].re, (const fp_t *)&ZERO, (const fp_t *)&ONE);
                    } else if (edge == 2) {
                        fp_set_one(&input[lane].re);
                        fp_set_zero(&input[lane].im);
                    }
                    fp2_64to51(&lanes[lane], &input[lane]);
                    for (unsigned k = 0; k < (lane ? im_bias : re_bias); k++) {
                        fp51_add_p_inplace(lanes[lane].re);
                    }
                    for (unsigned k = 0; k < (lane ? re_bias : im_bias); k++) {
                        fp51_add_p_inplace(lanes[lane].im);
                    }
                }
                r51_pack_fp2_2x2(&packed, &lanes[1], &lanes[0]);
                for (int alias = 0; alias < 2; alias++) {
                    result = packed;
                    fp2_sqr_2x2x2w(&result, alias ? &result : &packed);
                    ok &= check_packed_2p_range(&result, "packed-square-boundary");
                    r51_unpack_fp2_2x2(&out[1], &out[0], &result);
                    for (int lane = 0; lane < 2; lane++) {
                        fp2_sqr(&expected, &input[lane]);
                        ok &= r51_check_fp2(&expected, &out[lane], "packed-square-boundary");
                    }
                }
            }
        }
    }
    return ok;
}


/* A wrong bias, post-REDC doubling, missing correction, or aliased overwrite
 * must be caught before conversion hides the noncanonical representative. */

static int
check_vector_result(const vfp2_t *v8, const fp8_t *v4,
                    const fp2_t expected[8], const char *label)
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
        ok &= check_component_2p_range(out.re, label, 2 * lane);
        ok &= check_component_2p_range(out.im, label, 2 * lane + 1);
        ok &= r51_check_fp2(&expected[lane], &out, label);
    }
    for (int lane = 0; lane < 4; lane++) {
        for (int i = 0; i < FP51_LIMBS; i++) {
            _mm512_storeu_si512(words, v4->limb[i]);
            out.re[i] = words[2 * lane]; out.im[i] = words[2 * lane + 1];
        }
        ok &= check_component_2p_range(out.re, label, 2 * lane);
        ok &= check_component_2p_range(out.im, label, 2 * lane + 1);
        ok &= r51_check_fp2(&expected[lane], &out, label);
    }
    return ok;
}

static void
pack_range_case(vfp2_t *v8, fp8_t *v4, const fp2_vec_t input[8])
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        uint64_t re[8],im[8],words[8];
        for (int lane=0;lane<8;lane++) { re[lane]=input[lane].re[i]; im[lane]=input[lane].im[i]; }
        for (int lane=0;lane<4;lane++) { words[2*lane]=re[lane]; words[2*lane+1]=im[lane]; }
        v8->re.limb[i]=_mm512_loadu_si512(re); v8->im.limb[i]=_mm512_loadu_si512(im);
        v4->limb[i]=_mm512_loadu_si512(words);
    }
}

static int
check_range_specialized_operations(void)
{
    int ok = 1;
    for (unsigned k=2;k<=8;k*=2) {
        for (unsigned edge=0;edge<24;edge++) {
            fp2_vec_t input[8]; fp2_t scalar[8],expected[8];
            vfp2_t a8,r8;fp8_t a4,r4;
            for (int lane=0;lane<8;lane++) {
                unsigned kr=(edge+lane)%(k+1),ki=(edge*3+2*lane)%(k+1);
                int dr=kr==k ? -1-(int)(edge%7) : (int)(edge%3);
                int di=ki==k ? -1-(int)((edge+lane)%11) : (int)((edge+lane)%3);
                set_packed_boundary(&input[lane].re,&scalar[lane].re,kr,dr);
                set_packed_boundary(&input[lane].im,&scalar[lane].im,ki,di);
                fp2_sqr(&expected[lane],&scalar[lane]);
            }
            pack_range_case(&a8,&a4,input);
            for (int alias=0;alias<2;alias++) {
                r8=a8;r4=a4;
                void (*s8)(vfp2_t *,const vfp2_t *)=fp2_sqr_8x1x1w;
                void (*s4)(fp8_t *,const fp8_t *)=fp2_sqr_4x2x1w;
#if FP51_LIMBS == 17
                if(k==2){s8=fp2_sqr2p_8x1x1w;s4=fp2_sqr2p_4x2x1w;}
                if(k==4){s8=fp2_sqr4p_8x1x1w;s4=fp2_sqr4p_4x2x1w;}
#endif
                s8(&r8,alias?&r8:&a8);s4(&r4,alias?&r4:&a4);
                ok &= check_vector_result(&r8,&r4,expected,"bounded-square");
            }
        }
    }
#if FP51_LIMBS == 17
    static const unsigned pairs[][2]={{2,4},{2,6},{8,2},{6,4},{12,2}};
    for(unsigned pair=0;pair<sizeof(pairs)/sizeof(pairs[0]);pair++) {
        for(unsigned edge=0;edge<32;edge++) {
            fp2_vec_t input[2][8],out[2];fp2_t scalar[2][8],expected[8];
            vfp2_t a8[2],r8;fp8_t a4[2],r4;fp4_t a2[2],r2;
            for(int op=0;op<2;op++) {
                for(int lane=0;lane<8;lane++) {
                    unsigned k=pairs[pair][op],kr=(edge+lane+op)%(k+1),ki=(3*edge+lane+2*op)%(k+1);
                    set_packed_boundary(&input[op][lane].re,&scalar[op][lane].re,kr,kr==k?-5:0);
                    set_packed_boundary(&input[op][lane].im,&scalar[op][lane].im,ki,ki==k?-1:1);
                }
                pack_range_case(&a8[op],&a4[op],input[op]);
                /* The narrow packed entry must also accept the extra operand
                 * bit left by the curve's partial carry, without relying on
                 * the removed input contraction to normalize it. */
                fp2_vec_t packed_input[2] = {input[op][0], input[op][1]};
                const int limb = FP51_PACKED_WORDS - 1 + (edge & 1);
                for (int lane = 0; lane < 2; lane++) {
                    uint64_t *parts[2] = {packed_input[lane].re, packed_input[lane].im};
                    for (int part = 0; part < 2; part++) {
                        if (parts[part][limb + 1] != 0) {
                            parts[part][limb] += UINT64_C(1) << FP51_RADIX;
                            parts[part][limb + 1]--;
                        }
                    }
                }
                r51_pack_fp2_2x2(&a2[op], &packed_input[1], &packed_input[0]);
            }
            for(int lane=0;lane<8;lane++)fp2_mul(&expected[lane],&scalar[0][lane],&scalar[1][lane]);
            for(int alias=0;alias<3;alias++) {
                r8=a8[alias==2];r4=a4[alias==2];r2=a2[alias==2];
                void (*m8)(vfp2_t *,const vfp2_t *,const vfp2_t *)=pair<2?fp2_mullazy_8x1x1w:fp2_mul_8x1x1w;
                void (*m4)(fp8_t *,const fp8_t *,const fp8_t *)=pair<2?fp2_mullazy_4x2x1w:fp2_mul_4x2x1w;
                m8(&r8,alias==1?&r8:&a8[0],alias==2?&r8:&a8[1]);
                m4(&r4,alias==1?&r4:&a4[0],alias==2?&r4:&a4[1]);
                ok &= check_vector_result(&r8,&r4,expected,"asymmetric-multiply");
                if(pair==0) {
                    fp2_mul2p_2x2x2w(&r2,alias==1?&r2:&a2[0],alias==2?&r2:&a2[1]);
                    ok &= check_packed_2p_range(&r2,"packed-narrow-multiply");
                    r51_unpack_fp2_2x2(&out[1],&out[0],&r2);
                    for(int lane=0;lane<2;lane++)ok &= r51_check_fp2(&expected[lane],&out[lane],"packed-narrow-multiply");
                }
            }
        }
    }
#endif
    return ok;
}

#if FP51_LIMBS != 17
/* Catch the old +8p/+4p square bias at x=0, y near 12p, and signed
 * products of either sign. Compare all layouts with the scalar oracle. */
static int
check_wide_operations(void)
{
    int ok = 1;
    for (unsigned edge = 0; edge < 128; edge++) {
        fp2_vec_t input[2][8], packed[2][2];
        fp2_t scalar[2][8], expected[8], packed_scalar[2][2];
        vfp2_t a8[2], r8;
        fp8_t a4[2], r4;
        for (int op = 0; op < 2; op++) {
            for (int lane = 0; lane < 8; lane++) {
                unsigned kr = (edge + lane + op) % 13;
                unsigned ki = (3 * edge + 2 * lane + op + 12) % 13;
                set_packed_boundary(&input[op][lane].re, &scalar[op][lane].re,
                                    kr, kr == 12 ? -1 : 0);
                set_packed_boundary(&input[op][lane].im, &scalar[op][lane].im,
                                    ki, ki == 12 ? -5 : 1);
                if (edge >= 64) {
                    r51_set_fp2(&scalar[op][lane], UINT64_C(0x3141592653589793)
                                + 97 * edge + 13 * lane + op);
                    r51_fp2_from64(&input[op][lane], &scalar[op][lane]);
                    for (unsigned j = 0; j < kr % 12; j++)
                        fp51_add_p_inplace(input[op][lane].re);
                    for (unsigned j = 0; j < ki % 12; j++)
                        fp51_add_p_inplace(input[op][lane].im);
                }
            }
            pack_range_case(&a8[op], &a4[op], input[op]);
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
                ok &= check_vector_result(&r8, &r4, expected, "12p-vector");
            }
        }
        ok &= check_packed_case(packed, packed_scalar, "12p-packed-partial");
        ok &= check_sparse_case(input[0], input[1], scalar[0], scalar[1], "12p-sparse");
    }
    return ok;
}
#endif


static int check_nonnegative_redc_columns(void)
{
    __m512i signed_cols[FP51_PRODUCT_LIMBS], carried[FP51_PRODUCT_LIMBS];
    fp8_t a,b;
    for (int k=FP51_LIMBS; k<FP51_LIMBS+3; k++) {
        for(int j=0;j<FP51_PRODUCT_LIMBS;j++) signed_cols[j]=carried[j]=VZERO;
        /* B^(k+1)-B^k: positive integer, with a negative high column. */
        signed_cols[k]=VSET1(-1); signed_cols[k+1]=VSET1(1);
        carried[k]=VSET1(FP51_MASK);
        fp8_rdc(&a,signed_cols); fp8_rdc(&b,carried);
        if(memcmp(&a,&b,sizeof a)) { printf("nonnegative REDC signed column failed at %d\n",k);return 0; }
    }
    return 1;
}

int
main(int argc, char **argv)
{
    size_t loops = 32;
    size_t mismatches = !check_packed_square_boundaries();
    mismatches += !check_nonnegative_redc_columns();
    fp2_t a[8], b[8];

    mismatches += !check_packed_product_boundaries();
    mismatches += !check_range_specialized_operations();
#if FP51_LIMBS != 17
    mismatches += !check_wide_operations();
#endif

    if (argc > 1) {
        loops = (size_t)strtoul(argv[1], NULL, 10);
        if (loops == 0) {
            loops = 32;
        }
    }

    for (size_t i = 0; i < loops; i++) {
        char label[80];
        for (int lane = 0; lane < 8; lane++) {
            r51_set_fp2(&a[lane], 0x243f6a8885a308d3ULL + i * 17 + lane);
            r51_set_fp2(&b[lane], 0x13198a2e03707344ULL + i * 19 + lane);
        }
        /* The ASM boundary must consume lazy residues and unpropagated
         * radix-51 carries without changing their Montgomery value. */
        fp2_vec_t packed;
        fp2_t restored;
        fp2_64to51(&packed, &a[0]);
        fp2_vec_add_p_times(&packed, 7);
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
        mismatches += !run_case(a, b, label);
        snprintf(label, sizeof(label), "dirty-fp2 deterministic-%zu", i);
        mismatches += !run_dirty_case(a, b, label);
    }

    if (mismatches != 0) {
        printf("fp2_vec_vec_scalar mismatch count: %zu\n", mismatches);
        return 1;
    }
    printf("fp2_vec_vec_scalar: all checks passed (%zu deterministic vectors)\n", loops);
    return 0;
}
