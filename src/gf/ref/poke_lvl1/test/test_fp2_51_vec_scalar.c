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

int
main(int argc, char **argv)
{
    size_t loops = 32;
    size_t mismatches = !check_packed_square_boundaries();
    fp2_t a[8], b[8];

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
