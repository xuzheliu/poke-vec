#include "test_radix51_common.h"

static void
fp51_add_p_raw(fp51_t *x)
{
    __uint128_t carry = 0;

    for (size_t i = 0; i < FP51_LIMBS; i++) {
        carry += (__uint128_t)(*x)[i] + P51[i];
        (*x)[i] = (uint64_t)carry & FP51_MASK;
        carry >>= FP51_RADIX;
    }
}

static void
fp51_double_p(fp51_t out)
{
    __uint128_t carry = 0;

    for (size_t i = 0; i < FP51_LIMBS; i++) {
        carry += (__uint128_t)P51[i] + P51[i];
        out[i] = (uint64_t)carry & FP51_MASK;
        carry >>= FP51_RADIX;
    }
}

static int
fp51_lt(const fp51_t a, const fp51_t b)
{
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        if (a[i] != b[i]) {
            return a[i] < b[i];
        }
    }
    return 0;
}

static int
fp51_lt_2p(const fp51_t x)
{
    fp51_t two_p;

    fp51_double_p(two_p);
    return fp51_lt(x, two_p);
}

static int
fp2_51_lt_2p(const fp2_51t *x)
{
    return fp51_lt_2p(x->re) && fp51_lt_2p(x->im);
}

static int
check_fp2_lanes_lt_2p(const fp2_51t out[8], int lanes, const char *label)
{
    for (int lane = 0; lane < lanes; lane++) {
        if (!fp2_51_lt_2p(&out[lane])) {
            printf("[FAIL] %s lane%d output not below 2p\n", label, lane);
            return 0;
        }
    }
    return 1;
}

static int
main_case(void)
{
    fp2_t a64, b64, expected;
    fp2_51t a51[8], b51[8], out51[8];
    vfp2_51 va, vb, vr;
    fp8_51 va4, vb4, vr4;

    r51_set_fp2(&a64, 0x4a7c15bf58476d1cULL);
    r51_set_fp2(&b64, 0x85a308d313198a2eULL);
    r51_fp2_from64(&a51[0], &a64);
    r51_fp2_from64(&b51[0], &b64);

    for (int lane = 0; lane < 8; lane++) {
        a51[lane] = a51[0];
        b51[lane] = b51[0];
        for (int add = 0; add < (lane & 7); add++) {
            fp51_add_p_raw(&a51[lane].re);
            fp51_add_p_raw(&a51[lane].im);
        }
        for (int add = 0; add < ((lane + 1) & 7); add++) {
            fp51_add_p_raw(&b51[lane].re);
            fp51_add_p_raw(&b51[lane].im);
        }
    }

    r51_pack_vfp2(&va, a51);
    r51_pack_vfp2(&vb, b51);
    fp2_51_mul8x1x1(&vr, &va, &vb);
    r51_unpack_vfp2(out51, &vr);

    fp2_mul(&expected, &a64, &b64);
    if (!r51_check_fp2(&expected, &out51[0], "dirty mul8x1x1 lane0")) {
        return 0;
    }
    if (!r51_check_fp2(&expected, &out51[7], "dirty mul8x1x1 lane7")) {
        return 0;
    }
    if (!check_fp2_lanes_lt_2p(out51, 8, "dirty mul8x1x1")) {
        return 0;
    }

    fp2_51_sqr8x1x1(&vr, &va);
    r51_unpack_vfp2(out51, &vr);
    fp2_sqr(&expected, &a64);
    if (!r51_check_fp2(&expected, &out51[3], "dirty sqr8x1x1 lane3")) {
        return 0;
    }
    if (!check_fp2_lanes_lt_2p(out51, 8, "dirty sqr8x1x1")) {
        return 0;
    }

    r51_pack_fp2_4x2(&va4, a51);
    r51_pack_fp2_4x2(&vb4, b51);
    fp2_51_mul4x2x1(&vr4, &va4, &vb4);
    r51_unpack_fp2_4x2(out51, &vr4);

    fp2_mul(&expected, &a64, &b64);
    for (int lane = 0; lane < 4; lane++) {
        if (!r51_check_fp2(&expected, &out51[lane], "dirty mul4x2x1")) {
            return 0;
        }
    }
    if (!check_fp2_lanes_lt_2p(out51, 4, "dirty mul4x2x1")) {
        return 0;
    }

    fp2_51_sqr4x2x1(&vr4, &va4);
    r51_unpack_fp2_4x2(out51, &vr4);

    fp2_sqr(&expected, &a64);
    for (int lane = 0; lane < 4; lane++) {
        if (!r51_check_fp2(&expected, &out51[lane], "dirty sqr4x2x1")) {
            return 0;
        }
    }
    if (!check_fp2_lanes_lt_2p(out51, 4, "dirty sqr4x2x1")) {
        return 0;
    }

    return 1;
}

int
main(void)
{
    if (!main_case()) {
        printf("fp2_51_lazy_range: mismatch\n");
        return 1;
    }
    printf("fp2_51_lazy_range: all checks passed\n");
    return 0;
}
