#include <stdio.h>
#include <string.h>
#include <curve.h>
#include <curve_extras.h>
#include <endomorphism_action.h>

#ifdef XMUL_RADIX52
#define ec_point_51t ec_point_52t
#define fp2_vec_t fp2_52t
#define ec64to51 ec64to52
#define ec51to64 ec52to64
#define FP51_LIMBS FP52_LIMBS
#define P51 P52
#define P51_X2 P52_X2
#define TEST_RADIX 52
#else
#define TEST_RADIX 51
#endif

#ifdef XMUL_PACKED
#define xMUL_4x1x2x1w xMUL_4x2x1x1w
#endif

static unsigned inversions;
void __real_fp2_batched_inv(fp2_t *x, int len);
void __wrap_fp2_batched_inv(fp2_t *x, int len)
{
    inversions++;
    __real_fp2_batched_inv(x, len);
}

static int
point_equal(const ec_point_t *a, const ec_point_t *b)
{
    int az = fp2_is_zero(&a->x) && fp2_is_zero(&a->z);
    int bz = fp2_is_zero(&b->x) && fp2_is_zero(&b->z);
    return (az || bz) ? az == bz : ec_is_equal(a, b);
}

static void
add_p(uint64_t a[FP51_LIMBS])
{
    uint64_t carry = 0;
    for (int i = 0; i < FP51_LIMBS; i++) {
        uint64_t t = a[i] + P51[i] + carry;
        a[i] = t & ((UINT64_C(1) << TEST_RADIX) - 1);
        carry = t >> TEST_RADIX;
    }
}

static int
range_ok(const uint64_t a[FP51_LIMBS])
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        if (a[i] >> TEST_RADIX) return 0;
    }
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        if (a[i] != P51_X2[i]) return a[i] < P51_X2[i];
    }
    return 0;
}

int
main(void)
{
    const unsigned widths[] = {0, 1, 63, 64, 65, POWER_OF_2,
                               THREE_FIVE_bitlen, 64*NWORDS_ORDER, 64*NWORDS_ORDER+1};
    ec_point_t p[4], a24[4], want[4], got;
    ec_point_51t in[4], out[4];
    fp2_vec_t a[4], c[4];
    digit_t k[4][NWORDS_ORDER];
    unsigned failures = 0;
    uint64_t seed = UINT64_C(0xab37182bf045def1);

    for (int fixture = 0; fixture < 3; fixture++) {
        for (int lane = 0; lane < 4; lane++) {
            ec_curve_t curve = CURVE_E0;
            fp2_t scale;
            p[lane] = (lane & 1) ? BASIS_EVEN.Q : BASIS_EVEN.P;
            if (fixture) {
                /* Distinct nonsingular curves, x-coordinates on curves/twists. */
                fp2_set_small(&curve.A, 3 + lane);
                fp_set_small(&curve.A.im, 1 + lane);
                fp2_set_one(&curve.C);
                fp2_set_small(&p[lane].x, 11 + lane);
                fp_set_small(&p[lane].x.im, 2 + lane);
                fp2_set_one(&p[lane].z);
            }
            AC_to_A24(&a24[lane], &curve);
            fp2_set_small(&scale, lane + 2);
            fp_set_small(&scale.im, lane + 1);
            fp2_mul(&p[lane].x, &p[lane].x, &scale);
            fp2_mul(&p[lane].z, &p[lane].z, &scale);
            fp2_mul(&a24[lane].x, &a24[lane].x, &scale);
            fp2_mul(&a24[lane].z, &a24[lane].z, &scale);
            ec64to51(&in[lane], &p[lane]);
            ec_point_51t a24_vec;
            ec64to51(&a24_vec, &a24[lane]);
            a[lane] = a24_vec.X; c[lane] = a24_vec.Z;
            if (fixture == 2) {
                add_p(in[lane].X.re); add_p(in[lane].X.im);
                add_p(in[lane].Z.re); add_p(in[lane].Z.im);
                add_p(a[lane].re); add_p(a[lane].im);
                add_p(c[lane].re); add_p(c[lane].im);
            }
            for (int w = 0; w < NWORDS_ORDER; w++) {
                seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17;
                k[lane][w] = lane < 2 ? 0 : seed;
            }
            if (lane == 1) k[lane][0] = 1;
            if (lane == 2) memset(k[lane], 0xff, sizeof(k[lane]));
        }
        for (unsigned test = 0; test < sizeof(widths)/sizeof(widths[0]); test++) {
            unsigned bits = widths[test];
            unsigned bounded = bits > 64*NWORDS_ORDER ? 64*NWORDS_ORDER : bits;
            for (int lane = 0; lane < 4; lane++) {
                xMULv2(&want[lane], &p[lane], k[lane], bounded, &a24[lane]);
            }
            inversions = 0;
            memcpy(out, in, sizeof(out));
            xMUL_4x1x2x1w(&out[0], &out[1], &out[2], &out[3],
                (const digit_t *const[]){k[0], k[1], k[2], k[3]}, bits,
                (const fp2_vec_t *const[]){&a[0], &a[1], &a[2], &a[3]},
                (const fp2_vec_t *const[]){&c[0], &c[1], &c[2], &c[3]});
            if (inversions) {
                printf("FAIL fixture=%d bits=%u: projective xMUL performed %u batch inversions\n",
                       fixture, bits, inversions);
                failures++;
            }
            for (int lane = 0; lane < 4; lane++) {
                ec51to64(&got, &out[lane]);
                if (!point_equal(&got, &want[lane])) {
                    printf("FAIL fixture=%d bits=%u lane=%d oracle\n", fixture, bits, lane);
                    failures++;
                }
                if (!range_ok(out[lane].X.re) || !range_ok(out[lane].X.im) ||
                    !range_ok(out[lane].Z.re) || !range_ok(out[lane].Z.im)) {
                    printf("FAIL fixture=%d bits=%u lane=%d output range\n", fixture, bits, lane);
                    failures++;
                }
            }
        }
    }
    printf("xmul4 projective/inplace/range/no-inversion: %s (%u failures)\n",
           failures ? "FAIL" : "PASS", failures);
    return failures != 0;
}
