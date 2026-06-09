#include "curve.h"
#include "curve_extras.h"
#include "fp.h"
#include "fp431_vec.h"
#include <immintrin.h>
#include <assert.h>
#include <stdio.h>
#include "fp2.h"
#include "fp2_52.h"

#ifndef VEC3ISOG_PROFILE
#define VEC3ISOG_PROFILE 0
#endif

#if VEC3ISOG_PROFILE
#include <bench.h>
#include <inttypes.h>
#include <stdlib.h>

typedef enum {
    VEC3ISOG_PROF_SETUP = 0,
    VEC3ISOG_PROF_ROW_PACK_KERNEL,
    VEC3ISOG_PROF_XTPLE,
    VEC3ISOG_PROF_GET3ISOG,
    VEC3ISOG_PROF_COEFF_BROADCAST,
    VEC3ISOG_PROF_EVAL_IMAGE,
    VEC3ISOG_PROF_ROW_EXTRACT_R,
    VEC3ISOG_PROF_FINAL_EXTRACT,
    VEC3ISOG_PROF_COUNT
} vec3isog_profile_stage_t;

static const char *const vec3isog_profile_names[VEC3ISOG_PROF_COUNT] = {
    "setup_pack",
    "row_pack_kernel",
    "xTPLe_total",
    "get_3_isog_codomain",
    "coeff_extract_broadcast",
    "eval_image_points",
    "row_extract_R",
    "final_extract"
};

static uint64_t vec3isog_profile_totals[VEC3ISOG_PROF_COUNT];
static uint64_t vec3isog_profile_calls;
static uint64_t vec3isog_profile_chain_length;
static uint64_t vec3isog_profile_rows;
static uint64_t vec3isog_profile_xtple_calls;
static uint64_t vec3isog_profile_xtpl_iterations;
static uint64_t vec3isog_profile_xtple_tripling;
static uint64_t vec3isog_profile_xtple_extract;
static uint64_t vec3isog_profile_eval_targets;
static uint64_t vec3isog_profile_eval_batch8;
static uint64_t vec3isog_profile_eval_batch4;
static uint64_t vec3isog_profile_eval_batch2;
static uint64_t vec3isog_profile_eval_batch1;
static uint64_t vec3isog_profile_coeff_layout8;
static uint64_t vec3isog_profile_coeff_layout4;
static uint64_t vec3isog_profile_coeff_layout2;
static uint64_t vec3isog_profile_coeff_layout1;
static int vec3isog_profile_registered;

static void
vec3isog_profile_report(void)
{
    if (vec3isog_profile_calls == 0) {
        return;
    }

    uint64_t total = 0;
    for (int i = 0; i < VEC3ISOG_PROF_COUNT; i++) {
        total += vec3isog_profile_totals[i];
    }

    const double calls = (double)vec3isog_profile_calls;
    printf("vec3isog_profile calls: %" PRIu64 "\n", vec3isog_profile_calls);
    printf("  avg chain length %24.2f\n", (double)vec3isog_profile_chain_length / calls);
    printf("  avg rows/call %27.2f\n", (double)vec3isog_profile_rows / calls);
    printf("  avg xTPLe calls/call %20.2f\n", (double)vec3isog_profile_xtple_calls / calls);
    printf("  avg xTPL iterations/call %15.2f\n", (double)vec3isog_profile_xtpl_iterations / calls);
    if (vec3isog_profile_rows != 0) {
        const double rows = (double)vec3isog_profile_rows;
        printf("  avg eval targets/row %18.2f\n", (double)vec3isog_profile_eval_targets / rows);
        printf("  eval batches/row 8/4/2/1 %10.2f %8.2f %8.2f %8.2f\n",
               (double)vec3isog_profile_eval_batch8 / rows,
               (double)vec3isog_profile_eval_batch4 / rows,
               (double)vec3isog_profile_eval_batch2 / rows,
               (double)vec3isog_profile_eval_batch1 / rows);
        printf("  coeff layouts/row 8/4/2/1 %9.2f %8.2f %8.2f %8.2f\n",
               (double)vec3isog_profile_coeff_layout8 / rows,
               (double)vec3isog_profile_coeff_layout4 / rows,
               (double)vec3isog_profile_coeff_layout2 / rows,
               (double)vec3isog_profile_coeff_layout1 / rows);
    }
    printf("  total/call %29.2f %s\n", (double)total / calls, BENCH_UNITS);
    printf("  total/encrypt_2calls %17.2f %s\n", 2.0 * (double)total / calls, BENCH_UNITS);
    for (int i = 0; i < VEC3ISOG_PROF_COUNT; i++) {
        const double avg = (double)vec3isog_profile_totals[i] / calls;
        const double pct = (total == 0) ? 0.0 :
                           ((double)vec3isog_profile_totals[i] * 100.0 / (double)total);
        printf("  %-24s %14.2f %s %6.2f%%\n",
               vec3isog_profile_names[i],
               avg,
               BENCH_UNITS,
               pct);
    }
    printf("  xTPLe tripling loop/call %13.2f %s\n",
           (double)vec3isog_profile_xtple_tripling / calls,
           BENCH_UNITS);
    printf("  xTPLe extract/call %20.2f %s\n",
           (double)vec3isog_profile_xtple_extract / calls,
           BENCH_UNITS);
}

static void
vec3isog_profile_register_once(void)
{
    if (!vec3isog_profile_registered) {
        atexit(vec3isog_profile_report);
        vec3isog_profile_registered = 1;
    }
}

#define VEC3ISOG_PROFILE_BEGIN(name) \
    uint64_t name = (uint64_t)cpucycles()

#define VEC3ISOG_PROFILE_MARK(stage, name) \
    do { \
        uint64_t vec3isog_profile_now = (uint64_t)cpucycles(); \
        vec3isog_profile_totals[(stage)] += vec3isog_profile_now - (name); \
        (name) = vec3isog_profile_now; \
    } while (0)
#else
#define VEC3ISOG_PROFILE_BEGIN(name) do { } while (0)
#define VEC3ISOG_PROFILE_MARK(stage, name) do { } while (0)
#endif
#ifdef VEC3_ISOG_TRACE
static int
is_all_zero_fp52(const fp52_t a)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        if (a[i] != 0) {
            return 0;
        }
    }
    return 1;
}

static void
trace_fp52_limbs4(const fp52_t a)
{
    printf("0x%013llx 0x%013llx 0x%013llx 0x%013llx",
           (unsigned long long)a[0],
           (unsigned long long)a[1],
           (unsigned long long)a[2],
           (unsigned long long)a[3]);
}
#endif

static void
fp2_52_normalize_boundary(fp2_52t *a)
{
    fp52_normalize_boundary(a->re, a->re);
    fp52_normalize_boundary(a->im, a->im);
}

static void
ec_point_52_normalize_boundary(ec_point_52t *P)
{
    fp2_52_normalize_boundary(&P->X);
    fp2_52_normalize_boundary(&P->Z);
}

// -----------------------------------------------------------------------------
// 7x64-bit scalar bit accessor (little-endian words)
static inline digit_t scalar_getbit_7x64(const digit_t k[7], unsigned i)
{
    return (k[i >> 6] >> (i & 63)) & 1;
}

// -----------------------------------------------------------------------------
// xDBL_4x2x1x1w: 4-way projective point doubling over fp8_52.
//
// Each projective coordinate is one fp8_52 holding four fp2 values, matching
// pack_fp2_4x2x1_local: lanes 7..0 = < P0.im | P0.re | P1.im | P1.re | P2.im | P2.re | P3.im | P3.re >.
// This path intentionally uses the fp2_*_4x2x1w primitive family, whose fp8_52
// ABI stores real parts in even lanes and imaginary parts in odd lanes.
void xDBL_4x2x1x1w(fp8_52 *QX, fp8_52 *QZ,
                   const fp8_52 *PX, const fp8_52 *PZ,
                   const fp8_52 *A24, const fp8_52 *C24)
{
    fp8_52 t0, t1, t2, t3;

    fp2_add_4x2x1w_raw(&t0, PX, PZ);     // t0 = X+Z [4p], consumed by sqr
    fp2_sub_4x2x1w_add2p(&t1, PX, PZ);   // t1 = X-Z [4p], consumed by sqr
    fp2_sqr_4x2x1w(QX, &t0);             // QX = (X+Z)^2 [2p]
    fp2_sqr_4x2x1w(QZ, &t1);             // QZ = (X-Z)^2 [2p]
    fp2_sub_4x2x1w_add2p(&t2, QX, QZ);   // t2 = (X+Z)^2-(X-Z)^2 [4p], consumed by mul
    fp2_mul_4x2x1w(QZ, QZ, C24);         // QZ = C24*(X-Z)^2 [2p]
    fp2_mul_4x2x1w(QX, QX, QZ);          // QX = C24*(X+Z)^2*(X-Z)^2 [2p]
    fp2_mul_4x2x1w(&t3, A24, &t2);       // t3 = A24*[(X+Z)^2-(X-Z)^2] [2p]
    fp2_add_4x2x1w_raw(&t3, &t3, QZ);    // t3 = A24*t2 + C24*(X-Z)^2 [4p], consumed by mul
    fp2_mul_4x2x1w(QZ, &t3, &t2);        // QZ = (A24*t2+C24*(X-Z)^2)*t2 [2p]
}

// -----------------------------------------------------------------------------
// xDBLADD_4x2x1x1w: 4-way combined double-and-add over fp8_52.
//
// Each projective coordinate is one fp8_52 holding four fp2 values, matching
// pack_fp2_4x2x1_local: lanes 7..0 = < P0.im | P0.re | P1.im | P1.re | P2.im | P2.re | P3.im | P3.re >.
// This path intentionally uses the fp2_*_4x2x1w primitive family, whose fp8_52
// ABI stores real parts in even lanes and imaginary parts in odd lanes.
void xDBLADD_4x2x1x1w(fp8_52 *R0X, fp8_52 *R0Z,
                       fp8_52 *R1X, fp8_52 *R1Z,
                       const fp8_52 *XPQ, const fp8_52 *ZPQ,
                       const fp8_52 *A24, const fp8_52 *C24)
{
    fp8_52 t0, t1, t2;

    fp2_add_4x2x1w_raw(&t0, R0X, R0Z);    // t0 = X0+Z0 [4p], consumed by sqr/mul
    fp2_sub_4x2x1w_add2p(&t1, R0X, R0Z);  // t1 = X0-Z0 [4p], consumed by sqr/mul
    fp2_sqr_4x2x1w(R0X, &t0);             // R0X = (X0+Z0)^2 [2p]
    fp2_sub_4x2x1w_add2p(&t2, R1X, R1Z);  // t2 = X1-Z1 [4p], consumed by mul
    fp2_add_4x2x1w_raw(R1X, R1X, R1Z);    // R1X = X1+Z1 [4p], consumed by mul
    fp2_mul_4x2x1w(&t0, &t0, &t2);        // t0 = (X0+Z0)(X1-Z1) [2p]
    fp2_sqr_4x2x1w(R0Z, &t1);             // R0Z = (X0-Z0)^2 [2p]
    fp2_mul_4x2x1w(&t1, &t1, R1X);        // t1 = (X0-Z0)(X1+Z1) [2p]
    fp2_sub_4x2x1w_add2p(&t2, R0X, R0Z);  // t2 = (X0+Z0)^2-(X0-Z0)^2 [4p], consumed by mul
    fp2_mul_4x2x1w(R0Z, R0Z, C24);        // R0Z = C24*(X0-Z0)^2 [2p]
    fp2_mul_4x2x1w(R0X, R0X, R0Z);        // R0X = C24*(X0+Z0)^2*(X0-Z0)^2 [2p]
    fp2_mul_4x2x1w(R1X, A24, &t2);        // R1X = A24*t2 [2p]
    fp2_sub_4x2x1w_add2p(R1Z, &t0, &t1);  // R1.Z = u-v [4p], consumed by sqr
    fp2_add_4x2x1w_raw(R0Z, R1X, R0Z);    // R0Z = A24*t2 + C24*(X0-Z0)^2 [4p], consumed by mul
    fp2_add_4x2x1w_raw(R1X, &t0, &t1);    // R1X = u+v [4p], consumed by sqr
    fp2_mul_4x2x1w(R0Z, R0Z, &t2);        // R0Z = (A24*t2+C24*(X0-Z0)^2)*t2 [2p]
    fp2_sqr_4x2x1w(R1Z, R1Z);             // R1Z = (u-v)^2 [2p]
    fp2_sqr_4x2x1w(R1X, R1X);             // R1X = (u+v)^2 [2p]
    fp2_mul_4x2x1w(R1Z, R1Z, XPQ);        // R1Z = XPQ*(u-v)^2 [2p]
    fp2_mul_4x2x1w(R1X, R1X, ZPQ);        // R1X = ZPQ*(u+v)^2 [2p]
}

// -----------------------------------------------------------------------------
// xADD_4x2x1x1w: 4-way differential addition over fp8_52.
//
// INPUT  P,Q,D : four projective x-only points in 4x2x1w fp2 layout.
// OUTPUT R     : R = P + Q, using D = P - Q.
//   lanes 7..0 = < P0.im | P0.re | P1.im | P1.re | P2.im | P2.re | P3.im | P3.re >.
void
xADD_4x2x1x1w(fp8_52 *RX, fp8_52 *RZ,
              const fp8_52 *PX, const fp8_52 *PZ,
              const fp8_52 *QX, const fp8_52 *QZ,
              const fp8_52 *XD, const fp8_52 *ZD)
{
    fp8_52 t0, t1, t2, t3;

    fp2_add_4x2x1w_raw(&t0, PX, PZ);  // t0 = XP+ZP [4p], consumed by mul
    fp2_sub_4x2x1w_add2p(&t1, QX, QZ); // t1 = XQ-ZQ [4p], consumed by mul
    fp2_mul_4x2x1w(&t0, &t0, &t1);    // t0 = (XP+ZP)(XQ-ZQ) [2p]
    fp2_sub_4x2x1w_add2p(&t1, PX, PZ); // t1 = XP-ZP [4p], consumed by mul
    fp2_add_4x2x1w_raw(&t2, QX, QZ);  // t2 = XQ+ZQ [4p], consumed by mul
    fp2_mul_4x2x1w(&t1, &t1, &t2);    // t1 = (XP-ZP)(XQ+ZQ) [2p]
    fp2_add_4x2x1w_raw(&t2, &t0, &t1); // t2 = u+v [4p], consumed by sqr
    fp2_sub_4x2x1w_add2p(&t3, &t0, &t1); // t3 = u-v [4p], consumed by sqr
    fp2_sqr_4x2x1w(&t2, &t2);         // t2 = (u+v)^2 [2p]
    fp2_sqr_4x2x1w(&t3, &t3);         // t3 = (u-v)^2 [2p]
    fp2_mul_4x2x1w(RX, ZD, &t2);      // RX = ZD*(u+v)^2 [2p]
    fp2_mul_4x2x1w(RZ, XD, &t3);      // RZ = XD*(u-v)^2 [2p]
}

typedef struct xdbmul4_point_t
{
    fp8_52 X;
    fp8_52 Z;
} xdbmul4_point_t;

enum {
    XDBLMUL4_LANES = 4,
    XDBLMUL4_SCALAR_WORDS = 7,
    XDBLMUL4_SCALAR_MAXBITS = 64 * XDBLMUL4_SCALAR_WORDS,
    XDBLMUL4_FP2_LANE0_MASK = 0xc0,
    XDBLMUL4_FP2_LANE1_MASK = 0x30,
    XDBLMUL4_FP2_LANE2_MASK = 0x0c,
    XDBLMUL4_FP2_LANE3_MASK = 0x03
};

static __mmask8
xdbmul4_lane_mask(unsigned mask4)
{
    unsigned mask8 = 0;

    // Expand one logical bit per fp2 slot into the two physical lanes
    // holding that slot: slot0 -> lanes 7,6; slot1 -> 5,4; slot2 -> 3,2; slot3 -> 1,0.
    mask8 |= (0u - ((mask4 >> 0) & 1u)) & XDBLMUL4_FP2_LANE0_MASK;
    mask8 |= (0u - ((mask4 >> 1) & 1u)) & XDBLMUL4_FP2_LANE1_MASK;
    mask8 |= (0u - ((mask4 >> 2) & 1u)) & XDBLMUL4_FP2_LANE2_MASK;
    mask8 |= (0u - ((mask4 >> 3) & 1u)) & XDBLMUL4_FP2_LANE3_MASK;

    return (__mmask8)mask8;
}

// INPUT  P[0..3] : four RADIX-52 projective x-only points.
// OUTPUT R       : lanes 7..0 = < P0.im | P0.re | P1.im | P1.re | P2.im | P2.re | P3.im | P3.re >.
static void
xdbmul4_pack_point(xdbmul4_point_t *R, const ec_point_52t P[XDBLMUL4_LANES])
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        R->X.limb[i] = _SET(P[0].X.im[i], P[0].X.re[i],
                            P[1].X.im[i], P[1].X.re[i],
                            P[2].X.im[i], P[2].X.re[i],
                            P[3].X.im[i], P[3].X.re[i]);
        R->Z.limb[i] = _SET(P[0].Z.im[i], P[0].Z.re[i],
                            P[1].Z.im[i], P[1].Z.re[i],
                            P[2].Z.im[i], P[2].Z.re[i],
                            P[3].Z.im[i], P[3].Z.re[i]);
    }
}

static void
xdbmul4_unpack_point(ec_point_52t P[XDBLMUL4_LANES], const xdbmul4_point_t *R)
{
    // Inverse of xdbmul4_pack_point: logical slot i reads physical lanes 6-2i
    // for re and 7-2i for im.
    for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
        const int re_lane = 6 - 2 * lane;
        const int im_lane = re_lane + 1;

        get_channel_8x1w(P[lane].X.re, &R->X, re_lane);
        get_channel_8x1w(P[lane].X.im, &R->X, im_lane);
        get_channel_8x1w(P[lane].Z.re, &R->Z, re_lane);
        get_channel_8x1w(P[lane].Z.im, &R->Z, im_lane);
    }
}

static void
xdbmul4_pack_fp2(fp8_52 *R, const fp2_52t a[XDBLMUL4_LANES])
{
    // OUTPUT lanes 7..0 = < a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re >.
    for (int i = 0; i < FP52_LIMBS; i++) {
        R->limb[i] = _SET(a[0].im[i], a[0].re[i],
                          a[1].im[i], a[1].re[i],
                          a[2].im[i], a[2].re[i],
                          a[3].im[i], a[3].re[i]);
    }
}

static void
xdbmul4_set_infty(xdbmul4_point_t *R)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        R->X.limb[i] = _SET(0, ONE_52[i], 0, ONE_52[i],
                            0, ONE_52[i], 0, ONE_52[i]); // X = 1 in all four fp2 lanes
        R->Z.limb[i] = VZERO;                            // Z = 0 in all four fp2 lanes
    }
}

static void
xdbmul4_select_point(xdbmul4_point_t *R,
                     const xdbmul4_point_t *A,
                     const xdbmul4_point_t *B,
                     unsigned mask4)
{
    const __mmask8 mask8 = xdbmul4_lane_mask(mask4);

    // Per logical slot: mask bit 0 selects A, mask bit 1 selects B.
    for (int i = 0; i < FP52_LIMBS; i++) {
        R->X.limb[i] = VMBLEND(mask8, A->X.limb[i], B->X.limb[i]);
        R->Z.limb[i] = VMBLEND(mask8, A->Z.limb[i], B->Z.limb[i]);
    }
}

static void
xdbmul4_swap_points(xdbmul4_point_t *A, xdbmul4_point_t *B, unsigned mask4)
{
    const __mmask8 mask8 = xdbmul4_lane_mask(mask4);

    // Conditional xor-swap over complete fp2 slots; mask4 is public recoding state.
    for (int i = 0; i < FP52_LIMBS; i++) {
        __m512i c;

        c = VMXOR(FP52_ZERO, mask8, A->X.limb[i], B->X.limb[i]);
        A->X.limb[i] = VXOR(A->X.limb[i], c);
        B->X.limb[i] = VXOR(B->X.limb[i], c);
        c = VMXOR(FP52_ZERO, mask8, A->Z.limb[i], B->Z.limb[i]);
        A->Z.limb[i] = VXOR(A->Z.limb[i], c);
        B->Z.limb[i] = VXOR(B->Z.limb[i], c);
    }
}

static int
xdbmul4_fp2_is_zero_raw(const fp2_52t *a)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        if (a->re[i] != 0 || a->im[i] != 0) {
            return 0;
        }
    }

    return 1;
}

static int
xdbmul4_point_has_zero_coordinate(const ec_point_52t *P)
{
    return xdbmul4_fp2_is_zero_raw(&P->X) || xdbmul4_fp2_is_zero_raw(&P->Z);
}

static int
xdbmul4_any_zero_coordinate(const xdbmul4_point_t *P)
{
    ec_point_52t unpacked[XDBLMUL4_LANES];

    xdbmul4_unpack_point(unpacked, P);
    for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
        ec_point_52_normalize_boundary(&unpacked[lane]);
        if (xdbmul4_point_has_zero_coordinate(&unpacked[lane])) {
            return 1;
        }
    }

    return 0;
}

static void
xdbmul4_clear_tail_bits(digit_t scalar[XDBLMUL4_SCALAR_WORDS], unsigned kbits)
{
    const unsigned used_words = (kbits + 63u) / 64u;
    const unsigned top_bits = kbits - 64u * (used_words - 1u);
    const digit_t top_mask = (top_bits == 64u) ? ~(digit_t)0 : (((digit_t)1 << top_bits) - 1u);

    scalar[used_words - 1u] &= top_mask;
    for (unsigned w = used_words; w < XDBLMUL4_SCALAR_WORDS; w++) {
        scalar[w] = 0;
    }
}

static void
xdbmul4_sub_one(digit_t scalar[XDBLMUL4_SCALAR_WORDS], unsigned kbits)
{
    digit_t borrow = 1;

    for (unsigned w = 0; w < XDBLMUL4_SCALAR_WORDS; w++) {
        const digit_t x = scalar[w];

        scalar[w] = x - borrow;
        borrow &= (digit_t)(x == 0);
        if (!borrow) {
            break;
        }
    }
    xdbmul4_clear_tail_bits(scalar, kbits);
}

static void
xdbmul4_shiftr1(digit_t scalar[XDBLMUL4_SCALAR_WORDS])
{
    digit_t carry = 0;

    for (int w = XDBLMUL4_SCALAR_WORDS - 1; w >= 0; w--) {
        const digit_t x = scalar[w];

        scalar[w] = (x >> 1) | (carry << 63);
        carry = x & 1u;
    }
}

static void
xdbmul4_recode(uint8_t r_table[XDBLMUL4_LANES][2 * XDBLMUL4_SCALAR_MAXBITS],
               uint8_t sigma[XDBLMUL4_LANES][2],
               uint8_t k0[XDBLMUL4_LANES],
               uint8_t l0[XDBLMUL4_LANES],
               const digit_t k[XDBLMUL4_LANES][XDBLMUL4_SCALAR_WORDS],
               const digit_t l[XDBLMUL4_LANES][XDBLMUL4_SCALAR_WORDS],
               unsigned kbits)
{
    // Per lane, make k/l odd by subtracting one from even inputs, then emit
    // r_table[2*bit+0/1] and the running sigma pair used by Algorithm 8.8.
    for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
        digit_t k_t[XDBLMUL4_SCALAR_WORDS];
        digit_t l_t[XDBLMUL4_SCALAR_WORDS];
        uint8_t pre_sigma0 = 0;

        memcpy(k_t, k[lane], sizeof(k_t));
        memcpy(l_t, l[lane], sizeof(l_t));
        xdbmul4_clear_tail_bits(k_t, kbits);
        xdbmul4_clear_tail_bits(l_t, kbits);

        k0[lane] = (uint8_t)(k_t[0] & 1u);
        l0[lane] = (uint8_t)(l_t[0] & 1u);

        if (k0[lane] == 0 && l0[lane] == 1) {
            sigma[lane][0] = 1;
            sigma[lane][1] = 0;
        } else {
            sigma[lane][0] = 0;
            sigma[lane][1] = 1;
        }

        if (k0[lane] == 0) {
            xdbmul4_sub_one(k_t, kbits);
        }
        if (l0[lane] == 0) {
            xdbmul4_sub_one(l_t, kbits);
        }

        for (unsigned bit = 0; bit < kbits; bit++) {
            if ((sigma[lane][0] ^ pre_sigma0) & 1u) {
                for (int w = 0; w < XDBLMUL4_SCALAR_WORDS; w++) {
                    digit_t t = k_t[w];

                    k_t[w] = l_t[w];
                    l_t[w] = t;
                }
            }

            const uint8_t bs1_i = (uint8_t)(k_t[0] & 1u);
            const uint8_t bs2_i = (uint8_t)(l_t[0] & 1u);
            uint8_t bs1_ip1 = 0;
            uint8_t bs2_ip1 = 0;

            if (bit != kbits - 1u) {
                xdbmul4_shiftr1(k_t);
                xdbmul4_shiftr1(l_t);
                bs1_ip1 = (uint8_t)(k_t[0] & 1u);
                bs2_ip1 = (uint8_t)(l_t[0] & 1u);
            }

            r_table[lane][2 * bit] = (uint8_t)(bs1_i ^ bs1_ip1);
            r_table[lane][2 * bit + 1] = (uint8_t)(bs2_i ^ bs2_ip1);

            pre_sigma0 = sigma[lane][0];
            if (r_table[lane][2 * bit + 1]) {
                uint8_t t = sigma[lane][0];

                sigma[lane][0] = sigma[lane][1];
                sigma[lane][1] = t;
            }
        }
    }
}

// INPUT  P, Q, D : four packed x-only points in 4x2x1w fp2 layout.
// OUTPUT R       : R = P + Q, using D = P - Q.
static void
xdbmul4_xadd(xdbmul4_point_t *R,
             const xdbmul4_point_t *P,
             const xdbmul4_point_t *Q,
             const xdbmul4_point_t *D)
{
    fp8_52 t0, t1, t2, t3;

    fp2_add_4x2x1w_raw(&t0, &P->X, &P->Z);     // t0 = XP+ZP [4p], consumed by mul
    fp2_sub_4x2x1w_add2p(&t1, &Q->X, &Q->Z);   // t1 = XQ-ZQ [4p], consumed by mul
    fp2_mul_4x2x1w(&t0, &t0, &t1);      // t0 = (XP+ZP)(XQ-ZQ) [2p]
    fp2_sub_4x2x1w_add2p(&t1, &P->X, &P->Z);   // t1 = XP-ZP [4p], consumed by mul
    fp2_add_4x2x1w_raw(&t2, &Q->X, &Q->Z);     // t2 = XQ+ZQ [4p], consumed by mul
    fp2_mul_4x2x1w(&t1, &t1, &t2);      // t1 = (XP-ZP)(XQ+ZQ) [2p]
    fp2_add_4x2x1w_raw(&t2, &t0, &t1);         // t2 = u+v [4p], consumed by sqr
    fp2_sub_4x2x1w_add2p(&t3, &t0, &t1);       // t3 = u-v [4p], consumed by sqr
    fp2_sqr_4x2x1w(&t2, &t2);           // t2 = (u+v)^2 [2p]
    fp2_sqr_4x2x1w(&t3, &t3);           // t3 = (u-v)^2 [2p]
    fp2_mul_4x2x1w(&R->X, &D->Z, &t2);  // X(P+Q) = ZD*(u+v)^2 [2p]
    fp2_mul_4x2x1w(&R->Z, &D->X, &t3);  // Z(P+Q) = XD*(u-v)^2 [2p]
}

// INPUT  P          : four packed x-only points in 4x2x1w fp2 layout.
// INPUT  A24plus,C24: packed curve constants, A24plus=A+2C and C24=4C.
// OUTPUT Q          : Q = 2P.
static void
xdbmul4_xdbl(xdbmul4_point_t *Q,
             const xdbmul4_point_t *P,
             const fp8_52 *A24plus,
             const fp8_52 *C24)
{
    fp8_52 t0, t1, t2, t3;

    fp2_add_4x2x1w_raw(&t0, &P->X, &P->Z);      // t0 = X+Z [4p], consumed by sqr
    fp2_sub_4x2x1w_add2p(&t1, &P->X, &P->Z);    // t1 = X-Z [4p], consumed by sqr
    fp2_sqr_4x2x1w(&t0, &t0);               // t0 = (X+Z)^2 [2p]
    fp2_sqr_4x2x1w(&t1, &t1);               // t1 = (X-Z)^2 [2p]
    fp2_sub_4x2x1w_add2p(&t2, &t0, &t1);    // t2 = (X+Z)^2 - (X-Z)^2 [4p], consumed by mul
    fp2_mul_4x2x1w(&Q->Z, C24, &t1);        // QZ = C24*(X-Z)^2 [2p]
    fp2_mul_4x2x1w(&Q->X, &t0, &Q->Z);      // QX = C24*(X-Z)^2*(X+Z)^2 [2p]
    fp2_mul_4x2x1w(&t3, A24plus, &t2);      // t3 = A24plus*((X+Z)^2-(X-Z)^2) [2p]
    fp2_add_4x2x1w_raw(&t3, &t3, &Q->Z);    // t3 = A24plus*t2 + C24*(X-Z)^2 [4p], consumed by mul
    fp2_mul_4x2x1w(&Q->Z, &t3, &t2);        // QZ = t3*t2 [2p]
}

static void
xdbmul_small_set_infty(ec_point_52t *P)
{
    memcpy(P->X.re, ONE_52, sizeof(P->X.re));
    memset(P->X.im, 0, sizeof(P->X.im));
    memset(P->Z.re, 0, sizeof(P->Z.re));
    memset(P->Z.im, 0, sizeof(P->Z.im));
}

static void
xdbmul_small_select_fp2(fp2_52t *R, const fp2_52t *A, const fp2_52t *B, unsigned bit)
{
    const digit_t mask = (digit_t)0 - (digit_t)(bit & 1u);

    for (int i = 0; i < FP52_LIMBS; i++) {
        R->re[i] = (A->re[i] & ~mask) | (B->re[i] & mask);
        R->im[i] = (A->im[i] & ~mask) | (B->im[i] & mask);
    }
}

static void
xdbmul_small_select_point(ec_point_52t *R,
                          const ec_point_52t *A,
                          const ec_point_52t *B,
                          unsigned bit)
{
    xdbmul_small_select_fp2(&R->X, &A->X, &B->X, bit);
    xdbmul_small_select_fp2(&R->Z, &A->Z, &B->Z, bit);
}

static void
xdbmul_small_swap_fp2(fp2_52t *A, fp2_52t *B, unsigned bit)
{
    const digit_t mask = (digit_t)0 - (digit_t)(bit & 1u);

    for (int i = 0; i < FP52_LIMBS; i++) {
        digit_t c = mask & (A->re[i] ^ B->re[i]);

        A->re[i] ^= c;
        B->re[i] ^= c;
        c = mask & (A->im[i] ^ B->im[i]);
        A->im[i] ^= c;
        B->im[i] ^= c;
    }
}

static void
xdbmul_small_swap_points(ec_point_52t *A, ec_point_52t *B, unsigned bit)
{
    xdbmul_small_swap_fp2(&A->X, &B->X, bit);
    xdbmul_small_swap_fp2(&A->Z, &B->Z, bit);
}

static void
xdbmul_small_select_kbits1(ec_point_52t *S,
                           const ec_point_52t *P,
                           const digit_t k[XDBLMUL4_SCALAR_WORDS],
                           const ec_point_52t *Q,
                           const digit_t l[XDBLMUL4_SCALAR_WORDS],
                           const ec_point_52t *PmQ)
{
    const unsigned bitk = (unsigned)(k[0] & 1u);
    const unsigned bitl = (unsigned)(l[0] & 1u);
    ec_point_52t O;

    xdbmul_small_set_infty(&O);
    *S = O;
    xdbmul_small_select_point(S, S, P, bitk);
    xdbmul_small_select_point(S, S, Q, (bitk ^ 1u) & bitl);
    xdbmul_small_select_point(S, S, PmQ, bitk & bitl);
}

static void
xdbmul_recode_one(uint8_t r_table[2 * XDBLMUL4_SCALAR_MAXBITS],
                  uint8_t sigma[2],
                  uint8_t *k0,
                  uint8_t *l0,
                  const digit_t k[XDBLMUL4_SCALAR_WORDS],
                  const digit_t l[XDBLMUL4_SCALAR_WORDS],
                  unsigned kbits)
{
    digit_t k_t[XDBLMUL4_SCALAR_WORDS];
    digit_t l_t[XDBLMUL4_SCALAR_WORDS];
    uint8_t pre_sigma0 = 0;

    memcpy(k_t, k, sizeof(k_t));
    memcpy(l_t, l, sizeof(l_t));
    xdbmul4_clear_tail_bits(k_t, kbits);
    xdbmul4_clear_tail_bits(l_t, kbits);

    *k0 = (uint8_t)(k_t[0] & 1u);
    *l0 = (uint8_t)(l_t[0] & 1u);
    if (*k0 == 0 && *l0 == 1) {
        sigma[0] = 1;
        sigma[1] = 0;
    } else {
        sigma[0] = 0;
        sigma[1] = 1;
    }

    if (*k0 == 0) {
        xdbmul4_sub_one(k_t, kbits);
    }
    if (*l0 == 0) {
        xdbmul4_sub_one(l_t, kbits);
    }

    for (unsigned bit = 0; bit < kbits; bit++) {
        if ((sigma[0] ^ pre_sigma0) & 1u) {
            for (int w = 0; w < XDBLMUL4_SCALAR_WORDS; w++) {
                digit_t t = k_t[w];

                k_t[w] = l_t[w];
                l_t[w] = t;
            }
        }

        const uint8_t bs1_i = (uint8_t)(k_t[0] & 1u);
        const uint8_t bs2_i = (uint8_t)(l_t[0] & 1u);
        uint8_t bs1_ip1 = 0;
        uint8_t bs2_ip1 = 0;

        if (bit != kbits - 1u) {
            xdbmul4_shiftr1(k_t);
            xdbmul4_shiftr1(l_t);
            bs1_ip1 = (uint8_t)(k_t[0] & 1u);
            bs2_ip1 = (uint8_t)(l_t[0] & 1u);
        }

        r_table[2 * bit] = (uint8_t)(bs1_i ^ bs1_ip1);
        r_table[2 * bit + 1] = (uint8_t)(bs2_i ^ bs2_ip1);

        pre_sigma0 = sigma[0];
        if (r_table[2 * bit + 1]) {
            uint8_t t = sigma[0];

            sigma[0] = sigma[1];
            sigma[1] = t;
        }
    }
}

static void
xdbmul4_pack_fp2_ptrs(fp8_52 *R,
                      const fp2_52t *a0,
                      const fp2_52t *a1,
                      const fp2_52t *a2,
                      const fp2_52t *a3)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        R->limb[i] = _SET(a0->im[i], a0->re[i],
                          a1->im[i], a1->re[i],
                          a2->im[i], a2->re[i],
                          a3->im[i], a3->re[i]);
    }
}

static void
xdbmul4_unpack_fp2_slot(fp2_52t *R, const fp8_52 *A, unsigned slot)
{
    const int re_lane = 6 - 2 * (int)slot;
    const int im_lane = re_lane + 1;

    get_channel_8x1w(R->re, A, re_lane);
    get_channel_8x1w(R->im, A, im_lane);
}

// INPUT  A slots 0..3: < a0 | a1 | a2 | a3 >, each fp2 value in 4x2 lane pairs.
// OUTPUT R slots 0..3: < a0+a1 | a0-a1 | a2+a3 | a2-a3 >, add slots [4p], sub slots [4p].
static void
xdbmul4_pair_sumdiff(fp8_52 *R, const fp8_52 *A)
{
    fp8_52 rev, sum, diff, diff_rev;

    for (int i = 0; i < FP52_LIMBS; i++) {
        rev.limb[i] = VPERM(A->limb[i], 0x4e);
    }
    fp2_add_4x2x1w_raw(&sum, A, &rev);       // sum [4p], consumed by sqr after packing
    fp2_sub_4x2x1w_add2p(&diff, A, &rev);    // diff [4p], consumed by sqr after packing
    for (int i = 0; i < FP52_LIMBS; i++) {
        diff_rev.limb[i] = VPERM(diff.limb[i], 0x4e);
        R->limb[i] = VMBLEND(XDBLMUL4_FP2_LANE1_MASK | XDBLMUL4_FP2_LANE3_MASK,
                             sum.limb[i], diff_rev.limb[i]);
    }
}

// INPUT  D0,D1: two projective x-only points.
// OUTPUT S slots 0..3: < (D0.X+D0.Z)^2 | (D0.X-D0.Z)^2 |
//                       (D1.X+D1.Z)^2 | (D1.X-D1.Z)^2 >, all [2p].
static void
xdbmul_dbl_squares_2x(fp8_52 *S,
                      const ec_point_52t *D0,
                      const ec_point_52t *D1)
{
    fp8_52 x, z, x_plus_z, x_minus_z, sq_in;

    xdbmul4_pack_fp2_ptrs(&x, &D0->X, &D0->X, &D1->X, &D1->X);
    xdbmul4_pack_fp2_ptrs(&z, &D0->Z, &D0->Z, &D1->Z, &D1->Z);
    fp2_add_4x2x1w_raw(&x_plus_z, &x, &z);       // x_plus_z [4p], consumed by sqr
    fp2_sub_4x2x1w_add2p(&x_minus_z, &x, &z);    // x_minus_z [4p], consumed by sqr
    for (int i = 0; i < FP52_LIMBS; i++) {
        sq_in.limb[i] = VMBLEND(XDBLMUL4_FP2_LANE1_MASK | XDBLMUL4_FP2_LANE3_MASK,
                                x_plus_z.limb[i], x_minus_z.limb[i]);
    }
    fp2_sqr_4x2x1w(S, &sq_in);              // S = (X+Z)^2 | (X-Z)^2 [2p]
}

// INPUT  A0,B0,A1,B1: two xADD point pairs.
// OUTPUT UV slots 0..3: < u0 | v0 | u1 | v1 > where
//        u=(XA+ZA)(XB-ZB), v=(XA-ZA)(XB+ZB), all [2p].
static void
xdbmul_xadd_uv_2x(fp8_52 *UV,
                  const ec_point_52t *A0,
                  const ec_point_52t *B0,
                  const ec_point_52t *A1,
                  const ec_point_52t *B1)
{
    fp8_52 ax, az, bx, bz;
    fp8_52 a_plus, a_minus, b_plus, b_minus;
    fp8_52 left, right;

    xdbmul4_pack_fp2_ptrs(&ax, &A0->X, &A0->X, &A1->X, &A1->X);
    xdbmul4_pack_fp2_ptrs(&az, &A0->Z, &A0->Z, &A1->Z, &A1->Z);
    xdbmul4_pack_fp2_ptrs(&bx, &B0->X, &B0->X, &B1->X, &B1->X);
    xdbmul4_pack_fp2_ptrs(&bz, &B0->Z, &B0->Z, &B1->Z, &B1->Z);

    fp2_add_4x2x1w_raw(&a_plus, &ax, &az);       // a_plus [4p], consumed by mul
    fp2_sub_4x2x1w_add2p(&a_minus, &ax, &az);    // a_minus [4p], consumed by mul
    fp2_add_4x2x1w_raw(&b_plus, &bx, &bz);       // b_plus [4p], consumed by mul
    fp2_sub_4x2x1w_add2p(&b_minus, &bx, &bz);    // b_minus [4p], consumed by mul
    for (int i = 0; i < FP52_LIMBS; i++) {
        left.limb[i] = VMBLEND(XDBLMUL4_FP2_LANE1_MASK | XDBLMUL4_FP2_LANE3_MASK,
                               a_plus.limb[i], a_minus.limb[i]);
        right.limb[i] = VMBLEND(XDBLMUL4_FP2_LANE0_MASK | XDBLMUL4_FP2_LANE2_MASK,
                                b_plus.limb[i], b_minus.limb[i]);
    }
    fp2_mul_4x2x1w(UV, &left, &right);      // UV = u | v for both additions [2p]
}

// INPUT  E0,E1: affine/projective xADD differences for the two pairs.
// OUTPUT R0,R1: two xADD results in scalar fp2_52 point form.
static void
xdbmul_xadd_pair_4x2x1w(ec_point_52t *R0,
                        ec_point_52t *R1,
                        const ec_point_52t *A0,
                        const ec_point_52t *B0,
                        const ec_point_52t *E0,
                        const ec_point_52t *A1,
                        const ec_point_52t *B1,
                        const ec_point_52t *E1)
{
    fp8_52 uv, sq_in, sq, left, right, out;
    fp2_52t sx0, sz0, sx1, sz1;

    xdbmul_xadd_uv_2x(&uv, A0, B0, A1, B1);
    xdbmul4_pair_sumdiff(&sq_in, &uv);
    fp2_sqr_4x2x1w(&sq, &sq_in);            // sq = (u+v)^2 | (u-v)^2 [2p]

    xdbmul4_unpack_fp2_slot(&sx0, &sq, 0);
    xdbmul4_unpack_fp2_slot(&sz0, &sq, 1);
    xdbmul4_unpack_fp2_slot(&sx1, &sq, 2);
    xdbmul4_unpack_fp2_slot(&sz1, &sq, 3);
    xdbmul4_pack_fp2_ptrs(&left, &E0->Z, &E0->X, &E1->Z, &E1->X);
    xdbmul4_pack_fp2_ptrs(&right, &sx0, &sz0, &sx1, &sz1);
    fp2_mul_4x2x1w(&out, &left, &right);    // out = E.Z*SX | E.X*SZ for both lanes [2p]

    xdbmul4_unpack_fp2_slot(&R0->X, &out, 0);
    xdbmul4_unpack_fp2_slot(&R0->Z, &out, 1);
    xdbmul4_unpack_fp2_slot(&R1->X, &out, 2);
    xdbmul4_unpack_fp2_slot(&R1->Z, &out, 3);
}

static void
xdbmul_step_1x_4x2x1w(ec_point_52t T[3],
                      const ec_point_52t *D,
                      const ec_point_52t *A1,
                      const ec_point_52t *B1,
                      const ec_point_52t *E1,
                      const ec_point_52t *A2,
                      const ec_point_52t *B2,
                      const ec_point_52t *E2,
                      const fp2_52t *A24plus,
                      const fp2_52t *C24)
{
    // One Algorithm 8.8 step for one scalar pair:
    //   T[0] = xDBL(D), T[1] = xADD(A1,B1,E1), T[2] = xADD(A2,B2,E2).
    // The schedule packs one xDBL and two xADDs into fp8_52 slots 0..3.
    fp8_52 dbl_sq, uv, add_sq_in, add_sq;
    fp8_52 m1_left, m1_right, m1_out;
    fp8_52 m2_left, m2_right, m2_out;
    fp2_52t dbl_aa, dbl_bb, dbl_e, dbl_z0, dbl_t, dbl_t_z0;
    fp2_52t add1_sx, add1_sz, add2_sx, add2_sz;
    fp8_52 dbl_sub_a, dbl_sub_b, dbl_sub_r, dbl_add_a, dbl_add_b, dbl_add_r;

    xdbmul_dbl_squares_2x(&dbl_sq, D, D);          // S0: aa,bb,dummy,dummy
    xdbmul4_unpack_fp2_slot(&dbl_aa, &dbl_sq, 0);
    xdbmul4_unpack_fp2_slot(&dbl_bb, &dbl_sq, 1);
    xdbmul4_pack_fp2_ptrs(&dbl_sub_a, &dbl_aa, &dbl_aa, &dbl_aa, &dbl_aa);
    xdbmul4_pack_fp2_ptrs(&dbl_sub_b, &dbl_bb, &dbl_bb, &dbl_bb, &dbl_bb);
    fp2_sub_4x2x1w_add2p(&dbl_sub_r, &dbl_sub_a, &dbl_sub_b); // dbl_e = aa-bb [4p], consumed by M1/M2
    xdbmul4_unpack_fp2_slot(&dbl_e, &dbl_sub_r, 0);

    xdbmul_xadd_uv_2x(&uv, A1, B1, A2, B2);        // M0: add1 u/v, add2 u/v
    xdbmul4_pair_sumdiff(&add_sq_in, &uv);
    fp2_sqr_4x2x1w(&add_sq, &add_sq_in);           // S1: add square pairs [2p]
    xdbmul4_unpack_fp2_slot(&add1_sx, &add_sq, 0);
    xdbmul4_unpack_fp2_slot(&add1_sz, &add_sq, 1);
    xdbmul4_unpack_fp2_slot(&add2_sx, &add_sq, 2);
    xdbmul4_unpack_fp2_slot(&add2_sz, &add_sq, 3);

    xdbmul4_pack_fp2_ptrs(&m1_left, C24, A24plus, &E1->Z, &E1->X);
    xdbmul4_pack_fp2_ptrs(&m1_right, &dbl_bb, &dbl_e, &add1_sx, &add1_sz);
    fp2_mul_4x2x1w(&m1_out, &m1_left, &m1_right);  // M1: dbl z0/t and add1 [2p]
    xdbmul4_unpack_fp2_slot(&dbl_z0, &m1_out, 0);
    xdbmul4_unpack_fp2_slot(&dbl_t, &m1_out, 1);
    xdbmul4_unpack_fp2_slot(&T[1].X, &m1_out, 2);
    xdbmul4_unpack_fp2_slot(&T[1].Z, &m1_out, 3);
    xdbmul4_pack_fp2_ptrs(&dbl_add_a, &dbl_t, &dbl_t, &dbl_t, &dbl_t);
    xdbmul4_pack_fp2_ptrs(&dbl_add_b, &dbl_z0, &dbl_z0, &dbl_z0, &dbl_z0);
    fp2_add_4x2x1w_raw(&dbl_add_r, &dbl_add_a, &dbl_add_b); // dbl_t_z0 = t+z0 [4p], consumed by M2
    xdbmul4_unpack_fp2_slot(&dbl_t_z0, &dbl_add_r, 0);

    xdbmul4_pack_fp2_ptrs(&m2_left, &dbl_aa, &dbl_t_z0, &E2->Z, &E2->X);
    xdbmul4_pack_fp2_ptrs(&m2_right, &dbl_z0, &dbl_e, &add2_sx, &add2_sz);
    fp2_mul_4x2x1w(&m2_out, &m2_left, &m2_right);  // M2: dbl output and add2 [2p]
    xdbmul4_unpack_fp2_slot(&T[0].X, &m2_out, 0);
    xdbmul4_unpack_fp2_slot(&T[0].Z, &m2_out, 1);
    xdbmul4_unpack_fp2_slot(&T[2].X, &m2_out, 2);
    xdbmul4_unpack_fp2_slot(&T[2].Z, &m2_out, 3);
}

static void
xdbmul_step_2x_4x2x1w(ec_point_52t T[2][3],
                      const ec_point_52t D[2],
                      const ec_point_52t A0[2],
                      const ec_point_52t B0[2],
                      const ec_point_52t E0[2],
                      const ec_point_52t A1[2],
                      const ec_point_52t B1[2],
                      const ec_point_52t E1[2],
                      const fp2_52t A24plus[2],
                      const fp2_52t C24[2])
{
    // Two independent Algorithm 8.8 steps:
    //   T[lane][0] = xDBL(D[lane]),
    //   T[lane][1/2] = xADD(A0/B0/E0) and xADD(A1/B1/E1).
    // Slots 0,1 carry instance 0; slots 2,3 carry instance 1.
    fp8_52 dbl_sq, m0_left, m0_right, m0_out;
    fp8_52 uv0, sq0_in, sq0;
    fp8_52 uv1, sq1_in, sq1;
    fp8_52 m3_left, m3_right, m3_out;
    fp8_52 m4_left, m4_right, m4_out;
    fp8_52 m5_left, m5_right, m5_out;
    fp8_52 dbl_sub_a, dbl_sub_b, dbl_sub_r, dbl_add_a, dbl_add_b, dbl_add_r;
    fp2_52t dbl_aa[2], dbl_bb[2], dbl_e[2], dbl_z0[2], dbl_t[2], dbl_t_z0[2];
    fp2_52t add0_sx[2], add0_sz[2], add1_sx[2], add1_sz[2];

    xdbmul_dbl_squares_2x(&dbl_sq, &D[0], &D[1]);  // S0: both xDBL square pairs
    xdbmul4_unpack_fp2_slot(&dbl_aa[0], &dbl_sq, 0);
    xdbmul4_unpack_fp2_slot(&dbl_bb[0], &dbl_sq, 1);
    xdbmul4_unpack_fp2_slot(&dbl_aa[1], &dbl_sq, 2);
    xdbmul4_unpack_fp2_slot(&dbl_bb[1], &dbl_sq, 3);
    xdbmul4_pack_fp2_ptrs(&dbl_sub_a, &dbl_aa[0], &dbl_aa[0], &dbl_aa[1], &dbl_aa[1]);
    xdbmul4_pack_fp2_ptrs(&dbl_sub_b, &dbl_bb[0], &dbl_bb[0], &dbl_bb[1], &dbl_bb[1]);
    fp2_sub_4x2x1w_add2p(&dbl_sub_r, &dbl_sub_a, &dbl_sub_b); // dbl_e0|dbl_e0|dbl_e1|dbl_e1 [4p]
    xdbmul4_unpack_fp2_slot(&dbl_e[0], &dbl_sub_r, 0);
    xdbmul4_unpack_fp2_slot(&dbl_e[1], &dbl_sub_r, 2);

    xdbmul4_pack_fp2_ptrs(&m0_left, &C24[0], &A24plus[0], &C24[1], &A24plus[1]);
    xdbmul4_pack_fp2_ptrs(&m0_right, &dbl_bb[0], &dbl_e[0], &dbl_bb[1], &dbl_e[1]);
    fp2_mul_4x2x1w(&m0_out, &m0_left, &m0_right);  // M0: both dbl z0/t pairs [2p]
    xdbmul4_unpack_fp2_slot(&dbl_z0[0], &m0_out, 0);
    xdbmul4_unpack_fp2_slot(&dbl_t[0], &m0_out, 1);
    xdbmul4_unpack_fp2_slot(&dbl_z0[1], &m0_out, 2);
    xdbmul4_unpack_fp2_slot(&dbl_t[1], &m0_out, 3);
    xdbmul4_pack_fp2_ptrs(&dbl_add_a, &dbl_t[0], &dbl_t[0], &dbl_t[1], &dbl_t[1]);
    xdbmul4_pack_fp2_ptrs(&dbl_add_b, &dbl_z0[0], &dbl_z0[0], &dbl_z0[1], &dbl_z0[1]);
    fp2_add_4x2x1w_raw(&dbl_add_r, &dbl_add_a, &dbl_add_b); // dbl_t_z0 pairs [4p], consumed by M3
    xdbmul4_unpack_fp2_slot(&dbl_t_z0[0], &dbl_add_r, 0);
    xdbmul4_unpack_fp2_slot(&dbl_t_z0[1], &dbl_add_r, 2);

    xdbmul_xadd_uv_2x(&uv0, &A0[0], &B0[0], &A1[0], &B1[0]); // M1
    xdbmul4_pair_sumdiff(&sq0_in, &uv0);
    fp2_sqr_4x2x1w(&sq0, &sq0_in);                         // S1 [2p]
    xdbmul4_unpack_fp2_slot(&add0_sx[0], &sq0, 0);
    xdbmul4_unpack_fp2_slot(&add0_sz[0], &sq0, 1);
    xdbmul4_unpack_fp2_slot(&add1_sx[0], &sq0, 2);
    xdbmul4_unpack_fp2_slot(&add1_sz[0], &sq0, 3);

    xdbmul_xadd_uv_2x(&uv1, &A0[1], &B0[1], &A1[1], &B1[1]); // M2
    xdbmul4_pair_sumdiff(&sq1_in, &uv1);
    fp2_sqr_4x2x1w(&sq1, &sq1_in);                         // S2 [2p]
    xdbmul4_unpack_fp2_slot(&add0_sx[1], &sq1, 0);
    xdbmul4_unpack_fp2_slot(&add0_sz[1], &sq1, 1);
    xdbmul4_unpack_fp2_slot(&add1_sx[1], &sq1, 2);
    xdbmul4_unpack_fp2_slot(&add1_sz[1], &sq1, 3);

    xdbmul4_pack_fp2_ptrs(&m3_left, &dbl_aa[0], &dbl_t_z0[0], &dbl_aa[1], &dbl_t_z0[1]);
    xdbmul4_pack_fp2_ptrs(&m3_right, &dbl_z0[0], &dbl_e[0], &dbl_z0[1], &dbl_e[1]);
    fp2_mul_4x2x1w(&m3_out, &m3_left, &m3_right);           // M3: both xDBL outputs [2p]
    xdbmul4_unpack_fp2_slot(&T[0][0].X, &m3_out, 0);
    xdbmul4_unpack_fp2_slot(&T[0][0].Z, &m3_out, 1);
    xdbmul4_unpack_fp2_slot(&T[1][0].X, &m3_out, 2);
    xdbmul4_unpack_fp2_slot(&T[1][0].Z, &m3_out, 3);

    xdbmul4_pack_fp2_ptrs(&m4_left, &E0[0].Z, &E0[0].X, &E1[0].Z, &E1[0].X);
    xdbmul4_pack_fp2_ptrs(&m4_right, &add0_sx[0], &add0_sz[0], &add1_sx[0], &add1_sz[0]);
    fp2_mul_4x2x1w(&m4_out, &m4_left, &m4_right);           // M4: instance 0 xADD outputs [2p]
    xdbmul4_unpack_fp2_slot(&T[0][1].X, &m4_out, 0);
    xdbmul4_unpack_fp2_slot(&T[0][1].Z, &m4_out, 1);
    xdbmul4_unpack_fp2_slot(&T[0][2].X, &m4_out, 2);
    xdbmul4_unpack_fp2_slot(&T[0][2].Z, &m4_out, 3);

    xdbmul4_pack_fp2_ptrs(&m5_left, &E0[1].Z, &E0[1].X, &E1[1].Z, &E1[1].X);
    xdbmul4_pack_fp2_ptrs(&m5_right, &add0_sx[1], &add0_sz[1], &add1_sx[1], &add1_sz[1]);
    fp2_mul_4x2x1w(&m5_out, &m5_left, &m5_right);           // M5: instance 1 xADD outputs [2p]
    xdbmul4_unpack_fp2_slot(&T[1][1].X, &m5_out, 0);
    xdbmul4_unpack_fp2_slot(&T[1][1].Z, &m5_out, 1);
    xdbmul4_unpack_fp2_slot(&T[1][2].X, &m5_out, 2);
    xdbmul4_unpack_fp2_slot(&T[1][2].Z, &m5_out, 3);
}

int
xDBLMUL_1x_4x2x1w(ec_point_52t *S,
                  const ec_point_52t *P,
                  const digit_t k[XDBLMUL4_SCALAR_WORDS],
                  const ec_point_52t *Q,
                  const digit_t l[XDBLMUL4_SCALAR_WORDS],
                  const ec_point_52t *PmQ,
                  unsigned kbits,
                  const fp2_52t *A24plus,
                  const fp2_52t *C24)
{
    uint8_t r_table[2 * XDBLMUL4_SCALAR_MAXBITS] = { 0 };
    uint8_t sigma[2] = { 0 };
    uint8_t k0 = 0;
    uint8_t l0 = 0;
    ec_point_52t R[3], T[3];
    ec_point_52t DIFF1a, DIFF1b, DIFF2a, DIFF2b;

    if (kbits > XDBLMUL4_SCALAR_MAXBITS) {
        kbits = XDBLMUL4_SCALAR_MAXBITS;
    }
    if (kbits == 0) {
        xdbmul_small_set_infty(S);
        return 1;
    }
    if (kbits == 1) {
        if (xdbmul4_fp2_is_zero_raw(&PmQ->Z)) {
            return 0;
        }
        xdbmul_small_select_kbits1(S, P, k, Q, l, PmQ);
        return 1;
    }
    if (xdbmul4_point_has_zero_coordinate(P) ||
        xdbmul4_point_has_zero_coordinate(Q) ||
        xdbmul4_point_has_zero_coordinate(PmQ)) {
        return 0;
    }

    xdbmul_recode_one(r_table, sigma, &k0, &l0, k, l, kbits);
    // Initial state after recoding:
    //   R0 = O, R1/R2 = P,Q ordered by sigma0, DIFF1 = R1-R2,
    //   DIFF2 alternates between P+Q and P-Q.
    xdbmul_small_set_infty(&R[0]);
    xdbmul_small_select_point(&R[1], P, Q, sigma[0]);
    xdbmul_small_select_point(&R[2], Q, P, sigma[0]);
    DIFF1a = R[1];
    DIFF1b = R[2];
    xdbmul_xadd_pair_4x2x1w(&R[2], &T[0], &R[2], &R[1], PmQ, &R[2], &R[1], PmQ);
    ec_point_52_normalize_boundary(&R[2]);
    if (xdbmul4_point_has_zero_coordinate(&R[2])) {
        return 0;
    }
    DIFF2a = R[2];
    DIFF2b = *PmQ;

    for (int bit_index = (int)kbits - 1; bit_index >= 0; bit_index--) {
        const uint8_t r0 = r_table[2 * (unsigned)bit_index];
        const uint8_t r1 = r_table[2 * (unsigned)bit_index + 1];
        const uint8_t h = (uint8_t)(r0 + r1);
        ec_point_52t D, A1, B1;

        // h selects the doubled point; r1 selects the adjacent xADD edge.
        xdbmul_small_select_point(&D, &R[0], &R[1], h & 1u);
        xdbmul_small_select_point(&D, &D, &R[2], h >> 1);
        xdbmul_small_select_point(&A1, &R[0], &R[1], r1);
        xdbmul_small_select_point(&B1, &R[1], &R[2], r1);
        xdbmul_small_swap_points(&DIFF1a, &DIFF1b, r1);

        xdbmul_step_1x_4x2x1w(T, &D, &A1, &B1, &DIFF1a,
                              &R[0], &R[2], &DIFF2a, A24plus, C24);
        xdbmul_small_swap_points(&DIFF2a, &DIFF2b, h & 1u);
        R[0] = T[0];
        R[1] = T[1];
        R[2] = T[2];
    }

    *S = R[1];
    // Undo the even/even and odd/odd endpoint shift introduced by the recoding.
    xdbmul_small_select_point(S, S, &R[0], (unsigned)((k0 ^ 1u) & (l0 ^ 1u)));
    xdbmul_small_select_point(S, S, &R[2], (unsigned)(k0 & l0));
    return 1;
}

int
xDBLMUL_2x_4x2x1w(ec_point_52t S[2],
                  const ec_point_52t P[2],
                  const digit_t k[2][XDBLMUL4_SCALAR_WORDS],
                  const ec_point_52t Q[2],
                  const digit_t l[2][XDBLMUL4_SCALAR_WORDS],
                  const ec_point_52t PmQ[2],
                  const unsigned kbits[2],
                  const fp2_52t A24plus[2],
                  const fp2_52t C24[2])
{
    uint8_t r_table[2][2 * XDBLMUL4_SCALAR_MAXBITS] = {{ 0 }};
    uint8_t sigma[2][2] = {{ 0 }};
    uint8_t k0[2] = { 0 };
    uint8_t l0[2] = { 0 };
    ec_point_52t R[2][3], T[2][3];
    ec_point_52t DIFF1a[2], DIFF1b[2], DIFF2a[2], DIFF2b[2];
    unsigned bits = kbits[0];

    if (bits > XDBLMUL4_SCALAR_MAXBITS) {
        bits = XDBLMUL4_SCALAR_MAXBITS;
    }
    if (kbits[0] != kbits[1]) {
        const int ok0 = xDBLMUL_1x_4x2x1w(&S[0], &P[0], k[0], &Q[0], l[0],
                                          &PmQ[0], kbits[0], &A24plus[0], &C24[0]);
        const int ok1 = xDBLMUL_1x_4x2x1w(&S[1], &P[1], k[1], &Q[1], l[1],
                                          &PmQ[1], kbits[1], &A24plus[1], &C24[1]);
        return ok0 & ok1;
    }
    if (bits == 0) {
        xdbmul_small_set_infty(&S[0]);
        xdbmul_small_set_infty(&S[1]);
        return 1;
    }
    if (bits == 1) {
        for (int lane = 0; lane < 2; lane++) {
            if (xdbmul4_fp2_is_zero_raw(&PmQ[lane].Z)) {
                return 0;
            }
            xdbmul_small_select_kbits1(&S[lane], &P[lane], k[lane], &Q[lane],
                                       l[lane], &PmQ[lane]);
        }
        return 1;
    }
    for (int lane = 0; lane < 2; lane++) {
        if (xdbmul4_point_has_zero_coordinate(&P[lane]) ||
            xdbmul4_point_has_zero_coordinate(&Q[lane]) ||
            xdbmul4_point_has_zero_coordinate(&PmQ[lane])) {
            return 0;
        }
    }

    for (int lane = 0; lane < 2; lane++) {
        xdbmul_recode_one(r_table[lane], sigma[lane], &k0[lane], &l0[lane],
                          k[lane], l[lane], bits);
        // Per instance: R0 = O; R1/R2 are P,Q ordered by sigma0.
        xdbmul_small_set_infty(&R[lane][0]);
        xdbmul_small_select_point(&R[lane][1], &P[lane], &Q[lane], sigma[lane][0]);
        xdbmul_small_select_point(&R[lane][2], &Q[lane], &P[lane], sigma[lane][0]);
        DIFF1a[lane] = R[lane][1];
        DIFF1b[lane] = R[lane][2];
    }

    xdbmul_xadd_pair_4x2x1w(&R[0][2], &R[1][2],
                            &R[0][2], &R[0][1], &PmQ[0],
                            &R[1][2], &R[1][1], &PmQ[1]);
    for (int lane = 0; lane < 2; lane++) {
        ec_point_52_normalize_boundary(&R[lane][2]);
        if (xdbmul4_point_has_zero_coordinate(&R[lane][2])) {
            return 0;
        }
        DIFF2a[lane] = R[lane][2];
        DIFF2b[lane] = PmQ[lane];
    }

    for (int bit_index = (int)bits - 1; bit_index >= 0; bit_index--) {
        ec_point_52t D[2], A0[2], B0[2], E0[2], A1[2], B1[2], E1[2];
        uint8_t h[2];

        for (int lane = 0; lane < 2; lane++) {
            const uint8_t r0 = r_table[lane][2 * (unsigned)bit_index];
            const uint8_t r1 = r_table[lane][2 * (unsigned)bit_index + 1];

            h[lane] = (uint8_t)(r0 + r1);
            // D is doubled; A0/B0/E0 and A1/B1/E1 feed the two xADDs.
            xdbmul_small_select_point(&D[lane], &R[lane][0], &R[lane][1], h[lane] & 1u);
            xdbmul_small_select_point(&D[lane], &D[lane], &R[lane][2], h[lane] >> 1);
            xdbmul_small_select_point(&A0[lane], &R[lane][0], &R[lane][1], r1);
            xdbmul_small_select_point(&B0[lane], &R[lane][1], &R[lane][2], r1);
            xdbmul_small_swap_points(&DIFF1a[lane], &DIFF1b[lane], r1);
            E0[lane] = DIFF1a[lane];
            A1[lane] = R[lane][0];
            B1[lane] = R[lane][2];
            E1[lane] = DIFF2a[lane];
        }

        xdbmul_step_2x_4x2x1w(T, D, A0, B0, E0, A1, B1, E1, A24plus, C24);
        for (int lane = 0; lane < 2; lane++) {
            xdbmul_small_swap_points(&DIFF2a[lane], &DIFF2b[lane], h[lane] & 1u);
            R[lane][0] = T[lane][0];
            R[lane][1] = T[lane][1];
            R[lane][2] = T[lane][2];
        }
    }

    for (int lane = 0; lane < 2; lane++) {
        S[lane] = R[lane][1];
        // Undo the even/even and odd/odd endpoint shift introduced by the recoding.
        xdbmul_small_select_point(&S[lane], &S[lane], &R[lane][0],
                                  (unsigned)((k0[lane] ^ 1u) & (l0[lane] ^ 1u)));
        xdbmul_small_select_point(&S[lane], &S[lane], &R[lane][2],
                                  (unsigned)(k0[lane] & l0[lane]));
    }
    return 1;
}

int
xDBLMUL_4x_4x2x1w(ec_point_52t S[XDBLMUL4_LANES],
                  const ec_point_52t P[XDBLMUL4_LANES],
                  const digit_t k[XDBLMUL4_LANES][XDBLMUL4_SCALAR_WORDS],
                  const ec_point_52t Q[XDBLMUL4_LANES],
                  const digit_t l[XDBLMUL4_LANES][XDBLMUL4_SCALAR_WORDS],
                  const ec_point_52t PmQ[XDBLMUL4_LANES],
                  unsigned kbits,
                  const fp2_52t A24plus[XDBLMUL4_LANES],
                  const fp2_52t C24[XDBLMUL4_LANES])
{
    uint8_t r_table[XDBLMUL4_LANES][2 * XDBLMUL4_SCALAR_MAXBITS] = {{ 0 }};
    uint8_t sigma[XDBLMUL4_LANES][2] = {{ 0 }};
    uint8_t k0[XDBLMUL4_LANES] = { 0 };
    uint8_t l0[XDBLMUL4_LANES] = { 0 };
    xdbmul4_point_t vP, vQ, vPmQ;
    xdbmul4_point_t R[3], T[3];
    xdbmul4_point_t DIFF1a, DIFF1b, DIFF2a, DIFF2b;
    fp8_52 vA24plus, vC24;
    unsigned mask_sigma0 = 0;

    if (kbits > XDBLMUL4_SCALAR_MAXBITS) {
        kbits = XDBLMUL4_SCALAR_MAXBITS;
    }
    if (kbits == 0) {
        xdbmul4_point_t O;

        xdbmul4_set_infty(&O);
        xdbmul4_unpack_point(S, &O);
        return 1;
    }

    for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
        if (xdbmul4_point_has_zero_coordinate(&P[lane]) ||
            xdbmul4_point_has_zero_coordinate(&Q[lane]) ||
            xdbmul4_point_has_zero_coordinate(&PmQ[lane])) {
            return 0;
        }
    }

    xdbmul4_recode(r_table, sigma, k0, l0, k, l, kbits);
    // Vector state after recoding:
    //   R0 = O, R1/R2 = P,Q ordered per slot by sigma0.
    // DIFF1 follows the adjacent R1-R2 edge; DIFF2 alternates P+Q/P-Q.
    xdbmul4_pack_point(&vP, P);
    xdbmul4_pack_point(&vQ, Q);
    xdbmul4_pack_point(&vPmQ, PmQ);
    xdbmul4_pack_fp2(&vA24plus, A24plus);
    xdbmul4_pack_fp2(&vC24, C24);

    xdbmul4_set_infty(&R[0]);                    // R0 = O
    for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
        mask_sigma0 |= (unsigned)(sigma[lane][0] & 1u) << lane;
    }
    xdbmul4_select_point(&R[1], &vP, &vQ, mask_sigma0); // R1 = sigma0 ? Q : P
    xdbmul4_select_point(&R[2], &vQ, &vP, mask_sigma0); // R2 = sigma0 ? P : Q

    DIFF1a = R[1];
    DIFF1b = R[2];
    xdbmul4_xadd(&R[2], &R[2], &R[1], &vPmQ);    // R2 = R1+R2 using P-Q
    if (xdbmul4_any_zero_coordinate(&R[2])) {
        return 0;
    }
    DIFF2a = R[2];                               // DIFF2a = P+Q
    DIFF2b = vPmQ;                               // DIFF2b = P-Q

    for (int bit_index = (int)kbits - 1; bit_index >= 0; bit_index--) {
        unsigned mask_h_bit0 = 0;
        unsigned mask_h_bit1 = 0;
        unsigned mask_r_odd = 0;

        for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
            const uint8_t r0 = r_table[lane][2 * (unsigned)bit_index];
            const uint8_t r1 = r_table[lane][2 * (unsigned)bit_index + 1];
            const uint8_t h = (uint8_t)(r0 + r1);

            // h chooses the doubled node; r1 chooses the adjacent xADD edge.
            mask_h_bit0 |= (unsigned)(h & 1u) << lane;
            mask_h_bit1 |= (unsigned)(h >> 1) << lane;
            mask_r_odd |= (unsigned)(r1 & 1u) << lane;
        }

        xdbmul4_select_point(&T[0], &R[0], &R[1], mask_h_bit0);
        xdbmul4_select_point(&T[0], &T[0], &R[2], mask_h_bit1);
        xdbmul4_xdbl(&T[0], &T[0], &vA24plus, &vC24);

        xdbmul4_select_point(&T[1], &R[0], &R[1], mask_r_odd);
        xdbmul4_select_point(&T[2], &R[1], &R[2], mask_r_odd);

        xdbmul4_swap_points(&DIFF1a, &DIFF1b, mask_r_odd);
        xdbmul4_xadd(&T[1], &T[1], &T[2], &DIFF1a);
        xdbmul4_xadd(&T[2], &R[0], &R[2], &DIFF2a);
        xdbmul4_swap_points(&DIFF2a, &DIFF2b, mask_h_bit0);

        R[0] = T[0];
        R[1] = T[1];
        R[2] = T[2];
    }

    {
        unsigned mask_both_even = 0;
        unsigned mask_both_odd = 0;
        xdbmul4_point_t out = R[1];

        for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
            mask_both_even |= (unsigned)((k0[lane] ^ 1u) & (l0[lane] ^ 1u)) << lane;
            mask_both_odd |= (unsigned)(k0[lane] & l0[lane]) << lane;
        }

        // Default output is R1; parity-correct to R0 or R2 when both scalars
        // were shifted by the recoding.
        xdbmul4_select_point(&out, &out, &R[0], mask_both_even);
        xdbmul4_select_point(&out, &out, &R[2], mask_both_odd);
        xdbmul4_unpack_point(S, &out);
    }

    return 1;
}

// xMUL_4x2x1x1w: experimental 4-way scalar multiplication over fp8_52.
//
// Slots 0/1 use (A24,C24), slots 2/3 use (_A24,_C24); slots 0/2 use w1,
// slots 1/3 use w2.
void xMUL_4x2x1x1w(ec_point_52t *P1, ec_point_52t *P2,
                   ec_point_52t *P3, ec_point_52t *P4,
                   const digit_t w1[7], const digit_t w2[7],
                   unsigned kbits,
                   const fp2_52t *A24, const fp2_52t *_A24,
                   const fp2_52t *C24, const fp2_52t *_C24)
{
    enum { SCALAR_WORDS = 7, SCALAR_MAXBITS = 64 * SCALAR_WORDS };
    fp8_52 R0X, R0Z, R1X, R1Z;
    fp8_52 XPQ, ZPQ, A24v, C24v;
    digit_t prev1 = 0, prev2 = 0;

    if (kbits > SCALAR_MAXBITS) kbits = SCALAR_MAXBITS;

    for (int i = 0; i < FP52_LIMBS; i++) {
        // R0 = O; R1 = input points.  Each slot is < im | re > in lane pairs.
        R0X.limb[i] = _SET(0, ONE_52[i], 0, ONE_52[i],
                           0, ONE_52[i], 0, ONE_52[i]);
        R0Z.limb[i] = _SET(0, 0, 0, 0, 0, 0, 0, 0);

        R1X.limb[i] = _SET(P1->X.im[i], P1->X.re[i],
                           P2->X.im[i], P2->X.re[i],
                           P3->X.im[i], P3->X.re[i],
                           P4->X.im[i], P4->X.re[i]);
        R1Z.limb[i] = _SET(P1->Z.im[i], P1->Z.re[i],
                           P2->Z.im[i], P2->Z.re[i],
                           P3->Z.im[i], P3->Z.re[i],
                           P4->Z.im[i], P4->Z.re[i]);

        A24v.limb[i] = _SET(A24->im[i], A24->re[i],
                            A24->im[i], A24->re[i],
                            _A24->im[i], _A24->re[i],
                            _A24->im[i], _A24->re[i]);
        C24v.limb[i] = _SET(C24->im[i], C24->re[i],
                            C24->im[i], C24->re[i],
                            _C24->im[i], _C24->re[i],
                            _C24->im[i], _C24->re[i]);
    }

    XPQ = R1X;
    ZPQ = R1Z;

    if (kbits == 0) {
        get_channel_8x1w(P1->X.re, &R0X, 6);
        get_channel_8x1w(P1->X.im, &R0X, 7);
        get_channel_8x1w(P1->Z.re, &R0Z, 6);
        get_channel_8x1w(P1->Z.im, &R0Z, 7);
        get_channel_8x1w(P2->X.re, &R0X, 4);
        get_channel_8x1w(P2->X.im, &R0X, 5);
        get_channel_8x1w(P2->Z.re, &R0Z, 4);
        get_channel_8x1w(P2->Z.im, &R0Z, 5);
        get_channel_8x1w(P3->X.re, &R0X, 2);
        get_channel_8x1w(P3->X.im, &R0X, 3);
        get_channel_8x1w(P3->Z.re, &R0Z, 2);
        get_channel_8x1w(P3->Z.im, &R0Z, 3);
        get_channel_8x1w(P4->X.re, &R0X, 0);
        get_channel_8x1w(P4->X.im, &R0X, 1);
        get_channel_8x1w(P4->Z.re, &R0Z, 0);
        get_channel_8x1w(P4->Z.im, &R0Z, 1);
        return;
    }

    for (int bit_index = (int)kbits - 1; bit_index >= 0; bit_index--) {
        digit_t bit1 = scalar_getbit_7x64(w1, (unsigned)bit_index);
        digit_t bit2 = scalar_getbit_7x64(w2, (unsigned)bit_index);
        digit_t swap1 = bit1 ^ prev1;
        digit_t swap2 = bit2 ^ prev2;
        const __mmask8 m1 = ((__mmask8)(0 - (swap1 & 1))) & 0xCC;
        const __mmask8 m2 = ((__mmask8)(0 - (swap2 & 1))) & 0x33;
        const __mmask8 smask = m1 | m2;

        for (int i = 0; i < FP52_LIMBS; i++) {
            __m512i c;

            c = VMXOR(FP52_ZERO, smask, R0X.limb[i], R1X.limb[i]);
            R0X.limb[i] = VXOR(R0X.limb[i], c);
            R1X.limb[i] = VXOR(R1X.limb[i], c);
            c = VMXOR(FP52_ZERO, smask, R0Z.limb[i], R1Z.limb[i]);
            R0Z.limb[i] = VXOR(R0Z.limb[i], c);
            R1Z.limb[i] = VXOR(R1Z.limb[i], c);
        }

        xDBLADD_4x2x1x1w(&R0X, &R0Z, &R1X, &R1Z, &XPQ, &ZPQ, &A24v, &C24v);

        prev1 = bit1;
        prev2 = bit2;
    }

    {
        const __mmask8 m1 = ((__mmask8)(0 - (prev1 & 1))) & 0xCC;
        const __mmask8 m2 = ((__mmask8)(0 - (prev2 & 1))) & 0x33;
        const __mmask8 smask = m1 | m2;

        for (int i = 0; i < FP52_LIMBS; i++) {
            __m512i c;

            c = VMXOR(FP52_ZERO, smask, R0X.limb[i], R1X.limb[i]);
            R0X.limb[i] = VXOR(R0X.limb[i], c);
            R1X.limb[i] = VXOR(R1X.limb[i], c);
            c = VMXOR(FP52_ZERO, smask, R0Z.limb[i], R1Z.limb[i]);
            R0Z.limb[i] = VXOR(R0Z.limb[i], c);
            R1Z.limb[i] = VXOR(R1Z.limb[i], c);
        }
    }

    get_channel_8x1w(P1->X.re, &R0X, 6);
    get_channel_8x1w(P1->X.im, &R0X, 7);
    get_channel_8x1w(P1->Z.re, &R0Z, 6);
    get_channel_8x1w(P1->Z.im, &R0Z, 7);
    get_channel_8x1w(P2->X.re, &R0X, 4);
    get_channel_8x1w(P2->X.im, &R0X, 5);
    get_channel_8x1w(P2->Z.re, &R0Z, 4);
    get_channel_8x1w(P2->Z.im, &R0Z, 5);
    get_channel_8x1w(P3->X.re, &R0X, 2);
    get_channel_8x1w(P3->X.im, &R0X, 3);
    get_channel_8x1w(P3->Z.re, &R0Z, 2);
    get_channel_8x1w(P3->Z.im, &R0Z, 3);
    get_channel_8x1w(P4->X.re, &R0X, 0);
    get_channel_8x1w(P4->X.im, &R0X, 1);
    get_channel_8x1w(P4->Z.re, &R0Z, 0);
    get_channel_8x1w(P4->Z.im, &R0Z, 1);
}

// xMULv3_4x2x1x1w: compute 4 x-only ladder outputs and their successors.
//
// Slots 0/1 use (A24,C24), slots 2/3 use (_A24,_C24); slots 0/2 use w1,
// slots 1/3 use w2.  R0 holds x([s]P), and R1 holds x([s+1]P).
// Coordinates use the fp8_52 4x2x1w layout:
//   lanes 7..0 = < P0.im | P0.re | P1.im | P1.re | P2.im | P2.re | P3.im | P3.re >.
void xMULv3_4x2x1x1w(ec_point_52t *Q1, ec_point_52t *Q2,
                     ec_point_52t *Q3, ec_point_52t *Q4,
                     ec_point_52t *Q1p, ec_point_52t *Q2p,
                     ec_point_52t *Q3p, ec_point_52t *Q4p,
                     const ec_point_52t *P1, const ec_point_52t *P2,
                     const ec_point_52t *P3, const ec_point_52t *P4,
                     const digit_t w1[7], const digit_t w2[7],
                     unsigned kbits,
                     const fp2_52t *A24, const fp2_52t *_A24,
                     const fp2_52t *C24, const fp2_52t *_C24)
{
    enum { SCALAR_WORDS = 7, SCALAR_MAXBITS = 64 * SCALAR_WORDS };
    fp8_52 R0X, R0Z, R1X, R1Z;
    fp8_52 XPQ, ZPQ, A24v, C24v;
    digit_t prev1 = 0, prev2 = 0;

    if (kbits > SCALAR_MAXBITS) kbits = SCALAR_MAXBITS;

    for (int i = 0; i < FP52_LIMBS; i++) {
        // R0 = O; R1 = input points.  Each slot is < im | re > in lane pairs.
        R0X.limb[i] = _SET(0, ONE_52[i], 0, ONE_52[i],
                           0, ONE_52[i], 0, ONE_52[i]);
        R0Z.limb[i] = _SET(0, 0, 0, 0, 0, 0, 0, 0);

        R1X.limb[i] = _SET(P1->X.im[i], P1->X.re[i],
                           P2->X.im[i], P2->X.re[i],
                           P3->X.im[i], P3->X.re[i],
                           P4->X.im[i], P4->X.re[i]);
        R1Z.limb[i] = _SET(P1->Z.im[i], P1->Z.re[i],
                           P2->Z.im[i], P2->Z.re[i],
                           P3->Z.im[i], P3->Z.re[i],
                           P4->Z.im[i], P4->Z.re[i]);

        A24v.limb[i] = _SET(A24->im[i], A24->re[i],
                            A24->im[i], A24->re[i],
                            _A24->im[i], _A24->re[i],
                            _A24->im[i], _A24->re[i]);
        C24v.limb[i] = _SET(C24->im[i], C24->re[i],
                            C24->im[i], C24->re[i],
                            _C24->im[i], _C24->re[i],
                            _C24->im[i], _C24->re[i]);
    }

    XPQ = R1X;
    ZPQ = R1Z;

    for (int bit_index = (int)kbits - 1; bit_index >= 0; bit_index--) {
        digit_t bit1 = scalar_getbit_7x64(w1, (unsigned)bit_index);
        digit_t bit2 = scalar_getbit_7x64(w2, (unsigned)bit_index);
        digit_t swap1 = bit1 ^ prev1;
        digit_t swap2 = bit2 ^ prev2;
        const __mmask8 m1 = ((__mmask8)(0 - (swap1 & 1))) & 0xCC;
        const __mmask8 m2 = ((__mmask8)(0 - (swap2 & 1))) & 0x33;
        const __mmask8 smask = m1 | m2;

        for (int i = 0; i < FP52_LIMBS; i++) {
            __m512i c;

            c = VMXOR(FP52_ZERO, smask, R0X.limb[i], R1X.limb[i]);
            R0X.limb[i] = VXOR(R0X.limb[i], c);
            R1X.limb[i] = VXOR(R1X.limb[i], c);
            c = VMXOR(FP52_ZERO, smask, R0Z.limb[i], R1Z.limb[i]);
            R0Z.limb[i] = VXOR(R0Z.limb[i], c);
            R1Z.limb[i] = VXOR(R1Z.limb[i], c);
        }

        xDBLADD_4x2x1x1w(&R0X, &R0Z, &R1X, &R1Z, &XPQ, &ZPQ, &A24v, &C24v);

        prev1 = bit1;
        prev2 = bit2;
    }

    {
        const __mmask8 m1 = ((__mmask8)(0 - (prev1 & 1))) & 0xCC;
        const __mmask8 m2 = ((__mmask8)(0 - (prev2 & 1))) & 0x33;
        const __mmask8 smask = m1 | m2;

        for (int i = 0; i < FP52_LIMBS; i++) {
            __m512i c;

            c = VMXOR(FP52_ZERO, smask, R0X.limb[i], R1X.limb[i]);
            R0X.limb[i] = VXOR(R0X.limb[i], c);
            R1X.limb[i] = VXOR(R1X.limb[i], c);
            c = VMXOR(FP52_ZERO, smask, R0Z.limb[i], R1Z.limb[i]);
            R0Z.limb[i] = VXOR(R0Z.limb[i], c);
            R1Z.limb[i] = VXOR(R1Z.limb[i], c);
        }
    }

    get_channel_8x1w(Q1->X.re, &R0X, 6);
    get_channel_8x1w(Q1->X.im, &R0X, 7);
    get_channel_8x1w(Q1->Z.re, &R0Z, 6);
    get_channel_8x1w(Q1->Z.im, &R0Z, 7);
    get_channel_8x1w(Q2->X.re, &R0X, 4);
    get_channel_8x1w(Q2->X.im, &R0X, 5);
    get_channel_8x1w(Q2->Z.re, &R0Z, 4);
    get_channel_8x1w(Q2->Z.im, &R0Z, 5);
    get_channel_8x1w(Q3->X.re, &R0X, 2);
    get_channel_8x1w(Q3->X.im, &R0X, 3);
    get_channel_8x1w(Q3->Z.re, &R0Z, 2);
    get_channel_8x1w(Q3->Z.im, &R0Z, 3);
    get_channel_8x1w(Q4->X.re, &R0X, 0);
    get_channel_8x1w(Q4->X.im, &R0X, 1);
    get_channel_8x1w(Q4->Z.re, &R0Z, 0);
    get_channel_8x1w(Q4->Z.im, &R0Z, 1);

    get_channel_8x1w(Q1p->X.re, &R1X, 6);
    get_channel_8x1w(Q1p->X.im, &R1X, 7);
    get_channel_8x1w(Q1p->Z.re, &R1Z, 6);
    get_channel_8x1w(Q1p->Z.im, &R1Z, 7);
    get_channel_8x1w(Q2p->X.re, &R1X, 4);
    get_channel_8x1w(Q2p->X.im, &R1X, 5);
    get_channel_8x1w(Q2p->Z.re, &R1Z, 4);
    get_channel_8x1w(Q2p->Z.im, &R1Z, 5);
    get_channel_8x1w(Q3p->X.re, &R1X, 2);
    get_channel_8x1w(Q3p->X.im, &R1X, 3);
    get_channel_8x1w(Q3p->Z.re, &R1Z, 2);
    get_channel_8x1w(Q3p->Z.im, &R1Z, 3);
    get_channel_8x1w(Q4p->X.re, &R1X, 0);
    get_channel_8x1w(Q4p->X.im, &R1X, 1);
    get_channel_8x1w(Q4p->Z.re, &R1Z, 0);
    get_channel_8x1w(Q4p->Z.im, &R1Z, 1);
}

// lift_point_from_y_and_next_4x2x1w: Okeya-Sakurai y-recovery for four lanes.
//
// INPUT  xP/yP/xS/zS/xSp/zSp/A:
//   lanes 7..0 = < P0.im | P0.re | P1.im | P1.re | P2.im | P2.re | P3.im | P3.re >.
//   xS/zS is x([s]P), xSp/zSp is x([s+1]P), and A is the affine Montgomery A
//   coefficient.  Each lane must have nonzero zS and zSp.
// OUTPUT SX/SY/SZ:
//   Jacobian coordinates for [s]P in the same 4x2x1w layout.
void
lift_point_from_y_and_next_4x2x1w(fp8_52 *SX,
                                  fp8_52 *SY,
                                  fp8_52 *SZ,
                                  const fp8_52 *xP,
                                  const fp8_52 *yP,
                                  const fp8_52 *xS,
                                  const fp8_52 *zS,
                                  const fp8_52 *xSp,
                                  const fp8_52 *zSp,
                                  const fp8_52 *A)
{
    fp8_52 t1, t2, t3, t4;

    fp2_mul_4x2x1w(&t1, xP, zS);          // t1 = xP*zS [2p]
    fp2_add_4x2x1w_raw(&t2, xS, &t1);     // t2 = xS + xP*zS [4p], consumed by later mul
    fp2_sub_4x2x1w_add2p(&t3, xS, &t1);   // t3 = xS - xP*zS [4p], consumed by sqr
    fp2_sqr_4x2x1w(&t3, &t3);             // t3 = (xS - xP*zS)^2 [2p]
    fp2_mul_4x2x1w(&t3, &t3, xSp);        // t3 = xSp*(xS - xP*zS)^2 [2p]

    fp2_add_4x2x1w_raw(&t1, A, A);        // t1 = 2A [4p], consumed by mul
    fp2_mul_4x2x1w(&t1, &t1, zS);         // t1 = 2A*zS [2p]
    fp2_add_4x2x1w_raw(&t2, &t2, &t1);    // t2 = xS + xP*zS + 2A*zS [6p], consumed by mul
    fp2_mul_4x2x1w(&t4, xP, xS);          // t4 = xP*xS [2p]
    fp2_add_4x2x1w_raw(&t4, &t4, zS);     // t4 = xP*xS + zS [4p], consumed by mul
    fp2_mul_4x2x1w(&t2, &t2, &t4);        // t2 = (xS + xP*zS + 2A*zS)*(xP*xS + zS) [2p]
    fp2_mul_4x2x1w(&t1, &t1, zS);         // t1 = 2A*zS^2 [2p]
    fp2_sub_4x2x1w_add2p(&t2, &t2, &t1);  // t2 = t2 - 2A*zS^2 [4p], consumed by mul
    fp2_mul_4x2x1w(&t2, &t2, zSp);        // t2 = zSp*(t2 - 2A*zS^2) [2p]
    fp2_sub_4x2x1w_add2p(SY, &t2, &t3);   // SY = raw recovered y numerator [4p], consumed by mul

    fp2_add_4x2x1w_raw(&t1, yP, yP);      // t1 = 2*yP [4p], consumed by mul
    fp2_mul_4x2x1w(&t1, &t1, zS);         // t1 = 2*yP*zS [2p]
    fp2_mul_4x2x1w(&t1, &t1, zSp);        // t1 = 2*yP*zS*zSp [2p]
    fp2_mul_4x2x1w(SX, xS, &t1);          // SX = xS*(2*yP*zS*zSp) [2p]
    fp2_mul_4x2x1w(SZ, zS, &t1);          // SZ = zS*(2*yP*zS*zSp) [2p]

    fp2_sqr_4x2x1w(&t1, SZ);              // t1 = SZ^2 [2p]
    fp2_mul_4x2x1w(SY, SY, &t1);          // SY = SY*SZ^2 [2p]
    fp2_mul_4x2x1w(SX, SX, SZ);           // SX = SX*SZ [2p]
}

// recover_y_from_p_and_pmQ_2x4x1w: Okeya-Sakurai basis y-recovery for two lanes.
//
// INPUT xP/inv_2yP/xQ/xPmQ/A:
//   2x4x1w active lanes are lane0=re0, lane2=im0, lane4=re1, lane6=im1.
//   xP/yP is affine P, xQ is affine Q, xPmQ is affine x(P-Q), A is affine
//   Montgomery A, and inv_2yP is 1/(2*yP).
// OUTPUT yQ:
//   affine y-coordinate of Q in the same 2x4x1w layout.
void
recover_y_from_p_and_pmQ_2x4x1w(fp8_52 *yQ,
                                const fp8_52 *xP,
                                const fp8_52 *inv_2yP,
                                const fp8_52 *xQ,
                                const fp8_52 *xPmQ,
                                const fp8_52 *A)
{
    fp8_52 v1, v2, v3, v4, one;

    for (int i = 0; i < FP52_LIMBS; i++) {
        one.limb[i] = _SET(0, 0, 0, ONE_52[i],
                           0, 0, 0, ONE_52[i]);
    }

    fp2_add_2x4x1w_raw(&v2, xQ, xP);      // v2 = xQ + xP [4p], feeds next linear sum
    fp2_sub_2x4x1w_add2p(&v3, xQ, xP);    // v3 = xQ - xP [4p], consumed by sqr
    fp2_sqr_2x4x1w(&v3, &v3);             // v3 = (xQ - xP)^2
    fp2_mul_2x4x1w(&v3, &v3, xPmQ);       // v3 = x(P-Q)*(xQ - xP)^2

    fp2_add_2x4x1w(&v1, A, A);            // v1 = 2A [2p], reused below
    fp2_add_2x4x1w_raw(&v2, &v2, &v1);    // v2 = xQ + xP + 2A [6p], consumed by direct REDC mul
    fp2_mul_2x4x1w(&v4, xP, xQ);          // v4 = xP*xQ
    fp2_add_2x4x1w_raw(&v4, &v4, &one);   // v4 = xP*xQ + 1 [3p], consumed by mul
    fp2_mul_2x4x1w(&v2, &v2, &v4);        // v2 = (xQ + xP + 2A)*(xP*xQ + 1)
    fp2_sub_2x4x1w_add2p(&v2, &v2, &v1);  // v2 = v2 - 2A [4p], feeds final subtraction
    fp2_sub_2x4x1w_add4p(yQ, &v3, &v2);   // yQ = raw numerator [6p], consumed by direct REDC mul
    fp2_mul_2x4x1w(yQ, yQ, inv_2yP);      // yQ = raw/(2*yP)
}

// -----------------------------------------------------------------------------
// 8x1x1x1-way curve/isogeny arithmetic.
// NOTE: 8x1x1x1-way means each function performs 8 point/isogeny operations
// 8x1x1x1-way 3-isogeny
void xADD_8x1x1x1w(vpoint_proj_t *P,const vpoint_proj_t *Q,const vfp2_t *XPQ, const vfp2_t *ZPQ){
  vfp2_t t0,t1,t2;
  fp2_add_8x1x1w_raw(&t0,&P->X,&P->Z);      // t0 = XP + ZP [4p], consumed by mul
  fp2_sub_8x1x1w_add2p(&t1,&Q->X,&Q->Z);    // t1 = XQ - ZQ [4p], consumed by mul
  fp2_mul_8x1x1w(&t0,&t0,&t1);          // t0 = (XP + ZP)*(XQ - ZQ)
  fp2_sub_8x1x1w_add2p(&t1,&P->X,&P->Z);    // t1 = XP - ZP [4p], consumed by mul
  fp2_add_8x1x1w_raw(&t2,&Q->X,&Q->Z);      // t2 = XQ + ZQ [4p], consumed by mul
  fp2_mul_8x1x1w(&t1,&t1,&t2);          // t1 = (XP - ZP)*(XQ + ZQ)
  fp2_add_8x1x1w_raw(&P->X,&t0,&t1);        // X(P+Q) pre-square [4p]
  fp2_sub_8x1x1w_add2p(&P->Z,&t0,&t1);      // Z(P+Q) pre-square [4p]
  fp2_sqr_8x1x1w(&P->X,&P->X);              // X(P+Q) = [ (XP + ZP)*(XQ - ZQ) + (XP - ZP)*(XQ + ZQ) ]^2
  fp2_sqr_8x1x1w(&P->Z,&P->Z);              // Z(P+Q) = [ (XP + ZP)*(XQ - ZQ) - (XP - ZP)*(XQ + ZQ) ]^2 
  fp2_mul_8x1x1w(&P->X,&P->X, ZPQ);     // X(P+Q) = [ ... ]^2 * ZPQ
  fp2_mul_8x1x1w(&P->Z,&P->Z, XPQ);     // Z(P+Q) = [ ... ]^2 * XPQ
}
void xDBL_8x1x1x1w(const vpoint_proj_t *P, vpoint_proj_t *Q, const vfp2_t *A24plus, const vfp2_t *C24)
{
  vfp2_t t0, t1;
  fp2_sub_8x1x1w_add2p(&t0, &P->X, &P->Z); // t0 = X1-Z1 [4p], consumed by sqr
  fp2_add_8x1x1w_raw(&t1, &P->X, &P->Z);   // t1 = X1+Z1 [4p], consumed by sqr
  fp2_sqr_8x1x1w(&t0, &t0);                  // t0 = (X1-Z1)^2      
  fp2_sqr_8x1x1w(&t1, &t1);                  // t1 = (X1+Z1)^2     
  fp2_mul_8x1x1w(&Q->Z, C24, &t0);           // Z2 = C24*(X1-Z1)^2  
  fp2_mul_8x1x1w(&Q->X, &t1, &Q->Z);          // X2 = C24*(X1-Z1)^2*(X1+Z1)^2 
  fp2_sub_8x1x1w_add2p(&t1, &t1, &t0);     // t1 = (X1+Z1)^2-(X1-Z1)^2 [4p], consumed by mul
  fp2_mul_8x1x1w(&t0, A24plus, &t1);         // t0 = A24plus*[(X1+Z1)^2-(X1-Z1)^2]   
  fp2_add_8x1x1w_raw(&Q->Z, &Q->Z, &t0);    // Z2 pre-mul [4p]
  fp2_mul_8x1x1w(&Q->Z, &Q->Z, &t1);          // Z2 = [A24plus*[(X1+Z1)^2-(X1-Z1)^2] + C24*(X1-Z1)^2]*[(X1+Z1)^2-(X1-Z1)^2]
}
// -----------------------------------------------------------------------------
// Vectorized Helpers for xDBLMUL
// -----------------------------------------------------------------------------

static void vec_select_point_8x1x1x1w(vpoint_proj_t *out, const vpoint_proj_t *in1, const vpoint_proj_t *in2, __mmask8 mask)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        out->X.re.limb[i] = VMBLEND(mask, in1->X.re.limb[i], in2->X.re.limb[i]);
        out->X.im.limb[i] = VMBLEND(mask, in1->X.im.limb[i], in2->X.im.limb[i]);
        out->Z.re.limb[i] = VMBLEND(mask, in1->Z.re.limb[i], in2->Z.re.limb[i]);
        out->Z.im.limb[i] = VMBLEND(mask, in1->Z.im.limb[i], in2->Z.im.limb[i]);
    }
}

static void vec_swap_points_8x1x1x1w(vpoint_proj_t *P, vpoint_proj_t *Q, __mmask8 mask)
{
    __m512i tmp;
    for (int i = 0; i < FP52_LIMBS; i++) {
        // Swap X.re
        tmp = P->X.re.limb[i];
        P->X.re.limb[i] = VMBLEND(mask, tmp, Q->X.re.limb[i]);
        Q->X.re.limb[i] = VMBLEND(mask, Q->X.re.limb[i], tmp);
        // Swap X.im
        tmp = P->X.im.limb[i];
        P->X.im.limb[i] = VMBLEND(mask, tmp, Q->X.im.limb[i]);
        Q->X.im.limb[i] = VMBLEND(mask, Q->X.im.limb[i], tmp);
        // Swap Z.re
        tmp = P->Z.re.limb[i];
        P->Z.re.limb[i] = VMBLEND(mask, tmp, Q->Z.re.limb[i]);
        Q->Z.re.limb[i] = VMBLEND(mask, Q->Z.re.limb[i], tmp);
        // Swap Z.im
        tmp = P->Z.im.limb[i];
        P->Z.im.limb[i] = VMBLEND(mask, tmp, Q->Z.im.limb[i]);
        Q->Z.im.limb[i] = VMBLEND(mask, Q->Z.im.limb[i], tmp);
    }
}

static void
vpoint_pack_8x1x1x1w(vpoint_proj_t *R, const ec_point_52t P[8])
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        R->X.re.limb[i] = _SET(P[7].X.re[i], P[6].X.re[i], P[5].X.re[i], P[4].X.re[i],
                               P[3].X.re[i], P[2].X.re[i], P[1].X.re[i], P[0].X.re[i]);
        R->X.im.limb[i] = _SET(P[7].X.im[i], P[6].X.im[i], P[5].X.im[i], P[4].X.im[i],
                               P[3].X.im[i], P[2].X.im[i], P[1].X.im[i], P[0].X.im[i]);
        R->Z.re.limb[i] = _SET(P[7].Z.re[i], P[6].Z.re[i], P[5].Z.re[i], P[4].Z.re[i],
                               P[3].Z.re[i], P[2].Z.re[i], P[1].Z.re[i], P[0].Z.re[i]);
        R->Z.im.limb[i] = _SET(P[7].Z.im[i], P[6].Z.im[i], P[5].Z.im[i], P[4].Z.im[i],
                               P[3].Z.im[i], P[2].Z.im[i], P[1].Z.im[i], P[0].Z.im[i]);
    }
}

static void
vpoint_unpack_8x1x1x1w(ec_point_52t P[8], const vpoint_proj_t *R)
{
    for (int lane = 0; lane < 8; lane++) {
        get_channel_8x1w(P[lane].X.re, &R->X.re, lane);
        get_channel_8x1w(P[lane].X.im, &R->X.im, lane);
        get_channel_8x1w(P[lane].Z.re, &R->Z.re, lane);
        get_channel_8x1w(P[lane].Z.im, &R->Z.im, lane);
    }
}

static void
vfp2_pack_8x1x1x1w(vfp2_t *R, const fp2_52t a[8])
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        R->re.limb[i] = _SET(a[7].re[i], a[6].re[i], a[5].re[i], a[4].re[i],
                             a[3].re[i], a[2].re[i], a[1].re[i], a[0].re[i]);
        R->im.limb[i] = _SET(a[7].im[i], a[6].im[i], a[5].im[i], a[4].im[i],
                             a[3].im[i], a[2].im[i], a[1].im[i], a[0].im[i]);
    }
}

static void
vpoint_set_infty_8x1x1x1w(vpoint_proj_t *R)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        R->X.re.limb[i] = VSET1(ONE_52[i]);
        R->X.im.limb[i] = VZERO;
        R->Z.re.limb[i] = VZERO;
        R->Z.im.limb[i] = VZERO;
    }
}

static __mmask8
xmul8_scalar_swap_mask(const digit_t k[8][7], unsigned bit_index, const digit_t prev[8])
{
    __mmask8 mask = 0;

    for (int lane = 0; lane < 8; lane++) {
        const digit_t bit = scalar_getbit_7x64(k[lane], bit_index);
        const digit_t swap = bit ^ prev[lane];
        mask |= (__mmask8)((uint8_t)(0 - (uint8_t)(swap & 1)) & (uint8_t)(1u << lane));
    }

    return mask;
}


static void
xdbmul2_normalize_point(ec_point_52t *R, const ec_point_52t *P, const fp2_52t *inv_z)
{
    fp2_52_mul(&R->X, &P->X, inv_z);
    fp2_52_set_one(&R->Z);
    fp2_52_normalize(&R->X);
}

int
xDBLMUL_2x4x1x1w_prepare(ec_point_52t P_norm[2],
                         ec_point_52t Q_norm[2],
                         ec_point_52t PpQ_norm[2],
                         ec_point_52t PmQ_norm[2],
                         fp2_52t A_affine[2],
                         const ec_point_52t P[2],
                         const ec_point_52t Q[2],
                         const ec_point_52t PmQ[2],
                         const fp2_52t A24plus[2],
                         const fp2_52t C24[2])
{
    ec_point_52t PpQ[2];
    fp2_52t inv[10], two;

    for (int lane = 0; lane < 2; lane++) {
        if (xdbmul4_point_has_zero_coordinate(&P[lane]) ||
            xdbmul4_point_has_zero_coordinate(&Q[lane]) ||
            xdbmul4_point_has_zero_coordinate(&PmQ[lane]) ||
            xdbmul4_fp2_is_zero_raw(&C24[lane])) {
            return 0;
        }
    }

    xdbmul_xadd_pair_4x2x1w(&PpQ[0], &PpQ[1],
                            &P[0], &Q[0], &PmQ[0],
                            &P[1], &Q[1], &PmQ[1]);

    for (int lane = 0; lane < 2; lane++) {
        ec_point_52_normalize_boundary(&PpQ[lane]);
        if (xdbmul4_point_has_zero_coordinate(&PpQ[lane])) {
            return 0;
        }
        inv[5 * lane + 0] = P[lane].Z;
        inv[5 * lane + 1] = Q[lane].Z;
        inv[5 * lane + 2] = PpQ[lane].Z;
        inv[5 * lane + 3] = PmQ[lane].Z;
        inv[5 * lane + 4] = C24[lane];
    }

    fp2_52_batched_inv(inv, 10);
    fp2_52_set_one(&two);
    fp2_52_add(&two, &two, &two);

    for (int lane = 0; lane < 2; lane++) {
        xdbmul2_normalize_point(&P_norm[lane], &P[lane], &inv[5 * lane + 0]);
        xdbmul2_normalize_point(&Q_norm[lane], &Q[lane], &inv[5 * lane + 1]);
        xdbmul2_normalize_point(&PpQ_norm[lane], &PpQ[lane], &inv[5 * lane + 2]);
        xdbmul2_normalize_point(&PmQ_norm[lane], &PmQ[lane], &inv[5 * lane + 3]);
        fp2_52_mul(&A_affine[lane], &A24plus[lane], &inv[5 * lane + 4]);
        fp2_52_add(&A_affine[lane], &A_affine[lane], &A_affine[lane]);
        fp2_52_add(&A_affine[lane], &A_affine[lane], &A_affine[lane]);
        fp2_52_sub(&A_affine[lane], &A_affine[lane], &two);
        fp2_52_normalize(&A_affine[lane]);
    }

    return 1;
}

int
xDBLMUL_1x4x2x1w_package(xdbmul_1x4x2x1w_package_t *pack,
                         const ec_point_52t *P_norm,
                         const digit_t k[XDBLMUL4_SCALAR_WORDS],
                         const ec_point_52t *Q_norm,
                         const digit_t l[XDBLMUL4_SCALAR_WORDS],
                         const ec_point_52t *PpQ_norm,
                         const ec_point_52t *PmQ_norm,
                         unsigned kbits,
                         const fp2_52t *A_affine)
{
    uint8_t sigma[2] = { 0 };
    ec_point_52t R0, R1, B2, S0, T;

    memset(pack, 0, sizeof(*pack));
    if (kbits > XDBLMUL4_SCALAR_MAXBITS) {
        kbits = XDBLMUL4_SCALAR_MAXBITS;
    }
    pack->bits = kbits;
    if (kbits == 0) {
        xdbmul_small_set_infty(&pack->small_output);
        return 1;
    }
    if (kbits == 1) {
        if (xdbmul4_fp2_is_zero_raw(&PmQ_norm->Z)) {
            return 0;
        }
        xdbmul_small_select_kbits1(&pack->small_output, P_norm, k, Q_norm, l, PmQ_norm);
        return 1;
    }
    if (xdbmul4_point_has_zero_coordinate(P_norm) ||
        xdbmul4_point_has_zero_coordinate(Q_norm) ||
        xdbmul4_point_has_zero_coordinate(PpQ_norm) ||
        xdbmul4_point_has_zero_coordinate(PmQ_norm)) {
        return 0;
    }

    xdbmul_recode_one(pack->r_table, sigma, &pack->k0, &pack->l0, k, l, kbits);
    // Package the first M0 boundary for the fused schedule:
    //   R0 = O, R1/R2 = P,Q ordered by sigma0, R2 is represented by P+Q.
    // XD1 toggles between the R1/R2 x-differences; XD2 toggles P+Q/P-Q.
    xdbmul_small_set_infty(&R0);
    xdbmul_small_select_point(&R1, P_norm, Q_norm, sigma[0]);
    xdbmul_small_select_point(&B2, Q_norm, P_norm, sigma[0]);

    pack->XD1[0] = R1.X;
    pack->XD1[1] = B2.X;
    pack->XD2[0] = PpQ_norm->X;
    pack->XD2[1] = PmQ_norm->X;
    pack->A_affine = *A_affine;

    {
        const uint8_t b1 = pack->r_table[2 * (kbits - 1u) + 1];

        xdbmul_small_select_point(&S0, &R0, PpQ_norm, b1);
        xdbmul_small_select_point(&T, PpQ_norm, &R0, b1);
    }
    xdbmul4_pack_fp2_ptrs(&pack->M0_L, &S0.X, &S0.Z, &S0.X, &S0.Z);
    xdbmul4_pack_fp2_ptrs(&pack->M0_R, &R1.X, &R1.Z, &T.X, &T.Z);

    return 1;
}

int
xDBLMUL_1x4x2x1w_prepare(xdbmul_1x4x2x1w_package_t *pack,
                         const ec_point_52t *P,
                         const digit_t k[XDBLMUL4_SCALAR_WORDS],
                         const ec_point_52t *Q,
                         const digit_t l[XDBLMUL4_SCALAR_WORDS],
                         const ec_point_52t *PmQ,
                         unsigned kbits,
                         const fp2_52t *A24plus,
                         const fp2_52t *C24)
{
    ec_point_52t PpQ, PpQ_dummy, P_norm, Q_norm, PpQ_norm, PmQ_norm;
    fp2_52t inv[5], A_affine, two;

    if (xdbmul4_point_has_zero_coordinate(P) ||
        xdbmul4_point_has_zero_coordinate(Q) ||
        xdbmul4_point_has_zero_coordinate(PmQ) ||
        xdbmul4_fp2_is_zero_raw(C24)) {
        return 0;
    }

    xdbmul_xadd_pair_4x2x1w(&PpQ, &PpQ_dummy, P, Q, PmQ, P, Q, PmQ);
    ec_point_52_normalize_boundary(&PpQ);
    if (xdbmul4_point_has_zero_coordinate(&PpQ)) {
        return 0;
    }

    inv[0] = P->Z;
    inv[1] = Q->Z;
    inv[2] = PpQ.Z;
    inv[3] = PmQ->Z;
    inv[4] = *C24;
    fp2_52_batched_inv(inv, 5);

    xdbmul2_normalize_point(&P_norm, P, &inv[0]);
    xdbmul2_normalize_point(&Q_norm, Q, &inv[1]);
    xdbmul2_normalize_point(&PpQ_norm, &PpQ, &inv[2]);
    xdbmul2_normalize_point(&PmQ_norm, PmQ, &inv[3]);

    fp2_52_set_one(&two);
    fp2_52_add(&two, &two, &two);
    fp2_52_mul(&A_affine, A24plus, &inv[4]);
    fp2_52_add(&A_affine, &A_affine, &A_affine);
    fp2_52_add(&A_affine, &A_affine, &A_affine);
    fp2_52_sub(&A_affine, &A_affine, &two);
    fp2_52_normalize(&A_affine);

    return xDBLMUL_1x4x2x1w_package(pack, &P_norm, k, &Q_norm, l,
                                    &PpQ_norm, &PmQ_norm, kbits, &A_affine);
}

// INPUT  M0_L slots 0..3: < S0.X | S0.Z | S0.X | S0.Z >.
// INPUT  M0_R slots 0..3: < S1.X | S1.Z | T.X  | T.Z  >.
// INPUT  pack: recoded bits, affine x-differences XD1/XD2, and affine A/C.
// OUTPUT S: final parity-corrected xDBLMUL result in RADIX-52 form.
int
xDBLMUL_1x4x2x1w(ec_point_52t *S,
                 const xdbmul_1x4x2x1w_package_t *pack)
{
    const __mmask8 slot1_slot3 = XDBLMUL4_FP2_LANE1_MASK | XDBLMUL4_FP2_LANE3_MASK;
    const __mmask8 slot2_slot3 = XDBLMUL4_FP2_LANE2_MASK | XDBLMUL4_FP2_LANE3_MASK;
    const __m512i rin_h2_idx = VSET(7, 6, 3, 2, 7, 6, 5, 4);
    const __m512i u_s0_idx = VSET(7, 6, 7, 6, 5, 4, 7, 6);
    const __m512i u_s1_idx = VSET(7, 6, 7, 6, 7, 6, 5, 4);
    const __m512i sin_h2_idx = VSET(5, 4, 1, 0, 7, 6, 5, 4);
    const __m512i eps_idx = VSET(7, 6, 5, 4, 1, 0, 1, 0);
    const __m512i slot0_idx = VSET(7, 6, 7, 6, 7, 6, 7, 6);
    const __m512i slot1_idx = VSET(5, 4, 5, 4, 5, 4, 5, 4);
    const __m512i slot2_idx = VSET(3, 2, 3, 2, 3, 2, 3, 2);
    fp8_52 M0_L = pack->M0_L;
    fp8_52 M0_R = pack->M0_R;
    uint8_t sd1 = 0;
    uint8_t sd2 = 0;

    if (pack->bits <= 1) {
        *S = pack->small_output;
        return 1;
    }

    for (int bit_index = (int)pack->bits - 1; bit_index >= 0; bit_index--) {
        fp8_52 M0_L_pair, M0_R_pair, L_plus, L_minus, R_plus, R_minus, R_minus_pair;
        fp8_52 M0_L_h, M0_R_h, C, C_pair, C_plus, C_diff, C_diff_pair, H2;
        fp8_52 Rin, U0, U1, U, Rout, Rout_pair, AB_plus, AB_diff, AB_diff_pair, Sigma_eps;
        fp8_52 Sin, S4, M1_L, M1_R, Eps, F, S4_pair, DBL_X_pair, DBL_X;
        fp8_52 F_pair, F_twice, DBL_Z_pair, DBL_Z, DBL, A1_X, A1_Z, A1;
        fp8_52 A2_X, A2_Z, A2, Tnext;
        fp2_52t xD1, xD2, zero;
        const uint8_t b0 = pack->r_table[2 * (unsigned)bit_index];
        const uint8_t b1 = pack->r_table[2 * (unsigned)bit_index + 1];
        const uint8_t q = (uint8_t)(b0 ^ b1);
        const uint8_t next_b1 = (bit_index > 0) ?
                                pack->r_table[2 * ((unsigned)bit_index - 1u) + 1] : 0;
        const __mmask8 qmask = (__mmask8)(((uint8_t)0 - (q & 1u)) & slot2_slot3);
        const __mmask8 next_mask = (__mmask8)((uint8_t)0 - (next_b1 & 1u));

        // Public recoding state chooses which affine x-differences feed M1.
        sd1 ^= b1;
        xdbmul_small_select_fp2(&xD1, &pack->XD1[0], &pack->XD1[1], sd1);
        xdbmul_small_select_fp2(&xD2, &pack->XD2[0], &pack->XD2[1], sd2);

        // M0_L_h = S0- | S0+ | S0- | S0+; M0_R_h = S1+ | S1- | T+ | T-.
        for (int i = 0; i < FP52_LIMBS; i++) {
            M0_L_pair.limb[i] = VPERM(M0_L.limb[i], 0x4e);
            M0_R_pair.limb[i] = VPERM(M0_R.limb[i], 0x4e);
        }
        fp2_add_4x2x1w_raw(&L_plus, &M0_L, &M0_L_pair);       // L_plus [8p], consumed by M0
        fp2_sub_4x2x1w_add4p(&L_minus, &M0_L, &M0_L_pair);    // L_minus [8p], consumed by M0
        fp2_add_4x2x1w_raw(&R_plus, &M0_R, &M0_R_pair);       // R_plus [8p], consumed by M0
        fp2_sub_4x2x1w_add4p(&R_minus, &M0_R, &M0_R_pair);    // R_minus [8p], consumed by M0
        for (int i = 0; i < FP52_LIMBS; i++) {
            R_minus_pair.limb[i] = VPERM(R_minus.limb[i], 0x4e);
            M0_L_h.limb[i] = VMBLEND(slot1_slot3, L_minus.limb[i], L_plus.limb[i]);
            M0_R_h.limb[i] = VMBLEND(slot1_slot3, R_plus.limb[i], R_minus_pair.limb[i]);
        }

        fp2_mul_4x2x1w(&C, &M0_L_h, &M0_R_h);       // C = r00 | r01 | u00 | u01 [2p].
        for (int i = 0; i < FP52_LIMBS; i++) {
            C_pair.limb[i] = VPERM(C.limb[i], 0x4e);
        }
        fp2_add_4x2x1w_raw(&C_plus, &C, &C_pair);       // C_plus = r0+r1 | r1+r0 | u0+u1 | u1+u0 [4p]
        fp2_sub_4x2x1w_add2p(&C_diff, &C, &C_pair);     // C_diff = r0-r1 | r1-r0 | u0-u1 | u1-u0 [4p]
        for (int i = 0; i < FP52_LIMBS; i++) {
            C_diff_pair.limb[i] = VPERM(C_diff.limb[i], 0x4e);
            H2.limb[i] = VMBLEND(slot1_slot3, C_plus.limb[i], C_diff_pair.limb[i]);
        }                                               // H2 = rp | rm | up | um [4p]

        for (int i = 0; i < FP52_LIMBS; i++) {
            Rin.limb[i] = VPERMV(rin_h2_idx, H2.limb[i]);
            U0.limb[i] = VPERMV(u_s0_idx, M0_L_h.limb[i]);
            U1.limb[i] = VPERMV(u_s1_idx, M0_R_h.limb[i]);
            U.limb[i] = VMBLEND(qmask, U0.limb[i], U1.limb[i]);
            Rin.limb[i] = VMBLEND(slot2_slot3, Rin.limb[i], U.limb[i]);
        }                                           // Rin = rp | up | U+ | U-.
        fp2_sqr_4x2x1w(&Rout, &Rin);                // Rout = rp^2 | up^2 | alpha | beta [2p].
        for (int i = 0; i < FP52_LIMBS; i++) {
            Rout_pair.limb[i] = VPERM(Rout.limb[i], 0x4e);
        }
        fp2_add_4x2x1w_raw(&AB_plus, &Rout, &Rout_pair);       // AB_plus [4p], consumed by Sin/Sigma_eps
        fp2_sub_4x2x1w_add2p(&AB_diff, &Rout, &Rout_pair);     // AB_diff [4p], consumed by Sin/Sigma_eps
        for (int i = 0; i < FP52_LIMBS; i++) {
            AB_diff_pair.limb[i] = VPERM(AB_diff.limb[i], 0x4e);
            Sigma_eps.limb[i] = VMBLEND(slot1_slot3,
                                        AB_plus.limb[i], AB_diff_pair.limb[i]);
        }                                                     // Sigma_eps slot2,3 = sigma,eps [4p]

        for (int i = 0; i < FP52_LIMBS; i++) {
            Sin.limb[i] = VPERMV(sin_h2_idx, H2.limb[i]);
            Sin.limb[i] = VMBLEND(slot2_slot3, Sin.limb[i], Sigma_eps.limb[i]);
        }                                           // Sin = rm | um | sigma | eps.
        fp2_sqr_4x2x1w(&S4, &Sin);                  // S4 = rm^2 | um^2 | sigma^2 | eps^2 [2p].

        fp2_52_set_zero(&zero);
        xdbmul4_pack_fp2_ptrs(&M1_L, &xD1, &xD2, &zero, &pack->A_affine);
        for (int i = 0; i < FP52_LIMBS; i++) {
            M1_L.limb[i] = VMBLEND(XDBLMUL4_FP2_LANE2_MASK,
                                   M1_L.limb[i], Sigma_eps.limb[i]);
            Eps.limb[i] = VPERMV(eps_idx, Sigma_eps.limb[i]);
            M1_R.limb[i] = VMBLEND(XDBLMUL4_FP2_LANE2_MASK,
                                   S4.limb[i], Eps.limb[i]);
        }                                           // M1 = xD1|xD2|sigma|A times rm^2|um^2|eps|eps^2.
        fp2_mul_4x2x1w(&F, &M1_L, &M1_R);           // F = A1.Z | A2.Z | sigma*eps | A*eps^2 [2p].
        sd2 ^= q;

        // Extract the doubled node and two adjacent additions, then repack the
        // next raw M0 boundary according to next_b1.
        for (int i = 0; i < FP52_LIMBS; i++) {
            S4_pair.limb[i] = VPERM(S4.limb[i], 0x4e);
        }
        fp2_sub_4x2x1w_add2p(&DBL_X_pair, &S4, &S4_pair);     // DBL_X_pair [4p]
        fp2_add_4x2x1w_raw(&F_twice, &F, &F);                 // F_twice [4p]
        for (int i = 0; i < FP52_LIMBS; i++) {
            F_pair.limb[i] = VPERM(F.limb[i], 0x4e);
        }
        fp2_add_4x2x1w_raw(&DBL_Z_pair, &F_twice, &F_pair);   // DBL_Z_pair [6p]
        fp8_cond_sub_4p(&DBL_Z_pair, &DBL_Z_pair);            // DBL_Z_pair [4p]

        for (int i = 0; i < FP52_LIMBS; i++) {
            DBL_X.limb[i] = VPERMV(slot2_idx, DBL_X_pair.limb[i]);
            DBL_Z.limb[i] = VPERMV(slot2_idx, DBL_Z_pair.limb[i]);
            DBL.limb[i] = VMBLEND(slot1_slot3, DBL_X.limb[i], DBL_Z.limb[i]);

            A1_X.limb[i] = VPERMV(slot0_idx, Rout.limb[i]);
            A1_Z.limb[i] = VPERMV(slot0_idx, F.limb[i]);
            A1.limb[i] = VMBLEND(slot1_slot3, A1_X.limb[i], A1_Z.limb[i]);

            A2_X.limb[i] = VPERMV(slot1_idx, Rout.limb[i]);
            A2_Z.limb[i] = VPERMV(slot1_idx, F.limb[i]);
            A2.limb[i] = VMBLEND(slot1_slot3, A2_X.limb[i], A2_Z.limb[i]);

            M0_L.limb[i] = VMBLEND(next_mask, DBL.limb[i], A2.limb[i]);
            Tnext.limb[i] = VMBLEND(next_mask, A2.limb[i], DBL.limb[i]);
            M0_R.limb[i] = VMBLEND(slot2_slot3, A1.limb[i], Tnext.limb[i]);
        }                                           // Next raw M0_L/M0_R boundary.
    }

    {
        ec_point_52t R0, R1, R2;

        xdbmul4_unpack_fp2_slot(&R0.X, &M0_L, 0);
        xdbmul4_unpack_fp2_slot(&R0.Z, &M0_L, 1);
        xdbmul4_unpack_fp2_slot(&R1.X, &M0_R, 0);
        xdbmul4_unpack_fp2_slot(&R1.Z, &M0_R, 1);
        xdbmul4_unpack_fp2_slot(&R2.X, &M0_R, 2);
        xdbmul4_unpack_fp2_slot(&R2.Z, &M0_R, 3);

        *S = R1;
        // Default output is R1; parity-correct to R0/R2 for recoded endpoints.
        xdbmul_small_select_point(S, S, &R0, (unsigned)((pack->k0 ^ 1u) & (pack->l0 ^ 1u)));
        xdbmul_small_select_point(S, S, &R2, (unsigned)(pack->k0 & pack->l0));
        ec_point_52_normalize_boundary(S);
    }

    return 1;
}

// INPUT  M0_L lanes 7..0:
//   < S0_0.X | S0_0.Z | S0_0.X | S0_0.Z | S0_1.X | S0_1.Z | S0_1.X | S0_1.Z >
// INPUT  M0_R lanes 7..0:
//   < S1_0.X | S1_0.Z | T_0.X  | T_0.Z  | S1_1.X | S1_1.Z | T_1.X  | T_1.Z  >
// INPUT  P_norm,Q_norm,PpQ_norm,PmQ_norm: affine x-only points (Z = 1).
// INPUT  A_affine: affine Montgomery parameter A/C.
int
xDBLMUL_2x4x1x1w(ec_point_52t S[2],
                 const ec_point_52t P_norm[2],
                 const digit_t k[2][XDBLMUL4_SCALAR_WORDS],
                 const ec_point_52t Q_norm[2],
                 const digit_t l[2][XDBLMUL4_SCALAR_WORDS],
                 const ec_point_52t PpQ_norm[2],
                 const ec_point_52t PmQ_norm[2],
                 const unsigned kbits[2],
                 const fp2_52t A_affine[2])
{
    uint8_t r_table[2][2 * XDBLMUL4_SCALAR_MAXBITS] = {{ 0 }};
    uint8_t sigma[2][2] = {{ 0 }};
    uint8_t k0[2] = { 0 }, l0[2] = { 0 };
    uint8_t sd1[2] = { 0 }, sd2[2] = { 0 };
    ec_point_52t R[2][3], B2[2];
    fp2_52t XD1[2][2], XD2[2][2];
    vfp2_t M0_L, M0_R;
    unsigned bits0 = kbits[0];
    unsigned bits1 = kbits[1];
    unsigned bits;

    if (bits0 > XDBLMUL4_SCALAR_MAXBITS) {
        bits0 = XDBLMUL4_SCALAR_MAXBITS;
    }
    if (bits1 > XDBLMUL4_SCALAR_MAXBITS) {
        bits1 = XDBLMUL4_SCALAR_MAXBITS;
    }
    if (bits0 != bits1) {
        return 0;
    }
    bits = bits0;
    if (bits == 0) {
        xdbmul_small_set_infty(&S[0]);
        xdbmul_small_set_infty(&S[1]);
        return 1;
    }
    if (bits == 1) {
        for (int lane = 0; lane < 2; lane++) {
            if (xdbmul4_fp2_is_zero_raw(&PmQ_norm[lane].Z)) {
                return 0;
            }
            xdbmul_small_select_kbits1(&S[lane], &P_norm[lane], k[lane], &Q_norm[lane],
                                       l[lane], &PmQ_norm[lane]);
        }
        return 1;
    }
    for (int lane = 0; lane < 2; lane++) {
        if (xdbmul4_point_has_zero_coordinate(&P_norm[lane]) ||
            xdbmul4_point_has_zero_coordinate(&Q_norm[lane]) ||
            xdbmul4_point_has_zero_coordinate(&PpQ_norm[lane]) ||
            xdbmul4_point_has_zero_coordinate(&PmQ_norm[lane])) {
            return 0;
        }
    }

    for (int lane = 0; lane < 2; lane++) {
        xdbmul_recode_one(r_table[lane], sigma[lane], &k0[lane], &l0[lane],
                          k[lane], l[lane], bits);
        // Build the per-instance normalized state before packing M0_L/M0_R.
        xdbmul_small_set_infty(&R[lane][0]);
        xdbmul_small_select_point(&R[lane][1], &P_norm[lane], &Q_norm[lane], sigma[lane][0]);
        xdbmul_small_select_point(&B2[lane], &Q_norm[lane], &P_norm[lane], sigma[lane][0]);
        R[lane][2] = PpQ_norm[lane];
        XD1[lane][0] = R[lane][1].X;
        XD1[lane][1] = B2[lane].X;
        XD2[lane][0] = PpQ_norm[lane].X;
        XD2[lane][1] = PmQ_norm[lane].X;
    }

    {
        ec_point_52t S0[2], T[2];
        fp2_52t m0_l_init[8], m0_r_init[8];

        for (int lane = 0; lane < 2; lane++) {
            const uint8_t b1 = r_table[lane][2 * (bits - 1u) + 1];

            xdbmul_small_select_point(&S0[lane], &R[lane][0], &R[lane][2], b1);
            xdbmul_small_select_point(&T[lane], &R[lane][2], &R[lane][0], b1);
        }
        m0_l_init[7] = S0[0].X; m0_l_init[6] = S0[0].Z;
        m0_l_init[5] = S0[0].X; m0_l_init[4] = S0[0].Z;
        m0_l_init[3] = S0[1].X; m0_l_init[2] = S0[1].Z;
        m0_l_init[1] = S0[1].X; m0_l_init[0] = S0[1].Z;
        m0_r_init[7] = R[0][1].X; m0_r_init[6] = R[0][1].Z;
        m0_r_init[5] = T[0].X;    m0_r_init[4] = T[0].Z;
        m0_r_init[3] = R[1][1].X; m0_r_init[2] = R[1][1].Z;
        m0_r_init[1] = T[1].X;    m0_r_init[0] = T[1].Z;
        // M0_L/M0_R lanes 7..0 carry the two 4-slot instances.
        vfp2_pack_8x1x1x1w(&M0_L, m0_l_init);
        vfp2_pack_8x1x1x1w(&M0_R, m0_r_init);
    }

    for (int bit_index = (int)bits - 1; bit_index >= 0; bit_index--) {
        const __mmask8 pair_second_slots = 0x55;
        const __mmask8 pair_tail_slots = 0x33;
        const __mmask8 sigma_slots = 0x11;
        const __mmask8 m1_sigma_slot = 0x22;
        const __mmask8 lane0_q_slots = 0x30;
        const __mmask8 lane1_q_slots = 0x03;
        const __mmask8 lane0_next_slots = 0xf0;
        const __mmask8 lane1_next_slots = 0x0f;
        const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
        const __m512i rin_h2_idx = VSET(7, 5, 5, 4, 3, 1, 1, 0);
        const __m512i u_s0_idx = VSET(7, 6, 6, 7, 3, 2, 2, 3);
        const __m512i u_s1_idx = VSET(7, 6, 7, 6, 3, 2, 3, 2);
        const __m512i sin_h2_idx = VSET(6, 4, 5, 4, 2, 0, 1, 0);
        const __m512i eps_idx = VSET(7, 6, 4, 4, 3, 2, 0, 0);
        const __m512i dbl_idx = VSET(5, 5, 5, 5, 1, 1, 1, 1);
        const __m512i a1_idx = VSET(7, 7, 7, 7, 3, 3, 3, 3);
        const __m512i a2_idx = VSET(6, 6, 6, 6, 2, 2, 2, 2);
        vfp2_t M0_L_pair, M0_R_pair, L_plus, L_minus, R_plus, R_minus, R_minus_pair;
        vfp2_t M0_L_h, M0_R_h, C, C_pair, C_plus, C_diff, C_diff_pair, H2;
        vfp2_t Rin, U0, U1, U, Rout, Rout_pair, AB_plus, AB_diff, AB_diff_pair, Sigma_eps;
        vfp2_t Sin, S4, M1_L, M1_R, Eps, F, S4_pair, DBL_X_pair, DBL_X;
        vfp2_t F_pair, F_twice, DBL_Z_pair, DBL_Z, DBL, A1_X, A1_Z, A1;
        vfp2_t A2_X, A2_Z, A2, Tnext;
        fp2_52t xD1[2], xD2[2], m1_l_const[8];
        uint8_t b0[2], b1[2], q[2], next_b1[2];
        __mmask8 qmask, next_mask;

        for (int lane = 0; lane < 2; lane++) {
            b0[lane] = r_table[lane][2 * (unsigned)bit_index];
            b1[lane] = r_table[lane][2 * (unsigned)bit_index + 1];
            q[lane] = (uint8_t)(b0[lane] ^ b1[lane]);
            sd1[lane] ^= b1[lane];
            xdbmul_small_select_fp2(&xD1[lane], &XD1[lane][0], &XD1[lane][1], sd1[lane]);
            xdbmul_small_select_fp2(&xD2[lane], &XD2[lane][0], &XD2[lane][1], sd2[lane]);
            next_b1[lane] = (bit_index > 0) ?
                            r_table[lane][2 * ((unsigned)bit_index - 1u) + 1] : 0;
        }
        qmask = (__mmask8)((((uint8_t)0 - (q[0] & 1u)) & lane0_q_slots) |
                           (((uint8_t)0 - (q[1] & 1u)) & lane1_q_slots));
        next_mask = (__mmask8)((((uint8_t)0 - (next_b1[0] & 1u)) & lane0_next_slots) |
                               (((uint8_t)0 - (next_b1[1] & 1u)) & lane1_next_slots));

        // Each half-lane follows the 1x4 schedule; qmask and next_mask apply
        // the public recoding choices separately to the upper and lower groups.
        // M0_L_h = S0- | S0+ duplicated; M0_R_h = S1+ | S1- and T+ | T-.
        for (int i = 0; i < FP52_LIMBS; i++) {
            M0_L_pair.re.limb[i] = VPERMV(pair_idx, M0_L.re.limb[i]);
            M0_L_pair.im.limb[i] = VPERMV(pair_idx, M0_L.im.limb[i]);
            M0_R_pair.re.limb[i] = VPERMV(pair_idx, M0_R.re.limb[i]);
            M0_R_pair.im.limb[i] = VPERMV(pair_idx, M0_R.im.limb[i]);
        }
        fp2_add_8x1x1w_raw(&L_plus, &M0_L, &M0_L_pair);       // L_plus [8p], consumed by M0
        fp2_sub_8x1x1w_add4p(&L_minus, &M0_L, &M0_L_pair);    // L_minus [8p], consumed by M0
        fp2_add_8x1x1w_raw(&R_plus, &M0_R, &M0_R_pair);       // R_plus [8p], consumed by M0
        fp2_sub_8x1x1w_add4p(&R_minus, &M0_R, &M0_R_pair);    // R_minus [8p], consumed by M0
        for (int i = 0; i < FP52_LIMBS; i++) {
            R_minus_pair.re.limb[i] = VPERMV(pair_idx, R_minus.re.limb[i]);
            R_minus_pair.im.limb[i] = VPERMV(pair_idx, R_minus.im.limb[i]);
            M0_L_h.re.limb[i] = VMBLEND(pair_second_slots, L_minus.re.limb[i], L_plus.re.limb[i]);
            M0_L_h.im.limb[i] = VMBLEND(pair_second_slots, L_minus.im.limb[i], L_plus.im.limb[i]);
            M0_R_h.re.limb[i] = VMBLEND(pair_second_slots, R_plus.re.limb[i], R_minus_pair.re.limb[i]);
            M0_R_h.im.limb[i] = VMBLEND(pair_second_slots, R_plus.im.limb[i], R_minus_pair.im.limb[i]);
        }

        fp2_mul_8x1x1w(&C, &M0_L_h, &M0_R_h);       // C = r00|r01|u00|u01|r10|r11|u10|u11
        for (int i = 0; i < FP52_LIMBS; i++) {
            C_pair.re.limb[i] = VPERMV(pair_idx, C.re.limb[i]);
            C_pair.im.limb[i] = VPERMV(pair_idx, C.im.limb[i]);
        }
        fp2_add_8x1x1w_raw(&C_plus, &C, &C_pair);             // C_plus [4p], consumed by sqr via H2/Rin
        fp2_sub_8x1x1w_add2p(&C_diff, &C, &C_pair);           // C_diff [4p], consumed by sqr via H2/Rin
        for (int i = 0; i < FP52_LIMBS; i++) {
            C_diff_pair.re.limb[i] = VPERMV(pair_idx, C_diff.re.limb[i]);
            C_diff_pair.im.limb[i] = VPERMV(pair_idx, C_diff.im.limb[i]);
            H2.re.limb[i] = VMBLEND(pair_second_slots, C_plus.re.limb[i], C_diff_pair.re.limb[i]);
            H2.im.limb[i] = VMBLEND(pair_second_slots, C_plus.im.limb[i], C_diff_pair.im.limb[i]);
        }                                             // H2 = rp0|rm0|up0|um0|rp1|rm1|up1|um1

        for (int i = 0; i < FP52_LIMBS; i++) {
            Rin.re.limb[i] = VPERMV(rin_h2_idx, H2.re.limb[i]);
            Rin.im.limb[i] = VPERMV(rin_h2_idx, H2.im.limb[i]);
            U0.re.limb[i] = VPERMV(u_s0_idx, M0_L_h.re.limb[i]);
            U0.im.limb[i] = VPERMV(u_s0_idx, M0_L_h.im.limb[i]);
            U1.re.limb[i] = VPERMV(u_s1_idx, M0_R_h.re.limb[i]);
            U1.im.limb[i] = VPERMV(u_s1_idx, M0_R_h.im.limb[i]);
            U.re.limb[i] = VMBLEND(qmask, U0.re.limb[i], U1.re.limb[i]);
            U.im.limb[i] = VMBLEND(qmask, U0.im.limb[i], U1.im.limb[i]);
            Rin.re.limb[i] = VMBLEND(pair_tail_slots, Rin.re.limb[i], U.re.limb[i]);
            Rin.im.limb[i] = VMBLEND(pair_tail_slots, Rin.im.limb[i], U.im.limb[i]);
        }                                             // Rin = rp0|up0|U+0|U-0|rp1|up1|U+1|U-1
        fp2_sqr_8x1x1w(&Rout, &Rin);

        for (int i = 0; i < FP52_LIMBS; i++) {
            Rout_pair.re.limb[i] = VPERMV(pair_idx, Rout.re.limb[i]);
            Rout_pair.im.limb[i] = VPERMV(pair_idx, Rout.im.limb[i]);
        }
        fp2_add_8x1x1w_raw(&AB_plus, &Rout, &Rout_pair);      // AB_plus [4p], consumed by sqr via Sin
        fp2_sub_8x1x1w_add2p(&AB_diff, &Rout, &Rout_pair);    // AB_diff [4p], consumed by sqr via Sin
        for (int i = 0; i < FP52_LIMBS; i++) {
            AB_diff_pair.re.limb[i] = VPERMV(pair_idx, AB_diff.re.limb[i]);
            AB_diff_pair.im.limb[i] = VPERMV(pair_idx, AB_diff.im.limb[i]);
            Sigma_eps.re.limb[i] = VMBLEND(sigma_slots, AB_plus.re.limb[i], AB_diff_pair.re.limb[i]);
            Sigma_eps.im.limb[i] = VMBLEND(sigma_slots, AB_plus.im.limb[i], AB_diff_pair.im.limb[i]);
            Sin.re.limb[i] = VPERMV(sin_h2_idx, H2.re.limb[i]);
            Sin.im.limb[i] = VPERMV(sin_h2_idx, H2.im.limb[i]);
            Sin.re.limb[i] = VMBLEND(pair_tail_slots, Sin.re.limb[i], Sigma_eps.re.limb[i]);
            Sin.im.limb[i] = VMBLEND(pair_tail_slots, Sin.im.limb[i], Sigma_eps.im.limb[i]);
        }                                             // Sin = rm0|um0|sigma0|eps0|rm1|um1|sigma1|eps1
        fp2_sqr_8x1x1w(&S4, &Sin);

        fp2_52_set_zero(&m1_l_const[0]);
        m1_l_const[7] = xD1[0]; m1_l_const[6] = xD2[0];
        m1_l_const[5] = m1_l_const[0]; m1_l_const[4] = A_affine[0];
        m1_l_const[3] = xD1[1]; m1_l_const[2] = xD2[1];
        m1_l_const[1] = m1_l_const[0]; m1_l_const[0] = A_affine[1];
        vfp2_pack_8x1x1x1w(&M1_L, m1_l_const);
        for (int i = 0; i < FP52_LIMBS; i++) {
            M1_L.re.limb[i] = VMBLEND(m1_sigma_slot, M1_L.re.limb[i], Sigma_eps.re.limb[i]);
            M1_L.im.limb[i] = VMBLEND(m1_sigma_slot, M1_L.im.limb[i], Sigma_eps.im.limb[i]);
            Eps.re.limb[i] = VPERMV(eps_idx, Sigma_eps.re.limb[i]);
            Eps.im.limb[i] = VPERMV(eps_idx, Sigma_eps.im.limb[i]);
            M1_R.re.limb[i] = VMBLEND(m1_sigma_slot, S4.re.limb[i], Eps.re.limb[i]);
            M1_R.im.limb[i] = VMBLEND(m1_sigma_slot, S4.im.limb[i], Eps.im.limb[i]);
        }                                             // M1 = xD1|xD2|sigma|A times rm^2|um^2|eps|eps^2
        fp2_mul_8x1x1w(&F, &M1_L, &M1_R);

        for (int lane = 0; lane < 2; lane++) {
            sd2[lane] ^= q[lane];
        }

        // Extract the doubled node and two adjacent additions, then repack the
        // next M0 boundary independently in each 4-lane group.
        for (int i = 0; i < FP52_LIMBS; i++) {
            S4_pair.re.limb[i] = VPERMV(pair_idx, S4.re.limb[i]);
            S4_pair.im.limb[i] = VPERMV(pair_idx, S4.im.limb[i]);
        }
        fp2_sub_8x1x1w_add2p(&DBL_X_pair, &S4, &S4_pair);     // DBL_X_pair [4p]
        fp2_add_8x1x1w_raw(&F_twice, &F, &F);                 // F_twice [4p]
        for (int i = 0; i < FP52_LIMBS; i++) {
            F_pair.re.limb[i] = VPERMV(pair_idx, F.re.limb[i]);
            F_pair.im.limb[i] = VPERMV(pair_idx, F.im.limb[i]);
        }
        fp2_add_8x1x1w_raw(&DBL_Z_pair, &F_twice, &F_pair);   // DBL_Z_pair [6p]
        fp8_cond_sub_4p(&DBL_Z_pair.re, &DBL_Z_pair.re);
        fp8_cond_sub_4p(&DBL_Z_pair.im, &DBL_Z_pair.im);      // DBL_Z_pair [4p]
        for (int i = 0; i < FP52_LIMBS; i++) {
            DBL_X.re.limb[i] = VPERMV(dbl_idx, DBL_X_pair.re.limb[i]);
            DBL_X.im.limb[i] = VPERMV(dbl_idx, DBL_X_pair.im.limb[i]);
            DBL_Z.re.limb[i] = VPERMV(dbl_idx, DBL_Z_pair.re.limb[i]);
            DBL_Z.im.limb[i] = VPERMV(dbl_idx, DBL_Z_pair.im.limb[i]);
            DBL.re.limb[i] = VMBLEND(pair_second_slots, DBL_X.re.limb[i], DBL_Z.re.limb[i]);
            DBL.im.limb[i] = VMBLEND(pair_second_slots, DBL_X.im.limb[i], DBL_Z.im.limb[i]);

            A1_X.re.limb[i] = VPERMV(a1_idx, Rout.re.limb[i]);
            A1_X.im.limb[i] = VPERMV(a1_idx, Rout.im.limb[i]);
            A1_Z.re.limb[i] = VPERMV(a1_idx, F.re.limb[i]);
            A1_Z.im.limb[i] = VPERMV(a1_idx, F.im.limb[i]);
            A1.re.limb[i] = VMBLEND(pair_second_slots, A1_X.re.limb[i], A1_Z.re.limb[i]);
            A1.im.limb[i] = VMBLEND(pair_second_slots, A1_X.im.limb[i], A1_Z.im.limb[i]);

            A2_X.re.limb[i] = VPERMV(a2_idx, Rout.re.limb[i]);
            A2_X.im.limb[i] = VPERMV(a2_idx, Rout.im.limb[i]);
            A2_Z.re.limb[i] = VPERMV(a2_idx, F.re.limb[i]);
            A2_Z.im.limb[i] = VPERMV(a2_idx, F.im.limb[i]);
            A2.re.limb[i] = VMBLEND(pair_second_slots, A2_X.re.limb[i], A2_Z.re.limb[i]);
            A2.im.limb[i] = VMBLEND(pair_second_slots, A2_X.im.limb[i], A2_Z.im.limb[i]);

            M0_L.re.limb[i] = VMBLEND(next_mask, DBL.re.limb[i], A2.re.limb[i]);
            M0_L.im.limb[i] = VMBLEND(next_mask, DBL.im.limb[i], A2.im.limb[i]);
            Tnext.re.limb[i] = VMBLEND(next_mask, A2.re.limb[i], DBL.re.limb[i]);
            Tnext.im.limb[i] = VMBLEND(next_mask, A2.im.limb[i], DBL.im.limb[i]);
            M0_R.re.limb[i] = VMBLEND(pair_tail_slots, A1.re.limb[i], Tnext.re.limb[i]);
            M0_R.im.limb[i] = VMBLEND(pair_tail_slots, A1.im.limb[i], Tnext.im.limb[i]);
        }                                             // Next raw M0_L/M0_R boundary.
    }

    for (int lane = 0; lane < 2; lane++) {
        ec_point_52t R0, R1, R2;
        const int base_lane = (lane == 0) ? 7 : 3;

        get_channel_8x1w(R0.X.re, &M0_L.re, base_lane);
        get_channel_8x1w(R0.X.im, &M0_L.im, base_lane);
        get_channel_8x1w(R0.Z.re, &M0_L.re, base_lane - 1);
        get_channel_8x1w(R0.Z.im, &M0_L.im, base_lane - 1);
        get_channel_8x1w(R1.X.re, &M0_R.re, base_lane);
        get_channel_8x1w(R1.X.im, &M0_R.im, base_lane);
        get_channel_8x1w(R1.Z.re, &M0_R.re, base_lane - 1);
        get_channel_8x1w(R1.Z.im, &M0_R.im, base_lane - 1);
        get_channel_8x1w(R2.X.re, &M0_R.re, base_lane - 2);
        get_channel_8x1w(R2.X.im, &M0_R.im, base_lane - 2);
        get_channel_8x1w(R2.Z.re, &M0_R.re, base_lane - 3);
        get_channel_8x1w(R2.Z.im, &M0_R.im, base_lane - 3);

        S[lane] = R1;
        // Default output is R1; parity-correct to R0/R2 for recoded endpoints.
        xdbmul_small_select_point(&S[lane], &S[lane], &R0,
                                  (unsigned)((k0[lane] ^ 1u) & (l0[lane] ^ 1u)));
        xdbmul_small_select_point(&S[lane], &S[lane], &R2,
                                  (unsigned)(k0[lane] & l0[lane]));
        ec_point_52_normalize_boundary(&S[lane]);
    }

    return 1;
}

void
xMUL_8x1x1x1w(ec_point_52t Q[8],
              const ec_point_52t P[8],
              const digit_t k[8][7],
              unsigned kbits,
              const fp2_52t A24plus[8],
              const fp2_52t C24[8])
{
    enum { SCALAR_WORDS = 7, SCALAR_MAXBITS = 64 * SCALAR_WORDS };
    vpoint_proj_t R0, R1;
    vpoint_proj_t doubled_R0, added_R1;
    vfp2_t XPQ, ZPQ, A24plusv, C24v;
    digit_t prev[8] = { 0 };

    if (kbits > SCALAR_MAXBITS) {
        kbits = SCALAR_MAXBITS;
    }

    vpoint_set_infty_8x1x1x1w(&R0);
    vpoint_pack_8x1x1x1w(&R1, P);
    XPQ = R1.X;
    ZPQ = R1.Z;
    vfp2_pack_8x1x1x1w(&A24plusv, A24plus);
    vfp2_pack_8x1x1x1w(&C24v, C24);

    for (int bit_index = (int)kbits - 1; bit_index >= 0; bit_index--) {
        const unsigned ubit_index = (unsigned)bit_index;
        const __mmask8 smask = xmul8_scalar_swap_mask(k, ubit_index, prev);

        vec_swap_points_8x1x1x1w(&R0, &R1, smask);

        added_R1 = R1;
        xADD_8x1x1x1w(&added_R1, &R0, &XPQ, &ZPQ);
        xDBL_8x1x1x1w(&R0, &doubled_R0, &A24plusv, &C24v);
        R0 = doubled_R0;
        R1 = added_R1;

        for (int lane = 0; lane < 8; lane++) {
            prev[lane] = scalar_getbit_7x64(k[lane], ubit_index);
        }
    }

    {
        __mmask8 smask = 0;

        for (int lane = 0; lane < 8; lane++) {
            smask |= (__mmask8)((uint8_t)(0 - (uint8_t)(prev[lane] & 1)) &
                                (uint8_t)(1u << lane));
        }
        vec_swap_points_8x1x1x1w(&R0, &R1, smask);
    }

    vpoint_unpack_8x1x1x1w(Q, &R0);
}

// -----------------------------------------------------------------------------
// Double Scalar Multiplication k*P + l*Q
// Using 8x1x1x1-way parallelism (8 independent instances)
// k and l are arrays of 8 scalars (flattened, stride NWORDS_ORDER).
// This optimized path is only used for the current lvl1 encrypt tail, where all
// scalars are publicly bounded by POWER_OF_2 bits.
// -----------------------------------------------------------------------------
enum {
    VEC_BISCALAR_SCALAR_BITS = POWER_OF_2
};

static void
scalar_clear_biscalar_tail_bits_8x1w(uint64_t scalar[NWORDS_ORDER], unsigned kbits)
{
    const unsigned used_words = (kbits + 63u) / 64u;
    const unsigned top_bits = kbits - 64u * (used_words - 1u);
    const uint64_t top_mask = ~UINT64_C(0) >> (64u - top_bits);

    scalar[used_words - 1u] &= top_mask;
    for (unsigned w = used_words; w < NWORDS_ORDER; w++) {
        scalar[w] = 0;
    }
}

void xDBLMUL_8x1x1x1w(vpoint_proj_t *S,
                      const vpoint_proj_t *P, const uint64_t *k,
                      const vpoint_proj_t *Q, const uint64_t *l,
                      const vpoint_proj_t *PQ,
                      unsigned kbits,
                      const vfp2_t *A24plus, const vfp2_t *C24)
{
    const int SCALAR_WORDS = NWORDS_ORDER;
    if (kbits > VEC_BISCALAR_SCALAR_BITS) {
        kbits = VEC_BISCALAR_SCALAR_BITS;
    }
    assert(kbits > 0);
    const int SCALAR_BITS = (int)kbits;

    // Local scalar storage for recoding (per-lane, scalar bits processed serially)
    uint64_t k_t[8][SCALAR_WORDS], l_t[8][SCALAR_WORDS];
    uint8_t  r_table[8][2 * VEC_BISCALAR_SCALAR_BITS];
    uint8_t  sigma[8][2];          // per lane (sigma0,sigma1) updated by recoding
    uint8_t  m0_lane[8], n0_lane[8]; // original parity bits (for final selection)

    // -------------------------------------------------------------------------
    // 1) Scalar recoding stage (per-lane serial)
    // -------------------------------------------------------------------------
    for (int lane = 0; lane < 8; lane++) {
       const uint64_t *k_ptr = k + lane * SCALAR_WORDS;
       const uint64_t *l_ptr = l + lane * SCALAR_WORDS;

      memcpy(k_t[lane], k_ptr, SCALAR_WORDS * sizeof(uint64_t));
      memcpy(l_t[lane], l_ptr, SCALAR_WORDS * sizeof(uint64_t));

      scalar_clear_biscalar_tail_bits_8x1w(k_t[lane], kbits);
      scalar_clear_biscalar_tail_bits_8x1w(l_t[lane], kbits);

      m0_lane[lane] = (uint8_t)(k_t[lane][0] & 1);
      n0_lane[lane] = (uint8_t)(l_t[lane][0] & 1);

      if (m0_lane[lane] == 0 && n0_lane[lane] == 1) {
          sigma[lane][0] = 1; sigma[lane][1] = 0;
      } else {
          sigma[lane][0] = 0; sigma[lane][1] = 1;
      }

      // m' = m; if even then m'--
      if (m0_lane[lane] == 0) {
          uint64_t borrow = 0;
          for (unsigned w = 0; w < (kbits + 63u) / 64u; w++) {
              uint64_t x = k_t[lane][w];
              uint64_t y = 1 + borrow;
              k_t[lane][w] = x - y;
              borrow = (x < y);
              if (!borrow) break;
          }
          scalar_clear_biscalar_tail_bits_8x1w(k_t[lane], kbits);
      }

      // n' = n; if even then n'--
      if (n0_lane[lane] == 0) {
          uint64_t borrow = 0;
          for (unsigned w = 0; w < (kbits + 63u) / 64u; w++) {
              uint64_t x = l_t[lane][w];
              uint64_t y = 1 + borrow;
              l_t[lane][w] = x - y;
              borrow = (x < y);
              if (!borrow) break;
          }
          scalar_clear_biscalar_tail_bits_8x1w(l_t[lane], kbits);
      }

        // Recoding loop (Algorithm lines 11-18, implemented in the same style as your code):
        uint8_t pre_sigma0 = 0;
        for (int i = 0; i < SCALAR_BITS; i++) {

            if ( ((sigma[lane][0] ^ pre_sigma0) & 1) ) {
                for (int w = 0; w < SCALAR_WORDS; w++) {
                    uint64_t t = k_t[lane][w];
                    k_t[lane][w] = l_t[lane][w];
                    l_t[lane][w] = t;
                }
            }

            uint8_t bs1_i = (uint8_t)(k_t[lane][0] & 1);
            uint8_t bs2_i = (uint8_t)(l_t[lane][0] & 1);

            uint8_t bs1_ip1, bs2_ip1;

            if (i == SCALAR_BITS - 1) {
                bs1_ip1 = 0;
                bs2_ip1 = 0;
            } else {
                uint64_t carry_k = 0, carry_l = 0;
                for (int w = (int)((kbits + 63u) / 64u) - 1; w >= 0; w--) {
                    uint64_t xk = k_t[lane][w];
                    uint64_t xl = l_t[lane][w];

                    uint64_t nk = (xk >> 1) | (carry_k << 63);
                    uint64_t nl = (xl >> 1) | (carry_l << 63);

                    carry_k = xk & 1;
                    carry_l = xl & 1;

                    k_t[lane][w] = nk;
                    l_t[lane][w] = nl;
                }

                scalar_clear_biscalar_tail_bits_8x1w(k_t[lane], kbits);
                scalar_clear_biscalar_tail_bits_8x1w(l_t[lane], kbits);

                bs1_ip1 = (uint8_t)(k_t[lane][0] & 1);
                bs2_ip1 = (uint8_t)(l_t[lane][0] & 1);
            }

            r_table[lane][2 * i]     = (uint8_t)(bs1_i ^ bs1_ip1);
            r_table[lane][2 * i + 1] = (uint8_t)(bs2_i ^ bs2_ip1);

            pre_sigma0 = sigma[lane][0];
            if (r_table[lane][2 * i + 1]) {
                uint8_t t = sigma[lane][0];
                sigma[lane][0] = sigma[lane][1];
                sigma[lane][1] = t;
           }
          }
    }

    // -------------------------------------------------------------------------
    // 2) Vectorized evaluation stage (8 lanes in parallel)
    // -------------------------------------------------------------------------
    vpoint_proj_t R[3], T[3];
    vpoint_proj_t D1, D2;   // "edge differences" encoded as points
    vpoint_proj_t F1, F2;   // "diagonal differences": F1 and F2 are swapped depending on h mod 2

    // mask for selecting initial (R1,R2) based on final sigma0 after recoding
    __mmask8 mask_sigma0 = 0;
    for (int j = 0; j < 8; j++) {
        if (sigma[j][0]) mask_sigma0 |= (1u << j);
    }

    // R0 <- (1:0) : point at infinity in Montgomery x-only projective coords
    // Use Montgomery representation of 1: R52[]
   
    for (int i = 0; i < FP52_LIMBS; i++) {
        R[0].X.re.limb[i] = VSET1(R52[i]);
        R[0].X.im.limb[i] = VSET1(0);
        R[0].Z.re.limb[i] = VSET1(0);
        R[0].Z.im.limb[i] = VSET1(0);
    }

    // T <- (P,Q); R1 <- T_{sigma0}; R2 <- T_{sigma0+1 mod2}
    vec_select_point_8x1x1x1w(&R[1], P, Q, mask_sigma0);
    vec_select_point_8x1x1x1w(&R[2], Q, P, mask_sigma0);

    // D1 <- R1; D2 <- R2  (these are used as "differences" per Algorithm 8.8)
    D1 = R[1];
    D2 = R[2];

    // R2 <- xADD(R1, R2, P-Q)  (in-place: R2 = R2 + R1 using diff P-Q)
    xADD_8x1x1x1w(&R[2], &R[1], &PQ->X, &PQ->Z);

    // F1 <- R2 (= P+Q); F2 <- P-Q
    F1 = R[2];
    F2 = *PQ;

    // Main loop: for i from k-1 down to 0
    for (int i = SCALAR_BITS - 1; i >= 0; i--) {

        __mmask8 mask_h_bit0 = 0;  // h mod 2  (h odd)
        __mmask8 mask_h_bit1 = 0;  // (h >> 1) (h==2)
        __mmask8 mask_r_odd  = 0;  // r_{2i+1}

        for (int j = 0; j < 8; j++) {
            uint8_t r0 = r_table[j][2 * i];
            uint8_t r1 = r_table[j][2 * i + 1];
            uint8_t h  = (uint8_t)(r0 + r1); // h in {0,1,2}

            if (h & 1)  mask_h_bit0 |= (1u << j);   // h==1
            if (h >> 1) mask_h_bit1 |= (1u << j);   // h==2
            if (r1)     mask_r_odd  |= (1u << j);
        }

        // T0 <- R_{h mod 2}; then if h==2 select R2
        vec_select_point_8x1x1x1w(&T[0], &R[0], &R[1], mask_h_bit0);
        vec_select_point_8x1x1x1w(&T[0], &T[0], &R[2], mask_h_bit1);

        // T0 <- xDBL(T0)
        xDBL_8x1x1x1w(&T[0], &T[0], A24plus, C24);

        // T1 <- R_{r_{2i+1}}; T2 <- R_{r_{2i+1}+1}
        vec_select_point_8x1x1x1w(&T[1], &R[0], &R[1], mask_r_odd); // r=0 -> R0, r=1 -> R1
        vec_select_point_8x1x1x1w(&T[2], &R[1], &R[2], mask_r_odd); // r=0 -> R1, r=1 -> R2

        // if r_{2i+1}=1 then swap D1,D2
        vec_swap_points_8x1x1x1w(&D1, &D2, mask_r_odd);

        // T1 <- xADD(T1,T2,D1)
        xADD_8x1x1x1w(&T[1], &T[2], &D1.X, &D1.Z);

        // *** CRITICAL FIX (Algorithm 8.8 line 41):
        // T2 <- xADD(R0, R2, F1)  (independent of r_{2i+1})
        T[2] = R[2];
        xADD_8x1x1x1w(&T[2], &R[0], &F1.X, &F1.Z);

        // if h mod 2 == 1 then swap F1,F2
        vec_swap_points_8x1x1x1w(&F1, &F2, mask_h_bit0);

        // Commit
        R[0] = T[0];
        R[1] = T[1];
        R[2] = T[2];
    }

    __mmask8 mask_both_odd  = 0;
    __mmask8 mask_both_even = 0;

    for (int j = 0; j < 8; j++) {
        if (m0_lane[j] && n0_lane[j])       mask_both_odd  |= (1u << j);
        if (!m0_lane[j] && !n0_lane[j])     mask_both_even |= (1u << j);
    }

    *S = R[1]; // default: mixed parity -> R1
    // For both-even, select R[0]; for both-odd, select R[2]
    // This matches scalar xDBLMUL logic (ec.c:459-463)
    vec_select_point_8x1x1x1w(S, S, &R[0], mask_both_even);  // both-even -> R[0]
    vec_select_point_8x1x1x1w(S, S, &R[2], mask_both_odd);   // both-odd -> R[2]
}

void vec_biscalar_8x1w(ec_point_52t *S, const ec_point_52t *P, const ec_point_52t *Q, const ec_point_52t *PmQ, const uint64_t *k,const uint64_t *l,const fp2_52t *A24plus, const fp2_52t *C24,
                                        unsigned kbits,
                                        const fp2_52t *_A24plus, const fp2_52t *_C24)
{
    int i;
    vpoint_proj_t R,vP,vQ,vPmQ;
    vfp2_t vA24,vC24;
    // Pack eight RADIX-52 projective points.  _SET arguments map P[7]..P[0]
    // onto physical channels 7..0.
    for (i=0;i<FP52_LIMBS;i++){
        vP.X.re.limb[i]=_SET(P[7].X.re[i],P[6].X.re[i],P[5].X.re[i],P[4].X.re[i],P[3].X.re[i],P[2].X.re[i],P[1].X.re[i],P[0].X.re[i]);
        vP.X.im.limb[i]=_SET(P[7].X.im[i],P[6].X.im[i],P[5].X.im[i],P[4].X.im[i],P[3].X.im[i],P[2].X.im[i],P[1].X.im[i],P[0].X.im[i]);
        vP.Z.re.limb[i]=_SET(P[7].Z.re[i],P[6].Z.re[i],P[5].Z.re[i],P[4].Z.re[i],P[3].Z.re[i],P[2].Z.re[i],P[1].Z.re[i],P[0].Z.re[i]);
        vP.Z.im.limb[i]=_SET(P[7].Z.im[i],P[6].Z.im[i],P[5].Z.im[i],P[4].Z.im[i],P[3].Z.im[i],P[2].Z.im[i],P[1].Z.im[i],P[0].Z.im[i]);
        vQ.X.re.limb[i]=_SET(Q[7].X.re[i],Q[6].X.re[i],Q[5].X.re[i],Q[4].X.re[i],Q[3].X.re[i],Q[2].X.re[i],Q[1].X.re[i],Q[0].X.re[i]);
        vQ.X.im.limb[i]=_SET(Q[7].X.im[i],Q[6].X.im[i],Q[5].X.im[i],Q[4].X.im[i],Q[3].X.im[i],Q[2].X.im[i],Q[1].X.im[i],Q[0].X.im[i]);
        vQ.Z.re.limb[i]=_SET(Q[7].Z.re[i],Q[6].Z.re[i],Q[5].Z.re[i],Q[4].Z.re[i],Q[3].Z.re[i],Q[2].Z.re[i],Q[1].Z.re[i],Q[0].Z.re[i]);
        vQ.Z.im.limb[i]=_SET(Q[7].Z.im[i],Q[6].Z.im[i],Q[5].Z.im[i],Q[4].Z.im[i],Q[3].Z.im[i],Q[2].Z.im[i],Q[1].Z.im[i],Q[0].Z.im[i]);
        vPmQ.X.re.limb[i]=_SET(PmQ[7].X.re[i],PmQ[6].X.re[i],PmQ[5].X.re[i],PmQ[4].X.re[i],PmQ[3].X.re[i],PmQ[2].X.re[i],PmQ[1].X.re[i],PmQ[0].X.re[i]);
        vPmQ.X.im.limb[i]=_SET(PmQ[7].X.im[i],PmQ[6].X.im[i],PmQ[5].X.im[i],PmQ[4].X.im[i],PmQ[3].X.im[i],PmQ[2].X.im[i],PmQ[1].X.im[i],PmQ[0].X.im[i]);
        vPmQ.Z.re.limb[i]=_SET(PmQ[7].Z.re[i],PmQ[6].Z.re[i],PmQ[5].Z.re[i],PmQ[4].Z.re[i],PmQ[3].Z.re[i],PmQ[2].Z.re[i],PmQ[1].Z.re[i],PmQ[0].Z.re[i]);
        vPmQ.Z.im.limb[i]=_SET(PmQ[7].Z.im[i],PmQ[6].Z.im[i],PmQ[5].Z.im[i],PmQ[4].Z.im[i],PmQ[3].Z.im[i],PmQ[2].Z.im[i],PmQ[1].Z.im[i],PmQ[0].Z.im[i]);
        vA24.re.limb[i]=_SET(_A24plus->re[i],_A24plus->re[i],_A24plus->re[i],_A24plus->re[i],A24plus->re[i],A24plus->re[i],A24plus->re[i],A24plus->re[i]);
        vA24.im.limb[i]=_SET(_A24plus->im[i],_A24plus->im[i],_A24plus->im[i],_A24plus->im[i],A24plus->im[i],A24plus->im[i],A24plus->im[i],A24plus->im[i]);
        vC24.re.limb[i]=_SET(_C24->re[i],_C24->re[i],_C24->re[i],_C24->re[i],C24->re[i],C24->re[i],C24->re[i],C24->re[i]);
        vC24.im.limb[i]=_SET(_C24->im[i],_C24->im[i],_C24->im[i],_C24->im[i],C24->im[i],C24->im[i],C24->im[i],C24->im[i]);
    }
    xDBLMUL_8x1x1x1w(&R,&vP,k,&vQ,l,&vPmQ,kbits,&vA24,&vC24);
    for (i=0;i<8;i++){
    get_channel_8x1w(S[i].X.re,&R.X.re,i);
    get_channel_8x1w(S[i].X.im,&R.X.im,i);
    get_channel_8x1w(S[i].Z.re,&R.Z.re,i);
    get_channel_8x1w(S[i].Z.im,&R.Z.im,i);
    }
}
// -----------------------------------------------------------------------------
// (2x4x1x1)-way curve/isogeny arithmetic (based on (8x1x1)-way Fp2 arithmetic).
// NOTE: (2x4x1x1)-way means each function performs 2 curve/isogeny operation, 
// where each curve/isogeny operation performs 4 Fp2 operations, and each Fp2 
// operation performs 1 Fp operations and each Fp operation uses 1 lane. 

// INPUT  a = < H | G | F | E | D | C | B | A >                              all in [0, 2p)
// OUTPUT r = < H+G | H-G+2p | F+E | F-E+2p | D+C | D-C+2p | B+A | B-A+2p >  all in [0, 4p)
static void mp_hadamard_8x1w(fp8_52 *r, const fp8_52 *a)
{
  __m512i a0 = a->limb[0], a1 = a->limb[1], a2 = a->limb[2], a3 = a->limb[3], a4 = a->limb[4];
  __m512i a5 = a->limb[5], a6 = a->limb[6], a7 = a->limb[7], a8 = a->limb[8];
  __m512i r0, r1, r2, r3, r4, r5, r6, r7, r8;
  __m512i t0, t1, t2, t3, t4, t5, t6, t7, t8;
  // Add 2p on subtraction lanes because lazy fp2 mul/sqr outputs are [0, 2p).
  const __m512i vp0 = VSET1(P52_X2[0]), vp1 = VSET1(P52_X2[1]), vp2 = VSET1(P52_X2[2]);
  const __m512i vp3 = VSET1(P52_X2[3]), vp4 = VSET1(P52_X2[4]), vp5 = VSET1(P52_X2[5]);
  const __m512i vp6 = VSET1(P52_X2[6]), vp7 = VSET1(P52_X2[7]), vp8 = VSET1(P52_X2[8]);
  const __m512i fp52_mask = VSET1(FP52_MASK); 

  // t = < Z | X | Z | X | Z | X | Z | X >
  t0 = VSHUF(a0, 0x4E); t1 = VSHUF(a1, 0x4E);
  t2 = VSHUF(a2, 0x4E); t3 = VSHUF(a3, 0x4E);
  t4 = VSHUF(a4, 0x4E); t5 = VSHUF(a5, 0x4E);
  t6 = VSHUF(a6, 0x4E); t7 = VSHUF(a7, 0x4E);
  t8 = VSHUF(a8, 0x4E); 

  // r = < X | 2p | X | 2p | X | 2p | X | 2p >
  r0 = VMBLEND(0x55, a0, vp0); r1 = VMBLEND(0x55, a1, vp1);
  r2 = VMBLEND(0x55, a2, vp2); r3 = VMBLEND(0x55, a3, vp3);
  r4 = VMBLEND(0x55, a4, vp4); r5 = VMBLEND(0x55, a5, vp5);
  r6 = VMBLEND(0x55, a6, vp6); r7 = VMBLEND(0x55, a7, vp7);
  r8 = VMBLEND(0x55, a8, vp8); 

  // r = < X+Z | X+2p | X+Z | X+2p | X+Z | X+2p | X+Z | X+2p >
  r0 = VADD(r0, t0); r1 = VADD(r1, t1);
  r2 = VADD(r2, t2); r3 = VADD(r3, t3);
  r4 = VADD(r4, t4); r5 = VADD(r5, t5);
  r6 = VADD(r6, t6); r7 = VADD(r7, t7);
  r8 = VADD(r8, t8);

  // r = < X+Z | X+2p-Z | X+Z | X+2p-Z | X+Z | X+2p-Z | X+Z | X+2p-Z >
  r0 = VMSUB(r0, 0x55, r0, a0); r1 = VMSUB(r1, 0x55, r1, a1);
  r2 = VMSUB(r2, 0x55, r2, a2); r3 = VMSUB(r3, 0x55, r3, a3);
  r4 = VMSUB(r4, 0x55, r4, a4); r5 = VMSUB(r5, 0x55, r5, a5);
  r6 = VMSUB(r6, 0x55, r6, a6); r7 = VMSUB(r7, 0x55, r7, a7);
  r8 = VMSUB(r8, 0x55, r8, a8);

  // carry propagation 
  r1 = VADD(r1, VSRA(r0, FP52_RADIX)); r0 = VAND(r0, fp52_mask);
  r2 = VADD(r2, VSRA(r1, FP52_RADIX)); r1 = VAND(r1, fp52_mask);
  r3 = VADD(r3, VSRA(r2, FP52_RADIX)); r2 = VAND(r2, fp52_mask);
  r4 = VADD(r4, VSRA(r3, FP52_RADIX)); r3 = VAND(r3, fp52_mask);
  r5 = VADD(r5, VSRA(r4, FP52_RADIX)); r4 = VAND(r4, fp52_mask);
  r6 = VADD(r6, VSRA(r5, FP52_RADIX)); r5 = VAND(r5, fp52_mask);
  r7 = VADD(r7, VSRA(r6, FP52_RADIX)); r6 = VAND(r6, fp52_mask);
  r8 = VADD(r8, VSRA(r7, FP52_RADIX)); r7 = VAND(r7, fp52_mask);

  r->limb[0] = r0; r->limb[1] = r1; r->limb[2] = r2; r->limb[3] = r3; r->limb[4] = r4; 
  r->limb[5] = r5; r->limb[6] = r6; r->limb[7] = r7; r->limb[8] = r8; 
}

static void mp2_hadamard_8x1x1w(vfp2_t *r, const vfp2_t *a)
{
  mp_hadamard_8x1w(&r->re, &a->re);
  mp_hadamard_8x1w(&r->im, &a->im);
}

// INPUT  a = < H | G | F | E | D | C | B | A > 
// OUTPUT r = < D | E | E | D | A | B | B | A >
static void fpalign2_8x1w(fp8_52 *r, const fp8_52 *a)
{
  __m512i a0 = a->limb[0], a1 = a->limb[1], a2 = a->limb[2], a3 = a->limb[3], a4 = a->limb[4];
  __m512i a5 = a->limb[5], a6 = a->limb[6], a7 = a->limb[7], a8 = a->limb[8];
  __m512i r0, r1, r2, r3, r4, r5, r6, r7, r8;

  r0 = VPERM(a0, 0x14); r1 = VPERM(a1, 0x14);
  r2 = VPERM(a2, 0x14); r3 = VPERM(a3, 0x14);
  r4 = VPERM(a4, 0x14); r5 = VPERM(a5, 0x14);
  r6 = VPERM(a6, 0x14); r7 = VPERM(a7, 0x14);
  r8 = VPERM(a8, 0x14); 

  r->limb[0] = r0; r->limb[1] = r1; r->limb[2] = r2; r->limb[3] = r3; r->limb[4] = r4; 
  r->limb[5] = r5; r->limb[6] = r6; r->limb[7] = r7; r->limb[8] = r8;
}

static void fp2align2_8x1x1w(vfp2_t *r, const vfp2_t *a)
{
  fpalign2_8x1w(&r->re, &a->re);
  fpalign2_8x1w(&r->im, &a->im);
}

// INPUT  a = < D | C | B | A >
//        b = < H | G | F | E >
//        c = < L | K | J | I >
// OUTPUT r = < D | C | F | A >
//        s = < L | K | E | I >
static void fppremix_8x1w(fp8_52 *r, fp8_52 *s, const fp8_52 *a, const fp8_52 *b, const fp8_52 *c)
{
  __m512i a0 = a->limb[0], a1 = a->limb[1], a2 = a->limb[2], a3 = a->limb[3], a4 = a->limb[4];
  __m512i a5 = a->limb[5], a6 = a->limb[6], a7 = a->limb[7], a8 = a->limb[8];
  __m512i b0 = b->limb[0], b1 = b->limb[1], b2 = b->limb[2], b3 = b->limb[3], b4 = b->limb[4];
  __m512i b5 = b->limb[5], b6 = b->limb[6], b7 = b->limb[7], b8 = b->limb[8];
  __m512i c0 = c->limb[0], c1 = c->limb[1], c2 = c->limb[2], c3 = c->limb[3], c4 = c->limb[4];
  __m512i c5 = c->limb[5], c6 = c->limb[6], c7 = c->limb[7], c8 = c->limb[8];
  __m512i r0, r1, r2, r3, r4, r5, r6, r7, r8;
  __m512i s0, s1, s2, s3, s4, s5, s6, s7, s8;

  // r = < D | C | F | A >
  r0 = VMBLEND(0x22, a0, b0); r1 = VMBLEND(0x22, a1, b1);
  r2 = VMBLEND(0x22, a2, b2); r3 = VMBLEND(0x22, a3, b3);
  r4 = VMBLEND(0x22, a4, b4); r5 = VMBLEND(0x22, a5, b5);
  r6 = VMBLEND(0x22, a6, b6); r7 = VMBLEND(0x22, a7, b7);
  r8 = VMBLEND(0x22, a8, b8); 

  // b = < G | H | E | F >
  b0 = VSHUF(b0, 0x4E); b1 = VSHUF(b1, 0x4E);
  b2 = VSHUF(b2, 0x4E); b3 = VSHUF(b3, 0x4E);
  b4 = VSHUF(b4, 0x4E); b5 = VSHUF(b5, 0x4E);
  b6 = VSHUF(b6, 0x4E); b7 = VSHUF(b7, 0x4E);
  b8 = VSHUF(b8, 0x4E); 

  // s = < L | K | E | I >
  s0 = VMBLEND(0x22, c0, b0); s1 = VMBLEND(0x22, c1, b1);
  s2 = VMBLEND(0x22, c2, b2); s3 = VMBLEND(0x22, c3, b3);
  s4 = VMBLEND(0x22, c4, b4); s5 = VMBLEND(0x22, c5, b5);
  s6 = VMBLEND(0x22, c6, b6); s7 = VMBLEND(0x22, c7, b7);
  s8 = VMBLEND(0x22, c8, b8); 

  r->limb[0] = r0; r->limb[1] = r1; r->limb[2] = r2; r->limb[3] = r3; r->limb[4] = r4; 
  r->limb[5] = r5; r->limb[6] = r6; r->limb[7] = r7; r->limb[8] = r8; 

  s->limb[0] = s0; s->limb[1] = s1; s->limb[2] = s2; s->limb[3] = s3; s->limb[4] = s4; 
  s->limb[5] = s5; s->limb[6] = s6; s->limb[7] = s7; s->limb[8] = s8; 
}

static void fp2premix_8x1x1w(vfp2_t *r, vfp2_t *s, const vfp2_t *a, const vfp2_t *b, const vfp2_t *c)
{
  fppremix_8x1w(&r->re, &s->re, &a->re, &b->re, &c->re);
  fppremix_8x1w(&r->im, &s->im, &a->im, &b->im, &c->im);  
}

// INPUT  a = < D | C | B | A >               all in [0, 2p)
//        b = < H | G | F | E >               all in [0, 2p)
// OUTPUT r = < D | C | F-E | 2B+A >          all in [0, 2p)
static void fppostmix_8x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
  __m512i a0 = a->limb[0], a1 = a->limb[1], a2 = a->limb[2], a3 = a->limb[3], a4 = a->limb[4];
  __m512i a5 = a->limb[5], a6 = a->limb[6], a7 = a->limb[7], a8 = a->limb[8];
  __m512i b0 = b->limb[0], b1 = b->limb[1], b2 = b->limb[2], b3 = b->limb[3], b4 = b->limb[4];
  __m512i b5 = b->limb[5], b6 = b->limb[6], b7 = b->limb[7], b8 = b->limb[8];
  __m512i r0, r1, r2, r3, r4, r5, r6, r7, r8, smask;
  __m512i t0, t1, t2, t3, t4, t5, t6, t7, t8;
  __m512i s0, s1, s2, s3, s4, s5, s6, s7, s8;
  const __m512i vp0 = VSET1(P52_X2[0]), vp1 = VSET1(P52_X2[1]), vp2 = VSET1(P52_X2[2]);
  const __m512i vp3 = VSET1(P52_X2[3]), vp4 = VSET1(P52_X2[4]), vp5 = VSET1(P52_X2[5]);
  const __m512i vp6 = VSET1(P52_X2[6]), vp7 = VSET1(P52_X2[7]), vp8 = VSET1(P52_X2[8]);
  const __m512i fp52_mask = VSET1(FP52_MASK); 

  // t = < 2D | 2C | 2B | 2A >
  t0 = VADD(a0, a0); t1 = VADD(a1, a1); 
  t2 = VADD(a2, a2); t3 = VADD(a3, a3); 
  t4 = VADD(a4, a4); t5 = VADD(a5, a5); 
  t6 = VADD(a6, a6); t7 = VADD(a7, a7); 
  t8 = VADD(a8, a8); 

  // t = < 2C | 2D | 2A | 2B >
  t0 = VSHUF(t0, 0x4E); t1 = VSHUF(t1, 0x4E);
  t2 = VSHUF(t2, 0x4E); t3 = VSHUF(t3, 0x4E);
  t4 = VSHUF(t4, 0x4E); t5 = VSHUF(t5, 0x4E);
  t6 = VSHUF(t6, 0x4E); t7 = VSHUF(t7, 0x4E);
  t8 = VSHUF(t8, 0x4E); 

  // s = < G | H | E | F >
  s0 = VSHUF(b0, 0x4E); s1 = VSHUF(b1, 0x4E);
  s2 = VSHUF(b2, 0x4E); s3 = VSHUF(b3, 0x4E);
  s4 = VSHUF(b4, 0x4E); s5 = VSHUF(b5, 0x4E);
  s6 = VSHUF(b6, 0x4E); s7 = VSHUF(b7, 0x4E);
  s8 = VSHUF(b8, 0x4E); 

  // t = t + a = < 2C+D | 2D+C | 2A+B | 2B+A >
  t0 = VADD(t0, a0); t1 = VADD(t1, a1);
  t2 = VADD(t2, a2); t3 = VADD(t3, a3);
  t4 = VADD(t4, a4); t5 = VADD(t5, a5);
  t6 = VADD(t6, a6); t7 = VADD(t7, a7);
  t8 = VADD(t8, a8); 

  // s = b + 2p - s = < H+2p-G | G+2p-H | F+2p-E | E+2p-F >
  s0 = VSUB(VADD(b0, vp0), s0); s1 = VSUB(VADD(b1, vp1), s1); 
  s2 = VSUB(VADD(b2, vp2), s2); s3 = VSUB(VADD(b3, vp3), s3); 
  s4 = VSUB(VADD(b4, vp4), s4); s5 = VSUB(VADD(b5, vp5), s5); 
  s6 = VSUB(VADD(b6, vp6), s6); s7 = VSUB(VADD(b7, vp7), s7); 
  s8 = VSUB(VADD(b8, vp8), s8); 

  // r = < D | C | F-E+2p | A > 
  r0 = VMBLEND(0x22, a0, s0); r1 = VMBLEND(0x22, a1, s1); 
  r2 = VMBLEND(0x22, a2, s2); r3 = VMBLEND(0x22, a3, s3); 
  r4 = VMBLEND(0x22, a4, s4); r5 = VMBLEND(0x22, a5, s5); 
  r6 = VMBLEND(0x22, a6, s6); r7 = VMBLEND(0x22, a7, s7); 
  r8 = VMBLEND(0x22, a8, s8);

  // r =  < D  | C  | F-E+2p | 2B+A >
  //        2p | 2p | 4p     | 6p 
  r0 = VMBLEND(0x11, r0, t0); r1 = VMBLEND(0x11, r1, t1); 
  r2 = VMBLEND(0x11, r2, t2); r3 = VMBLEND(0x11, r3, t3); 
  r4 = VMBLEND(0x11, r4, t4); r5 = VMBLEND(0x11, r5, t5); 
  r6 = VMBLEND(0x11, r6, t6); r7 = VMBLEND(0x11, r7, t7); 
  r8 = VMBLEND(0x11, r8, t8);

  // Normalize the mixed postmix output with three carry-propagation passes.

  // r = r - 2p
  r0 = VSUB(r0, vp0); r1 = VSUB(r1, vp1);
  r2 = VSUB(r2, vp2); r3 = VSUB(r3, vp3);
  r4 = VSUB(r4, vp4); r5 = VSUB(r5, vp5);
  r6 = VSUB(r6, vp6); r7 = VSUB(r7, vp7);
  r8 = VSUB(r8, vp8); 

  // carry propagation
  r1 = VADD(r1, VSRA(r0, FP52_RADIX)); r0 = VAND(r0, fp52_mask);
  r2 = VADD(r2, VSRA(r1, FP52_RADIX)); r1 = VAND(r1, fp52_mask);
  r3 = VADD(r3, VSRA(r2, FP52_RADIX)); r2 = VAND(r2, fp52_mask);
  r4 = VADD(r4, VSRA(r3, FP52_RADIX)); r3 = VAND(r3, fp52_mask);
  r5 = VADD(r5, VSRA(r4, FP52_RADIX)); r4 = VAND(r4, fp52_mask);
  r6 = VADD(r6, VSRA(r5, FP52_RADIX)); r5 = VAND(r5, fp52_mask);
  r7 = VADD(r7, VSRA(r6, FP52_RADIX)); r6 = VAND(r6, fp52_mask);
  r8 = VADD(r8, VSRA(r7, FP52_RADIX)); r7 = VAND(r7, fp52_mask);

  // if r is non-negative, smask = all-0 
  // if r is     negative, smask = all-1
  smask = VSRA(r8, 63);
  // r = r + (2p & smask)
  r0 = VADD(r0, VAND(vp0, smask)); r1 = VADD(r1, VAND(vp1, smask)); 
  r2 = VADD(r2, VAND(vp2, smask)); r3 = VADD(r3, VAND(vp3, smask)); 
  r4 = VADD(r4, VAND(vp4, smask)); r5 = VADD(r5, VAND(vp5, smask)); 
  r6 = VADD(r6, VAND(vp6, smask)); r7 = VADD(r7, VAND(vp7, smask)); 
  r8 = VADD(r8, VAND(vp8, smask)); 
  // r =  < D  | C  | F-E | 2B+A >
  //        2p | 2p | 2p  | 4p    

  // r = r - 2p
  r0 = VSUB(r0, vp0); r1 = VSUB(r1, vp1);
  r2 = VSUB(r2, vp2); r3 = VSUB(r3, vp3);
  r4 = VSUB(r4, vp4); r5 = VSUB(r5, vp5);
  r6 = VSUB(r6, vp6); r7 = VSUB(r7, vp7);
  r8 = VSUB(r8, vp8); 

  // carry propagation
  r1 = VADD(r1, VSRA(r0, FP52_RADIX)); r0 = VAND(r0, fp52_mask);
  r2 = VADD(r2, VSRA(r1, FP52_RADIX)); r1 = VAND(r1, fp52_mask);
  r3 = VADD(r3, VSRA(r2, FP52_RADIX)); r2 = VAND(r2, fp52_mask);
  r4 = VADD(r4, VSRA(r3, FP52_RADIX)); r3 = VAND(r3, fp52_mask);
  r5 = VADD(r5, VSRA(r4, FP52_RADIX)); r4 = VAND(r4, fp52_mask);
  r6 = VADD(r6, VSRA(r5, FP52_RADIX)); r5 = VAND(r5, fp52_mask);
  r7 = VADD(r7, VSRA(r6, FP52_RADIX)); r6 = VAND(r6, fp52_mask);
  r8 = VADD(r8, VSRA(r7, FP52_RADIX)); r7 = VAND(r7, fp52_mask);

  // if r is non-negative, smask = all-0 
  // if r is     negative, smask = all-1
  smask = VSRA(r8, 63);
  // r = r + (2p & smask)
  r0 = VADD(r0, VAND(vp0, smask)); r1 = VADD(r1, VAND(vp1, smask)); 
  r2 = VADD(r2, VAND(vp2, smask)); r3 = VADD(r3, VAND(vp3, smask)); 
  r4 = VADD(r4, VAND(vp4, smask)); r5 = VADD(r5, VAND(vp5, smask)); 
  r6 = VADD(r6, VAND(vp6, smask)); r7 = VADD(r7, VAND(vp7, smask)); 
  r8 = VADD(r8, VAND(vp8, smask)); 
  // r =  < D  | C  | F-E | 2B+A >
  //        2p | 2p | 2p  | 2p 

  // carry propagation
  r1 = VADD(r1, VSRA(r0, FP52_RADIX)); r0 = VAND(r0, fp52_mask);
  r2 = VADD(r2, VSRA(r1, FP52_RADIX)); r1 = VAND(r1, fp52_mask);
  r3 = VADD(r3, VSRA(r2, FP52_RADIX)); r2 = VAND(r2, fp52_mask);
  r4 = VADD(r4, VSRA(r3, FP52_RADIX)); r3 = VAND(r3, fp52_mask);
  r5 = VADD(r5, VSRA(r4, FP52_RADIX)); r4 = VAND(r4, fp52_mask);
  r6 = VADD(r6, VSRA(r5, FP52_RADIX)); r5 = VAND(r5, fp52_mask);
  r7 = VADD(r7, VSRA(r6, FP52_RADIX)); r6 = VAND(r6, fp52_mask);
  r8 = VADD(r8, VSRA(r7, FP52_RADIX)); r7 = VAND(r7, fp52_mask);

  r->limb[0] = r0; r->limb[1] = r1; r->limb[2] = r2; r->limb[3] = r3; r->limb[4] = r4; 
  r->limb[5] = r5; r->limb[6] = r6; r->limb[7] = r7; r->limb[8] = r8; 
}

static void fp2postmix_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b)
{
  fppostmix_8x1w(&r->re, &a->re, &b->re);
  fppostmix_8x1w(&r->im, &a->im, &b->im);
}

static void fp2_52_set_zero_local(fp2_52t *r)
{
  memset(r, 0, sizeof(*r));
}

static void fp2_52_set_one_local(fp2_52t *r)
{
  memcpy(r->re, R52, sizeof(r->re));
  memset(r->im, 0, sizeof(r->im));
}

static void ec_point_52_set_zero_local(ec_point_52t *P)
{
  fp2_52_set_one_local(&P->X);
  fp2_52_set_zero_local(&P->Z);
}

static void fp2hadamard_cubical_m0_l_8x1x1w(vfp2_t *r, const vfp2_t *a)
{
  vfp2_t h;

  mp2_hadamard_8x1x1w(&h, a);
  for (int i = 0; i < FP52_LIMBS; i++) {
    r->re.limb[i] = VPERM(h.re.limb[i], 0xb1);
    r->im.limb[i] = VPERM(h.im.limb[i], 0xb1);
  }
}

static void fp2hadamard_cubical_m0_r_8x1x1w(vfp2_t *r, const vfp2_t *a)
{
  mp2_hadamard_8x1x1w(r, a);
}

static void fp2hadamard_cubical_svt_8x1x1w(vfp2_t *m0_l, vfp2_t *m0_r, const vfp2_t *S, const vfp2_t *vT)
{
  vfp2_t hS, hT;

  mp2_hadamard_8x1x1w(&hS, S);
  mp2_hadamard_8x1x1w(&hT, vT);

  for (int i = 0; i < FP52_LIMBS; i++) {
    m0_l->re.limb[i] = VPERM(hS.re.limb[i], 0xbb);   // m0_l = duplicate hS lanes
    m0_l->im.limb[i] = VPERM(hS.im.limb[i], 0xbb);
    m0_r->re.limb[i] = VPERM(hS.re.limb[i], 0x44);   // m0_r = hS base, hT fills 0x33
    m0_r->im.limb[i] = VPERM(hS.im.limb[i], 0x44);
    m0_r->re.limb[i] =
        _mm512_mask_permutex_epi64(m0_r->re.limb[i], 0x33,
                                   hT.re.limb[i], 0x4e);
    m0_r->im.limb[i] =
        _mm512_mask_permutex_epi64(m0_r->im.limb[i], 0x33,
                                   hT.im.limb[i], 0x4e);
  }
}

static void cubical_product_hadamard_8x1x1w(vfp2_t *r, const vfp2_t *a)
{
  vfp2_t t1, t2, t3;

  for (int i = 0; i < FP52_LIMBS; i++) {
    t1.re.limb[i] = VPERM(a->re.limb[i], 0xb1);      // t1 = pair reverse(a)
    t1.im.limb[i] = VPERM(a->im.limb[i], 0xb1);
  }
  fp2_add_8x1x1w_raw(&t2, a, &t1);                   // t2 = a + t1 [4p], consumed by sqr via prod
  fp2_sub_8x1x1w_add2p(&t3, a, &t1);                 // t3 = a - t1 [4p], consumed by sqr via prod
  for (int i = 0; i < FP52_LIMBS; i++) {
    r->re.limb[i] = VPERM(t2.re.limb[i], 0xdd);      // r = fixed duplicate(t2)
    r->im.limb[i] = VPERM(t2.im.limb[i], 0xdd);
    r->re.limb[i] =
        _mm512_mask_permutex_epi64(r->re.limb[i], 0x33,
                                   t3.re.limb[i], 0xdd); // r[0x33] = duplicate(t3)
    r->im.limb[i] =
        _mm512_mask_permutex_epi64(r->im.limb[i], 0x33,
                                   t3.im.limb[i], 0xdd);
  }
}

static void cubical_build_sq0_input_8x1x1w(vfp2_t *r, const vfp2_t *prod, const vfp2_t *m0_l_h)
{
  for (int i = 0; i < FP52_LIMBS; i++) {
    r->re.limb[i] = VPERM(prod->re.limb[i], 0xee);   // r = duplicate prod lanes
    r->im.limb[i] = VPERM(prod->im.limb[i], 0xee);
    r->re.limb[i] =
        _mm512_mask_permutex_epi64(r->re.limb[i], 0x33,
                                   m0_l_h->re.limb[i], 0xeb);
    r->im.limb[i] =
        _mm512_mask_permutex_epi64(r->im.limb[i], 0x33,
                                   m0_l_h->im.limb[i], 0xeb);
  }
}

static void cubical_sigma_eps_8x1x1w(vfp2_t *r, const vfp2_t *sq0)
{
  vfp2_t t1, t2, t3;

  for (int i = 0; i < FP52_LIMBS; i++) {
    t1.re.limb[i] = VPERM(sq0->re.limb[i], 0xb1);    // t1 = pair reverse(sq0)
    t1.im.limb[i] = VPERM(sq0->im.limb[i], 0xb1);
  }
  fp2_add_8x1x1w_raw(&t2, sq0, &t1);                 // t2 = sq0 + t1 [4p], consumed by sqr via sigma_eps
  fp2_sub_8x1x1w_add2p(&t3, sq0, &t1);               // t3 = sq0 - t1 [4p], consumed by sqr via sigma_eps
  for (int i = 0; i < FP52_LIMBS; i++) {
    r->re.limb[i] = VPERM(t2.re.limb[i], 0x55);      // r = duplicate(t2)
    r->im.limb[i] = VPERM(t2.im.limb[i], 0x55);
    r->re.limb[i] =
        _mm512_mask_permutex_epi64(r->re.limb[i], 0x55,
                                   t3.re.limb[i], 0x55); // r[0x55] = duplicate(t3)
    r->im.limb[i] =
        _mm512_mask_permutex_epi64(r->im.limb[i], 0x55,
                                   t3.im.limb[i], 0x55);
  }
}

static void cubical_build_sq1_input_8x1x1w(vfp2_t *r, const vfp2_t *prod, const vfp2_t *sigma_eps)
{
  for (int i = 0; i < FP52_LIMBS; i++) {
    r->re.limb[i] = VPERM(prod->re.limb[i], 0x44);   // r = prod base, sigma_eps fills 0x33
    r->im.limb[i] = VPERM(prod->im.limb[i], 0x44);
    r->re.limb[i] =
        _mm512_mask_mov_epi64(r->re.limb[i], 0x33,
                              sigma_eps->re.limb[i]);
    r->im.limb[i] =
        _mm512_mask_mov_epi64(r->im.limb[i], 0x33,
                              sigma_eps->im.limb[i]);
  }
}

static void cubical_pack_m1_l_base_8x1x1w(vfp2_t m1_l_base[2],
                                          const fp2_52t *ixP,
                                          const fp2_52t *ixQ,
                                          const fp2_52t *ixPQ,
                                          const fp2_52t *A)
{
  // m1_l_base[0/1] are the public bit=0/1 M1-left templates:
  // lanes 7..0 = < ixP | ixQ/ixPQ | sigma | A | ixQ | ixP/ixPQ | sigma | A >,
  // with the sigma lanes filled later by cubical_build_m1_l_8x1x1w.
  for (int i = 0; i < FP52_LIMBS; i++) {
    m1_l_base[0].re.limb[i] = _SET(ixP->re[i], ixQ->re[i], 0, A->re[i],
                                   ixQ->re[i], ixP->re[i], 0, A->re[i]);
    m1_l_base[0].im.limb[i] = _SET(ixP->im[i], ixQ->im[i], 0, A->im[i],
                                   ixQ->im[i], ixP->im[i], 0, A->im[i]);
    m1_l_base[1].re.limb[i] = _SET(ixP->re[i], ixPQ->re[i], 0, A->re[i],
                                   ixQ->re[i], ixPQ->re[i], 0, A->re[i]);
    m1_l_base[1].im.limb[i] = _SET(ixP->im[i], ixPQ->im[i], 0, A->im[i],
                                   ixQ->im[i], ixPQ->im[i], 0, A->im[i]);
  }
}

static void cubical_build_m1_l_8x1x1w(vfp2_t *m1_l,
                                      const vfp2_t *sigma_eps,
                                      const vfp2_t m1_l_base[2],
                                      int bit)
{
  const vfp2_t *base = &m1_l_base[bit];

  *m1_l = *base;
  // Insert sigma/eps into the M1-left template before the final F multiply.
  for (int i = 0; i < FP52_LIMBS; i++) {
    m1_l->re.limb[i] =
        _mm512_mask_mov_epi64(m1_l->re.limb[i], 0x22,
                              sigma_eps->re.limb[i]);
    m1_l->im.limb[i] =
        _mm512_mask_mov_epi64(m1_l->im.limb[i], 0x22,
                              sigma_eps->im.limb[i]);
  }
}

static void cubical_build_m1_r_8x1x1w(vfp2_t *m1_r, const vfp2_t *sq0, const vfp2_t *sq1, const vfp2_t *sigma_eps)
{
  // M1-right combines sq0, sq1, and eps so that
  // F = M1_L * M1_R yields add/double postmix terms in one vector multiply.
  for (int i = 0; i < FP52_LIMBS; i++) {
    m1_r->re.limb[i] = VPERM(sq0->re.limb[i], 0xee); // m1_r = sq0 base
    m1_r->im.limb[i] = VPERM(sq0->im.limb[i], 0xee);
    m1_r->re.limb[i] =
        _mm512_mask_permutex_epi64(m1_r->re.limb[i], 0x22,
                                   sigma_eps->re.limb[i], 0xe0);
    m1_r->im.limb[i] =
        _mm512_mask_permutex_epi64(m1_r->im.limb[i], 0x22,
                                   sigma_eps->im.limb[i], 0xe0);
    m1_r->re.limb[i] =
        _mm512_mask_mov_epi64(m1_r->re.limb[i], 0x11,
                              sq1->re.limb[i]);
    m1_r->im.limb[i] =
        _mm512_mask_mov_epi64(m1_r->im.limb[i], 0x11,
                              sq1->im.limb[i]);
  }
}

static void cubical_round_core_8x1x1w(vfp2_t *sq1, vfp2_t *F, const vfp2_t *m0_l_h, const vfp2_t *m0_r_h,
                                      const vfp2_t m1_l_base[2], int bit)
{
  vfp2_t c, prod, sq0_in, sq0, sigma_eps, sq1_in, m1_l, m1_r;

  fp2_mul_8x1x1w(&c, m0_l_h, m0_r_h);                 // C = M0_L_h * M0_R_h [2p]
  cubical_product_hadamard_8x1x1w(&prod, &c);          // prod = product Hadamard(C) [4p]
  cubical_build_sq0_input_8x1x1w(&sq0_in, &prod, m0_l_h); // sq0_in = prod mixed with M0_L_h
  fp2_sqr_8x1x1w(&sq0, &sq0_in);                       // sq0 [2p]
  cubical_sigma_eps_8x1x1w(&sigma_eps, &sq0);           // sigma_eps = sigma | eps [4p]
  cubical_build_sq1_input_8x1x1w(&sq1_in, &prod, &sigma_eps); // sq1 input = prod/sigma_eps mix
  fp2_sqr_8x1x1w(sq1, &sq1_in);                         // sq1 [2p], consumed by postmix
  cubical_build_m1_l_8x1x1w(&m1_l, &sigma_eps, m1_l_base, bit);
  cubical_build_m1_r_8x1x1w(&m1_r, &sq0, sq1, &sigma_eps);
  fp2_mul_8x1x1w(F, &m1_l, &m1_r);                      // F [2p], consumed by postmix
}

static void cubical_dbl_postmix_terms_8x1x1w(vfp2_t *dX, vfp2_t *dZ, const vfp2_t *sq1, const vfp2_t *F)
{
  vfp2_t t1, t2, t3;

  for (int i = 0; i < FP52_LIMBS; i++) {
    t1.re.limb[i] = VPERM(sq1->re.limb[i], 0xb1);    // t1 = pair reverse(sq1)
    t1.im.limb[i] = VPERM(sq1->im.limb[i], 0xb1);
  }
  fp2_sub_8x1x1w(dX, sq1, &t1);                      // dX = sq1 - t1
  for (int i = 0; i < FP52_LIMBS; i++) {
    t2.re.limb[i] = VPERM(F->re.limb[i], 0xb1);      // t2 = pair reverse(F)
    t2.im.limb[i] = VPERM(F->im.limb[i], 0xb1);
  }
  fp2_add_8x1x1w(&t3, F, F);                         // t3 = 2F
  fp2_add_8x1x1w(dZ, &t3, &t2);                      // dZ = 2F + t2
  // Keep the natural vector cDBL writeback, which is 4 times the scalar
  // cubicalDBL representative. Pairing callers compare this exact form against
  // biext_ladder_qq4_reference; the final Weil ratio is insensitive to this
  // matched projective scaling.
}

static void fp2postmix_cubical_svt_8x1x1w(vfp2_t *S_next, vfp2_t *vT_next, const vfp2_t *sq1, const vfp2_t *F)
{
  vfp2_t dX, dZ;

  cubical_dbl_postmix_terms_8x1x1w(&dX, &dZ, sq1, F);
  for (int i = 0; i < FP52_LIMBS; i++) {
    S_next->re.limb[i] = VPERM(dX.re.limb[i], 0x55); // S_next = dX/dZ/F/sq1 mix
    S_next->im.limb[i] = VPERM(dX.im.limb[i], 0x55);
    S_next->re.limb[i] =
        _mm512_mask_permutex_epi64(S_next->re.limb[i], 0x44,
                                   dZ.re.limb[i], 0x55);
    S_next->im.limb[i] =
        _mm512_mask_permutex_epi64(S_next->im.limb[i], 0x44,
                                   dZ.im.limb[i], 0x55);
    S_next->re.limb[i] =
        _mm512_mask_permutex_epi64(S_next->re.limb[i], 0x22,
                                   F->re.limb[i], 0xff);
    S_next->im.limb[i] =
        _mm512_mask_permutex_epi64(S_next->im.limb[i], 0x22,
                                   F->im.limb[i], 0xff);
    S_next->re.limb[i] =
        _mm512_mask_permutex_epi64(S_next->re.limb[i], 0x11,
                                   sq1->re.limb[i], 0xff);
    S_next->im.limb[i] =
        _mm512_mask_permutex_epi64(S_next->im.limb[i], 0x11,
                                   sq1->im.limb[i], 0xff);
  }

  for (int i = 0; i < FP52_LIMBS; i++) {
    vT_next->re.limb[i] = VPERM(F->re.limb[i], 0xaa); // vT_next = F/sq1 mix
    vT_next->im.limb[i] = VPERM(F->im.limb[i], 0xaa);
    vT_next->re.limb[i] =
        _mm512_mask_permutex_epi64(vT_next->re.limb[i], 0x55,
                                   sq1->re.limb[i], 0xaa);
    vT_next->im.limb[i] =
        _mm512_mask_permutex_epi64(vT_next->im.limb[i], 0x55,
                                   sq1->im.limb[i], 0xaa);
  }
}

static void fp2postmix_cubical_m0_8x1x1w(vfp2_t *m0_l_next, vfp2_t *m0_r_next, const vfp2_t *sq1, const vfp2_t *F)
{
  vfp2_t dX, dZ;

  cubical_dbl_postmix_terms_8x1x1w(&dX, &dZ, sq1, F);
  for (int i = 0; i < FP52_LIMBS; i++) {
    m0_l_next->re.limb[i] = VPERM(dX.re.limb[i], 0x55); // m0_l_next = dX/dZ mix
    m0_l_next->im.limb[i] = VPERM(dX.im.limb[i], 0x55);
    m0_l_next->re.limb[i] =
        _mm512_mask_permutex_epi64(m0_l_next->re.limb[i], 0x55,
                                   dZ.re.limb[i], 0x55);
    m0_l_next->im.limb[i] =
        _mm512_mask_permutex_epi64(m0_l_next->im.limb[i], 0x55,
                                   dZ.im.limb[i], 0x55);
  }

  for (int i = 0; i < FP52_LIMBS; i++) {
    m0_r_next->re.limb[i] = VPERM(F->re.limb[i], 0xfa); // m0_r_next = F/sq1 mix
    m0_r_next->im.limb[i] = VPERM(F->im.limb[i], 0xfa);
    m0_r_next->re.limb[i] =
        _mm512_mask_permutex_epi64(m0_r_next->re.limb[i], 0x55,
                                   sq1->re.limb[i], 0xfa);
    m0_r_next->im.limb[i] =
        _mm512_mask_permutex_epi64(m0_r_next->im.limb[i], 0x55,
                                   sq1->im.limb[i], 0xfa);
  }
}

static void cubical_swap_s_8x1x1w(vfp2_t *S, int swap)
{
  const __mmask8 mask = ((uint8_t)(-swap)) & 0xFF;

  for (int i = 0; i < FP52_LIMBS; i++) {
    S->re.limb[i] =
        _mm512_mask_permutex_epi64(S->re.limb[i], mask,
                                   S->re.limb[i], 0x4e);
    S->im.limb[i] =
        _mm512_mask_permutex_epi64(S->im.limb[i], mask,
                                   S->im.limb[i], 0x4e);
  }
}

static void cubical_swap_m0_8x1x1w(vfp2_t *m0_l, vfp2_t *m0_r, int swap)
{
  vfp2_t old_l, old_r;
  const __mmask8 all_mask = ((uint8_t)(-swap)) & 0xFF;
  const __mmask8 r_mask = ((uint8_t)(-swap)) & 0xCC;

  // Conditional cubical ladder swap in M0 representation:
  // m0_l takes selected pieces from old m0_r, while m0_r receives the
  // corresponding old m0_l slots.  The mask is derived from public scalar bits.
  old_l = *m0_l;
  old_r = *m0_r;
  *m0_l = old_l;
  *m0_r = old_r;
  for (int i = 0; i < FP52_LIMBS; i++) {
    m0_l->re.limb[i] =
        _mm512_mask_permutex_epi64(m0_l->re.limb[i], all_mask,
                                   old_r.re.limb[i], 0xee);
    m0_l->im.limb[i] =
        _mm512_mask_permutex_epi64(m0_l->im.limb[i], all_mask,
                                   old_r.im.limb[i], 0xee);
    m0_r->re.limb[i] =
        _mm512_mask_mov_epi64(m0_r->re.limb[i], r_mask,
                              old_l.re.limb[i]);
    m0_r->im.limb[i] =
        _mm512_mask_mov_epi64(m0_r->im.limb[i], r_mask,
                              old_l.im.limb[i]);
  }
}

static void cubical_pack_svt_8x1x1w(vfp2_t *S,
                                    vfp2_t *vT,
                                    const ec_point_52t *S0,
                                    const ec_point_52t *S1,
                                    const ec_point_52t *T0,
                                    const ec_point_52t *S0p,
                                    const ec_point_52t *S1p,
                                    const ec_point_52t *T1)
{
  // _SET arguments map to channels 7..0:
  //   S  = < S0.X | S0.Z | S1.X | S1.Z | S0'.X | S0'.Z | S1'.X | S1'.Z >
  //   vT = < T0.X | T0.Z | T0.X | T0.Z | T1.X  | T1.Z  | T1.X  | T1.Z  >
  for (int i = 0; i < FP52_LIMBS; i++) {
    S->re.limb[i] = _SET(S0->X.re[i], S0->Z.re[i], S1->X.re[i], S1->Z.re[i],
                         S0p->X.re[i], S0p->Z.re[i], S1p->X.re[i], S1p->Z.re[i]);
    S->im.limb[i] = _SET(S0->X.im[i], S0->Z.im[i], S1->X.im[i], S1->Z.im[i],
                         S0p->X.im[i], S0p->Z.im[i], S1p->X.im[i], S1p->Z.im[i]);
    vT->re.limb[i] = _SET(T0->X.re[i], T0->Z.re[i], T0->X.re[i], T0->Z.re[i],
                          T1->X.re[i], T1->Z.re[i], T1->X.re[i], T1->Z.re[i]);
    vT->im.limb[i] = _SET(T0->X.im[i], T0->Z.im[i], T0->X.im[i], T0->Z.im[i],
                          T1->X.im[i], T1->Z.im[i], T1->X.im[i], T1->Z.im[i]);
  }
}

static void cubical_pack_m0_8x1x1w(vfp2_t *m0_l,
                                   vfp2_t *m0_r,
                                   const ec_point_52t *S0,
                                   const ec_point_52t *S1,
                                   const ec_point_52t *T0,
                                   const ec_point_52t *S0p,
                                   const ec_point_52t *S1p,
                                   const ec_point_52t *T1)
{
  // M0 layout used by the dlog path:
  //   m0_l = < S0.X | S0.Z | S0.X | S0.Z | S0'.X | S0'.Z | S0'.X | S0'.Z >
  //   m0_r = < S1.X | S1.Z | T0.X | T0.Z | S1'.X | S1'.Z | T1.X  | T1.Z  >
  for (int i = 0; i < FP52_LIMBS; i++) {
    m0_l->re.limb[i] = _SET(S0->X.re[i], S0->Z.re[i], S0->X.re[i], S0->Z.re[i],
                            S0p->X.re[i], S0p->Z.re[i], S0p->X.re[i], S0p->Z.re[i]);
    m0_l->im.limb[i] = _SET(S0->X.im[i], S0->Z.im[i], S0->X.im[i], S0->Z.im[i],
                            S0p->X.im[i], S0p->Z.im[i], S0p->X.im[i], S0p->Z.im[i]);
    m0_r->re.limb[i] = _SET(S1->X.re[i], S1->Z.re[i], T0->X.re[i], T0->Z.re[i],
                            S1p->X.re[i], S1p->Z.re[i], T1->X.re[i], T1->Z.re[i]);
    m0_r->im.limb[i] = _SET(S1->X.im[i], S1->Z.im[i], T0->X.im[i], T0->Z.im[i],
                            S1p->X.im[i], S1p->Z.im[i], T1->X.im[i], T1->Z.im[i]);
  }
}

void cubical_ladder2x_svt_2x4x1x1w(ec_point_52t *QnP,
                                    ec_point_52t *nP,
                                    ec_point_52t *PnQ,
                                    ec_point_52t *nQ,
                                    const ec_point_52t *P,
                                    const ec_point_52t *Q,
                                    const ec_point_52t *PQ,
                                    const fp2_52t *ixP,
                                    const fp2_52t *ixQ,
                                    const fp2_52t *ixPQ,
                                    const fp2_52t *A,
                                    const digit_t *m,
                                    size_t mbitlen)
{
  ec_point_52t zero;
  vfp2_t S, vT, m0_l_h, m0_r_h, sq1, F, m1_l_base[2];
  int prevbit = 0;

  (void)PQ;
  ec_point_52_set_zero_local(&zero);
  // SVT entry layout tracks S and T separately.  The loop swaps by scalar bit,
  // maps S/T to M0_L_h/M0_R_h, runs the cubical round, then postmixes S/T.
  cubical_pack_svt_8x1x1w(&S, &vT, &zero, P, Q, &zero, Q, P);
  cubical_pack_m1_l_base_8x1x1w(m1_l_base, ixP, ixQ, ixPQ, A);

  for (size_t i = mbitlen; i > 0; i--) {
    int bit = (m[(i - 1) >> 6] >> ((i - 1) & (RADIX - 1))) & 1;
    int swap = bit ^ prevbit;

    prevbit = bit;
    cubical_swap_s_8x1x1w(&S, swap);
    fp2hadamard_cubical_svt_8x1x1w(&m0_l_h, &m0_r_h, &S, &vT);
    cubical_round_core_8x1x1w(&sq1, &F, &m0_l_h, &m0_r_h, m1_l_base, bit);
    fp2postmix_cubical_svt_8x1x1w(&S, &vT, &sq1, &F);
  }

  cubical_swap_s_8x1x1w(&S, prevbit);

  // Write back Q-nP/nP and P-nQ/nQ from the final S/T lanes.
  get_channel_8x1w(QnP->X.re, &vT.re, 7);
  get_channel_8x1w(QnP->X.im, &vT.im, 7);
  get_channel_8x1w(QnP->Z.re, &vT.re, 6);
  get_channel_8x1w(QnP->Z.im, &vT.im, 6);
  get_channel_8x1w(nP->X.re, &S.re, 7);
  get_channel_8x1w(nP->X.im, &S.im, 7);
  get_channel_8x1w(nP->Z.re, &S.re, 6);
  get_channel_8x1w(nP->Z.im, &S.im, 6);
  get_channel_8x1w(PnQ->X.re, &vT.re, 3);
  get_channel_8x1w(PnQ->X.im, &vT.im, 3);
  get_channel_8x1w(PnQ->Z.re, &vT.re, 2);
  get_channel_8x1w(PnQ->Z.im, &vT.im, 2);
  get_channel_8x1w(nQ->X.re, &S.re, 3);
  get_channel_8x1w(nQ->X.im, &S.im, 3);
  get_channel_8x1w(nQ->Z.re, &S.re, 2);
  get_channel_8x1w(nQ->Z.im, &S.im, 2);
}

void cubical_ladder2x_m0_2x4x1x1w(ec_point_52t *QnP,
                                  ec_point_52t *nP,
                                  ec_point_52t *PnQ,
                                  ec_point_52t *nQ,
                                  const ec_point_52t *P,
                                  const ec_point_52t *Q,
                                  const ec_point_52t *PQ,
                                  const fp2_52t *ixP,
                                  const fp2_52t *ixQ,
                                  const fp2_52t *ixPQ,
                                  const fp2_52t *A,
                                  const digit_t *m,
                                  size_t mbitlen)
{
  ec_point_52t zero;
  vfp2_t m0_l, m0_r, m0_l_h, m0_r_h, sq1, F, m1_l_base[2];
  int prevbit = 0;

  (void)PQ;
  ec_point_52_set_zero_local(&zero);
  // M0 entry layout is the production dlog path: keep the ladder state already
  // packed as M0_L/M0_R so each bit only needs swap, Hadamard, round, postmix.
  cubical_pack_m0_8x1x1w(&m0_l, &m0_r, &zero, P, Q, &zero, Q, P);
  cubical_pack_m1_l_base_8x1x1w(m1_l_base, ixP, ixQ, ixPQ, A);

  for (size_t i = mbitlen; i > 0; i--) {
    int bit = (m[(i - 1) >> 6] >> ((i - 1) & (RADIX - 1))) & 1;
    int swap = bit ^ prevbit;

    prevbit = bit;
    cubical_swap_m0_8x1x1w(&m0_l, &m0_r, swap);
    fp2hadamard_cubical_m0_l_8x1x1w(&m0_l_h, &m0_l);
    fp2hadamard_cubical_m0_r_8x1x1w(&m0_r_h, &m0_r);
    cubical_round_core_8x1x1w(&sq1, &F, &m0_l_h, &m0_r_h, m1_l_base, bit);
    fp2postmix_cubical_m0_8x1x1w(&m0_l, &m0_r, &sq1, &F);
  }

  cubical_swap_m0_8x1x1w(&m0_l, &m0_r, prevbit);

  // Final M0 lanes hold Q-nP/nP and P-nQ/nQ in m0_r/m0_l respectively.
  get_channel_8x1w(QnP->X.re, &m0_r.re, 5);
  get_channel_8x1w(QnP->X.im, &m0_r.im, 5);
  get_channel_8x1w(QnP->Z.re, &m0_r.re, 4);
  get_channel_8x1w(QnP->Z.im, &m0_r.im, 4);
  get_channel_8x1w(nP->X.re, &m0_l.re, 7);
  get_channel_8x1w(nP->X.im, &m0_l.im, 7);
  get_channel_8x1w(nP->Z.re, &m0_l.re, 6);
  get_channel_8x1w(nP->Z.im, &m0_l.im, 6);
  get_channel_8x1w(PnQ->X.re, &m0_r.re, 1);
  get_channel_8x1w(PnQ->X.im, &m0_r.im, 1);
  get_channel_8x1w(PnQ->Z.re, &m0_r.re, 0);
  get_channel_8x1w(PnQ->Z.im, &m0_r.im, 0);
  get_channel_8x1w(nQ->X.re, &m0_l.re, 3);
  get_channel_8x1w(nQ->X.im, &m0_l.im, 3);
  get_channel_8x1w(nQ->Z.re, &m0_l.re, 2);
  get_channel_8x1w(nQ->Z.im, &m0_l.im, 2);
}

// Here we use the algorithm presented in [HEY20] and try to keep our implementation 
// as same as [HEY20] implementation. 
void xDBLADD_2x4x1x1w(vfp2_t *x3z3x2z2, const vfp2_t *z1x1_A)
{
  vfp2_t z2x2x2z2, x5z5x4z4, z1x1x2A, x5z5z2z4, x7z7x6z6;

  mp2_hadamard_8x1x1w(x3z3x2z2, x3z3x2z2);            // x3z3x2z2 = x3+z3 | x3-z3 | x2+z2 | x2-z2
  fp2align2_8x1x1w(&z2x2x2z2, x3z3x2z2);               // z2x2x2z2 = x2-z2 | x2+z2 | x2+z2 | x2-z2
  fp2_mul_8x1x1w(x3z3x2z2, x3z3x2z2, &z2x2x2z2);   // x3z3x2z2 = (x3+z3)(x2-z2) | (x3-z3)(x2+z2) | (x2+z2)^2 | (x2-z2)^2
  mp2_hadamard_8x1x1w(x3z3x2z2, x3z3x2z2);            // x3z3x2z2 = 2(x2x3-z2z3) | 2(x2z3-x3z2) | 2(x2^2+z2^2) | 4x2z2
  fp2_sqr_8x1x1w(&x5z5x4z4, x3z3x2z2);             // x5z5x4z4 = 4(x2x3-z2z3)^2 | 4(x2z3-x3z2)^2 | 4(x2^2+z2^2)^2 | 16 x2^2 z2^2
  fp2premix_8x1x1w(&z1x1x2A, &x5z5z2z4, z1x1_A, x3z3x2z2, &x5z5x4z4); // z1x1x2A = z1 | x1 | 2(x2^2+z2^2) | A, x5z5z2z4 = 4(x2x3-z2z3)^2 | 4(x2z3-x3z2)^2 | 4x2z2 | 16 x2^2 z2^2
  fp2_mul_8x1x1w(&x7z7x6z6, &z1x1x2A, &x5z5z2z4);    // x7z7x6z6 = z1(x2x3-z2z3)^2 | x1(x2z3-x3z2)^2 | 2x2z2(x2^2+z2^2) | 4A x2^2 z2^2
  fp2postmix_8x1x1w(x3z3x2z2, &x7z7x6z6, &x5z5x4z4);    // x3z3x2z2 = z1(x2x3-z2z3)^2 | x1(x2z3-x3z2)^2 | 4(x2^2-z2^2)^2 | 4x2z2(x2^2+z2^2+A x2^2 z2^2)
}

// xMUL_2x4x1x1w: two independent Montgomery ladders over the HEY20
// xDBLADD_2x4x1x1w schedule.
//
// INPUT  state x3z3x2z2 lanes 7..0 after packing:
//   < R1_0.X | R1_0.Z | R0_0.X | R0_0.Z | R1_1.X | R1_1.Z | R0_1.X | R0_1.Z >
// INPUT  diff z1x1_A lanes 7..0:
//   < P0.Z | P0.X | 0 | A0 | P1.Z | P1.X | 0 | A1 >
// OUTPUT Q0,Q1 are the final R0 lanes, i.e. [k0]P0 and [k1]P1.
void
xMUL_2x4x1x1w(ec_point_52t *Q0, ec_point_52t *Q1,
              const ec_point_52t *P0, const ec_point_52t *P1,
              const digit_t k0[7], const digit_t k1[7],
              unsigned kbits,
              const fp2_52t *A0, const fp2_52t *A1)
{
  enum { SCALAR_WORDS = 7, SCALAR_MAXBITS = 64 * SCALAR_WORDS };
  vfp2_t x3z3x2z2, z1x1_A;
  const __m512i swap_idx = VSET(5, 4, 7, 6, 1, 0, 3, 2);
  digit_t prev0 = 0, prev1 = 0;
  int i;

  if (kbits > SCALAR_MAXBITS) kbits = SCALAR_MAXBITS;

  for (i = 0; i < FP52_LIMBS; i++) {
    // R0_i = (1:0), R1_i = P_i.
    x3z3x2z2.re.limb[i] = _SET(P0->X.re[i], P0->Z.re[i], ONE_52[i], 0,
                                P1->X.re[i], P1->Z.re[i], ONE_52[i], 0);
    x3z3x2z2.im.limb[i] = _SET(P0->X.im[i], P0->Z.im[i], 0, 0,
                                P1->X.im[i], P1->Z.im[i], 0, 0);

    // Fixed difference point for each ladder, plus affine Montgomery A.
    z1x1_A.re.limb[i] = _SET(P0->Z.re[i], P0->X.re[i], 0, A0->re[i],
                              P1->Z.re[i], P1->X.re[i], 0, A1->re[i]);
    z1x1_A.im.limb[i] = _SET(P0->Z.im[i], P0->X.im[i], 0, A0->im[i],
                              P1->Z.im[i], P1->X.im[i], 0, A1->im[i]);
  }

  for (int bit_index = (int)kbits - 1; bit_index >= 0; bit_index--) {
    digit_t bit0 = scalar_getbit_7x64(k0, (unsigned)bit_index);
    digit_t bit1 = scalar_getbit_7x64(k1, (unsigned)bit_index);
    digit_t swap0 = bit0 ^ prev0;
    digit_t swap1 = bit1 ^ prev1;
    const __mmask8 m0 = ((__mmask8)(0 - (swap0 & 1))) & 0xF0;
    const __mmask8 m1 = ((__mmask8)(0 - (swap1 & 1))) & 0x0F;
    const __mmask8 smask = m0 | m1;

    // Conditional R0/R1 swap inside each 4-lane slot.  diff stays fixed.
    for (i = 0; i < FP52_LIMBS; i++) {
      __m512i t0, t1;

      t0 = VPERMV(swap_idx, x3z3x2z2.re.limb[i]);
      t1 = VPERMV(swap_idx, x3z3x2z2.im.limb[i]);
      x3z3x2z2.re.limb[i] = VMBLEND(smask, x3z3x2z2.re.limb[i], t0);
      x3z3x2z2.im.limb[i] = VMBLEND(smask, x3z3x2z2.im.limb[i], t1);
    }

    xDBLADD_2x4x1x1w(&x3z3x2z2, &z1x1_A);

    prev0 = bit0;
    prev1 = bit1;
  }

  {
    const __mmask8 m0 = ((__mmask8)(0 - (prev0 & 1))) & 0xF0;
    const __mmask8 m1 = ((__mmask8)(0 - (prev1 & 1))) & 0x0F;
    const __mmask8 smask = m0 | m1;

    // Final Montgomery-ladder cleanup swap.  R0 remains in lanes 5/4 and 1/0.
    for (i = 0; i < FP52_LIMBS; i++) {
      __m512i t0, t1;

      t0 = VPERMV(swap_idx, x3z3x2z2.re.limb[i]);
      t1 = VPERMV(swap_idx, x3z3x2z2.im.limb[i]);
      x3z3x2z2.re.limb[i] = VMBLEND(smask, x3z3x2z2.re.limb[i], t0);
      x3z3x2z2.im.limb[i] = VMBLEND(smask, x3z3x2z2.im.limb[i], t1);
    }
  }

  get_channel_8x1w(Q0->X.re, &x3z3x2z2.re, 5);
  get_channel_8x1w(Q0->X.im, &x3z3x2z2.im, 5);
  get_channel_8x1w(Q0->Z.re, &x3z3x2z2.re, 4);
  get_channel_8x1w(Q0->Z.im, &x3z3x2z2.im, 4);
  get_channel_8x1w(Q1->X.re, &x3z3x2z2.re, 1);
  get_channel_8x1w(Q1->X.im, &x3z3x2z2.im, 1);
  get_channel_8x1w(Q1->Z.re, &x3z3x2z2.re, 0);
  get_channel_8x1w(Q1->Z.im, &x3z3x2z2.im, 0);
}

// In each 4-lane group, map [0,1,2,3] -> [3,2,2,3] for xADD alignment.
static void fpalign_xadd_8x1w(fp8_52 *r, const fp8_52 *a)
{
    const __m512i idx = VSET(4,5,5,4,0,1,1,0); // lanes7..0
    r->limb[0] = VPERMV(idx, a->limb[0]);
    r->limb[1] = VPERMV(idx, a->limb[1]);
    r->limb[2] = VPERMV(idx, a->limb[2]);
    r->limb[3] = VPERMV(idx, a->limb[3]);
    r->limb[4] = VPERMV(idx, a->limb[4]);
    r->limb[5] = VPERMV(idx, a->limb[5]);
    r->limb[6] = VPERMV(idx, a->limb[6]);
    r->limb[7] = VPERMV(idx, a->limb[7]);
    r->limb[8] = VPERMV(idx, a->limb[8]);
}

static void fp2align_xadd_8x1x1w(vfp2_t *r, const vfp2_t *a)
{
    fpalign_xadd_8x1w(&r->re, &a->re);
    fpalign_xadd_8x1w(&r->im, &a->im);
}
// INPUT/INOUT xQzQxPzP lanes 7..0 =
//   < XQ1 | ZQ1 | XP1 | ZP1 | XQ0 | ZQ0 | XP0 | ZP0 >
// INPUT zPQxPQ lanes 7..0 =
//   < ZPQ1 | XPQ1 | 0 | 0 | ZPQ0 | XPQ0 | 0 | 0 >
// OUTPUT xQzQxPzP lanes 7,6 and 3,2 contain X/Z(P+Q) for the two groups.
void xADD_2x4x1x1w(vfp2_t *xQzQxPzP, const vfp2_t *zPQxPQ)
{
    vfp2_t a;

    // t = [XQ+ZQ, XQ-ZQ, XP+ZP, XP-ZP] 
    // reuse xQzQxPzP as t
    mp2_hadamard_8x1x1w(xQzQxPzP, xQzQxPzP);

    // a = [XP-ZP, XP+ZP, XP+ZP, XP-ZP]
    fp2align_xadd_8x1x1w(&a, xQzQxPzP);

    // m = [ (XQ+ZQ)(XP-ZP), (XQ-ZQ)(XP+ZP), (XP+ZP)^2, (XP-ZP)^2 ]
    // reuse xQzQxPzP as m
    fp2_mul_8x1x1w(xQzQxPzP, xQzQxPzP, &a);

    // h = [ u+v, u-v, *, * ], where u=(XQ+ZQ)(XP-ZP), v=(XQ-ZQ)(XP+ZP).
    // reuse xQzQxPzP as h
    mp2_hadamard_8x1x1w(xQzQxPzP, xQzQxPzP);

    // s = [ (u+v)^2, (u-v)^2, *, * ]
    // reuse xQzQxPzP as s
    fp2_sqr_8x1x1w(xQzQxPzP, xQzQxPzP);
    //   X(P+Q) = ZPQ*(u+v)^2
    //   Z(P+Q) = XPQ*(u-v)^2
    fp2_mul_8x1x1w(xQzQxPzP, xQzQxPzP, zPQxPQ);
}
void vxadd_2x4x1x1w(ec_point_52t *R, ec_point_52t *_R, const ec_point_52t *P, const ec_point_52t *Q, const ec_point_52t *PQ, 
                                         const ec_point_52t *_P, const ec_point_52t *_Q,const ec_point_52t *_PQ)
{
    vfp2_t xQzQxPzP, zPQxPQ;

    for (int i= 0; i<FP52_LIMBS;i++){
        // xQzQxPzP layout: < XQ1 | ZQ1 | XP1 | ZP1 | XQ0 | ZQ0 | XP0 | ZP0 >
        // zPQxPQ   : < ZPQ1| XPQ1|0    |0    | ZPQ0| XPQ0| 0    |0   >
        xQzQxPzP.re.limb[i]=_SET(Q->X.re[i],Q->Z.re[i],P->X.re[i],P->Z.re[i],
                                _Q->X.re[i],_Q->Z.re[i],_P->X.re[i],_P->Z.re[i]);
        xQzQxPzP.im.limb[i]=_SET(Q->X.im[i],Q->Z.im[i],P->X.im[i],P->Z.im[i],
                                _Q->X.im[i],_Q->Z.im[i],_P->X.im[i],_P->Z.im[i]);

        zPQxPQ.re.limb[i]=_SET(PQ->Z.re[i],PQ->X.re[i],0,0,
                                _PQ->Z.re[i],_PQ->X.re[i],0,0);
        zPQxPQ.im.limb[i]=_SET(PQ->Z.im[i],PQ->X.im[i],0,0,
                                _PQ->Z.im[i],_PQ->X.im[i],0,0);
    }
    xADD_2x4x1x1w(&xQzQxPzP, &zPQxPQ);

    get_channel_8x1w(R->X.re, &xQzQxPzP.re, 7);
    get_channel_8x1w(R->X.im, &xQzQxPzP.im, 7);
    get_channel_8x1w(R->Z.re, &xQzQxPzP.re, 6);
    get_channel_8x1w(R->Z.im, &xQzQxPzP.im, 6);
    get_channel_8x1w(_R->X.re, &xQzQxPzP.re, 3);
    get_channel_8x1w(_R->X.im, &xQzQxPzP.im, 3);
    get_channel_8x1w(_R->Z.re, &xQzQxPzP.re, 2); 
    get_channel_8x1w(_R->Z.im, &xQzQxPzP.im, 2);
}

// if swap == 0, then x3z3x2z2, z1x1_A -> x3z3x2z2, z1x1_A
// if swap == 1, then x3z3x2z2, z1x1_A -> x1z1x2z2, z3x3_A
void swap_points_2x4x1x1w(vfp2_t *x3z3x2z2, vfp2_t *z1x1_A ,int swap)
{
  vfp2_t x1z1_A, z3x3x2z2;
  uint8_t mask = ((uint8_t)(-swap)) & 0xCC; // mask = 0x00 or 0xCC
  int i;

  for (i = 0; i < FP52_LIMBS; i++) {
    z3x3x2z2.re.limb[i] = VPERM(x3z3x2z2->re.limb[i], 0xB4);
    z3x3x2z2.im.limb[i] = VPERM(x3z3x2z2->im.limb[i], 0xB4);
    x1z1_A.re.limb[i]   = VPERM(z1x1_A->re.limb[i], 0xB4);
    x1z1_A.im.limb[i]   = VPERM(z1x1_A->im.limb[i], 0xB4);
  }

  for (i = 0; i < FP52_LIMBS; i++) {
    x3z3x2z2->re.limb[i] = VMBLEND(mask, x3z3x2z2->re.limb[i], x1z1_A.re.limb[i]);
    x3z3x2z2->im.limb[i] = VMBLEND(mask, x3z3x2z2->im.limb[i], x1z1_A.im.limb[i]);
    z1x1_A->re.limb[i]   = VMBLEND(mask, z1x1_A->re.limb[i], z3x3x2z2.re.limb[i]);
    z1x1_A->im.limb[i]   = VMBLEND(mask, z1x1_A->im.limb[i], z3x3x2z2.im.limb[i]);
  }
}

// INPUT x3z3x2z2 lanes 7..0 =
//   < X3 | Z3 | X2 | Z2 | X3' | Z3' | X2' | Z2' >
// INPUT z1x1_A lanes 7..0 =
//   < Z1 | X1 | 0 | A | Z1' | X1' | 0 | A' >
void ladder3pt_2x4x1x1w(ec_point_52t *R, ec_point_52t *_R, const ec_point_52t *P, const ec_point_52t *Q, const ec_point_52t *PQ, 
                                         const ec_point_52t *_P, const ec_point_52t *_Q,const ec_point_52t *_PQ,
                                         fp2_52t *A,fp2_52t *_A,
                        const digit_t *m, size_t mbitlen)
{
    // Two simultaneous Montgomery ladders using the HEY20 xDBLADD layout.
    vfp2_t x3z3x2z2, z1x1_A;
    int i,bit,swap,prevbit=0;
    // Initialize lanes 7..0:
    //   x3z3x2z2 = < X3 | Z3 | X2 | Z2 | X3' | Z3' | X2' | Z2' >
    //   z1x1_A   = < Z1 | X1 | 0  | A  | Z1' | X1' | 0   | A'  >
    for (i=0; i<FP52_LIMBS; i++){
        x3z3x2z2.re.limb[i]=_SET(PQ->X.re[i], PQ->Z.re[i], Q->X.re[i], Q->Z.re[i],
                                 _PQ->X.re[i], _PQ->Z.re[i], _Q->X.re[i], _Q->Z.re[i]);
        x3z3x2z2.im.limb[i]=_SET(PQ->X.im[i], PQ->Z.im[i], Q->X.im[i], Q->Z.im[i],
                                 _PQ->X.im[i], _PQ->Z.im[i], _Q->X.im[i], _Q->Z.im[i]);
        z1x1_A.re.limb[i]=_SET(P->Z.re[i], P->X.re[i], 0, A->re[i],
                               _P->Z.re[i], _P->X.re[i], 0, _A->re[i]);
        z1x1_A.im.limb[i]=_SET(P->Z.im[i], P->X.im[i], 0, A->im[i],
                               _P->Z.im[i], _P->X.im[i], 0, _A->im[i]);
    }
    // main loop
    for (i=0;i<mbitlen;i++){
        bit = (m[i >> 6] >> (i & (64-1))) & 1;
        swap = bit ^ prevbit;
        prevbit = bit;
        swap_points_2x4x1x1w(&x3z3x2z2, &z1x1_A, swap);
        xDBLADD_2x4x1x1w(&x3z3x2z2, &z1x1_A);
    }
    swap_points_2x4x1x1w(&x3z3x2z2, &z1x1_A, prevbit);
    // After the final cleanup swap, R is stored in z1x1_A lanes 6/7 and 2/3.
    get_channel_8x1w(R->X.re, &z1x1_A.re, 6);
    get_channel_8x1w(R->X.im, &z1x1_A.im, 6);
    get_channel_8x1w(R->Z.re, &z1x1_A.re, 7);
    get_channel_8x1w(R->Z.im, &z1x1_A.im, 7);
    get_channel_8x1w(_R->X.re, &z1x1_A.re, 2);
    get_channel_8x1w(_R->X.im, &z1x1_A.im, 2);
    get_channel_8x1w(_R->Z.re, &z1x1_A.re, 3);
    get_channel_8x1w(_R->Z.im, &z1x1_A.im, 3);
}

// -----------------------------------------------------------------------------
// (1x2x2x2)-way curve/isogeny arithmetic (based on (2x2x2)-way Fp2 arithmetic).
// NOTE: (1x2x2x2)-way means each function performs 1 curve/isogeny operation, 
// where each curve/isogeny operation performs 2 Fp2 operations, and each Fp2 
// operation performs 2 Fp operations and each Fp operation uses 2 lanes. 

// INPUT  a = < X1'     | X1    | X0'     | X0    | Z1'     | Z1    | Z0'     | Z0    >  all in [0, 2p)
// OUTPUT r = < X1'+Z1' | X1+Z1 | X0'+Z0' | X0+Z0 | X1'-Z1' | X1-Z1 | X0'-Z0' | X0-Z0 >  all in [0, 4p)
static void mp2_hadamard_2x2x2w(fp4_52 *r, const fp4_52 *a)
{
  __m512i a0 = a->zmm[0], a1 = a->zmm[1], a2 = a->zmm[2], a3 = a->zmm[3], a4 = a->zmm[4];
  __m512i r0, r1, r2, r3, r4, c;
  __m512i t0, t1, t2, t3, t4;
  const __m512i vp0 = VSET(P52_X2[5], P52_X2[0], P52_X2[5], P52_X2[0], P52_X2[5], P52_X2[0], P52_X2[5], P52_X2[0]);
  const __m512i vp1 = VSET(P52_X2[6], P52_X2[1], P52_X2[6], P52_X2[1], P52_X2[6], P52_X2[1], P52_X2[6], P52_X2[1]);
  const __m512i vp2 = VSET(P52_X2[7], P52_X2[2], P52_X2[7], P52_X2[2], P52_X2[7], P52_X2[2], P52_X2[7], P52_X2[2]);
  const __m512i vp3 = VSET(P52_X2[8], P52_X2[3], P52_X2[8], P52_X2[3], P52_X2[8], P52_X2[3], P52_X2[8], P52_X2[3]);
  const __m512i vp4 = VSET(         0, P52_X2[4],          0, P52_X2[4],          0, P52_X2[4],          0, P52_X2[4]);
  const __m512i fp52_mask = VSET1(FP52_MASK); 

  // t = <Z1' | Z1 | Z0' | Z0 | X1' | X1 | X0' | X0>
  t0 = VALIGNR(a0, a0, 4); t1 = VALIGNR(a1, a1, 4);
  t2 = VALIGNR(a2, a2, 4); t3 = VALIGNR(a3, a3, 4);
  t4 = VALIGNR(a4, a4, 4);

  // r = <X1' | X1 | X0' | X0 | 2p' | 2p | 2p' | 2p>
  r0 = VMBLEND(0x0F, a0, vp0); r1 = VMBLEND(0x0F, a1, vp1);
  r2 = VMBLEND(0x0F, a2, vp2); r3 = VMBLEND(0x0F, a3, vp3);
  r4 = VMBLEND(0x0F, a4, vp4);

  // r = <X1'+Z1' | X1+Z1 | X0'+Z0' | X0+Z0 | X1'+2p' | X1+2p | X0'+2p' | X0+2p>
  r0 = VADD(r0, t0); r1 = VADD(r1, t1);
  r2 = VADD(r2, t2); r3 = VADD(r3, t3);
  r4 = VADD(r4, t4); 

  // r = <X1'+Z1' | X1+Z1 | X0'+Z0' | X0+Z0 | X1'-Z1' | X1-Z1 | X0'-Z0' | X0-Z0>
  r0 = VMSUB(r0, 0x0F, r0, a0); r1 = VMSUB(r1, 0x0F, r1, a1); 
  r2 = VMSUB(r2, 0x0F, r2, a2); r3 = VMSUB(r3, 0x0F, r3, a3); 
  r4 = VMSUB(r4, 0x0F, r4, a4); 

  // ---------------------------------------------------------------------------
  // *simple* carry propagation
  // some limbs are finally 52-bit not 51-bit 

  c = VSRA(r0, FP52_RADIX); r0 = VAND(r0, fp52_mask); r1 = VADD(r1, c);
  c = VSRA(r1, FP52_RADIX); r1 = VAND(r1, fp52_mask); r2 = VADD(r2, c);
  c = VSRA(r2, FP52_RADIX); r2 = VAND(r2, fp52_mask); r3 = VADD(r3, c);
  c = VSRA(r3, FP52_RADIX); r3 = VAND(r3, fp52_mask); r4 = VADD(r4, c);
  c = VSRA(r4, FP52_RADIX); r4 = VAND(r4, fp52_mask);
  r0 = VMADD(r0, 0xAA, r0, VSHUF(c, 0x4E));

  r->zmm[0] = r0; r->zmm[1] = r1; r->zmm[2] = r2; r->zmm[3] = r3; r->zmm[4] = r4;
}
// INPUT  a = < C1' | C1 | C0' | C0 | A1' | A1 | A0' | A0 >
//        b = < D1' | D1 | D0' | D0 | B1' | B1 | B0' | B0 >
// OUTPUT r = < B1' | B1 | B0' | B0 | A1' | A1 | A0' | A0 >
static void fp2mix1_2x2x2w(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
  __m512i a0 = a->zmm[0], a1 = a->zmm[1], a2 = a->zmm[2], a3 = a->zmm[3], a4 = a->zmm[4];
  __m512i b0 = b->zmm[0], b1 = b->zmm[1], b2 = b->zmm[2], b3 = b->zmm[3], b4 = b->zmm[4];
  __m512i r0, r1, r2, r3, r4;
  __m512i t0, t1, t2, t3, t4;
  
  // t = <B1' | B1 | B0' | B0 | D1' | D1 | D0' | D0>
  t0 = VALIGNR(b0, b0, 4); t1 = VALIGNR(b1, b1, 4);
  t2 = VALIGNR(b2, b2, 4); t3 = VALIGNR(b3, b3, 4);
  t4 = VALIGNR(b4, b4, 4);

  // r = < B1' | B1 | B0' | B0 | A1' | A1 | A0' | A0 >
  r0 = VMBLEND(0x0F, t0, a0); r1 = VMBLEND(0x0F, t1, a1);
  r2 = VMBLEND(0x0F, t2, a2); r3 = VMBLEND(0x0F, t3, a3);
  r4 = VMBLEND(0x0F, t4, a4);

  r->zmm[0] = r0; r->zmm[1] = r1; r->zmm[2] = r2; r->zmm[3] = r3; r->zmm[4] = r4; 
}
// INPUT  a = < C1' | C1 | C0' | C0 | A1' | A1 | A0' | A0 >
//        b = < D1' | D1 | D0' | D0 | B1' | B1 | B0' | B0 >
// OUTPUT r = < C1' | C1 | C0' | C0 | B1' | B1 | B0' | B0 >
//        s = < C1' | C1 | C0' | C0 | D1' | D1 | D0' | D0 >
static void fp2mix3_2x2x2w(fp4_52 *r, fp4_52 *s, const fp4_52 *a, const fp4_52 *b)
{
  __m512i a0 = a->zmm[0], a1 = a->zmm[1], a2 = a->zmm[2], a3 = a->zmm[3], a4 = a->zmm[4];
  __m512i b0 = b->zmm[0], b1 = b->zmm[1], b2 = b->zmm[2], b3 = b->zmm[3], b4 = b->zmm[4];
  __m512i r0, r1, r2, r3, r4;
  __m512i s0, s1, s2, s3, s4;

  // r = < C1' | C1 | C0' | C0 | B1' | B1 | B0' | B0 >
  r0 = VMBLEND(0x0F, a0, b0); r1 = VMBLEND(0x0F, a1, b1); 
  r2 = VMBLEND(0x0F, a2, b2); r3 = VMBLEND(0x0F, a3, b3); 
  r4 = VMBLEND(0x0F, a4, b4);

  // s = < B1' | B1 | B0' | B0 | D1' | D1 | D0' | D0 >
  s0 = VALIGNR(b0, b0, 4); s1 = VALIGNR(b1, b1, 4);
  s2 = VALIGNR(b2, b2, 4); s3 = VALIGNR(b3, b3, 4);
  s4 = VALIGNR(b4, b4, 4); 

  // s = < C1' | C1 | C0' | C0 | D1' | D1 | D0' | D0 >
  s0 = VMBLEND(0x0F, a0, s0); s1 = VMBLEND(0x0F, a1, s1); 
  s2 = VMBLEND(0x0F, a2, s2); s3 = VMBLEND(0x0F, a3, s3); 
  s4 = VMBLEND(0x0F, a4, s4); 

  r->zmm[0] = r0; r->zmm[1] = r1; r->zmm[2] = r2; r->zmm[3] = r3; r->zmm[4] = r4; 
  s->zmm[0] = s0; s->zmm[1] = s1; s->zmm[2] = s2; s->zmm[3] = s3; s->zmm[4] = s4; 
}
// INPUT  a = < C1' | C1 | C0' | C0 | A1' | A1 | A0' | A0 >               all in [0, 2p)
//        b = < D1' | D1 | D0' | D0 | B1' | B1 | B0' | B0 >               all in [0, 2p)
// OUTPUT r = < C1+D1' | C1+D1 | C0+D0' | C0+D0 | A1-B1' | A1-B1 | A0-B0' | A0-B0 >   all in [0, 2p)
static void fp2addsub_2x2x2w(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
  __m512i a0 = a->zmm[0], a1 = a->zmm[1], a2 = a->zmm[2], a3 = a->zmm[3], a4 = a->zmm[4];
  __m512i b0 = b->zmm[0], b1 = b->zmm[1], b2 = b->zmm[2], b3 = b->zmm[3], b4 = b->zmm[4];
  __m512i r0, r1, r2, r3, r4, c, smask;
  __m512i t0, t1, t2, t3, t4;
  const __m512i vp0 = VSET(P52_X2[5], P52_X2[0], P52_X2[5], P52_X2[0], P52_X2[5], P52_X2[0], P52_X2[5], P52_X2[0]);
  const __m512i vp1 = VSET(P52_X2[6], P52_X2[1], P52_X2[6], P52_X2[1], P52_X2[6], P52_X2[1], P52_X2[6], P52_X2[1]);
  const __m512i vp2 = VSET(P52_X2[7], P52_X2[2], P52_X2[7], P52_X2[2], P52_X2[7], P52_X2[2], P52_X2[7], P52_X2[2]);
  const __m512i vp3 = VSET(P52_X2[8], P52_X2[3], P52_X2[8], P52_X2[3], P52_X2[8], P52_X2[3], P52_X2[8], P52_X2[3]);
  const __m512i vp4 = VSET(         0, P52_X2[4],          0, P52_X2[4],          0, P52_X2[4],          0, P52_X2[4]);
  const __m512i fp52_mask = VSET1(FP52_MASK); 

  // r = < C1+D1' | C1+D1 | C0+D0' | C0+D0 | A1+0' | A1+0 | A0+0' | A0+0 >
  r0 = VMADD(a0, 0xF0, a0, b0); r1 = VMADD(a1, 0xF0, a1, b1);
  r2 = VMADD(a2, 0xF0, a2, b2); r3 = VMADD(a3, 0xF0, a3, b3);
  r4 = VMADD(a4, 0xF0, a4, b4); 

  // t = < 2p' | 2p | 2p' | 2p | B1' | B1 | B0' | B0 >
  t0 = VMBLEND(0xF0, b0, vp0); t1 = VMBLEND(0xF0, b1, vp1);
  t2 = VMBLEND(0xF0, b2, vp2); t3 = VMBLEND(0xF0, b3, vp3);
  t4 = VMBLEND(0xF0, b4, vp4); 

  // r = < C1+D1-2p' | C1+D1-2p | C0+D0-2p' | C0+D0-2p | A1-B1' | A1-B1 | A0-B0' | A0-B0 >
  r0 = VSUB(r0, t0); r1 = VSUB(r1, t1);
  r2 = VSUB(r2, t2); r3 = VSUB(r3, t3);
  r4 = VSUB(r4, t4); 

  // the complete carry propagation 
  c = VSRA(r0, FP52_RADIX); r0 = VMAND(r0, 0x55, r0, fp52_mask); r1 = VMADD(r1, 0x55, r1, c);
  c = VSRA(r1, FP52_RADIX); r1 = VMAND(r1, 0x55, r1, fp52_mask); r2 = VMADD(r2, 0x55, r2, c);
  c = VSRA(r2, FP52_RADIX); r2 = VMAND(r2, 0x55, r2, fp52_mask); r3 = VMADD(r3, 0x55, r3, c);
  c = VSRA(r3, FP52_RADIX); r3 = VMAND(r3, 0x55, r3, fp52_mask); r4 = VMADD(r4, 0x55, r4, c);
  c = VSRA(r4, FP52_RADIX); r4 = VMAND(r4, 0x55, r4, fp52_mask); 
  c = VZSHUF(0xCCCC, c, 0x4E); r0 = VMADD(r0, 0xAA, r0, c); 
  c = VSRA(r0, FP52_RADIX); r0 = VMAND(r0, 0xAA, r0, fp52_mask); r1 = VMADD(r1, 0xAA, r1, c);
  c = VSRA(r1, FP52_RADIX); r1 = VMAND(r1, 0xAA, r1, fp52_mask); r2 = VMADD(r2, 0xAA, r2, c);
  c = VSRA(r2, FP52_RADIX); r2 = VMAND(r2, 0xAA, r2, fp52_mask); r3 = VMADD(r3, 0xAA, r3, c);

  // if r is non-negative, smask = all-0 
  // if r is     negative, smask = all-1
  smask = VSRA(r3, 63);                 // smask = all-0/-1 X | all-0/-1 X | all-0/-1 X | all-0/-1 X | 
  smask = VSHUF(smask, 0xEE);           // smask = all-0/-1 | all-0/-1 | all-0/-1 | all-0/-1
  // r = r + (2p & smask)
  r0 = VADD(r0, VAND(vp0, smask));
  r1 = VADD(r1, VAND(vp1, smask));
  r2 = VADD(r2, VAND(vp2, smask));
  r3 = VADD(r3, VAND(vp3, smask));
  r4 = VADD(r4, VAND(vp4, smask));

  // ---------------------------------------------------------------------------
  // *simple* carry propagation
  // some limbs are finally 52-bit not 51-bit 

  c = VSRA(r0, FP52_RADIX); r0 = VAND(r0, fp52_mask); r1 = VADD(r1, c);
  c = VSRA(r1, FP52_RADIX); r1 = VAND(r1, fp52_mask); r2 = VADD(r2, c);
  c = VSRA(r2, FP52_RADIX); r2 = VAND(r2, fp52_mask); r3 = VADD(r3, c);
  c = VSRA(r3, FP52_RADIX); r3 = VAND(r3, fp52_mask); r4 = VADD(r4, c);
  c = VSRA(r4, FP52_RADIX); r4 = VAND(r4, fp52_mask);
  r0 = VMADD(r0, 0xAA, r0, VSHUF(c, 0x4E));

  r->zmm[0] = r0; r->zmm[1] = r1; r->zmm[2] = r2; r->zmm[3] = r3; r->zmm[4] = r4;
}
// INPUT  a = < C1' | C1 | C0' | C0 | A1' | A1 | A0' | A0 >
//        b = < D1' | D1 | D0' | D0 | B1' | B1 | B0' | B0 >
// OUTPUT r = < C1' | C1 | C0' | C0 | B1' | B1 | B0' | B0 >
static void vec_blend_4x2w(fp4_52 *r, const fp4_52 *a, const fp4_52 *b, const __mmask8 mask)
{
  __m512i a0 = a->zmm[0], a1 = a->zmm[1], a2 = a->zmm[2], a3 = a->zmm[3], a4 = a->zmm[4];
  __m512i b0 = b->zmm[0], b1 = b->zmm[1], b2 = b->zmm[2], b3 = b->zmm[3], b4 = b->zmm[4];
  __m512i r0, r1, r2, r3, r4;

  r0 = VMBLEND(mask, a0, b0); r1 = VMBLEND(mask, a1, b1); 
  r2 = VMBLEND(mask, a2, b2); r3 = VMBLEND(mask, a3, b3); 
  r4 = VMBLEND(mask, a4, b4); 

  r->zmm[0] = r0; r->zmm[1] = r1; r->zmm[2] = r2; r->zmm[3] = r3; r->zmm[4] = r4; 
}
// INPUT  a = < D1' | D1 | D0' | D0 | A1' | A1 | A0' | A0 >
//        b = < E1' | E1 | E0' | E0 | B1' | B1 | B0' | B0 >
//        c = < F1' | F1 | F0' | F0 | C1' | C1 | C0' | C0 >
// OUTPUT r = < D1' | D1 | D0' | D0 | F1' | F1 | F0' | F0 >
//        s = < E1' | E1 | E0' | E0 | F1' | F1 | F0' | F0 >
static void fp2mix4_2x2x2w(fp4_52 *r, fp4_52 *s, const fp4_52 *a, const fp4_52 *b, const fp4_52 *c)
{
  __m512i a0 = a->zmm[0], a1 = a->zmm[1], a2 = a->zmm[2], a3 = a->zmm[3], a4 = a->zmm[4];
  __m512i b0 = b->zmm[0], b1 = b->zmm[1], b2 = b->zmm[2], b3 = b->zmm[3], b4 = b->zmm[4];
  __m512i c0 = c->zmm[0], c1 = c->zmm[1], c2 = c->zmm[2], c3 = c->zmm[3], c4 = c->zmm[4];
  __m512i r0, r1, r2, r3, r4;
  __m512i s0, s1, s2, s3, s4;

  // c = < C1' | C1 | C0' | C0 | F1' | F1 | F0' | F0 >
  c0 = VALIGNR(c0, c0, 4); c1 = VALIGNR(c1, c1, 4);
  c2 = VALIGNR(c2, c2, 4); c3 = VALIGNR(c3, c3, 4);
  c4 = VALIGNR(c4, c4, 4); 

  // r = < D1' | D1 | D0' | D0 | F1' | F1 | F0' | F0 >
  r0 = VMBLEND(0x0F, a0, c0); r1 = VMBLEND(0x0F, a1, c1); 
  r2 = VMBLEND(0x0F, a2, c2); r3 = VMBLEND(0x0F, a3, c3); 
  r4 = VMBLEND(0x0F, a4, c4); 

  // s = < E1' | E1 | E0' | E0 | F1' | F1 | F0' | F0 >
  s0 = VMBLEND(0x0F, b0, c0); s1 = VMBLEND(0x0F, b1, c1); 
  s2 = VMBLEND(0x0F, b2, c2); s3 = VMBLEND(0x0F, b3, c3); 
  s4 = VMBLEND(0x0F, b4, c4); 

  r->zmm[0] = r0; r->zmm[1] = r1; r->zmm[2] = r2; r->zmm[3] = r3; r->zmm[4] = r4; 
  s->zmm[0] = s0; s->zmm[1] = s1; s->zmm[2] = s2; s->zmm[3] = s3; s->zmm[4] = s4; 
}

// INPUT  a = < C1' | C1 | C0' | C0 | A1' | A1 | A0' | A0 >
//        b = < D1' | D1 | D0' | D0 | B1' | B1 | B0' | B0 >
// OUTPUT r = < C1' | C1 | C0' | C0 | D1' | D1 | D0' | D0 >
//        s = < A1' | A1 | A0' | A0 | B1' | B1 | B0' | B0 >
static void fp2mix5_2x2x2w(fp4_52 *r, fp4_52 *s, const fp4_52 *a, const fp4_52 *b)
{
  __m512i a0 = a->zmm[0], a1 = a->zmm[1], a2 = a->zmm[2], a3 = a->zmm[3], a4 = a->zmm[4];
  __m512i b0 = b->zmm[0], b1 = b->zmm[1], b2 = b->zmm[2], b3 = b->zmm[3], b4 = b->zmm[4];
  __m512i r0, r1, r2, r3, r4;
  __m512i s0, s1, s2, s3, s4;

  // r = < B1' | B1 | B0' | B0 | D1' | D1 | D0' | D0 >
  r0 = VALIGNR(b0, b0, 4); r1 = VALIGNR(b1, b1, 4);
  r2 = VALIGNR(b2, b2, 4); r3 = VALIGNR(b3, b3, 4);
  r4 = VALIGNR(b4, b4, 4); 

  // r = < C1' | C1 | C0' | C0 | D1' | D1 | D0' | D0 >
  r0 = VMBLEND(0x0F, a0, r0); r1 = VMBLEND(0x0F, a1, r1); 
  r2 = VMBLEND(0x0F, a2, r2); r3 = VMBLEND(0x0F, a3, r3); 
  r4 = VMBLEND(0x0F, a4, r4); 

  // s = < A1' | A1 | A0' | A0 | C1' | C1 | C0' | C0 >
  s0 = VALIGNR(a0, a0, 4); s1 = VALIGNR(a1, a1, 4);
  s2 = VALIGNR(a2, a2, 4); s3 = VALIGNR(a3, a3, 4);
  s4 = VALIGNR(a4, a4, 4); 

  // r = < A1' | A1 | A0' | A0 | B1' | B1 | B0' | B0 >
  s0 = VMBLEND(0x0F, s0, b0); s1 = VMBLEND(0x0F, s1, b1); 
  s2 = VMBLEND(0x0F, s2, b2); s3 = VMBLEND(0x0F, s3, b3); 
  s4 = VMBLEND(0x0F, s4, b4); 

  r->zmm[0] = r0; r->zmm[1] = r1; r->zmm[2] = r2; r->zmm[3] = r3; r->zmm[4] = r4; 
  s->zmm[0] = s0; s->zmm[1] = s1; s->zmm[2] = s2; s->zmm[3] = s3; s->zmm[4] = s4; 
}

// INPUT  a = < C1' | C1 | C0' | C0 | A1' | A1 | A0' | A0 >
//        b = < D1' | D1 | D0' | D0 | B1' | B1 | B0' | B0 >
// OUTPUT r = < C1' | C1 | C0' | C0 | C1' | C1 | C0' | C0 >
//        s = < A1' | A1 | A0' | A0 | B1' | B1 | B0' | B0 >
static void fp2mix6_2x2x2w(fp4_52 *r, fp4_52 *s, const fp4_52 *a, const fp4_52 *b)
{
  __m512i a0 = a->zmm[0], a1 = a->zmm[1], a2 = a->zmm[2], a3 = a->zmm[3], a4 = a->zmm[4];
  __m512i b0 = b->zmm[0], b1 = b->zmm[1], b2 = b->zmm[2], b3 = b->zmm[3], b4 = b->zmm[4];
  __m512i r0, r1, r2, r3, r4;
  __m512i s0, s1, s2, s3, s4;
  __m512i mask = VSET(7, 6, 5, 4, 7, 6, 5, 4); 

  // s = < A1' | A1 | A0' | A0 | C1' | C1 | C0' | C0 >
  s0 = VALIGNR(a0, a0, 4); s1 = VALIGNR(a1, a1, 4);
  s2 = VALIGNR(a2, a2, 4); s3 = VALIGNR(a3, a3, 4);
  s4 = VALIGNR(a4, a4, 4); 

  // s = < A1' | A1 | A0' | A0 | B1' | B1 | B0' | B0 >
  s0 = VMBLEND(0x0F, s0, b0); s1 = VMBLEND(0x0F, s1, b1); 
  s2 = VMBLEND(0x0F, s2, b2); s3 = VMBLEND(0x0F, s3, b3); 
  s4 = VMBLEND(0x0F, s4, b4); 

  // r = < C1' | C1 | C0' | C0 | C1' | C1 | C0' | C0 >
  r0 = VPERMV(mask, a0); r1 = VPERMV(mask, a1);
  r2 = VPERMV(mask, a2); r3 = VPERMV(mask, a3);
  r4 = VPERMV(mask, a4); 

  r->zmm[0] = r0; r->zmm[1] = r1; r->zmm[2] = r2; r->zmm[3] = r3; r->zmm[4] = r4; 
  s->zmm[0] = s0; s->zmm[1] = s1; s->zmm[2] = s2; s->zmm[3] = s3; s->zmm[4] = s4; 
}
// INPUT  a = < C1' | C1 | C0' | C0 | A1' | A1 | A0' | A0 >               all in [0, 2p)
//        b = < D1' | D1 | D0' | D0 | B1' | B1 | B0' | B0 >               all in [0, 2p)
// OUTPUT r = < C1+D1' | C1+D1 | C0+D0' | C0+D0 | A1-B1' | A1-B1 | A0-B0' | A0-B0 >   all in [0, 4p)
static void mp2_addsub_2x2x2w(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
  __m512i a0 = a->zmm[0], a1 = a->zmm[1], a2 = a->zmm[2], a3 = a->zmm[3], a4 = a->zmm[4];
  __m512i b0 = b->zmm[0], b1 = b->zmm[1], b2 = b->zmm[2], b3 = b->zmm[3], b4 = b->zmm[4];
  __m512i r0, r1, r2, r3, r4, c;
  __m512i t0, t1, t2, t3, t4;
  const __m512i vp0 = VSET(P52_X2[5], P52_X2[0], P52_X2[5], P52_X2[0], P52_X2[5], P52_X2[0], P52_X2[5], P52_X2[0]);
  const __m512i vp1 = VSET(P52_X2[6], P52_X2[1], P52_X2[6], P52_X2[1], P52_X2[6], P52_X2[1], P52_X2[6], P52_X2[1]);
  const __m512i vp2 = VSET(P52_X2[7], P52_X2[2], P52_X2[7], P52_X2[2], P52_X2[7], P52_X2[2], P52_X2[7], P52_X2[2]);
  const __m512i vp3 = VSET(P52_X2[8], P52_X2[3], P52_X2[8], P52_X2[3], P52_X2[8], P52_X2[3], P52_X2[8], P52_X2[3]);
  const __m512i vp4 = VSET(         0, P52_X2[4],          0, P52_X2[4],          0, P52_X2[4],          0, P52_X2[4]);
  const __m512i fp52_mask = VSET1(FP52_MASK); 

  // t = < D1' | D1 | D0' | D0 | 2p' | 2p | 2p' | 2p >
  t0 = VMBLEND(0x0F, b0, vp0); t1 = VMBLEND(0x0F, b1, vp1);
  t2 = VMBLEND(0x0F, b2, vp2); t3 = VMBLEND(0x0F, b3, vp3);
  t4 = VMBLEND(0x0F, b4, vp4); 

  // r = < C1+D1' | C1+D1 | C0+D0' | C0+D0 | A1+2p' | A1+2p | A0+2p' | A0+2p >
  r0 = VADD(a0, t0); r1 = VADD(a1, t1);
  r2 = VADD(a2, t2); r3 = VADD(a3, t3);
  r4 = VADD(a4, t4); 

  // r = < C1+D1' | C1+D1 | C0+D0' | C0+D0 | A1+2p-B1' | A1+2p-B1 | A0+2p-B0' | A0+2p-B0 >
  r0 = VMSUB(r0, 0x0F, r0, b0); r1 = VMSUB(r1, 0x0F, r1, b1);
  r2 = VMSUB(r2, 0x0F, r2, b2); r3 = VMSUB(r3, 0x0F, r3, b3);
  r4 = VMSUB(r4, 0x0F, r4, b4); 

  // ---------------------------------------------------------------------------
  // *simple* carry propagation
  // some limbs are finally 52-bit not 51-bit 

  c = VSRA(r0, FP52_RADIX); r0 = VAND(r0, fp52_mask); r1 = VADD(r1, c);
  c = VSRA(r1, FP52_RADIX); r1 = VAND(r1, fp52_mask); r2 = VADD(r2, c);
  c = VSRA(r2, FP52_RADIX); r2 = VAND(r2, fp52_mask); r3 = VADD(r3, c);
  c = VSRA(r3, FP52_RADIX); r3 = VAND(r3, fp52_mask); r4 = VADD(r4, c);
  c = VSRA(r4, FP52_RADIX); r4 = VAND(r4, fp52_mask);
  r0 = VMADD(r0, 0xAA, r0, VSHUF(c, 0x4E));

  r->zmm[0] = r0; r->zmm[1] = r1; r->zmm[2] = r2; r->zmm[3] = r3; r->zmm[4] = r4;
}
// INPUT  a = < B1' | B1 | B0' | B0 | A1' | A1 | A0' | A0 >
// OUTPUT r = < B1' | B1 | B0' | B0 | B1' | B1 | B0' | B0 >
static void fp2align_2x2x2w(fp4_52 *r, const fp4_52 *a)
{
  __m512i a0 = a->zmm[0], a1 = a->zmm[1], a2 = a->zmm[2], a3 = a->zmm[3], a4 = a->zmm[4];
  __m512i r0, r1, r2, r3, r4;
  __m512i mask = VSET(7, 6, 5, 4, 7, 6, 5, 4); 

  // r = < B1' | B1 | B0' | B0 | B1' | B1 | B0' | B0 >
  r0 = VPERMV(mask, a0); r1 = VPERMV(mask, a1);
  r2 = VPERMV(mask, a2); r3 = VPERMV(mask, a3);
  r4 = VPERMV(mask, a4);

  r->zmm[0] = r0; r->zmm[1] = r1; r->zmm[2] = r2; r->zmm[3] = r3; r->zmm[4] = r4; 
}
// integer subtraction r = a - b + 2p
static void mp_sub_p2_4x2w(__m512i *r, const __m512i *a, const __m512i *b)
{
  __m512i a0 = a[0], a1 = a[1], a2 = a[2], a3 = a[3], a4 = a[4];
  __m512i b0 = b[0], b1 = b[1], b2 = b[2], b3 = b[3], b4 = b[4];
  __m512i r0, r1, r2, r3, r4, c;
  const __m512i vp0 = VSET(P52_X2[5], P52_X2[0], P52_X2[5], P52_X2[0], P52_X2[5], P52_X2[0], P52_X2[5], P52_X2[0]);
  const __m512i vp1 = VSET(P52_X2[6], P52_X2[1], P52_X2[6], P52_X2[1], P52_X2[6], P52_X2[1], P52_X2[6], P52_X2[1]);
  const __m512i vp2 = VSET(P52_X2[7], P52_X2[2], P52_X2[7], P52_X2[2], P52_X2[7], P52_X2[2], P52_X2[7], P52_X2[2]);
  const __m512i vp3 = VSET(P52_X2[8], P52_X2[3], P52_X2[8], P52_X2[3], P52_X2[8], P52_X2[3], P52_X2[8], P52_X2[3]);
  const __m512i vp4 = VSET(         0, P52_X2[4],          0, P52_X2[4],          0, P52_X2[4],          0, P52_X2[4]);
  const __m512i fp52_mask = VSET1(FP52_MASK); 

  // r = a + 2p
  r0 = VADD(a0, vp0); r1 = VADD(a1, vp1); r2 = VADD(a2, vp2); 
  r3 = VADD(a3, vp3); r4 = VADD(a4, vp4);

  // r = r - b
  r0 = VSUB(r0, b0); r1 = VSUB(r1, b1); r2 = VSUB(r2, b2);
  r3 = VSUB(r3, b3); r4 = VSUB(r4, b4);

  // *simple* carry propagation
  // some limbs are finally 52-bit not 51-bit 

  c = VSRA(r0, FP52_RADIX); r0 = VAND(r0, fp52_mask); r1 = VADD(r1, c);
  c = VSRA(r1, FP52_RADIX); r1 = VAND(r1, fp52_mask); r2 = VADD(r2, c);
  c = VSRA(r2, FP52_RADIX); r2 = VAND(r2, fp52_mask); r3 = VADD(r3, c);
  c = VSRA(r3, FP52_RADIX); r3 = VAND(r3, fp52_mask); r4 = VADD(r4, c);
  c = VSRA(r4, FP52_RADIX); r4 = VAND(r4, fp52_mask);
  r0 = VMADD(r0, 0xAA, r0, VSHUF(c, 0x4E));

  r[0] = r0; r[1] = r1; r[2] = r2; r[3] = r3; r[4] = r4; 
}


// INPUT  a = < B1' | B1 | B0' | B0 | A1' | A1 | A0' | A0 >
// OUTPUT r = < A1' | A1 | A0' | A0 | B1' | B1 | B0' | B0 >
static void vec_alignr4_4x2w(fp4_52 *r, const fp4_52 *a)
{  
  __m512i a0 = a->zmm[0], a1 = a->zmm[1], a2 = a->zmm[2], a3 = a->zmm[3], a4 = a->zmm[4];
  __m512i r0, r1, r2, r3, r4;

  // r = < A1' | A1 | A0' | A0 | B1' | B1 | B0' | B0 >
  r0 = VALIGNR(a0, a0, 4); r1 = VALIGNR(a1, a1, 4);
  r2 = VALIGNR(a2, a2, 4); r3 = VALIGNR(a3, a3, 4);
  r4 = VALIGNR(a4, a4, 4); 

  r->zmm[0] = r0; r->zmm[1] = r1; r->zmm[2] = r2; r->zmm[3] = r3; r->zmm[4] = r4; 
}
// INPUT  a = < D1' | D1 | D0' | D0 | A1' | A1 | A0' | A0 >
//        b = < E1' | E1 | E0' | E0 | B1' | B1 | B0' | B0 >
//        c = < F1' | F1 | F0' | F0 | C1' | C1 | C0' | C0 >
// OUTPUT r = < E1' | E1 | E0' | E0 | A1' | A1 | A0' | A0 >
//        s = < C1' | C1 | C0' | C0 | D1' | D1 | D0' | D0 >
static void fp2mix8_2x2x2w(fp4_52 *r, fp4_52 *s, const fp4_52 *a, const fp4_52 *b, const fp4_52 *c)
{
  __m512i a0 = a->zmm[0], a1 = a->zmm[1], a2 = a->zmm[2], a3 = a->zmm[3], a4 = a->zmm[4];
  __m512i b0 = b->zmm[0], b1 = b->zmm[1], b2 = b->zmm[2], b3 = b->zmm[3], b4 = b->zmm[4];
  __m512i c0 = c->zmm[0], c1 = c->zmm[1], c2 = c->zmm[2], c3 = c->zmm[3], c4 = c->zmm[4];
  __m512i r0, r1, r2, r3, r4;
  __m512i s0, s1, s2, s3, s4;

  // c = < C1' | C1 | C0' | C0 | F1' | F1 | F0' | F0 >
  c0 = VALIGNR(c0, c0, 4); c1 = VALIGNR(c1, c1, 4);
  c2 = VALIGNR(c2, c2, 4); c3 = VALIGNR(c3, c3, 4);
  c4 = VALIGNR(c4, c4, 4); 

  // r = < E1' | E1 | E0' | E0 | A1' | A1 | A0' | A0 >
  r0 = VMBLEND(0x0F, b0, a0); r1 = VMBLEND(0x0F, b1, a1); 
  r2 = VMBLEND(0x0F, b2, a2); r3 = VMBLEND(0x0F, b3, a3); 
  r4 = VMBLEND(0x0F, b4, a4); 

  // a = < A1' | A1 | A0' | A0 | D1' | D1 | D0' | D0 >
  a0 = VALIGNR(a0, a0, 4); a1 = VALIGNR(a1, a1, 4);
  a2 = VALIGNR(a2, a2, 4); a3 = VALIGNR(a3, a3, 4);
  a4 = VALIGNR(a4, a4, 4); 

  // s = < C1' | C1 | C0' | C0 | D1' | D1 | D0' | D0 >
  s0 = VMBLEND(0x0F, c0, a0); s1 = VMBLEND(0x0F, c1, a1); 
  s2 = VMBLEND(0x0F, c2, a2); s3 = VMBLEND(0x0F, c3, a3); 
  s4 = VMBLEND(0x0F, c4, a4); 

  r->zmm[0] = r0; r->zmm[1] = r1; r->zmm[2] = r2; r->zmm[3] = r3; r->zmm[4] = r4; 
  s->zmm[0] = s0; s->zmm[1] = s1; s->zmm[2] = s2; s->zmm[3] = s3; s->zmm[4] = s4; 
}
static void
fp4_cond_sub_2p_local(fp4_52 *r, const fp4_52 *a)
{
  fp4_52 two_p, diff;
  __mmask8 borrow_pair, sub_mask;

  fp4_load_scalar(&two_p, P52_X2);
  borrow_pair = fp4_sub_raw(&diff, a, &two_p);
  sub_mask = (uint8_t)(~borrow_pair);
  for (int i = 0; i < 5; i++) {
    r->zmm[i] = VMBLEND(sub_mask, a->zmm[i], diff.zmm[i]);
  }
  r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);
}

static void
fp4_cond_sub_4p_local(fp4_52 *r, const fp4_52 *a)
{
  fp4_52 four_p, diff;
  __mmask8 borrow_pair, sub_mask;

  fp4_load_scalar(&four_p, P52_X4);
  borrow_pair = fp4_sub_raw(&diff, a, &four_p);
  sub_mask = (uint8_t)(~borrow_pair);
  for (int i = 0; i < 5; i++) {
    r->zmm[i] = VMBLEND(sub_mask, a->zmm[i], diff.zmm[i]);
  }
  r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);
}

static void
fp4_add_lazy4p_local(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
  fp4_52 a_copy, b_copy;
  const fp4_52 *a_ptr = a;
  const fp4_52 *b_ptr = b;

  if (r == a) {
    a_copy = *a;
    a_ptr = &a_copy;
  }
  if (r == b) {
    b_copy = *b;
    b_ptr = &b_copy;
  }

  fp4_add_raw(r, a_ptr, b_ptr);      // inputs [4p], raw sum [8p]
  fp4_cond_sub_4p_local(r, r);       // output [4p]
}

static void
fp4_add_lazy2p_local(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
  fp4_52 a_copy, b_copy;
  const fp4_52 *a_ptr = a;
  const fp4_52 *b_ptr = b;

  if (r == a) {
    a_copy = *a;
    a_ptr = &a_copy;
  }
  if (r == b) {
    b_copy = *b;
    b_ptr = &b_copy;
  }

  fp4_add_raw(r, a_ptr, b_ptr);      // inputs [2p], raw sum [4p]
  fp4_cond_sub_2p_local(r, r);       // output [2p]
}

static void
fp2addsub_2x2x2w_lazy4(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
  __m512i a0 = a->zmm[0], a1 = a->zmm[1], a2 = a->zmm[2], a3 = a->zmm[3], a4 = a->zmm[4];
  __m512i b0 = b->zmm[0], b1 = b->zmm[1], b2 = b->zmm[2], b3 = b->zmm[3], b4 = b->zmm[4];
  __m512i r0, r1, r2, r3, r4, c;
  __m512i t0, t1, t2, t3, t4;
  const __m512i vp0 = VSET(P52_X4[5], P52_X4[0], P52_X4[5], P52_X4[0], P52_X4[5], P52_X4[0], P52_X4[5], P52_X4[0]);
  const __m512i vp1 = VSET(P52_X4[6], P52_X4[1], P52_X4[6], P52_X4[1], P52_X4[6], P52_X4[1], P52_X4[6], P52_X4[1]);
  const __m512i vp2 = VSET(P52_X4[7], P52_X4[2], P52_X4[7], P52_X4[2], P52_X4[7], P52_X4[2], P52_X4[7], P52_X4[2]);
  const __m512i vp3 = VSET(P52_X4[8], P52_X4[3], P52_X4[8], P52_X4[3], P52_X4[8], P52_X4[3], P52_X4[8], P52_X4[3]);
  const __m512i vp4 = VSET(         0, P52_X4[4],          0, P52_X4[4],          0, P52_X4[4],          0, P52_X4[4]);
  const __m512i fp52_mask = VSET1(FP52_MASK);

  // t = < D1' | D1 | D0' | D0 | 4p' | 4p | 4p' | 4p >
  t0 = VMBLEND(0x0F, b0, vp0); t1 = VMBLEND(0x0F, b1, vp1);
  t2 = VMBLEND(0x0F, b2, vp2); t3 = VMBLEND(0x0F, b3, vp3);
  t4 = VMBLEND(0x0F, b4, vp4);

  // r = < C+D | A+4p >, then subtract B on the low half.
  r0 = VADD(a0, t0); r1 = VADD(a1, t1);
  r2 = VADD(a2, t2); r3 = VADD(a3, t3);
  r4 = VADD(a4, t4);
  r0 = VMSUB(r0, 0x0F, r0, b0); r1 = VMSUB(r1, 0x0F, r1, b1);
  r2 = VMSUB(r2, 0x0F, r2, b2); r3 = VMSUB(r3, 0x0F, r3, b3);
  r4 = VMSUB(r4, 0x0F, r4, b4);

  c = VSRA(r0, FP52_RADIX); r0 = VAND(r0, fp52_mask); r1 = VADD(r1, c);
  c = VSRA(r1, FP52_RADIX); r1 = VAND(r1, fp52_mask); r2 = VADD(r2, c);
  c = VSRA(r2, FP52_RADIX); r2 = VAND(r2, fp52_mask); r3 = VADD(r3, c);
  c = VSRA(r3, FP52_RADIX); r3 = VAND(r3, fp52_mask); r4 = VADD(r4, c);
  c = VSRA(r4, FP52_RADIX); r4 = VAND(r4, fp52_mask);
  r0 = VMADD(r0, 0xAA, r0, VSHUF(c, 0x4E));

  r->zmm[0] = r0; r->zmm[1] = r1; r->zmm[2] = r2; r->zmm[3] = r3; r->zmm[4] = r4;
  fp4_cond_sub_4p_local(r, r);       // output [4p]
}

// INPUT
// P           : < XP1' | XP1 | XP0' | XP0 |   ZP1' |  ZP1 |  ZP0' |  ZP0 >
// OUTPUT 
// C24_A24plus : <   C1' |   C1 |   C0' |   C0 |    A1' |   A1 |   A0' |   A0 >
// coeff1_0    : < cf11' | cf11 | cf10' | cf10 |  cf01' | cf01 | cf00' | cf00 >
void get_3_isog_1x2x2x2w(const fp4_52 *P, fp4_52 *C24_A24plus, fp4_52 *coeff1_0)
{
  fp4_52 t1, t2, t3, t4, t5;

  // Kernel linear forms and evaluation coefficients.
  mp2_hadamard_2x2x2w(coeff1_0, P);     //    coeff1_0 = X+Z                | X-Z           [4p]
  fp2_sqr_2x2x2w(&t2, coeff1_0);     //          t2 = (X+Z)^2            | (X-Z)^2       [2p]

  // Build the codomain numerator pieces from X, Z, (X+Z)^2, and (X-Z)^2.
  fp2mix3_2x2x2w(&t1, &t3, P, &t2);        //          t1 = X                  | (X-Z)^2       [2p]
                                        //          t3 = X                  | (X+Z)^2       [2p]
  fp2addsub_2x2x2w(&t1, &t1, &t3);         //          t1 = 2X                 | -4XZ          [2p] 
  vec_blend_4x2w(&t3, &t1, P, 0x0F);      //          t3 = 2X                 | Z             [2p]
  fp2_sqr_2x2x2w(&t3, &t3);           //          t3 = 4X^2               | Z^2           [2p]
  vec_blend_4x2w(&t1, &t3, &t1, 0x0F);     //          t1 = 4X^2               | -4XZ          [2p]
  fp4_add_lazy2p_local(&t1, &t1, &t1);       //          t1 = 8X^2               | -8XZ          [2p]
  vec_alignr4_4x2w(&t3, &t3);             //         !t3 = Z^2                | 4X^2          [2p]
  fp2mix3_2x2x2w(&t1, &t4, &t3, &t1);       //         !t1 = Z^2                | -8XZ          [2p]
                                        //          t4 = Z^2                | 8X^2          [2p]
  fp2addsub_2x2x2w(&t4, &t4, &t1);         //         !t4 = 2Z^2               | 8X^2+8XZ      [2p]
  vec_alignr4_4x2w(&t2, &t2);             //         !t2 = (X-Z)^2            | (X+Z)^2       [2p]
  vec_alignr4_4x2w(&t5, &t4);             //         !t5 = 8X^2+8XZ           | 2Z^2          [2p]
  vec_blend_4x2w(&t5, &t5, &t3, 0x0F);     //         !t5 = 8X^2+8XZ           | 4X^2          [2p]
  mp2_addsub_2x2x2w(&t5, &t5, &t2);        //          t5 = (3X+Z)^2           | 3X^2-2XZ-Z^2  [4p]

  // Final codomain: C24 | A24plus.
  fp2mix8_2x2x2w(&t1, &t2, &t5, &t4, &t1);   //          t1 = 2Z^2               | 3X^2-2XZ-Z^2  [2p|4p] 
                                        //          t2 = -8XZ               | (3X+Z)^2      [2p|4p]
  fp2_mul_2x2x2w(C24_A24plus, &t1, &t2); // C24_A24plus = -16XZ^3         | (3X^2-2XZ-Z^2)*(3X+Z)^2 [2p]
}
#ifdef VEC3ISOG_TEST_DUAL
void get3isog_trace_prefix(const fp4_52 *P, fp4_52 *hadamard_out, fp4_52 *sqr_out)
{
  mp2_hadamard_2x2x2w(hadamard_out, P);
  fp2_sqr_2x2x2w(sqr_out, hadamard_out);
}

void get3isog_trace_tail(const fp4_52 *P,
                        fp4_52 *t5_after_addsub,
                        fp4_52 *t1_after_mix8,
                        fp4_52 *t2_after_mix8,
                        fp4_52 *curve_out)
{
  fp4_52 t1, t2, t3, t4, t5;

  mp2_hadamard_2x2x2w(&t1, P);
  fp2_sqr_2x2x2w(&t2, &t1);
  fp2mix3_2x2x2w(&t1, &t3, P, &t2);
  fp2addsub_2x2x2w(&t1, &t1, &t3);
  vec_blend_4x2w(&t3, &t1, P, 0x0F);
  fp2_sqr_2x2x2w(&t3, &t3);
  vec_blend_4x2w(&t1, &t3, &t1, 0x0F);
  fp4_add_lazy2p_local(&t1, &t1, &t1);
  vec_alignr4_4x2w(&t3, &t3);
  fp2mix3_2x2x2w(&t1, &t4, &t3, &t1);
  fp2addsub_2x2x2w(&t4, &t4, &t1);
  vec_alignr4_4x2w(&t2, &t2);
  vec_alignr4_4x2w(&t5, &t4);
  vec_blend_4x2w(&t5, &t5, &t3, 0x0F);
  mp2_addsub_2x2x2w(&t5, &t5, &t2);
  *t5_after_addsub = t5;
  fp2mix8_2x2x2w(&t1, &t2, &t5, &t4, &t1);
  *t1_after_mix8 = t1;
  *t2_after_mix8 = t2;
  fp2_mul_2x2x2w(curve_out, &t1, &t2);
}

void vec3isog_lazy_contract_trace(fp4_52 *add_out,
                                  fp4_52 *addsub_out,
                                  fp4_52 *mul_out,
                                  fp4_52 *sqr_out)
{
  fp4_52 near_2p;

  fp4_load_scalar(&near_2p, P52_X2);
  near_2p.zmm[0] = VSUB(near_2p.zmm[0], VSET1(1));

  fp4_add_lazy4p_local(add_out, &near_2p, &near_2p);
  fp2addsub_2x2x2w_lazy4(addsub_out, &near_2p, &near_2p);
  fp2_mul_2x2x2w(mul_out, &near_2p, &near_2p);
  fp2_sqr_2x2x2w(sqr_out, &near_2p);
}
#endif
// C24 = 4C and A24plus = A+2C.  The projective scale differs from scalar
// formulas, so the comments below write C for this stored C24 representative.
// INPUT
// P           : < XP1' | XP1 | XP0' | XP0 | ZP1' | ZP1 | ZP0' | ZP0 >
// C24_A24plus : <  C1' |  C1 |  C0' |  C0 |  A1' |  A1 |  A0' |  A0 >
// OUTPUT 
// Q           : < XQ1' | XQ1 | XQ0' | XQ0 | ZQ1' | ZQ1 | ZQ0' | ZQ0 >

void xTPL_1x2x2x2w(const fp4_52 *P, fp4_52 *Q, const fp4_52 *C24_A24plus)
{
  fp4_52 t1, t2, t3, t4, t5;

  // Start from X+Z and X-Z.
  mp2_hadamard_2x2x2w(&t1, P);             //  t1 = X+Z                | X-Z                 [4p]
  fp2_sqr_2x2x2w(&t2, &t1);             //  t2 = (X+Z)^2            | (X-Z)^2             [2p]

  // Build 2X and 4XZ terms.
  fp2mix3_2x2x2w(&t1, &t3, P, &t2);          //  t1 = X                  | (X-Z)^2             [2p]
                                          //  t3 = X                  | (X+Z)^2             [2p]
  fp2addsub_2x2x2w(&t1, &t3, &t1);           //  t1 = 2X                 | 4XZ                 [2p]
  vec_blend_4x2w(&t3, &t2, &t1, 0x0F);       //  t3 = (X+Z)^2            | 4XZ                 [2p]
  fp4_add_lazy2p_local(&t3, &t3, &t3);         //  t3 = 2(X+Z)^2           | 8XZ                 [2p]
  fp2mix1_2x2x2w(&t4, &t1, &t2);             //  t4 = (X-Z)^2            | 4XZ                 [2p]
  fp2_mul_2x2x2w(&t4, C24_A24plus, &t4);//  t4 = C(X-Z)^2           | 4AXZ                [2p]
  fp2mix4_2x2x2w(&t1, &t2, &t4, &t2, &t1);     //  t1 = C(X-Z)^2           | 2X                  [2p]
                                          //  t2 = (X+Z)^2            | 2X                  [2p]

  // Form the two squared factors for tripling.
  fp2_mul_2x2x2w(&t1, &t1, &t2);         // !t1 = C(X^2-Z^2)^2       | 4X^2                [2p]
  vec_blend_4x2w(&t2, &t3, &t1, 0x0F);       //  t2 = 2(X+Z)^2           | 4X^2                [2p]
  fp4_add_lazy2p_local(&t2, &t2, &t3);         //  t2 = 4(X+Z)^2           | 4X^2+8XZ            [2p]
  fp2mix5_2x2x2w(&t3, &t2, &t4, &t2);         //  t3 = C(X-Z)^2           | 4(X+Z)^2            [2p]
                                          //  t2 = 4AXZ               | 4X^2+8XZ            [2p]
  mp2_addsub_2x2x2w(&t4, &t3, &t2);          // !t4 = C(X-Z)^2+4AXZ      | 4Z^2                [4p]
  fp2mix6_2x2x2w(&t5, &t2, &t4, &t1);         //  t5 = C(X-Z)^2+4AXZ      | C(X-Z)^2+4AXZ       [4p]
                                          // !t2 = 4Z^2               | 4X^2                [4p|2p]
  fp2_mul_2x2x2w(&t5, &t5, &t2);         //  t5 = 4Z^2(C(X-Z)^2+4AXZ)| 4X^2(C(X-Z)^2+4AXZ) [2p]

  // Subtract, square, and multiply by the original projective point.
  fp2align_2x2x2w(&t3, &t1);                // !t3 = C(X^2-Z^2)^2       | C(X^2-Z^2)^2        [2p]
  mp_sub_p2_4x2w((__m512i *)&t5, (const __m512i *)&t3, (const __m512i *)&t5);             //  t5 = C(X^2-Z^2)^2-4Z^2(C(X-Z)^2+4AXZ) | C(X^2-Z^2)^2-4X^2(C(X-Z)^2+4AXZ)  [4p]
  fp2_sqr_2x2x2w(&t5, &t5);             // !t5 = (C(X^2-Z^2)^2-4Z^2(C(X-Z)^2+4AXZ))^2 | (C(X^2-Z^2)^2-4X^2(C(X-Z)^2+4AXZ))^2 [2p]
  fp2_mul_2x2x2w(Q, &t5, P);           //   Q = X(C(X^2-Z^2)^2-4Z^2(C(X-Z)^2+4AXZ))^2 | Z(C(X^2-Z^2)^2-4X^2(C(X-Z)^2+4AXZ))^2 [2p]
}
#ifdef VEC3ISOG_TEST_DUAL
void xtpl_stage1681_trace(const fp4_52 *P,
                          const fp4_52 *C24_A24plus,
                          fp4_52 *t1_after_hadamard,
                          fp4_52 *t1_after_addsub,
                          fp4_52 *t2_after_sqr,
                          fp4_52 *t4_pre_mul,
                          fp4_52 *t4_post_mul,
                          fp4_52 *t1_after_mix4,
                          fp4_52 *t2_after_mix4,
                          fp4_52 *t1_after_mul2,
                          fp4_52 *t2_after_add,
                          fp4_52 *t3_after_mix5,
                          fp4_52 *t2_after_mix5,
                          fp4_52 *t4_after_addsub2,
                          fp4_52 *t5_after_mix6,
                          fp4_52 *t2_after_mix6,
                          fp4_52 *t5_after_mul_last,
                          fp4_52 *t3_after_align,
                          fp4_52 *t5_after_sub)
{
  fp4_52 t1, t2, t3, t4, t5;

  mp2_hadamard_2x2x2w(&t1, P);
  *t1_after_hadamard = t1;
  fp2_sqr_2x2x2w(&t2, &t1);
  *t2_after_sqr = t2;
  fp2mix3_2x2x2w(&t1, &t3, P, &t2);
  fp2addsub_2x2x2w(&t1, &t3, &t1);
  *t1_after_addsub = t1;
  vec_blend_4x2w(&t3, &t2, &t1, 0x0F);
  fp4_add_lazy2p_local(&t3, &t3, &t3);
  fp2mix1_2x2x2w(&t4, &t1, &t2);

  *t4_pre_mul = t4;
  fp2_mul_2x2x2w(&t4, C24_A24plus, &t4);
  *t4_post_mul = t4;
  fp2mix4_2x2x2w(&t1, &t2, &t4, &t2, &t1);
  *t1_after_mix4 = t1;
  *t2_after_mix4 = t2;
  fp2_mul_2x2x2w(&t1, &t1, &t2);
  *t1_after_mul2 = t1;
  vec_blend_4x2w(&t2, &t3, &t1, 0x0F);
  fp4_add_lazy2p_local(&t2, &t2, &t3);
  *t2_after_add = t2;
  fp2mix5_2x2x2w(&t3, &t2, &t4, &t2);
  *t3_after_mix5 = t3;
  *t2_after_mix5 = t2;
  mp2_addsub_2x2x2w(&t4, &t3, &t2);
  *t4_after_addsub2 = t4;
  fp2mix6_2x2x2w(&t5, &t2, &t4, &t1);
  *t5_after_mix6 = t5;
  *t2_after_mix6 = t2;
  fp2_mul_2x2x2w(&t5, &t5, &t2);
  *t5_after_mul_last = t5;
  fp2align_2x2x2w(&t3, &t1);
  *t3_after_align = t3;
  mp_sub_p2_4x2w((__m512i *)&t5, (const __m512i *)&t3, (const __m512i *)&t5);
  *t5_after_sub = t5;
}
#endif
void xTPLe(fp4_52 *vP, ec_point_52t *Q, const fp4_52 *C24_A24plus, const int e)
{
  int i;
#if VEC3ISOG_PROFILE
  vec3isog_profile_register_once();
  vec3isog_profile_xtple_calls++;
  vec3isog_profile_xtpl_iterations += (uint64_t)e;
  VEC3ISOG_PROFILE_BEGIN(vec3isog_xtple_last);
#endif

  for (i = 0; i < e; i++) {
    xTPL_1x2x2x2w(vP, vP, C24_A24plus);
  }
#if VEC3ISOG_PROFILE
  {
    uint64_t vec3isog_profile_now = (uint64_t)cpucycles();
    vec3isog_profile_xtple_tripling += vec3isog_profile_now - vec3isog_xtple_last;
    vec3isog_xtple_last = vec3isog_profile_now;
  }
#endif

  get_channel_4x2w(Q->X.re, vP, 4);
  get_channel_4x2w(Q->X.im, vP, 6);
  get_channel_4x2w(Q->Z.re, vP, 0);
  get_channel_4x2w(Q->Z.im, vP, 2);
#if VEC3ISOG_PROFILE
  vec3isog_profile_xtple_extract += (uint64_t)cpucycles() - vec3isog_xtple_last;
#endif
}

typedef struct eval_3isog_coeff_words_t {
  fp52_t cf00, cf01, cf10, cf11;
} eval_3isog_coeff_words_t;

static void
eval_3isog_pack_coeff4_poke(vfp2_t *coeff4,
                            const eval_3isog_coeff_words_t *words)
{
  for (int i = 0; i < FP52_LIMBS; i++) {
    coeff4->re.limb[i] = _SET(words->cf00[i], words->cf10[i],
                              words->cf00[i], words->cf10[i],
                              words->cf00[i], words->cf10[i],
                              words->cf00[i], words->cf10[i]);
    coeff4->im.limb[i] = _SET(words->cf01[i], words->cf11[i],
                              words->cf01[i], words->cf11[i],
                              words->cf01[i], words->cf11[i],
                              words->cf01[i], words->cf11[i]);
  }
}

void eval_3_isog_1x2x2x2w(fp4_52 *Q, const fp4_52 *coeff0_1)
{
  vfp2_t P, coeff4;
  eval_3isog_coeff_words_t coeff_words;
  fp52_t x_re, x_im, z_re, z_im;

  get_channel_4x2w(x_re, Q, 4);
  get_channel_4x2w(x_im, Q, 6);
  get_channel_4x2w(z_re, Q, 0);
  get_channel_4x2w(z_im, Q, 2);
  get_channel_4x2w(coeff_words.cf00, coeff0_1, 4);
  get_channel_4x2w(coeff_words.cf01, coeff0_1, 6);
  get_channel_4x2w(coeff_words.cf10, coeff0_1, 0);
  get_channel_4x2w(coeff_words.cf11, coeff0_1, 2);
  eval_3isog_pack_coeff4_poke(&coeff4, &coeff_words);

  for (int i = 0; i < FP52_LIMBS; i++) {
    P.re.limb[i] = _SET(x_re[i], z_re[i], 0, 0, 0, 0, 0, 0);
    P.im.limb[i] = _SET(x_im[i], z_im[i], 0, 0, 0, 0, 0, 0);
  }

  eval_3_isog_4x2x1x1w(&P, &coeff4);

  get_channel_8x1w(x_re, &P.re, 7);
  get_channel_8x1w(x_im, &P.im, 7);
  get_channel_8x1w(z_re, &P.re, 6);
  get_channel_8x1w(z_im, &P.im, 6);

  for (int i = 0; i < 5; i++) {
    Q->zmm[i] = _SET((i + 5 < FP52_LIMBS ? x_im[i + 5] : 0), x_im[i],
                     (i + 5 < FP52_LIMBS ? x_re[i + 5] : 0), x_re[i],
                     (i + 5 < FP52_LIMBS ? z_im[i + 5] : 0), z_im[i],
                     (i + 5 < FP52_LIMBS ? z_re[i + 5] : 0), z_re[i]);
  }
}

void eval_3_isog_2x2x2x1w(fp8_52 *Q, const fp8_52 *coeff0_1)
{
  vfp2_t P, coeff4;
  eval_3isog_coeff_words_t coeff_words;
  fp52_t x0_re, x0_im, z0_re, z0_im;
  fp52_t x1_re, x1_im, z1_re, z1_im;

  get_channel_8x1w(x0_re, Q, 6);
  get_channel_8x1w(x0_im, Q, 7);
  get_channel_8x1w(z0_re, Q, 4);
  get_channel_8x1w(z0_im, Q, 5);
  get_channel_8x1w(x1_re, Q, 2);
  get_channel_8x1w(x1_im, Q, 3);
  get_channel_8x1w(z1_re, Q, 0);
  get_channel_8x1w(z1_im, Q, 1);
  get_channel_8x1w(coeff_words.cf00, coeff0_1, 6);
  get_channel_8x1w(coeff_words.cf01, coeff0_1, 7);
  get_channel_8x1w(coeff_words.cf10, coeff0_1, 4);
  get_channel_8x1w(coeff_words.cf11, coeff0_1, 5);
  eval_3isog_pack_coeff4_poke(&coeff4, &coeff_words);

  for (int i = 0; i < FP52_LIMBS; i++) {
    P.re.limb[i] = _SET(x0_re[i], z0_re[i], x1_re[i], z1_re[i],
                        0, 0, 0, 0);
    P.im.limb[i] = _SET(x0_im[i], z0_im[i], x1_im[i], z1_im[i],
                        0, 0, 0, 0);
  }

  eval_3_isog_4x2x1x1w(&P, &coeff4);

  get_channel_8x1w(x0_re, &P.re, 7);
  get_channel_8x1w(x0_im, &P.im, 7);
  get_channel_8x1w(z0_re, &P.re, 6);
  get_channel_8x1w(z0_im, &P.im, 6);
  get_channel_8x1w(x1_re, &P.re, 5);
  get_channel_8x1w(x1_im, &P.im, 5);
  get_channel_8x1w(z1_re, &P.re, 4);
  get_channel_8x1w(z1_im, &P.im, 4);

  for (int i = 0; i < FP52_LIMBS; i++) {
    Q->limb[i] = _SET(x0_im[i], x0_re[i], z0_im[i], z0_re[i],
                      x1_im[i], x1_re[i], z1_im[i], z1_re[i]);
  }
}

void eval_3_isog_4x2x1x1w(vfp2_t *Q, const vfp2_t *coeff0_1)
{
  vfp2_t t1;

  // Layout: Q = X | Z | X | Z, coeff0_1 = coeff0 | coeff1 repeated.
  mp2_hadamard_8x1x1w(&t1, Q);
  fp2_mul_8x1x1w(&t1, coeff0_1, &t1);
  mp2_hadamard_8x1x1w(&t1, &t1);
  fp2_sqr_8x1x1w(&t1, &t1);
  fp2_mul_8x1x1w(Q, &t1, Q);
}

void eval_3_isog_8x1x1x1w(vpoint_proj_t *Q, const vfp2_t *coeff)
{
  vfp2_t t0, t1, t2, t3;

  // Linear forms.
  fp2_add_8x1x1w_raw(&t0, &Q->X, &Q->Z);   // t0 = X+Z [4p], consumed by mul
  fp2_sub_8x1x1w_add2p(&t1, &Q->X, &Q->Z); // t1 = X-Z [4p], consumed by mul

  // Apply isogeny coefficients.
  fp2_mul_8x1x1w(&t0, &coeff[0], &t0);     // t0 = coeff0*(X+Z)
  fp2_mul_8x1x1w(&t1, &coeff[1], &t1);     // t1 = coeff1*(X-Z)

  // Sum/difference, square, then multiply by the original projective coords.
  fp2_add_8x1x1w_raw(&t2, &t0, &t1);       // t2 = coeff0*(X+Z) + coeff1*(X-Z) [4p], consumed by sqr
  fp2_sub_8x1x1w_add2p(&t3, &t1, &t0);     // t3 = coeff1*(X-Z) - coeff0*(X+Z) [4p], consumed by sqr
  fp2_sqr_8x1x1w(&t2, &t2);                // t2 = [coeff0*(X+Z) + coeff1*(X-Z)]^2
  fp2_sqr_8x1x1w(&t3, &t3);                // t3 = [coeff1*(X-Z) - coeff0*(X+Z)]^2
  fp2_mul_8x1x1w(&Q->X, &Q->X, &t2);       // Xfinal = X*t2
  fp2_mul_8x1x1w(&Q->Z, &Q->Z, &t3);       // Zfinal = Z*t3
}

#ifdef VEC3ISOG_TEST_DUAL
void eval3isog_trace(const vpoint_proj_t *Q,
                     const vfp2_t *coeff,
                     vfp2_t *x_plus_z,
                     vfp2_t *x_minus_z,
                     vfp2_t *c0_x_plus_z,
                     vfp2_t *c1_x_minus_z,
                     vfp2_t *sum,
                     vfp2_t *diff,
                     vfp2_t *sum_sq,
                     vfp2_t *diff_sq,
                     vpoint_proj_t *out)
{
  vfp2_t t0, t1, t2, t3;

  fp2_add_8x1x1w_raw(&t0, &Q->X, &Q->Z);
  *x_plus_z = t0;
  fp2_sub_8x1x1w_add2p(&t1, &Q->X, &Q->Z);
  *x_minus_z = t1;
  fp2_mul_8x1x1w(&t0, &coeff[0], &t0);
  *c0_x_plus_z = t0;
  fp2_mul_8x1x1w(&t1, &coeff[1], &t1);
  *c1_x_minus_z = t1;
  fp2_add_8x1x1w_raw(&t2, &t0, &t1);
  *sum = t2;
  fp2_sub_8x1x1w_add2p(&t3, &t1, &t0);
  *diff = t3;
  fp2_sqr_8x1x1w(&t2, &t2);
  *sum_sq = t2;
  fp2_sqr_8x1x1w(&t3, &t3);
  *diff_sq = t3;
  fp2_mul_8x1x1w(&out->X, &Q->X, &t2);
  fp2_mul_8x1x1w(&out->Z, &Q->Z, &t3);
}
#endif

// 3e-isogeny computation
// Three-isogeny chain driver:
//   INPUT R has order 3^e on A24=(A+2C:4C); pts[0..eval_npts-1] are eval points.
//   Each row computes K_i = 3^(e-i-1)R_i, gets C24_A24plus/coeff1_0,
//   evaluates stack points plus pts in 8x/4x batches, and carries R_{i+1}.
//   OUTPUT updates pts in place and returns the final A24plus_new.

#if defined(POWER_OF_3)
#define VEC_3ISOG_STRATEGY_LEN (POWER_OF_3 - 1)
#ifdef STRATEGY3_VEC_AVAILABLE
#define VEC_3ISOG_STRATEGY STRATEGY3_VEC
#else
#define VEC_3ISOG_STRATEGY STRATEGY3
#endif
#ifdef STRATEGY3_VEC_STACK_BOUND
#define VEC_3ISOG_STRATEGY_STACK_BOUND STRATEGY3_VEC_STACK_BOUND
#else
#define VEC_3ISOG_STRATEGY_STACK_BOUND 16
#endif
#endif

static void
eval_3isog_unpack_coeff_words_poke(eval_3isog_coeff_words_t *words,
                                   const fp4_52 *coeff1_0)
{
  get_channel_4x2w(words->cf00, coeff1_0, 0);
  get_channel_4x2w(words->cf01, coeff1_0, 2);
  get_channel_4x2w(words->cf10, coeff1_0, 4);
  get_channel_4x2w(words->cf11, coeff1_0, 6);
}

static void
eval_3isog_pack_coeff8_poke(vfp2_t coeff8[2],
                            const eval_3isog_coeff_words_t *words)
{
  for (int i = 0; i < FP52_LIMBS; i++) {
    coeff8[0].re.limb[i] = VSET1(words->cf00[i]);
    coeff8[0].im.limb[i] = VSET1(words->cf01[i]);
    coeff8[1].re.limb[i] = VSET1(words->cf10[i]);
    coeff8[1].im.limb[i] = VSET1(words->cf11[i]);
  }
}

static void
eval_3isog_batch8_poke(ec_point_52t **targets, const vfp2_t coeff8[2])
{
  vpoint_proj_t P;

  for (int i = 0; i < FP52_LIMBS; i++) {
    P.X.re.limb[i] = _SET(targets[0]->X.re[i], targets[1]->X.re[i],
                          targets[2]->X.re[i], targets[3]->X.re[i],
                          targets[4]->X.re[i], targets[5]->X.re[i],
                          targets[6]->X.re[i], targets[7]->X.re[i]);
    P.X.im.limb[i] = _SET(targets[0]->X.im[i], targets[1]->X.im[i],
                          targets[2]->X.im[i], targets[3]->X.im[i],
                          targets[4]->X.im[i], targets[5]->X.im[i],
                          targets[6]->X.im[i], targets[7]->X.im[i]);
    P.Z.re.limb[i] = _SET(targets[0]->Z.re[i], targets[1]->Z.re[i],
                          targets[2]->Z.re[i], targets[3]->Z.re[i],
                          targets[4]->Z.re[i], targets[5]->Z.re[i],
                          targets[6]->Z.re[i], targets[7]->Z.re[i]);
    P.Z.im.limb[i] = _SET(targets[0]->Z.im[i], targets[1]->Z.im[i],
                          targets[2]->Z.im[i], targets[3]->Z.im[i],
                          targets[4]->Z.im[i], targets[5]->Z.im[i],
                          targets[6]->Z.im[i], targets[7]->Z.im[i]);
  }

  eval_3_isog_8x1x1x1w(&P, coeff8);

  for (int i = 0; i < 8; i++) {
    const int lane = 7 - i;
    get_channel_8x1w(targets[i]->X.re, &P.X.re, lane);
    get_channel_8x1w(targets[i]->X.im, &P.X.im, lane);
    get_channel_8x1w(targets[i]->Z.re, &P.Z.re, lane);
    get_channel_8x1w(targets[i]->Z.im, &P.Z.im, lane);
  }
}

static void
eval_3isog_batch4_poke(ec_point_52t **targets, const vfp2_t *coeff4)
{
  vfp2_t P;

  for (int i = 0; i < FP52_LIMBS; i++) {
    P.re.limb[i] = _SET(targets[0]->X.re[i], targets[0]->Z.re[i],
                        targets[1]->X.re[i], targets[1]->Z.re[i],
                        targets[2]->X.re[i], targets[2]->Z.re[i],
                        targets[3]->X.re[i], targets[3]->Z.re[i]);
    P.im.limb[i] = _SET(targets[0]->X.im[i], targets[0]->Z.im[i],
                        targets[1]->X.im[i], targets[1]->Z.im[i],
                        targets[2]->X.im[i], targets[2]->Z.im[i],
                        targets[3]->X.im[i], targets[3]->Z.im[i]);
  }

  eval_3_isog_4x2x1x1w(&P, coeff4);

  for (int i = 0; i < 4; i++) {
    const int x_lane = 7 - 2 * i;
    const int z_lane = x_lane - 1;
    get_channel_8x1w(targets[i]->X.re, &P.re, x_lane);
    get_channel_8x1w(targets[i]->X.im, &P.im, x_lane);
    get_channel_8x1w(targets[i]->Z.re, &P.re, z_lane);
    get_channel_8x1w(targets[i]->Z.im, &P.im, z_lane);
  }
}

static void
eval_3isog_batch2_poke(ec_point_52t **targets, const vfp2_t *coeff4)
{
  vfp2_t P;

  for (int i = 0; i < FP52_LIMBS; i++) {
    P.re.limb[i] = _SET(targets[0]->X.re[i], targets[0]->Z.re[i],
                        targets[1]->X.re[i], targets[1]->Z.re[i],
                        0, 0, 0, 0);
    P.im.limb[i] = _SET(targets[0]->X.im[i], targets[0]->Z.im[i],
                        targets[1]->X.im[i], targets[1]->Z.im[i],
                        0, 0, 0, 0);
  }

  eval_3_isog_4x2x1x1w(&P, coeff4);

  get_channel_8x1w(targets[0]->X.re, &P.re, 7);
  get_channel_8x1w(targets[0]->X.im, &P.im, 7);
  get_channel_8x1w(targets[0]->Z.re, &P.re, 6);
  get_channel_8x1w(targets[0]->Z.im, &P.im, 6);
  get_channel_8x1w(targets[1]->X.re, &P.re, 5);
  get_channel_8x1w(targets[1]->X.im, &P.im, 5);
  get_channel_8x1w(targets[1]->Z.re, &P.re, 4);
  get_channel_8x1w(targets[1]->Z.im, &P.im, 4);
}

static void
eval_3isog_batch1_poke(ec_point_52t *target, const vfp2_t *coeff4)
{
  vfp2_t P;

  for (int i = 0; i < FP52_LIMBS; i++) {
    P.re.limb[i] = _SET(target->X.re[i], target->Z.re[i], 0, 0, 0, 0, 0, 0);
    P.im.limb[i] = _SET(target->X.im[i], target->Z.im[i], 0, 0, 0, 0, 0, 0);
  }

  eval_3_isog_4x2x1x1w(&P, coeff4);

  get_channel_8x1w(target->X.re, &P.re, 7);
  get_channel_8x1w(target->X.im, &P.im, 7);
  get_channel_8x1w(target->Z.re, &P.re, 6);
  get_channel_8x1w(target->Z.im, &P.im, 6);
}

static void
eval_3isog_batch8_padded_poke(ec_point_52t **targets,
                              int count,
                              const vfp2_t coeff8[2])
{
  ec_point_52t dummy[8];
  ec_point_52t *batch[8];

  assert(count > 0);
  assert(count <= 8);

  for (int i = 0; i < count; i++) {
    batch[i] = targets[i];
  }
  for (int i = count; i < 8; i++) {
    dummy[i] = *targets[count - 1];
    batch[i] = &dummy[i];
  }

  eval_3isog_batch8_poke(batch, coeff8);
}

static void
eval_3isog_batch4_padded_poke(ec_point_52t **targets,
                              int count,
                              const vfp2_t *coeff4)
{
  ec_point_52t dummy[4];
  ec_point_52t *batch[4];

  assert(count > 0);
  assert(count <= 4);

  for (int i = 0; i < count; i++) {
    batch[i] = targets[i];
  }
  for (int i = count; i < 4; i++) {
    dummy[i] = *targets[count - 1];
    batch[i] = &dummy[i];
  }

  eval_3isog_batch4_poke(batch, coeff4);
}

static void
eval_3isog_parallel_poke(ec_point_52t *stack,
                         int nstack,
                         ec_point_52t *pts,
                         const fp4_52 *coeff1_0)
{
  eval_3isog_coeff_words_t coeff_words;
  vfp2_t coeff8[2], coeff4;
  ec_point_52t *targets[POWER_OF_3 + 6];
  int batch8_count;
  int use4;
  int use2;
  int use1;
  int use4_coeff;
  int remaining;
  int total = 0;
  int offset = 0;
#if VEC3ISOG_PROFILE
  uint64_t coeff_start;
  uint64_t eval_start;
  uint64_t eval_end;
#endif

  assert(nstack >= 0);

  // Stack points first, followed by the six protocol image points.
  for (int i = 0; i < nstack; i++) {
    targets[total++] = &stack[i];
  }
  for (int i = 0; i < 6; i++) {
    targets[total++] = &pts[i];
  }

  batch8_count = total / 8;
  remaining = total - 8 * batch8_count;
  use4 = remaining >= 4;
  if (use4) {
    remaining -= 4;
  }
  use2 = remaining >= 2;
  if (use2) {
    remaining -= 2;
  }
  use1 = remaining == 1;
  use4_coeff = use4 || use2 || use1;

#if VEC3ISOG_PROFILE
  coeff_start = (uint64_t)cpucycles();
#endif

  // Broadcast coefficients once in each layout needed by the selected batches.
  eval_3isog_unpack_coeff_words_poke(&coeff_words, coeff1_0);
  if (batch8_count > 0) {
    eval_3isog_pack_coeff8_poke(coeff8, &coeff_words);
  }
  if (use4_coeff) {
    eval_3isog_pack_coeff4_poke(&coeff4, &coeff_words);
  }
#if VEC3ISOG_PROFILE
  eval_start = (uint64_t)cpucycles();
  vec3isog_profile_totals[VEC3ISOG_PROF_COEFF_BROADCAST] += eval_start - coeff_start;
  vec3isog_profile_eval_targets += (uint64_t)total;
  vec3isog_profile_eval_batch8 += (uint64_t)batch8_count;
  vec3isog_profile_eval_batch4 += (uint64_t)use4;
  vec3isog_profile_eval_batch2 += (uint64_t)use2;
  vec3isog_profile_eval_batch1 += (uint64_t)use1;
  vec3isog_profile_coeff_layout8 += (uint64_t)(batch8_count > 0);
  vec3isog_profile_coeff_layout4 += (uint64_t)use4_coeff;
#endif

  // Consume targets in descending vector width: 8, then 4, then 2, then 1.
  for (int i = 0; i < batch8_count; i++) {
    eval_3isog_batch8_poke(&targets[offset], coeff8);
    offset += 8;
  }
  if (use4) {
    eval_3isog_batch4_poke(&targets[offset], &coeff4);
    offset += 4;
  }
  if (use2) {
    eval_3isog_batch2_poke(&targets[offset], &coeff4);
    offset += 2;
  }
  if (use1) {
    eval_3isog_batch1_poke(targets[offset], &coeff4);
  }
#if VEC3ISOG_PROFILE
  eval_end = (uint64_t)cpucycles();
  vec3isog_profile_totals[VEC3ISOG_PROF_EVAL_IMAGE] += eval_end - eval_start;
#endif
}

static void
eval_3isog_parallel_poke_highpar(ec_point_52t *stack,
                                 int nstack,
                                 ec_point_52t *pts,
                                 unsigned short eval_npts,
                                 const fp4_52 *coeff1_0)
{
  eval_3isog_coeff_words_t coeff_words;
  vfp2_t coeff8[2], coeff4;
  ec_point_52t *targets[POWER_OF_3 + 6];
  int batch8_count;
  int use8_tail;
  int use4_tail;
  int remaining;
  int total = 0;
  int offset = 0;
#if VEC3ISOG_PROFILE
  uint64_t coeff_start;
  uint64_t eval_start;
  uint64_t eval_end;
#endif

  assert(nstack >= 0);
  assert(eval_npts <= 6);

  for (int i = 0; i < nstack; i++) {
    targets[total++] = &stack[i];
  }
  for (unsigned short i = 0; i < eval_npts; i++) {
    targets[total++] = &pts[i];
  }

  batch8_count = total / 8;
  remaining = total - 8 * batch8_count;
  use8_tail = remaining > 4;
  use4_tail = remaining > 0 && remaining <= 4;

#if VEC3ISOG_PROFILE
  coeff_start = (uint64_t)cpucycles();
#endif

  eval_3isog_unpack_coeff_words_poke(&coeff_words, coeff1_0);
  if (batch8_count > 0 || use8_tail) {
    eval_3isog_pack_coeff8_poke(coeff8, &coeff_words);
  }
  if (use4_tail) {
    eval_3isog_pack_coeff4_poke(&coeff4, &coeff_words);
  }
#if VEC3ISOG_PROFILE
  eval_start = (uint64_t)cpucycles();
  vec3isog_profile_totals[VEC3ISOG_PROF_COEFF_BROADCAST] += eval_start - coeff_start;
  vec3isog_profile_eval_targets += (uint64_t)total;
  vec3isog_profile_eval_batch8 += (uint64_t)(batch8_count + use8_tail);
  vec3isog_profile_eval_batch4 += (uint64_t)use4_tail;
  vec3isog_profile_coeff_layout8 += (uint64_t)(batch8_count > 0 || use8_tail);
  vec3isog_profile_coeff_layout4 += (uint64_t)use4_tail;
#endif

  for (int i = 0; i < batch8_count; i++) {
    eval_3isog_batch8_poke(&targets[offset], coeff8);
    offset += 8;
  }
  if (use8_tail) {
    eval_3isog_batch8_padded_poke(&targets[offset], remaining, coeff8);
  } else if (use4_tail) {
    eval_3isog_batch4_padded_poke(&targets[offset], remaining, &coeff4);
  }
#if VEC3ISOG_PROFILE
  eval_end = (uint64_t)cpucycles();
  vec3isog_profile_totals[VEC3ISOG_PROF_EVAL_IMAGE] += eval_end - eval_start;
#endif
}

// Package strategy rows from MSB to LSB.
void vec_3isog(ec_point_52t *R, ec_point_52t *A24, ec_point_52t *pts, uint8_t e)
{
  fp4_52 vR, C24_A24plus, coeff1_0;
  int i;
  ec_point_52t R_tmp;
  vfp2_t coeff[2];
  vpoint_proj_t P;
  fp52_t cf00, cf01, cf10, cf11;
#if VEC3ISOG_PROFILE
  vec3isog_profile_register_once();
  vec3isog_profile_calls++;
  vec3isog_profile_chain_length += (uint64_t)e;
  vec3isog_profile_rows += (uint64_t)e;
  VEC3ISOG_PROFILE_BEGIN(vec3isog_last);
#endif

  // Pack A24 = (A24plus : C24) into the 1x2x2x2 field layout.
  for (i = 0; i < 5; i++) {
    C24_A24plus.zmm[i] = _SET(
      (i + 5 < FP52_LIMBS ? A24->Z.im[i + 5] : 0), A24->Z.im[i],
      (i + 5 < FP52_LIMBS ? A24->Z.re[i + 5] : 0), A24->Z.re[i],
      (i + 5 < FP52_LIMBS ? A24->X.im[i + 5] : 0), A24->X.im[i],
      (i + 5 < FP52_LIMBS ? A24->X.re[i + 5] : 0), A24->X.re[i]);
  }

  // Pack six image points plus the live kernel point R into one 8-way point.
  for (i = 0; i < FP52_LIMBS; i++) {
    P.X.re.limb[i] = _SET(pts[0].X.re[i], pts[1].X.re[i],
                          pts[2].X.re[i], pts[3].X.re[i],
                          pts[4].X.re[i], pts[5].X.re[i],
                          R->X.re[i], 0);
    P.X.im.limb[i] = _SET(pts[0].X.im[i], pts[1].X.im[i],
                          pts[2].X.im[i], pts[3].X.im[i],
                          pts[4].X.im[i], pts[5].X.im[i],
                          R->X.im[i], 0);
    P.Z.re.limb[i] = _SET(pts[0].Z.re[i], pts[1].Z.re[i],
                          pts[2].Z.re[i], pts[3].Z.re[i],
                          pts[4].Z.re[i], pts[5].Z.re[i],
                          R->Z.re[i], 0);
    P.Z.im.limb[i] = _SET(pts[0].Z.im[i], pts[1].Z.im[i],
                          pts[2].Z.im[i], pts[3].Z.im[i],
                          pts[4].Z.im[i], pts[5].Z.im[i],
                          R->Z.im[i], 0);
  }
  VEC3ISOG_PROFILE_MARK(VEC3ISOG_PROF_SETUP, vec3isog_last);

  for (int row = 0; row < e; row++) {
    // Repack the current kernel point in the layout expected by xTPLe/get_3_isog.
    for (i = 0; i < 5; i++) {
      vR.zmm[i] = _SET(
        (i + 5 < FP52_LIMBS ? R->X.im[i + 5] : 0), R->X.im[i],
        (i + 5 < FP52_LIMBS ? R->X.re[i + 5] : 0), R->X.re[i],
        (i + 5 < FP52_LIMBS ? R->Z.im[i + 5] : 0), R->Z.im[i],
        (i + 5 < FP52_LIMBS ? R->Z.re[i + 5] : 0), R->Z.re[i]);
    }
    VEC3ISOG_PROFILE_MARK(VEC3ISOG_PROF_ROW_PACK_KERNEL, vec3isog_last);

    // Move to the row kernel, then derive the 3-isogeny coefficients.
    xTPLe(&vR, &R_tmp, &C24_A24plus, e - row - 1);
    VEC3ISOG_PROFILE_MARK(VEC3ISOG_PROF_XTPLE, vec3isog_last);
    get_3_isog_1x2x2x2w(&vR, &C24_A24plus, &coeff1_0);
    VEC3ISOG_PROFILE_MARK(VEC3ISOG_PROF_GET3ISOG, vec3isog_last);

    // Broadcast coeff0/coeff1 into the 8x1x1x1 evaluation layout.
    get_channel_4x2w(cf00, &coeff1_0, 0);
    get_channel_4x2w(cf01, &coeff1_0, 2);
    get_channel_4x2w(cf10, &coeff1_0, 4);
    get_channel_4x2w(cf11, &coeff1_0, 6);

    for (i = 0; i < FP52_LIMBS; i++) {
      coeff[0].re.limb[i] = VSET1(cf00[i]);
      coeff[0].im.limb[i] = VSET1(cf01[i]);
      coeff[1].re.limb[i] = VSET1(cf10[i]);
      coeff[1].im.limb[i] = VSET1(cf11[i]);
    }
    VEC3ISOG_PROFILE_MARK(VEC3ISOG_PROF_COEFF_BROADCAST, vec3isog_last);

    // Evaluate all packed image points and the live R point.
    eval_3_isog_8x1x1x1w(&P, coeff);
    VEC3ISOG_PROFILE_MARK(VEC3ISOG_PROF_EVAL_IMAGE, vec3isog_last);

    // Lane 1 holds the image of the live R point for the next row.
    get_channel_8x1w(R->X.re, &P.X.re, 1);
    get_channel_8x1w(R->X.im, &P.X.im, 1);
    get_channel_8x1w(R->Z.re, &P.Z.re, 1);
    get_channel_8x1w(R->Z.im, &P.Z.im, 1);
    ec_point_52_normalize_boundary(R);
    VEC3ISOG_PROFILE_MARK(VEC3ISOG_PROF_ROW_EXTRACT_R, vec3isog_last);
  }

  // Unpack the six final image points from lanes 7..2.
  get_channel_8x1w(pts[0].X.re, &P.X.re, 7);
  get_channel_8x1w(pts[0].X.im, &P.X.im, 7);
  get_channel_8x1w(pts[0].Z.re, &P.Z.re, 7);
  get_channel_8x1w(pts[0].Z.im, &P.Z.im, 7);
  get_channel_8x1w(pts[1].X.re, &P.X.re, 6);
  get_channel_8x1w(pts[1].X.im, &P.X.im, 6);
  get_channel_8x1w(pts[1].Z.re, &P.Z.re, 6);
  get_channel_8x1w(pts[1].Z.im, &P.Z.im, 6);
  get_channel_8x1w(pts[2].X.re, &P.X.re, 5);
  get_channel_8x1w(pts[2].X.im, &P.X.im, 5);
  get_channel_8x1w(pts[2].Z.re, &P.Z.re, 5);
  get_channel_8x1w(pts[2].Z.im, &P.Z.im, 5);
  get_channel_8x1w(pts[3].X.re, &P.X.re, 4);
  get_channel_8x1w(pts[3].X.im, &P.X.im, 4);
  get_channel_8x1w(pts[3].Z.re, &P.Z.re, 4);
  get_channel_8x1w(pts[3].Z.im, &P.Z.im, 4);
  get_channel_8x1w(pts[4].X.re, &P.X.re, 3);
  get_channel_8x1w(pts[4].X.im, &P.X.im, 3);
  get_channel_8x1w(pts[4].Z.re, &P.Z.re, 3);
  get_channel_8x1w(pts[4].Z.im, &P.Z.im, 3);
  get_channel_8x1w(pts[5].X.re, &P.X.re, 2);
  get_channel_8x1w(pts[5].X.im, &P.X.im, 2);
  get_channel_8x1w(pts[5].Z.re, &P.Z.re, 2);
  get_channel_8x1w(pts[5].Z.im, &P.Z.im, 2);

  // Unpack the final codomain.
  get_channel_4x2w(A24->X.re, &C24_A24plus, 0);
  get_channel_4x2w(A24->X.im, &C24_A24plus, 2);
  get_channel_4x2w(A24->Z.re, &C24_A24plus, 4);
  get_channel_4x2w(A24->Z.im, &C24_A24plus, 6);
  VEC3ISOG_PROFILE_MARK(VEC3ISOG_PROF_FINAL_EXTRACT, vec3isog_last);
}

void vec_3isog_strategy(ec_point_52t *R, ec_point_52t *A24, ec_point_52t *pts, unsigned short eval_npts, uint8_t e)
{
  fp4_52 vR, C24_A24plus, coeff1_0;
  int index = 0;
  int npts = 0;
  int ii = 0;
  assert(eval_npts <= 6);
#if defined(POWER_OF_3)
  if (e != POWER_OF_3) {
    assert(eval_npts == 6);
    vec_3isog(R, A24, pts, e);
    return;
  }

  ec_point_52t stack[VEC_3ISOG_STRATEGY_STACK_BOUND];
  int stack_index[VEC_3ISOG_STRATEGY_STACK_BOUND];
#if VEC3ISOG_PROFILE
  vec3isog_profile_register_once();
  vec3isog_profile_calls++;
  vec3isog_profile_chain_length += (uint64_t)e;
  vec3isog_profile_rows += (uint64_t)e;
  VEC3ISOG_PROFILE_BEGIN(vec3isog_last);
#endif

  // Pack the starting codomain once; get_3_isog updates it in place each row.
  for (int i = 0; i < 5; i++) {
    C24_A24plus.zmm[i] = _SET(
      (i + 5 < FP52_LIMBS ? A24->Z.im[i + 5] : 0), A24->Z.im[i],
      (i + 5 < FP52_LIMBS ? A24->Z.re[i + 5] : 0), A24->Z.re[i],
      (i + 5 < FP52_LIMBS ? A24->X.im[i + 5] : 0), A24->X.im[i],
      (i + 5 < FP52_LIMBS ? A24->X.re[i + 5] : 0), A24->X.re[i]);
  }
  VEC3ISOG_PROFILE_MARK(VEC3ISOG_PROF_SETUP, vec3isog_last);

  for (int row = 1; row < e; row++) {
    const int target = e - row;

    // Current kernel point in 1x2x2x2 layout.
    for (int i = 0; i < 5; i++) {
      vR.zmm[i] = _SET(
        (i + 5 < FP52_LIMBS ? R->X.im[i + 5] : 0), R->X.im[i],
        (i + 5 < FP52_LIMBS ? R->X.re[i + 5] : 0), R->X.re[i],
        (i + 5 < FP52_LIMBS ? R->Z.im[i + 5] : 0), R->Z.im[i],
        (i + 5 < FP52_LIMBS ? R->Z.re[i + 5] : 0), R->Z.re[i]);
    }
    VEC3ISOG_PROFILE_MARK(VEC3ISOG_PROF_ROW_PACK_KERNEL, vec3isog_last);

    // Strategy walk: push intermediate R values, then advance by m triplings.
    while (index < target) {
      assert(npts < VEC_3ISOG_STRATEGY_STACK_BOUND);
      assert(ii < VEC_3ISOG_STRATEGY_LEN);
      stack[npts] = *R;
      stack_index[npts] = index;
      npts++;
      const uint8_t m = (uint8_t)VEC_3ISOG_STRATEGY[ii++];
      assert(m != 0);
      assert(index + (int)m <= target);
      xTPLe(&vR, R, &C24_A24plus, m);
      index += (int)m;
    }
    VEC3ISOG_PROFILE_MARK(VEC3ISOG_PROF_XTPLE, vec3isog_last);

    assert(npts > 0);
    get_3_isog_1x2x2x2w(&vR, &C24_A24plus, &coeff1_0);
    VEC3ISOG_PROFILE_MARK(VEC3ISOG_PROF_GET3ISOG, vec3isog_last);

    // Evaluate stacked kernel points and image points with the new isogeny.
    eval_3isog_parallel_poke_highpar(stack, npts, pts, eval_npts, &coeff1_0);
#if VEC3ISOG_PROFILE
    vec3isog_last = (uint64_t)cpucycles();
#endif

    // Pop the previous R for the next row.
    *R = stack[npts - 1];
    ec_point_52_normalize_boundary(R);
    index = stack_index[npts - 1];
    npts--;
    VEC3ISOG_PROFILE_MARK(VEC3ISOG_PROF_ROW_EXTRACT_R, vec3isog_last);
  }

  for (int i = 0; i < 5; i++) {
    vR.zmm[i] = _SET(
      (i + 5 < FP52_LIMBS ? R->X.im[i + 5] : 0), R->X.im[i],
      (i + 5 < FP52_LIMBS ? R->X.re[i + 5] : 0), R->X.re[i],
      (i + 5 < FP52_LIMBS ? R->Z.im[i + 5] : 0), R->Z.im[i],
      (i + 5 < FP52_LIMBS ? R->Z.re[i + 5] : 0), R->Z.re[i]);
  }
  VEC3ISOG_PROFILE_MARK(VEC3ISOG_PROF_ROW_PACK_KERNEL, vec3isog_last);

  get_3_isog_1x2x2x2w(&vR, &C24_A24plus, &coeff1_0);
  VEC3ISOG_PROFILE_MARK(VEC3ISOG_PROF_GET3ISOG, vec3isog_last);

  // Final row: only the public image points remain.
  eval_3isog_parallel_poke_highpar(NULL, 0, pts, eval_npts, &coeff1_0);
#if VEC3ISOG_PROFILE
  vec3isog_last = (uint64_t)cpucycles();
#endif

  get_channel_4x2w(A24->X.re, &C24_A24plus, 0);
  get_channel_4x2w(A24->X.im, &C24_A24plus, 2);
  get_channel_4x2w(A24->Z.re, &C24_A24plus, 4);
  get_channel_4x2w(A24->Z.im, &C24_A24plus, 6);
  VEC3ISOG_PROFILE_MARK(VEC3ISOG_PROF_FINAL_EXTRACT, vec3isog_last);

#else
  assert(eval_npts == 6);
  vec_3isog(R, A24, pts, e);
#endif
}
