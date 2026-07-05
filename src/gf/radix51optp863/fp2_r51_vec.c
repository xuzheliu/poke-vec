#include "fp2_r51_vec.h"
#include "fp2.h"

#include <string.h>

static void
fp2_51_binary_bridge(fp2_51t *r, const fp2_51t *a, const fp2_51t *b,
                     void (*op)(fp2_t *, const fp2_t *, const fp2_t *))
{
    fp2_t aa, bb, rr;

    fp2_51to64(&aa, a);
    fp2_51to64(&bb, b);
    op(&rr, &aa, &bb);
    fp2_64to51(r, &rr);
}

static void
fp2_51_square_bridge(fp2_51t *r, const fp2_51t *a)
{
    fp2_t aa, rr;

    fp2_51to64(&aa, a);
    fp2_sqr(&rr, &aa);
    fp2_64to51(r, &rr);
}

static void
vfp2_unpack_physical(fp2_51t out[8], const vfp2_51 *in)
{
    fp51_t re[8], im[8];

    fp8_51_unpack(re, &in->re);
    fp8_51_unpack(im, &in->im);
    for (int lane = 0; lane < 8; lane++) {
        memcpy(out[lane].re, re[lane], sizeof(fp51_t));
        memcpy(out[lane].im, im[lane], sizeof(fp51_t));
    }
}

static void
vfp2_pack_physical(vfp2_51 *out, const fp2_51t in[8])
{
    fp51_t re[8], im[8];

    for (int lane = 0; lane < 8; lane++) {
        memcpy(re[lane], in[lane].re, sizeof(fp51_t));
        memcpy(im[lane], in[lane].im, sizeof(fp51_t));
    }
    fp8_51_pack(&out->re, re);
    fp8_51_pack(&out->im, im);
}

static void
fp2_vec8_binary(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b,
                void (*op)(fp2_t *, const fp2_t *, const fp2_t *))
{
    fp2_51t aa[8], bb[8], rr[8];

    vfp2_unpack_physical(aa, a);
    vfp2_unpack_physical(bb, b);
    for (int lane = 0; lane < 8; lane++) {
        fp2_51_binary_bridge(&rr[lane], &aa[lane], &bb[lane], op);
    }
    vfp2_pack_physical(r, rr);
}

static void
fp2_vec8_sqr(vfp2_51 *r, const vfp2_51 *a)
{
    fp2_51t aa[8], rr[8];

    vfp2_unpack_physical(aa, a);
    for (int lane = 0; lane < 8; lane++) {
        fp2_51_square_bridge(&rr[lane], &aa[lane]);
    }
    vfp2_pack_physical(r, rr);
}

void fp2_51_add8x1x1(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b) { fp2_vec8_binary(r, a, b, fp2_add); }
void fp2_51_sub8x1x1(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b) { fp2_vec8_binary(r, a, b, fp2_sub); }
void fp2_51_mul8x1x1(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b) { fp2_vec8_binary(r, a, b, fp2_mul); }
void fp2_51_mul8x1x1_2rdc(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b) { fp2_51_mul8x1x1(r, a, b); }
void fp2_51_sqr8x1x1(vfp2_51 *r, const vfp2_51 *a) { fp2_vec8_sqr(r, a); }
void fp2_51_add8x1x1_raw(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b) { fp2_51_add8x1x1(r, a, b); }
void fp2_51_sub8x1x1_add2p(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b) { fp2_51_sub8x1x1(r, a, b); }
void fp2_51_sub8x1x1_add4p(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b) { fp2_51_sub8x1x1(r, a, b); }

static int
slot4_re_lane(int slot)
{
    return 6 - 2 * slot;
}

static int
slot4_im_lane(int slot)
{
    return 7 - 2 * slot;
}

static void
fp8_unpack_4x2(fp2_51t out[4], const fp8_51 *in)
{
    fp51_t lanes[8];

    fp8_51_unpack(lanes, in);
    for (int slot = 0; slot < 4; slot++) {
        memcpy(out[slot].re, lanes[slot4_re_lane(slot)], sizeof(fp51_t));
        memcpy(out[slot].im, lanes[slot4_im_lane(slot)], sizeof(fp51_t));
    }
}

static void
fp8_pack_4x2(fp8_51 *out, const fp2_51t in[4])
{
    fp51_t lanes[8] = { 0 };

    for (int slot = 0; slot < 4; slot++) {
        memcpy(lanes[slot4_re_lane(slot)], in[slot].re, sizeof(fp51_t));
        memcpy(lanes[slot4_im_lane(slot)], in[slot].im, sizeof(fp51_t));
    }
    fp8_51_pack(out, lanes);
}

static void
fp2_vec4_binary(fp8_51 *r, const fp8_51 *a, const fp8_51 *b,
                void (*op)(fp2_t *, const fp2_t *, const fp2_t *))
{
    fp2_51t aa[4], bb[4], rr[4];

    fp8_unpack_4x2(aa, a);
    fp8_unpack_4x2(bb, b);
    for (int slot = 0; slot < 4; slot++) {
        fp2_51_binary_bridge(&rr[slot], &aa[slot], &bb[slot], op);
    }
    fp8_pack_4x2(r, rr);
}

static void
fp2_vec4_sqr(fp8_51 *r, const fp8_51 *a)
{
    fp2_51t aa[4], rr[4];

    fp8_unpack_4x2(aa, a);
    for (int slot = 0; slot < 4; slot++) {
        fp2_51_square_bridge(&rr[slot], &aa[slot]);
    }
    fp8_pack_4x2(r, rr);
}

void fp2_51_add4x2x1(fp8_51 *r, const fp8_51 *a, const fp8_51 *b) { fp2_vec4_binary(r, a, b, fp2_add); }
void fp2_51_sub4x2x1(fp8_51 *r, const fp8_51 *a, const fp8_51 *b) { fp2_vec4_binary(r, a, b, fp2_sub); }
void fp2_51_mul4x2x1(fp8_51 *r, const fp8_51 *a, const fp8_51 *b) { fp2_vec4_binary(r, a, b, fp2_mul); }
void fp2_51_mul4x2x1_1rdc(fp8_51 *r, const fp8_51 *a, const fp8_51 *b) { fp2_51_mul4x2x1(r, a, b); }
void fp2_51_sqr4x2x1(fp8_51 *r, const fp8_51 *a) { fp2_vec4_sqr(r, a); }
void fp2_51_add4x2x1_raw(fp8_51 *r, const fp8_51 *a, const fp8_51 *b) { fp2_51_add4x2x1(r, a, b); }
void fp2_51_sub4x2x1_add2p(fp8_51 *r, const fp8_51 *a, const fp8_51 *b) { fp2_51_sub4x2x1(r, a, b); }
void fp2_51_sub4x2x1_add4p(fp8_51 *r, const fp8_51 *a, const fp8_51 *b) { fp2_51_sub4x2x1(r, a, b); }

static void
fp8_unpack_2x4(fp2_51t out[2], const fp8_51 *in)
{
    fp51_t lanes[8];

    fp8_51_unpack(lanes, in);
    memcpy(out[0].re, lanes[0], sizeof(fp51_t));
    memcpy(out[0].im, lanes[2], sizeof(fp51_t));
    memcpy(out[1].re, lanes[4], sizeof(fp51_t));
    memcpy(out[1].im, lanes[6], sizeof(fp51_t));
}

static void
fp8_pack_2x4(fp8_51 *out, const fp2_51t in[2])
{
    fp51_t lanes[8] = { 0 };

    memcpy(lanes[0], in[0].re, sizeof(fp51_t));
    memcpy(lanes[2], in[0].im, sizeof(fp51_t));
    memcpy(lanes[4], in[1].re, sizeof(fp51_t));
    memcpy(lanes[6], in[1].im, sizeof(fp51_t));
    fp8_51_pack(out, lanes);
}

static void
fp2_vec2_binary(fp8_51 *r, const fp8_51 *a, const fp8_51 *b,
                void (*op)(fp2_t *, const fp2_t *, const fp2_t *))
{
    fp2_51t aa[2], bb[2], rr[2];

    fp8_unpack_2x4(aa, a);
    fp8_unpack_2x4(bb, b);
    for (int slot = 0; slot < 2; slot++) {
        fp2_51_binary_bridge(&rr[slot], &aa[slot], &bb[slot], op);
    }
    fp8_pack_2x4(r, rr);
}

static void
fp2_vec2_sqr(fp8_51 *r, const fp8_51 *a)
{
    fp2_51t aa[2], rr[2];

    fp8_unpack_2x4(aa, a);
    for (int slot = 0; slot < 2; slot++) {
        fp2_51_square_bridge(&rr[slot], &aa[slot]);
    }
    fp8_pack_2x4(r, rr);
}

void fp2_51_add2x4x1(fp8_51 *r, const fp8_51 *a, const fp8_51 *b) { fp2_vec2_binary(r, a, b, fp2_add); }
void fp2_51_sub2x4x1(fp8_51 *r, const fp8_51 *a, const fp8_51 *b) { fp2_vec2_binary(r, a, b, fp2_sub); }
void fp2_51_mul2x4x1(fp8_51 *r, const fp8_51 *a, const fp8_51 *b) { fp2_vec2_binary(r, a, b, fp2_mul); }
void fp2_51_sqr2x4x1(fp8_51 *r, const fp8_51 *a) { fp2_vec2_sqr(r, a); }
void fp2_51_add2x4x1_raw(fp8_51 *r, const fp8_51 *a, const fp8_51 *b) { fp2_51_add2x4x1(r, a, b); }
void fp2_51_sub2x4x1_add2p(fp8_51 *r, const fp8_51 *a, const fp8_51 *b) { fp2_51_sub2x4x1(r, a, b); }
void fp2_51_sub2x4x1_add4p(fp8_51 *r, const fp8_51 *a, const fp8_51 *b) { fp2_51_sub2x4x1(r, a, b); }

static void
fp4_unpack_2x2(fp2_51t out[2], const fp4_51 *in)
{
    fp51_t lanes[4];

    fp4_51_unpack(lanes, in);
    memcpy(out[0].re, lanes[0], sizeof(fp51_t));
    memcpy(out[0].im, lanes[1], sizeof(fp51_t));
    memcpy(out[1].re, lanes[2], sizeof(fp51_t));
    memcpy(out[1].im, lanes[3], sizeof(fp51_t));
}

static void
fp4_pack_2x2(fp4_51 *out, const fp2_51t in[2])
{
    fp51_t lanes[4];

    memcpy(lanes[0], in[0].re, sizeof(fp51_t));
    memcpy(lanes[1], in[0].im, sizeof(fp51_t));
    memcpy(lanes[2], in[1].re, sizeof(fp51_t));
    memcpy(lanes[3], in[1].im, sizeof(fp51_t));
    fp4_51_pack(out, lanes);
}

void
fp2_51_mul2x2x2(fp4_51 *r, const fp4_51 *a, const fp4_51 *b)
{
    fp2_51t aa[2], bb[2], rr[2];

    fp4_unpack_2x2(aa, a);
    fp4_unpack_2x2(bb, b);
    for (int slot = 0; slot < 2; slot++) {
        fp2_51_binary_bridge(&rr[slot], &aa[slot], &bb[slot], fp2_mul);
    }
    fp4_pack_2x2(r, rr);
}

void
fp2_51_sqr2x2x2(fp4_51 *r, const fp4_51 *a)
{
    fp2_51t aa[2], rr[2];

    fp4_unpack_2x2(aa, a);
    for (int slot = 0; slot < 2; slot++) {
        fp2_51_square_bridge(&rr[slot], &aa[slot]);
    }
    fp4_pack_2x2(r, rr);
}
