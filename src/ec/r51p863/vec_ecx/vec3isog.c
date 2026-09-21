#include "curve.h"
#include "curve_extras.h"
#include "fp.h"
#include "fpx.h"
#include <immintrin.h>
#include <assert.h>
#include <stdio.h>
#include "fp2.h"
#include "fpx.h"

static void
fp2_vec_normalize_boundary(fp2_vec_t *a)
{
    fp51_normalize_boundary(a->re, a->re);
    fp51_normalize_boundary(a->im, a->im);
}

static void
ec_point_51_normalize_boundary(ec_point_51t *P)
{
    fp2_vec_normalize_boundary(&P->X);
    fp2_vec_normalize_boundary(&P->Z);
}

// INPUT  a = < H | G | F | E | D | C | B | A >                              all in [0, 2p)
// OUTPUT r = < H+G | H-G+2p | F+E | F-E+2p | D+C | D-C+2p | B+A | B-A+2p >  all in [0, 4p)
static void mp_hadamard_8x1w(fp8_t *r, const fp8_t *a)
{
  const __m512i fp51_mask = VSET1(FP51_MASK);

  for (int i = 0; i < FP51_LIMBS; i++) {
    __m512i t = VSHUF(a->limb[i], 0x4E);
    __m512i ri = VMBLEND(0x55, a->limb[i], VSET1(P51_X2[i]));

    ri = VADD(ri, t);
    r->limb[i] = VMSUB(ri, 0x55, ri, a->limb[i]);
  }

  for (int i = 0; i < FP51_LIMBS - 1; i++) {
    r->limb[i + 1] = VADD(r->limb[i + 1], VSRA(r->limb[i], FP51_RADIX));
    r->limb[i] = VAND(r->limb[i], fp51_mask);
  }
}

static void mp2_hadamard_8x1x1w(vfp2_t *r, const vfp2_t *a)
{
  mp_hadamard_8x1w(&r->re, &a->re);
  mp_hadamard_8x1w(&r->im, &a->im);
}

// -----------------------------------------------------------------------------
// (1x2x2x2)-way curve/isogeny arithmetic (based on (2x2x2)-way Fp2 arithmetic).
// NOTE: (1x2x2x2)-way means each function performs 1 curve/isogeny operation,
// where each curve/isogeny operation performs 2 Fp2 operations, and each Fp2
// operation performs 2 Fp operations and each Fp operation uses 2 lanes.

// INPUT  a = < X1'     | X1    | X0'     | X0    | Z1'     | Z1    | Z0'     | Z0    >  all in [0, 2p)
// OUTPUT r = < X1'+Z1' | X1+Z1 | X0'+Z0' | X0+Z0 | X1'-Z1' | X1-Z1 | X0'-Z0' | X0-Z0 >  all in [0, 4p)
static inline __m512i fp4_const_4x2w(const uint64_t c[FP51_LIMBS], int i)
{
  const int hi = i + FP51_PACKED_WORDS;
  const uint64_t hi_c = (hi < FP51_LIMBS) ? c[hi] : 0;

  return VSET(hi_c, c[i], hi_c, c[i], hi_c, c[i], hi_c, c[i]);
}

static void fp4_carry_4x2w(fp4_t *r)
{
  const __m512i fp51_mask = VSET1(FP51_MASK);
  __m512i c;

  for (int i = 0; i < FP51_PACKED_WORDS - 1; i++) {
    c = VSRA(r->zmm[i], FP51_RADIX);
    r->zmm[i] = VAND(r->zmm[i], fp51_mask);
    r->zmm[i + 1] = VADD(r->zmm[i + 1], c);
  }
  c = VSRA(r->zmm[FP51_PACKED_WORDS - 1], FP51_RADIX);
  r->zmm[FP51_PACKED_WORDS - 1] = VAND(r->zmm[FP51_PACKED_WORDS - 1], fp51_mask);
  r->zmm[0] = VMADD(r->zmm[0], 0xAA, r->zmm[0], VSHUF(c, 0x4E));
}

static void fp4_carry2_4x2w(fp4_t *r)
{
  const int hi_words = FP51_LIMBS - FP51_PACKED_WORDS;
  const __m512i fp51_mask = VSET1(FP51_MASK);
  __m512i c;

  for (int i = 0; i < FP51_PACKED_WORDS - 1; i++) {
    c = VSRA(r->zmm[i], FP51_RADIX);
    r->zmm[i] = VMAND(r->zmm[i], 0x55, r->zmm[i], fp51_mask);
    r->zmm[i + 1] = VMADD(r->zmm[i + 1], 0x55, r->zmm[i + 1], c);
  }
  c = VSRA(r->zmm[FP51_PACKED_WORDS - 1], FP51_RADIX);
  r->zmm[FP51_PACKED_WORDS - 1] = VMAND(r->zmm[FP51_PACKED_WORDS - 1],
                                        0x55,
                                        r->zmm[FP51_PACKED_WORDS - 1],
                                        fp51_mask);
  c = VZSHUF(0xCCCC, c, 0x4E);
  r->zmm[0] = VMADD(r->zmm[0], 0xAA, r->zmm[0], c);

  for (int i = 0; i < hi_words - 1; i++) {
    c = VSRA(r->zmm[i], FP51_RADIX);
    r->zmm[i] = VMAND(r->zmm[i], 0xAA, r->zmm[i], fp51_mask);
    r->zmm[i + 1] = VMADD(r->zmm[i + 1], 0xAA, r->zmm[i + 1], c);
  }
}

static void mp2_hadamard_2x2x2w(fp4_t *r, const fp4_t *a)
{
  for (int i = 0; i < FP51_PACKED_WORDS; i++) {
    __m512i t = VALIGNR(a->zmm[i], a->zmm[i], 4);
    __m512i ri = VMBLEND(0x0F, a->zmm[i], fp4_const_4x2w(P51_X2, i));

    ri = VADD(ri, t);
    r->zmm[i] = VMSUB(ri, 0x0F, ri, a->zmm[i]);
  }
  fp4_carry_4x2w(r);
}
// INPUT  a = < C1' | C1 | C0' | C0 | A1' | A1 | A0' | A0 >
//        b = < D1' | D1 | D0' | D0 | B1' | B1 | B0' | B0 >
// OUTPUT r = < B1' | B1 | B0' | B0 | A1' | A1 | A0' | A0 >
static void fp2mix1_2x2x2w(fp4_t *r, const fp4_t *a, const fp4_t *b)
{
  for (int i = 0; i < FP51_PACKED_WORDS; i++) {
    const __m512i t = VALIGNR(b->zmm[i], b->zmm[i], 4);

    r->zmm[i] = VMBLEND(0x0F, t, a->zmm[i]);
  }
}
// INPUT  a = < C1' | C1 | C0' | C0 | A1' | A1 | A0' | A0 >
//        b = < D1' | D1 | D0' | D0 | B1' | B1 | B0' | B0 >
// OUTPUT r = < C1' | C1 | C0' | C0 | B1' | B1 | B0' | B0 >
//        s = < C1' | C1 | C0' | C0 | D1' | D1 | D0' | D0 >
static void fp2mix3_2x2x2w(fp4_t *r, fp4_t *s, const fp4_t *a, const fp4_t *b)
{
  for (int i = 0; i < FP51_PACKED_WORDS; i++) {
    const __m512i si = VALIGNR(b->zmm[i], b->zmm[i], 4);

    r->zmm[i] = VMBLEND(0x0F, a->zmm[i], b->zmm[i]);
    s->zmm[i] = VMBLEND(0x0F, a->zmm[i], si);
  }
}
// INPUT  a = < C1' | C1 | C0' | C0 | A1' | A1 | A0' | A0 >               all in [0, 2p)
//        b = < D1' | D1 | D0' | D0 | B1' | B1 | B0' | B0 >               all in [0, 2p)
// OUTPUT r = < C1+D1' | C1+D1 | C0+D0' | C0+D0 | A1-B1' | A1-B1 | A0-B0' | A0-B0 >   all in [0, 2p)
static void fp2addsub_2x2x2w(fp4_t *r, const fp4_t *a, const fp4_t *b)
{
  __m512i smask;

  for (int i = 0; i < FP51_PACKED_WORDS; i++) {
    __m512i ri = VMADD(a->zmm[i], 0xF0, a->zmm[i], b->zmm[i]);
    __m512i t = VMBLEND(0xF0, b->zmm[i], fp4_const_4x2w(P51_X2, i));

    r->zmm[i] = VSUB(ri, t);
  }
  fp4_carry2_4x2w(r);

  // if r is non-negative, smask = all-0
  // if r is     negative, smask = all-1
  smask = VSRA(r->zmm[FP51_LIMBS - FP51_PACKED_WORDS - 1], 63);
  smask = VSHUF(smask, 0xEE);           // smask = all-0/-1 | all-0/-1 | all-0/-1 | all-0/-1
  // r = r + (2p & smask)
  for (int i = 0; i < FP51_PACKED_WORDS; i++) {
    r->zmm[i] = VADD(r->zmm[i], VAND(fp4_const_4x2w(P51_X2, i), smask));
  }
  fp4_carry_4x2w(r);
}
// INPUT  a = < C1' | C1 | C0' | C0 | A1' | A1 | A0' | A0 >
//        b = < D1' | D1 | D0' | D0 | B1' | B1 | B0' | B0 >
// OUTPUT r = < C1' | C1 | C0' | C0 | B1' | B1 | B0' | B0 >
static void vec_blend_4x2w(fp4_t *r, const fp4_t *a, const fp4_t *b, const __mmask8 mask)
{
  for (int i = 0; i < FP51_PACKED_WORDS; i++) {
    r->zmm[i] = VMBLEND(mask, a->zmm[i], b->zmm[i]);
  }
}
// INPUT  a = < D1' | D1 | D0' | D0 | A1' | A1 | A0' | A0 >
//        b = < E1' | E1 | E0' | E0 | B1' | B1 | B0' | B0 >
//        c = < F1' | F1 | F0' | F0 | C1' | C1 | C0' | C0 >
// OUTPUT r = < D1' | D1 | D0' | D0 | F1' | F1 | F0' | F0 >
//        s = < E1' | E1 | E0' | E0 | F1' | F1 | F0' | F0 >
static void fp2mix4_2x2x2w(fp4_t *r, fp4_t *s, const fp4_t *a, const fp4_t *b, const fp4_t *c)
{
  for (int i = 0; i < FP51_PACKED_WORDS; i++) {
    const __m512i ci = VALIGNR(c->zmm[i], c->zmm[i], 4);

    r->zmm[i] = VMBLEND(0x0F, a->zmm[i], ci);
    s->zmm[i] = VMBLEND(0x0F, b->zmm[i], ci);
  }
}

// INPUT  a = < C1' | C1 | C0' | C0 | A1' | A1 | A0' | A0 >
//        b = < D1' | D1 | D0' | D0 | B1' | B1 | B0' | B0 >
// OUTPUT r = < C1' | C1 | C0' | C0 | D1' | D1 | D0' | D0 >
//        s = < A1' | A1 | A0' | A0 | B1' | B1 | B0' | B0 >
static void fp2mix5_2x2x2w(fp4_t *r, fp4_t *s, const fp4_t *a, const fp4_t *b)
{
  for (int i = 0; i < FP51_PACKED_WORDS; i++) {
    const __m512i ri = VALIGNR(b->zmm[i], b->zmm[i], 4);
    const __m512i si = VALIGNR(a->zmm[i], a->zmm[i], 4);

    r->zmm[i] = VMBLEND(0x0F, a->zmm[i], ri);
    s->zmm[i] = VMBLEND(0x0F, si, b->zmm[i]);
  }
}

// INPUT  a = < C1' | C1 | C0' | C0 | A1' | A1 | A0' | A0 >
//        b = < D1' | D1 | D0' | D0 | B1' | B1 | B0' | B0 >
// OUTPUT r = < C1' | C1 | C0' | C0 | C1' | C1 | C0' | C0 >
//        s = < A1' | A1 | A0' | A0 | B1' | B1 | B0' | B0 >
static void fp2mix6_2x2x2w(fp4_t *r, fp4_t *s, const fp4_t *a, const fp4_t *b)
{
  __m512i mask = VSET(7, 6, 5, 4, 7, 6, 5, 4);

  for (int i = 0; i < FP51_PACKED_WORDS; i++) {
    const __m512i si = VALIGNR(a->zmm[i], a->zmm[i], 4);

    s->zmm[i] = VMBLEND(0x0F, si, b->zmm[i]);
    r->zmm[i] = VPERMV(mask, a->zmm[i]);
  }
}
// INPUT  a = < C1' | C1 | C0' | C0 | A1' | A1 | A0' | A0 >               all in [0, 2p)
//        b = < D1' | D1 | D0' | D0 | B1' | B1 | B0' | B0 >               all in [0, 2p)
// OUTPUT r = < C1+D1' | C1+D1 | C0+D0' | C0+D0 | A1-B1' | A1-B1 | A0-B0' | A0-B0 >   all in [0, 4p)
static void mp2_addsub_2x2x2w(fp4_t *r, const fp4_t *a, const fp4_t *b)
{
  for (int i = 0; i < FP51_PACKED_WORDS; i++) {
    __m512i t = VMBLEND(0x0F, b->zmm[i], fp4_const_4x2w(P51_X2, i));

    r->zmm[i] = VADD(a->zmm[i], t);
    r->zmm[i] = VMSUB(r->zmm[i], 0x0F, r->zmm[i], b->zmm[i]);
  }
  fp4_carry_4x2w(r);
}
// INPUT  a = < B1' | B1 | B0' | B0 | A1' | A1 | A0' | A0 >
// OUTPUT r = < B1' | B1 | B0' | B0 | B1' | B1 | B0' | B0 >
static void fp2align_2x2x2w(fp4_t *r, const fp4_t *a)
{
  __m512i mask = VSET(7, 6, 5, 4, 7, 6, 5, 4);

  for (int i = 0; i < FP51_PACKED_WORDS; i++) {
    r->zmm[i] = VPERMV(mask, a->zmm[i]);
  }
}
// integer subtraction r = a - b + 2p
static void mp_sub_p2_4x2w(__m512i *r, const __m512i *a, const __m512i *b)
{
  const __m512i fp51_mask = VSET1(FP51_MASK);
  __m512i c;

  for (int i = 0; i < FP51_PACKED_WORDS; i++) {
    r[i] = VSUB(VADD(a[i], fp4_const_4x2w(P51_X2, i)), b[i]);
  }

  for (int i = 0; i < FP51_PACKED_WORDS - 1; i++) {
    c = VSRA(r[i], FP51_RADIX);
    r[i] = VAND(r[i], fp51_mask);
    r[i + 1] = VADD(r[i + 1], c);
  }
  c = VSRA(r[FP51_PACKED_WORDS - 1], FP51_RADIX);
  r[FP51_PACKED_WORDS - 1] = VAND(r[FP51_PACKED_WORDS - 1], fp51_mask);
  r[0] = VMADD(r[0], 0xAA, r[0], VSHUF(c, 0x4E));
}


// INPUT  a = < B1' | B1 | B0' | B0 | A1' | A1 | A0' | A0 >
// OUTPUT r = < A1' | A1 | A0' | A0 | B1' | B1 | B0' | B0 >
static void vec_alignr4_4x2w(fp4_t *r, const fp4_t *a)
{
  for (int i = 0; i < FP51_PACKED_WORDS; i++) {
    r->zmm[i] = VALIGNR(a->zmm[i], a->zmm[i], 4);
  }
}
// INPUT  a = < D1' | D1 | D0' | D0 | A1' | A1 | A0' | A0 >
//        b = < E1' | E1 | E0' | E0 | B1' | B1 | B0' | B0 >
//        c = < F1' | F1 | F0' | F0 | C1' | C1 | C0' | C0 >
// OUTPUT r = < E1' | E1 | E0' | E0 | A1' | A1 | A0' | A0 >
//        s = < C1' | C1 | C0' | C0 | D1' | D1 | D0' | D0 >
static void fp2mix8_2x2x2w(fp4_t *r, fp4_t *s, const fp4_t *a, const fp4_t *b, const fp4_t *c)
{
  for (int i = 0; i < FP51_PACKED_WORDS; i++) {
    const __m512i ci = VALIGNR(c->zmm[i], c->zmm[i], 4);
    const __m512i ai = VALIGNR(a->zmm[i], a->zmm[i], 4);

    r->zmm[i] = VMBLEND(0x0F, b->zmm[i], a->zmm[i]);
    s->zmm[i] = VMBLEND(0x0F, ci, ai);
  }
}
static void
fp4_cond_sub_2p_local(fp4_t *r, const fp4_t *a)
{
  fp4_t two_p, diff;
  __mmask8 borrow_pair, sub_mask;

  two_p.zmm[0] = VSET(P51_X2[9], P51_X2[0], P51_X2[9], P51_X2[0],
                      P51_X2[9], P51_X2[0], P51_X2[9], P51_X2[0]);
  two_p.zmm[1] = VSET(P51_X2[10], P51_X2[1], P51_X2[10], P51_X2[1],
                      P51_X2[10], P51_X2[1], P51_X2[10], P51_X2[1]);
  two_p.zmm[2] = VSET(P51_X2[11], P51_X2[2], P51_X2[11], P51_X2[2],
                      P51_X2[11], P51_X2[2], P51_X2[11], P51_X2[2]);
  two_p.zmm[3] = VSET(P51_X2[12], P51_X2[3], P51_X2[12], P51_X2[3],
                      P51_X2[12], P51_X2[3], P51_X2[12], P51_X2[3]);
  two_p.zmm[4] = VSET(P51_X2[13], P51_X2[4], P51_X2[13], P51_X2[4],
                      P51_X2[13], P51_X2[4], P51_X2[13], P51_X2[4]);
  two_p.zmm[5] = VSET(P51_X2[14], P51_X2[5], P51_X2[14], P51_X2[5],
                      P51_X2[14], P51_X2[5], P51_X2[14], P51_X2[5]);
  two_p.zmm[6] = VSET(P51_X2[15], P51_X2[6], P51_X2[15], P51_X2[6],
                      P51_X2[15], P51_X2[6], P51_X2[15], P51_X2[6]);
  two_p.zmm[7] = VSET(P51_X2[16], P51_X2[7], P51_X2[16], P51_X2[7],
                      P51_X2[16], P51_X2[7], P51_X2[16], P51_X2[7]);
  two_p.zmm[8] = VSET(0, P51_X2[8], 0, P51_X2[8],
                      0, P51_X2[8], 0, P51_X2[8]);
  borrow_pair = fp4_sub_raw(&diff, a, &two_p);
  sub_mask = (uint8_t)(~borrow_pair);
  for (int i = 0; i < FP51_PACKED_WORDS; i++) {
    r->zmm[i] = VMBLEND(sub_mask, a->zmm[i], diff.zmm[i]);
  }
  if (2 * FP51_PACKED_WORDS != FP51_LIMBS) {
    r->zmm[FP51_PACKED_WORDS - 1] =
        VZMOV(MASK_LO, r->zmm[FP51_PACKED_WORDS - 1]);
  }
}

static void
fp4_cond_sub_4p_local(fp4_t *r, const fp4_t *a)
{
  fp4_t four_p, diff;
  __mmask8 borrow_pair, sub_mask;

  four_p.zmm[0] = VSET(P51_X4[9], P51_X4[0], P51_X4[9], P51_X4[0],
                       P51_X4[9], P51_X4[0], P51_X4[9], P51_X4[0]);
  four_p.zmm[1] = VSET(P51_X4[10], P51_X4[1], P51_X4[10], P51_X4[1],
                       P51_X4[10], P51_X4[1], P51_X4[10], P51_X4[1]);
  four_p.zmm[2] = VSET(P51_X4[11], P51_X4[2], P51_X4[11], P51_X4[2],
                       P51_X4[11], P51_X4[2], P51_X4[11], P51_X4[2]);
  four_p.zmm[3] = VSET(P51_X4[12], P51_X4[3], P51_X4[12], P51_X4[3],
                       P51_X4[12], P51_X4[3], P51_X4[12], P51_X4[3]);
  four_p.zmm[4] = VSET(P51_X4[13], P51_X4[4], P51_X4[13], P51_X4[4],
                       P51_X4[13], P51_X4[4], P51_X4[13], P51_X4[4]);
  four_p.zmm[5] = VSET(P51_X4[14], P51_X4[5], P51_X4[14], P51_X4[5],
                       P51_X4[14], P51_X4[5], P51_X4[14], P51_X4[5]);
  four_p.zmm[6] = VSET(P51_X4[15], P51_X4[6], P51_X4[15], P51_X4[6],
                       P51_X4[15], P51_X4[6], P51_X4[15], P51_X4[6]);
  four_p.zmm[7] = VSET(P51_X4[16], P51_X4[7], P51_X4[16], P51_X4[7],
                       P51_X4[16], P51_X4[7], P51_X4[16], P51_X4[7]);
  four_p.zmm[8] = VSET(0, P51_X4[8], 0, P51_X4[8],
                       0, P51_X4[8], 0, P51_X4[8]);
  borrow_pair = fp4_sub_raw(&diff, a, &four_p);
  sub_mask = (uint8_t)(~borrow_pair);
  for (int i = 0; i < FP51_PACKED_WORDS; i++) {
    r->zmm[i] = VMBLEND(sub_mask, a->zmm[i], diff.zmm[i]);
  }
  if (2 * FP51_PACKED_WORDS != FP51_LIMBS) {
    r->zmm[FP51_PACKED_WORDS - 1] =
        VZMOV(MASK_LO, r->zmm[FP51_PACKED_WORDS - 1]);
  }
}

static void
fp4_add_lazy4p_local(fp4_t *r, const fp4_t *a, const fp4_t *b)
{
  fp4_t a_copy, b_copy;
  const fp4_t *a_ptr = a;
  const fp4_t *b_ptr = b;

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
fp4_add_lazy2p_local(fp4_t *r, const fp4_t *a, const fp4_t *b)
{
  fp4_t a_copy, b_copy;
  const fp4_t *a_ptr = a;
  const fp4_t *b_ptr = b;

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
fp2addsub_2x2x2w_lazy4(fp4_t *r, const fp4_t *a, const fp4_t *b)
{
  for (int i = 0; i < FP51_PACKED_WORDS; i++) {
    __m512i t = VMBLEND(0x0F, b->zmm[i], fp4_const_4x2w(P51_X4, i));

    r->zmm[i] = VADD(a->zmm[i], t);
    r->zmm[i] = VMSUB(r->zmm[i], 0x0F, r->zmm[i], b->zmm[i]);
  }
  fp4_carry_4x2w(r);
  fp4_cond_sub_4p_local(r, r);       // output [4p]
}

// INPUT
// P           : < XP1' | XP1 | XP0' | XP0 |   ZP1' |  ZP1 |  ZP0' |  ZP0 >
// OUTPUT
// C24_A24plus : <   C1' |   C1 |   C0' |   C0 |    A1' |   A1 |   A0' |   A0 >
// coeff1_0    : < cf11' | cf11 | cf10' | cf10 |  cf01' | cf01 | cf00' | cf00 >
void get_3_isog_1x2x2x2w(const fp4_t *P, fp4_t *C24_A24plus, fp4_t *coeff1_0)
{
  fp4_t t1, t2, t3, t4, t5;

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
void get3isog_trace_prefix(const fp4_t *P, fp4_t *hadamard_out, fp4_t *sqr_out)
{
  mp2_hadamard_2x2x2w(hadamard_out, P);
  fp2_sqr_2x2x2w(sqr_out, hadamard_out);
}

void get3isog_trace_tail(const fp4_t *P,
                        fp4_t *t5_after_addsub,
                        fp4_t *t1_after_mix8,
                        fp4_t *t2_after_mix8,
                        fp4_t *curve_out)
{
  fp4_t t1, t2, t3, t4, t5;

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

void vec3isog_lazy_contract_trace(fp4_t *add_out,
                                  fp4_t *addsub_out,
                                  fp4_t *mul_out,
                                  fp4_t *sqr_out)
{
  fp4_t near_2p;

  near_2p.zmm[0] = VSET(P51_X2[9], P51_X2[0], P51_X2[9], P51_X2[0],
                        P51_X2[9], P51_X2[0], P51_X2[9], P51_X2[0]);
  near_2p.zmm[1] = VSET(P51_X2[10], P51_X2[1], P51_X2[10], P51_X2[1],
                        P51_X2[10], P51_X2[1], P51_X2[10], P51_X2[1]);
  near_2p.zmm[2] = VSET(P51_X2[11], P51_X2[2], P51_X2[11], P51_X2[2],
                        P51_X2[11], P51_X2[2], P51_X2[11], P51_X2[2]);
  near_2p.zmm[3] = VSET(P51_X2[12], P51_X2[3], P51_X2[12], P51_X2[3],
                        P51_X2[12], P51_X2[3], P51_X2[12], P51_X2[3]);
  near_2p.zmm[4] = VSET(P51_X2[13], P51_X2[4], P51_X2[13], P51_X2[4],
                        P51_X2[13], P51_X2[4], P51_X2[13], P51_X2[4]);
  near_2p.zmm[5] = VSET(P51_X2[14], P51_X2[5], P51_X2[14], P51_X2[5],
                        P51_X2[14], P51_X2[5], P51_X2[14], P51_X2[5]);
  near_2p.zmm[6] = VSET(P51_X2[15], P51_X2[6], P51_X2[15], P51_X2[6],
                        P51_X2[15], P51_X2[6], P51_X2[15], P51_X2[6]);
  near_2p.zmm[7] = VSET(P51_X2[16], P51_X2[7], P51_X2[16], P51_X2[7],
                        P51_X2[16], P51_X2[7], P51_X2[16], P51_X2[7]);
  near_2p.zmm[8] = VSET(0, P51_X2[8], 0, P51_X2[8],
                        0, P51_X2[8], 0, P51_X2[8]);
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

void xTPL_1x2x2x2w(const fp4_t *P, fp4_t *Q, const fp4_t *C24_A24plus)
{
  fp4_t t1, t2, t3, t4, t5;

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
void xtpl_stage1681_trace(const fp4_t *P,
                          const fp4_t *C24_A24plus,
                          fp4_t *t1_after_hadamard,
                          fp4_t *t1_after_addsub,
                          fp4_t *t2_after_sqr,
                          fp4_t *t4_pre_mul,
                          fp4_t *t4_post_mul,
                          fp4_t *t1_after_mix4,
                          fp4_t *t2_after_mix4,
                          fp4_t *t1_after_mul2,
                          fp4_t *t2_after_add,
                          fp4_t *t3_after_mix5,
                          fp4_t *t2_after_mix5,
                          fp4_t *t4_after_addsub2,
                          fp4_t *t5_after_mix6,
                          fp4_t *t2_after_mix6,
                          fp4_t *t5_after_mul_last,
                          fp4_t *t3_after_align,
                          fp4_t *t5_after_sub)
{
  fp4_t t1, t2, t3, t4, t5;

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
void xTPLe(fp4_t *vP, ec_point_51t *Q, const fp4_t *C24_A24plus, const int e)
{
  int i;

  for (i = 0; i < e; i++) {
    xTPL_1x2x2x2w(vP, vP, C24_A24plus);
  }

  get_channel_4x2w(Q->X.re, vP, 4);
  get_channel_4x2w(Q->X.im, vP, 6);
  get_channel_4x2w(Q->Z.re, vP, 0);
  get_channel_4x2w(Q->Z.im, vP, 2);
}

typedef struct eval_3isog_coeff_words_t {
  fp_vec_t cf00, cf01, cf10, cf11;
} eval_3isog_coeff_words_t;

static void
eval_3isog_pack_coeff4_poke(vfp2_t *coeff4,
                            const eval_3isog_coeff_words_t *words)
{
  for (int i = 0; i < FP51_LIMBS; i++) {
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

void eval_3_isog_1x2x2x2w(fp4_t *Q, const fp4_t *coeff0_1)
{
  vfp2_t P, coeff4;
  eval_3isog_coeff_words_t coeff_words;
  fp_vec_t x_re, x_im, z_re, z_im;

  get_channel_4x2w(x_re, Q, 4);
  get_channel_4x2w(x_im, Q, 6);
  get_channel_4x2w(z_re, Q, 0);
  get_channel_4x2w(z_im, Q, 2);
  get_channel_4x2w(coeff_words.cf00, coeff0_1, 4);
  get_channel_4x2w(coeff_words.cf01, coeff0_1, 6);
  get_channel_4x2w(coeff_words.cf10, coeff0_1, 0);
  get_channel_4x2w(coeff_words.cf11, coeff0_1, 2);
  eval_3isog_pack_coeff4_poke(&coeff4, &coeff_words);

  for (int i = 0; i < FP51_LIMBS; i++) {
    P.re.limb[i] = _SET(x_re[i], z_re[i], 0, 0, 0, 0, 0, 0);
    P.im.limb[i] = _SET(x_im[i], z_im[i], 0, 0, 0, 0, 0, 0);
  }

  eval_3_isog_4x2x1x1w(&P, &coeff4);

  get_channel_8x1w(x_re, &P.re, 7);
  get_channel_8x1w(x_im, &P.im, 7);
  get_channel_8x1w(z_re, &P.re, 6);
  get_channel_8x1w(z_im, &P.im, 6);

  for (int i = 0; i < FP51_PACKED_WORDS; i++) {
    Q->zmm[i] = _SET((i + FP51_PACKED_WORDS < FP51_LIMBS ? x_im[i + FP51_PACKED_WORDS] : 0), x_im[i],
                     (i + FP51_PACKED_WORDS < FP51_LIMBS ? x_re[i + FP51_PACKED_WORDS] : 0), x_re[i],
                     (i + FP51_PACKED_WORDS < FP51_LIMBS ? z_im[i + FP51_PACKED_WORDS] : 0), z_im[i],
                     (i + FP51_PACKED_WORDS < FP51_LIMBS ? z_re[i + FP51_PACKED_WORDS] : 0), z_re[i]);
  }
}

void eval_3_isog_2x2x2x1w(fp8_t *Q, const fp8_t *coeff0_1)
{
  vfp2_t P, coeff4;
  eval_3isog_coeff_words_t coeff_words;
  fp_vec_t x0_re, x0_im, z0_re, z0_im;
  fp_vec_t x1_re, x1_im, z1_re, z1_im;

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

  for (int i = 0; i < FP51_LIMBS; i++) {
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

  for (int i = 0; i < FP51_LIMBS; i++) {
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
                                   const fp4_t *coeff1_0)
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
  for (int i = 0; i < FP51_LIMBS; i++) {
    coeff8[0].re.limb[i] = VSET1(words->cf00[i]);
    coeff8[0].im.limb[i] = VSET1(words->cf01[i]);
    coeff8[1].re.limb[i] = VSET1(words->cf10[i]);
    coeff8[1].im.limb[i] = VSET1(words->cf11[i]);
  }
}

static void
eval_3isog_batch8_poke(ec_point_51t **targets, const vfp2_t coeff8[2])
{
  vpoint_proj_t P;

  for (int i = 0; i < FP51_LIMBS; i++) {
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
eval_3isog_batch4_poke(ec_point_51t **targets, const vfp2_t *coeff4)
{
  vfp2_t P;

  for (int i = 0; i < FP51_LIMBS; i++) {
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
eval_3isog_batch2_poke(ec_point_51t **targets, const vfp2_t *coeff4)
{
  vfp2_t P;

  for (int i = 0; i < FP51_LIMBS; i++) {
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
eval_3isog_batch1_poke(ec_point_51t *target, const vfp2_t *coeff4)
{
  vfp2_t P;

  for (int i = 0; i < FP51_LIMBS; i++) {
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
eval_3isog_batch8_padded_poke(ec_point_51t **targets,
                              int count,
                              const vfp2_t coeff8[2])
{
  ec_point_51t dummy[8];
  ec_point_51t *batch[8];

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
eval_3isog_batch4_padded_poke(ec_point_51t **targets,
                              int count,
                              const vfp2_t *coeff4)
{
  ec_point_51t dummy[4];
  ec_point_51t *batch[4];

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
eval_3isog_parallel_poke(ec_point_51t *stack,
                         int nstack,
                         ec_point_51t *pts,
                         const fp4_t *coeff1_0)
{
  eval_3isog_coeff_words_t coeff_words;
  vfp2_t coeff8[2], coeff4;
  ec_point_51t *targets[POWER_OF_3 + 6];
  int batch8_count;
  int use4;
  int use2;
  int use1;
  int use4_coeff;
  int remaining;
  int total = 0;
  int offset = 0;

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


  // Broadcast coefficients once in each layout needed by the selected batches.
  eval_3isog_unpack_coeff_words_poke(&coeff_words, coeff1_0);
  if (batch8_count > 0) {
    eval_3isog_pack_coeff8_poke(coeff8, &coeff_words);
  }
  if (use4_coeff) {
    eval_3isog_pack_coeff4_poke(&coeff4, &coeff_words);
  }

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
}

static void
eval_3isog_parallel_poke_highpar(ec_point_51t *stack,
                                 int nstack,
                                 ec_point_51t *pts,
                                 unsigned short eval_npts,
                                 const fp4_t *coeff1_0)
{
  eval_3isog_coeff_words_t coeff_words;
  vfp2_t coeff8[2], coeff4;
  ec_point_51t *targets[POWER_OF_3 + 6];
  int batch8_count;
  int use8_tail;
  int use4_tail;
  int remaining;
  int total = 0;
  int offset = 0;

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


  eval_3isog_unpack_coeff_words_poke(&coeff_words, coeff1_0);
  if (batch8_count > 0 || use8_tail) {
    eval_3isog_pack_coeff8_poke(coeff8, &coeff_words);
  }
  if (use4_tail) {
    eval_3isog_pack_coeff4_poke(&coeff4, &coeff_words);
  }

  for (int i = 0; i < batch8_count; i++) {
    eval_3isog_batch8_poke(&targets[offset], coeff8);
    offset += 8;
  }
  if (use8_tail) {
    eval_3isog_batch8_padded_poke(&targets[offset], remaining, coeff8);
  } else if (use4_tail) {
    eval_3isog_batch4_padded_poke(&targets[offset], remaining, &coeff4);
  }
}

// Package strategy rows from MSB to LSB.
void vec_3isog(ec_point_51t *R, ec_point_51t *A24, ec_point_51t *pts, unsigned e)
{
  fp4_t vR, C24_A24plus, coeff1_0;
  int i;
  ec_point_51t R_tmp;
  vfp2_t coeff[2];
  vpoint_proj_t P;
  fp_vec_t cf00, cf01, cf10, cf11;

  // Pack A24 = (A24plus : C24) into the 1x2x2x2 field layout.
  for (i = 0; i < FP51_PACKED_WORDS; i++) {
    C24_A24plus.zmm[i] = _SET(
      (i + FP51_PACKED_WORDS < FP51_LIMBS ? A24->Z.im[i + FP51_PACKED_WORDS] : 0), A24->Z.im[i],
      (i + FP51_PACKED_WORDS < FP51_LIMBS ? A24->Z.re[i + FP51_PACKED_WORDS] : 0), A24->Z.re[i],
      (i + FP51_PACKED_WORDS < FP51_LIMBS ? A24->X.im[i + FP51_PACKED_WORDS] : 0), A24->X.im[i],
      (i + FP51_PACKED_WORDS < FP51_LIMBS ? A24->X.re[i + FP51_PACKED_WORDS] : 0), A24->X.re[i]);
  }

  // Pack six image points plus the live kernel point R into one 8-way point.
  for (i = 0; i < FP51_LIMBS; i++) {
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

  for (int row = 0; row < e; row++) {
    // Repack the current kernel point in the layout expected by xTPLe/get_3_isog.
    for (i = 0; i < FP51_PACKED_WORDS; i++) {
      vR.zmm[i] = _SET(
        (i + FP51_PACKED_WORDS < FP51_LIMBS ? R->X.im[i + FP51_PACKED_WORDS] : 0), R->X.im[i],
        (i + FP51_PACKED_WORDS < FP51_LIMBS ? R->X.re[i + FP51_PACKED_WORDS] : 0), R->X.re[i],
        (i + FP51_PACKED_WORDS < FP51_LIMBS ? R->Z.im[i + FP51_PACKED_WORDS] : 0), R->Z.im[i],
        (i + FP51_PACKED_WORDS < FP51_LIMBS ? R->Z.re[i + FP51_PACKED_WORDS] : 0), R->Z.re[i]);
    }

    // Move to the row kernel, then derive the 3-isogeny coefficients.
    xTPLe(&vR, &R_tmp, &C24_A24plus, e - row - 1);
    get_3_isog_1x2x2x2w(&vR, &C24_A24plus, &coeff1_0);

    // Broadcast coeff0/coeff1 into the 8x1x1x1 evaluation layout.
    get_channel_4x2w(cf00, &coeff1_0, 0);
    get_channel_4x2w(cf01, &coeff1_0, 2);
    get_channel_4x2w(cf10, &coeff1_0, 4);
    get_channel_4x2w(cf11, &coeff1_0, 6);

    for (i = 0; i < FP51_LIMBS; i++) {
      coeff[0].re.limb[i] = VSET1(cf00[i]);
      coeff[0].im.limb[i] = VSET1(cf01[i]);
      coeff[1].re.limb[i] = VSET1(cf10[i]);
      coeff[1].im.limb[i] = VSET1(cf11[i]);
    }

    // Evaluate all packed image points and the live R point.
    eval_3_isog_8x1x1x1w(&P, coeff);

    // Lane 1 holds the image of the live R point for the next row.
    get_channel_8x1w(R->X.re, &P.X.re, 1);
    get_channel_8x1w(R->X.im, &P.X.im, 1);
    get_channel_8x1w(R->Z.re, &P.Z.re, 1);
    get_channel_8x1w(R->Z.im, &P.Z.im, 1);
    ec_point_51_normalize_boundary(R);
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
}

void vec_3isog_strategy(ec_point_51t *R, ec_point_51t *A24, ec_point_51t *pts, unsigned short eval_npts, unsigned e)
{
  fp4_t vR, C24_A24plus, coeff1_0;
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

  ec_point_51t stack[VEC_3ISOG_STRATEGY_STACK_BOUND];
  int stack_index[VEC_3ISOG_STRATEGY_STACK_BOUND];

  // Pack the starting codomain once; get_3_isog updates it in place each row.
  for (int i = 0; i < FP51_PACKED_WORDS; i++) {
    C24_A24plus.zmm[i] = _SET(
      (i + FP51_PACKED_WORDS < FP51_LIMBS ? A24->Z.im[i + FP51_PACKED_WORDS] : 0), A24->Z.im[i],
      (i + FP51_PACKED_WORDS < FP51_LIMBS ? A24->Z.re[i + FP51_PACKED_WORDS] : 0), A24->Z.re[i],
      (i + FP51_PACKED_WORDS < FP51_LIMBS ? A24->X.im[i + FP51_PACKED_WORDS] : 0), A24->X.im[i],
      (i + FP51_PACKED_WORDS < FP51_LIMBS ? A24->X.re[i + FP51_PACKED_WORDS] : 0), A24->X.re[i]);
  }

  for (int row = 1; row < e; row++) {
    const int target = e - row;

    // Current kernel point in 1x2x2x2 layout.
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
      vR.zmm[i] = _SET(
        (i + FP51_PACKED_WORDS < FP51_LIMBS ? R->X.im[i + FP51_PACKED_WORDS] : 0), R->X.im[i],
        (i + FP51_PACKED_WORDS < FP51_LIMBS ? R->X.re[i + FP51_PACKED_WORDS] : 0), R->X.re[i],
        (i + FP51_PACKED_WORDS < FP51_LIMBS ? R->Z.im[i + FP51_PACKED_WORDS] : 0), R->Z.im[i],
        (i + FP51_PACKED_WORDS < FP51_LIMBS ? R->Z.re[i + FP51_PACKED_WORDS] : 0), R->Z.re[i]);
    }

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

    assert(npts > 0);
    get_3_isog_1x2x2x2w(&vR, &C24_A24plus, &coeff1_0);

    // Evaluate stacked kernel points and image points with the new isogeny.
    eval_3isog_parallel_poke_highpar(stack, npts, pts, eval_npts, &coeff1_0);

    // Pop the previous R for the next row.
    *R = stack[npts - 1];
    ec_point_51_normalize_boundary(R);
    index = stack_index[npts - 1];
    npts--;
  }

  for (int i = 0; i < FP51_PACKED_WORDS; i++) {
    vR.zmm[i] = _SET(
      (i + FP51_PACKED_WORDS < FP51_LIMBS ? R->X.im[i + FP51_PACKED_WORDS] : 0), R->X.im[i],
      (i + FP51_PACKED_WORDS < FP51_LIMBS ? R->X.re[i + FP51_PACKED_WORDS] : 0), R->X.re[i],
      (i + FP51_PACKED_WORDS < FP51_LIMBS ? R->Z.im[i + FP51_PACKED_WORDS] : 0), R->Z.im[i],
      (i + FP51_PACKED_WORDS < FP51_LIMBS ? R->Z.re[i + FP51_PACKED_WORDS] : 0), R->Z.re[i]);
  }

  get_3_isog_1x2x2x2w(&vR, &C24_A24plus, &coeff1_0);

  // Final row: only the public image points remain.
  eval_3isog_parallel_poke_highpar(NULL, 0, pts, eval_npts, &coeff1_0);

  get_channel_4x2w(A24->X.re, &C24_A24plus, 0);
  get_channel_4x2w(A24->X.im, &C24_A24plus, 2);
  get_channel_4x2w(A24->Z.re, &C24_A24plus, 4);
  get_channel_4x2w(A24->Z.im, &C24_A24plus, 6);

#else
  assert(eval_npts == 6);
  vec_3isog(R, A24, pts, e);
#endif
}
