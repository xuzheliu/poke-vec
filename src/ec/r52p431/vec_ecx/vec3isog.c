#include "curve.h"
#include "curve_extras.h"
#include "fp.h"
#include "fp431_vec.h"
#include <immintrin.h>
#include <assert.h>
#include <stdio.h>
#include "fp2.h"
#include "fp2_52.h"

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

  // Carry both halves in parallel, retaining the signed high top limb.
  // RADIX-52 needs the split carry propagated through the high half too:
  // a 53-bit limb would lose its high bit in the next IFMA multiply.

  c = VSRA(r0, FP52_RADIX); r0 = VAND(r0, fp52_mask); r1 = VADD(r1, c);
  c = VSRA(r1, FP52_RADIX); r1 = VAND(r1, fp52_mask); r2 = VADD(r2, c);
  c = VSRA(r2, FP52_RADIX); r2 = VAND(r2, fp52_mask); r3 = VADD(r3, c);
  c = VSRA(r3, FP52_RADIX); r3 = VMAND(r3, 0x55, r3, fp52_mask); r4 = VMADD(r4, 0x55, r4, c);
  c = VSRA(r4, FP52_RADIX); r4 = VAND(r4, fp52_mask);
  r0 = VMADD(r0, 0xAA, r0, VSHUF(c, 0x4E));
  c = VSRA(r0, FP52_RADIX); r0 = VMAND(r0, 0xAA, r0, fp52_mask); r1 = VMADD(r1, 0xAA, r1, c);
  c = VSRA(r1, FP52_RADIX); r1 = VMAND(r1, 0xAA, r1, fp52_mask); r2 = VMADD(r2, 0xAA, r2, c);
  c = VSRA(r2, FP52_RADIX); r2 = VMAND(r2, 0xAA, r2, fp52_mask); r3 = VMADD(r3, 0xAA, r3, c);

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

  // Carry both halves in parallel, retaining the signed high top limb.
  // RADIX-52 needs the split carry propagated through the high half too:
  // a 53-bit limb would lose its high bit in the next IFMA multiply.

  c = VSRA(r0, FP52_RADIX); r0 = VAND(r0, fp52_mask); r1 = VADD(r1, c);
  c = VSRA(r1, FP52_RADIX); r1 = VAND(r1, fp52_mask); r2 = VADD(r2, c);
  c = VSRA(r2, FP52_RADIX); r2 = VAND(r2, fp52_mask); r3 = VADD(r3, c);
  c = VSRA(r3, FP52_RADIX); r3 = VMAND(r3, 0x55, r3, fp52_mask); r4 = VMADD(r4, 0x55, r4, c);
  c = VSRA(r4, FP52_RADIX); r4 = VAND(r4, fp52_mask);
  r0 = VMADD(r0, 0xAA, r0, VSHUF(c, 0x4E));
  c = VSRA(r0, FP52_RADIX); r0 = VMAND(r0, 0xAA, r0, fp52_mask); r1 = VMADD(r1, 0xAA, r1, c);
  c = VSRA(r1, FP52_RADIX); r1 = VMAND(r1, 0xAA, r1, fp52_mask); r2 = VMADD(r2, 0xAA, r2, c);
  c = VSRA(r2, FP52_RADIX); r2 = VMAND(r2, 0xAA, r2, fp52_mask); r3 = VMADD(r3, 0xAA, r3, c);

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

  // Carry both halves in parallel, retaining the signed high top limb.
  // RADIX-52 needs the split carry propagated through the high half too:
  // a 53-bit limb would lose its high bit in the next IFMA multiply.

  c = VSRA(r0, FP52_RADIX); r0 = VAND(r0, fp52_mask); r1 = VADD(r1, c);
  c = VSRA(r1, FP52_RADIX); r1 = VAND(r1, fp52_mask); r2 = VADD(r2, c);
  c = VSRA(r2, FP52_RADIX); r2 = VAND(r2, fp52_mask); r3 = VADD(r3, c);
  c = VSRA(r3, FP52_RADIX); r3 = VMAND(r3, 0x55, r3, fp52_mask); r4 = VMADD(r4, 0x55, r4, c);
  c = VSRA(r4, FP52_RADIX); r4 = VAND(r4, fp52_mask);
  r0 = VMADD(r0, 0xAA, r0, VSHUF(c, 0x4E));
  c = VSRA(r0, FP52_RADIX); r0 = VMAND(r0, 0xAA, r0, fp52_mask); r1 = VMADD(r1, 0xAA, r1, c);
  c = VSRA(r1, FP52_RADIX); r1 = VMAND(r1, 0xAA, r1, fp52_mask); r2 = VMADD(r2, 0xAA, r2, c);
  c = VSRA(r2, FP52_RADIX); r2 = VMAND(r2, 0xAA, r2, fp52_mask); r3 = VMADD(r3, 0xAA, r3, c);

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
fp4_cond_sub_4p_local(fp4_52 *r, const fp4_52 *a)
{
  fp4_52 four_p, diff;
  __mmask8 borrow_pair, sub_mask;

  four_p.zmm[0] = VSET(P52_X4[5], P52_X4[0], P52_X4[5], P52_X4[0], P52_X4[5], P52_X4[0], P52_X4[5], P52_X4[0]);
  four_p.zmm[1] = VSET(P52_X4[6], P52_X4[1], P52_X4[6], P52_X4[1], P52_X4[6], P52_X4[1], P52_X4[6], P52_X4[1]);
  four_p.zmm[2] = VSET(P52_X4[7], P52_X4[2], P52_X4[7], P52_X4[2], P52_X4[7], P52_X4[2], P52_X4[7], P52_X4[2]);
  four_p.zmm[3] = VSET(P52_X4[8], P52_X4[3], P52_X4[8], P52_X4[3], P52_X4[8], P52_X4[3], P52_X4[8], P52_X4[3]);
  four_p.zmm[4] = VSET(0, P52_X4[4], 0, P52_X4[4], 0, P52_X4[4], 0, P52_X4[4]);
  borrow_pair = mp_sub4x2w(&diff, a, &four_p);
  sub_mask = (uint8_t)(~borrow_pair);
  for (int i = 0; i < 5; i++) {
    r->zmm[i] = VMBLEND(sub_mask, a->zmm[i], diff.zmm[i]);
  }
  r->zmm[4] = VZMOV(MASK_LO, r->zmm[4]);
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

  mp_add4x2w(r, a_ptr, b_ptr);      // inputs [4p], raw sum [8p]
  fp4_cond_sub_4p_local(r, r);       // output [4p]
}

static void fp4_carry2_4x2w(fp4_52 *r)
{
  const __m512i mask = VSET1(FP52_MASK);
  __m512i carry;

  for (int i = 0; i < 4; i++) {
    carry = VSRA(r->zmm[i], FP52_RADIX);
    r->zmm[i] = VMAND(r->zmm[i], 0x55, r->zmm[i], mask);
    r->zmm[i + 1] = VMADD(r->zmm[i + 1], 0x55, r->zmm[i + 1], carry);
  }
  carry = VSRA(r->zmm[4], FP52_RADIX);
  r->zmm[4] = VMAND(r->zmm[4], 0x55, r->zmm[4], mask);
  r->zmm[0] = VMADD(r->zmm[0], 0xAA, r->zmm[0], VSHUF(carry, 0x4E));
  for (int i = 0; i < 3; i++) {
    carry = VSRA(r->zmm[i], FP52_RADIX);
    r->zmm[i] = VMAND(r->zmm[i], 0xAA, r->zmm[i], mask);
    r->zmm[i + 1] = VMADD(r->zmm[i + 1], 0xAA, r->zmm[i + 1], carry);
  }
}

/* AVXSIKE fpadd_4x2w: inputs/output in [0, 2p), with fully carried limbs. */
static void
fpadd_4x2w(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
  fp4_52 t;
  __m512i two_p[5], smask;

  for (int i = 0; i < 5; i++) {
    const uint64_t hi_p = i + 5 < FP52_LIMBS ? P52_X2[i + 5] : 0;
    two_p[i] = VSET(hi_p, P52_X2[i], hi_p, P52_X2[i],
                    hi_p, P52_X2[i], hi_p, P52_X2[i]);
    t.zmm[i] = VSUB(VADD(a->zmm[i], b->zmm[i]), two_p[i]);
  }
  fp4_carry2_4x2w(&t);
  smask = VSHUF(VSRA(t.zmm[FP52_LIMBS - 5 - 1], 63), 0xEE);
  for (int i = 0; i < 5; i++) {
    t.zmm[i] = VADD(t.zmm[i], VAND(two_p[i], smask));
  }

  /* Raw field helpers require every limb carried, including across lane pairs. */
  fp4_carry2_4x2w(&t);
  t.zmm[5 - 1] = VZMOV(MASK_LO, t.zmm[5 - 1]);
  *r = t;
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
  fpadd_4x2w(&t1, &t1, &t1);       //          t1 = 8X^2               | -8XZ          [2p]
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
  fpadd_4x2w(&t1, &t1, &t1);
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

  near_2p.zmm[0] = VSET(P52_X2[5], P52_X2[0], P52_X2[5], P52_X2[0], P52_X2[5], P52_X2[0], P52_X2[5], P52_X2[0]);
  near_2p.zmm[1] = VSET(P52_X2[6], P52_X2[1], P52_X2[6], P52_X2[1], P52_X2[6], P52_X2[1], P52_X2[6], P52_X2[1]);
  near_2p.zmm[2] = VSET(P52_X2[7], P52_X2[2], P52_X2[7], P52_X2[2], P52_X2[7], P52_X2[2], P52_X2[7], P52_X2[2]);
  near_2p.zmm[3] = VSET(P52_X2[8], P52_X2[3], P52_X2[8], P52_X2[3], P52_X2[8], P52_X2[3], P52_X2[8], P52_X2[3]);
  near_2p.zmm[4] = VSET(0, P52_X2[4], 0, P52_X2[4], 0, P52_X2[4], 0, P52_X2[4]);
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
  fpadd_4x2w(&t3, &t3, &t3);         //  t3 = 2(X+Z)^2           | 8XZ                 [2p]
  fp2mix1_2x2x2w(&t4, &t1, &t2);             //  t4 = (X-Z)^2            | 4XZ                 [2p]
  fp2_mul_2x2x2w(&t4, C24_A24plus, &t4);//  t4 = C(X-Z)^2           | 4AXZ                [2p]
  fp2mix4_2x2x2w(&t1, &t2, &t4, &t2, &t1);     //  t1 = C(X-Z)^2           | 2X                  [2p]
                                          //  t2 = (X+Z)^2            | 2X                  [2p]

  // Form the two squared factors for tripling.
  fp2_mul_2x2x2w(&t1, &t1, &t2);         // !t1 = C(X^2-Z^2)^2       | 4X^2                [2p]
  vec_blend_4x2w(&t2, &t3, &t1, 0x0F);       //  t2 = 2(X+Z)^2           | 4X^2                [2p]
  fpadd_4x2w(&t2, &t2, &t3);         //  t2 = 4(X+Z)^2           | 4X^2+8XZ            [2p]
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
  fpadd_4x2w(&t3, &t3, &t3);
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
  fpadd_4x2w(&t2, &t2, &t3);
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

  for (i = 0; i < e; i++) {
    xTPL_1x2x2x2w(vP, vP, C24_A24plus);
  }

  get_channel_4x2w(Q->X.re, vP, 4);
  get_channel_4x2w(Q->X.im, vP, 6);
  get_channel_4x2w(Q->Z.re, vP, 0);
  get_channel_4x2w(Q->Z.im, vP, 2);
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
  mp2_add_8x1x1w(&t0, &Q->X, &Q->Z);   // t0 = X+Z [4p], consumed by mul
  mp2_subadd2p_8x1x1w(&t1, &Q->X, &Q->Z); // t1 = X-Z [4p], consumed by mul

  // Apply isogeny coefficients.
  fp2_mul_8x1x1w(&t0, &coeff[0], &t0);     // t0 = coeff0*(X+Z)
  fp2_mul_8x1x1w(&t1, &coeff[1], &t1);     // t1 = coeff1*(X-Z)

  // Sum/difference, square, then multiply by the original projective coords.
  mp2_add_8x1x1w(&t2, &t0, &t1);       // t2 = coeff0*(X+Z) + coeff1*(X-Z) [4p], consumed by sqr
  mp2_subadd2p_8x1x1w(&t3, &t1, &t0);     // t3 = coeff1*(X-Z) - coeff0*(X+Z) [4p], consumed by sqr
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

  mp2_add_8x1x1w(&t0, &Q->X, &Q->Z);
  *x_plus_z = t0;
  mp2_subadd2p_8x1x1w(&t1, &Q->X, &Q->Z);
  *x_minus_z = t1;
  fp2_mul_8x1x1w(&t0, &coeff[0], &t0);
  *c0_x_plus_z = t0;
  fp2_mul_8x1x1w(&t1, &coeff[1], &t1);
  *c1_x_minus_z = t1;
  mp2_add_8x1x1w(&t2, &t0, &t1);
  *sum = t2;
  mp2_subadd2p_8x1x1w(&t3, &t1, &t0);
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
void vec_3isog(ec_point_52t *R, ec_point_52t *A24, ec_point_52t *pts, uint8_t e)
{
  fp4_52 vR, C24_A24plus, coeff1_0;
  int i;
  ec_point_52t R_tmp;
  vfp2_t coeff[2];
  vpoint_proj_t P;
  fp52_t cf00, cf01, cf10, cf11;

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

  for (int row = 0; row < e; row++) {
    // Repack the current kernel point in the layout expected by xTPLe/get_3_isog.
    for (i = 0; i < 5; i++) {
      vR.zmm[i] = _SET(
        (i + 5 < FP52_LIMBS ? R->X.im[i + 5] : 0), R->X.im[i],
        (i + 5 < FP52_LIMBS ? R->X.re[i + 5] : 0), R->X.re[i],
        (i + 5 < FP52_LIMBS ? R->Z.im[i + 5] : 0), R->Z.im[i],
        (i + 5 < FP52_LIMBS ? R->Z.re[i + 5] : 0), R->Z.re[i]);
    }

    // Move to the row kernel, then derive the 3-isogeny coefficients.
    xTPLe(&vR, &R_tmp, &C24_A24plus, e - row - 1);
    get_3_isog_1x2x2x2w(&vR, &C24_A24plus, &coeff1_0);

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

    // Evaluate all packed image points and the live R point.
    eval_3_isog_8x1x1x1w(&P, coeff);

    // Evaluation returns carried coordinates <2p; repack them directly next row.
    get_channel_8x1w(R->X.re, &P.X.re, 1);
    get_channel_8x1w(R->X.im, &P.X.im, 1);
    get_channel_8x1w(R->Z.re, &P.Z.re, 1);
    get_channel_8x1w(R->Z.im, &P.Z.im, 1);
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

  // Pack the starting codomain once; get_3_isog updates it in place each row.
  for (int i = 0; i < 5; i++) {
    C24_A24plus.zmm[i] = _SET(
      (i + 5 < FP52_LIMBS ? A24->Z.im[i + 5] : 0), A24->Z.im[i],
      (i + 5 < FP52_LIMBS ? A24->Z.re[i + 5] : 0), A24->Z.re[i],
      (i + 5 < FP52_LIMBS ? A24->X.im[i + 5] : 0), A24->X.im[i],
      (i + 5 < FP52_LIMBS ? A24->X.re[i + 5] : 0), A24->X.re[i]);
  }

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
    // Evaluation already returns carried coordinates <2p for xTPL/get_3_isog.
    *R = stack[npts - 1];
    index = stack_index[npts - 1];
    npts--;
  }

  for (int i = 0; i < 5; i++) {
    vR.zmm[i] = _SET(
      (i + 5 < FP52_LIMBS ? R->X.im[i + 5] : 0), R->X.im[i],
      (i + 5 < FP52_LIMBS ? R->X.re[i + 5] : 0), R->X.re[i],
      (i + 5 < FP52_LIMBS ? R->Z.im[i + 5] : 0), R->Z.im[i],
      (i + 5 < FP52_LIMBS ? R->Z.re[i + 5] : 0), R->Z.re[i]);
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
