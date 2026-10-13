#include <string.h>
#include "curve.h"
#include "curve_extras.h"
#include "fp.h"
#include "fpx.h"
#include <immintrin.h>
#include <assert.h>
#include <stdio.h>
#include "fp2.h"
#include "fpx.h"

/* Loop invariant: X<2p, Z<3p. Use M8,S6,S6,M8 with carried limbs.
 * The only intermediate contraction is sq0.re; addition Z slots stay <3p.
 * Exact bounds, including correlated products, are in ladder-range-proof.py. */
static void CDBL2CADD_2x4x1x1w(vfp2_t *sq1, vfp2_t *F,
                               const vfp2_t *left_raw,
                               const vfp2_t *right_raw,
                               const vfp2_t left_base[2],
                               int bit)
{
  const __m512i mask = VSET1(FP51_MASK);
  const __m512i idx0 = VSET(15, 13, 4, 5, 11, 9, 0, 1);
  const __m512i idx1 = VSET(14, 12, 5, 4, 10, 8, 1, 0);
  const __m512i idxm = VSET(7, 6, 4, 12, 3, 2, 0, 8);
  vfp2_t left, right, c, h, sq0_in, sq0, u, sq1_in, final_l, final_r;

  /* In each four-slot group, high to low: left = [b,a,b,a],
   * a=X0+Z0, b=X0-Z0+bias. Form the reversed Hadamard directly. */
  for (int i = 0; i < FP51_LIMBS; i++) {
    __m512i ar = left_raw->re.limb[i], ai = left_raw->im.limb[i];
    __m512i tr = VPERM(ar, 0xb1), ti = VPERM(ai, 0xb1);
    __m512i zr = VMADD(ar, 0x55, ar, tr), zi = VMADD(ai, 0x55, ai, ti);
    zr = VMADD(zr, 0xaa, ar, VSET1(P51_X3[i]));
    zi = VMADD(zi, 0xaa, ai, VSET1(P51_X3[i]));
    left.re.limb[i] = VMSUB(zr, 0xaa, zr, tr);
    left.im.limb[i] = VMSUB(zi, 0xaa, zi, ti);
  }
  for (int i = 0; i < FP51_LIMBS - 1; i++) {
    left.re.limb[i + 1] = VADD(left.re.limb[i + 1], VSRA(left.re.limb[i], FP51_RADIX));
    left.im.limb[i + 1] = VADD(left.im.limb[i + 1], VSRA(left.im.limb[i], FP51_RADIX));
    left.re.limb[i] = VAND(left.re.limb[i], mask); left.im.limb[i] = VAND(left.im.limb[i], mask);
  }

  /* right = [S1+,S1-,T+,T-]. Keep the subtraction bias in masked arithmetic. */
  for (int i = 0; i < FP51_LIMBS; i++) {
    __m512i ar = right_raw->re.limb[i], ai = right_raw->im.limb[i];
    __m512i tr = VPERM(ar, 0xb1), ti = VPERM(ai, 0xb1);
    __m512i zr = VMADD(ar, 0xaa, ar, tr), zi = VMADD(ai, 0xaa, ai, ti);
    zr = VMADD(zr, 0x55, tr, VSET1(P51_X3[i]));
    zi = VMADD(zi, 0x55, ti, VSET1(P51_X3[i]));
    right.re.limb[i] = VMSUB(zr, 0x55, zr, ar);
    right.im.limb[i] = VMSUB(zi, 0x55, zi, ai);
  }
  for (int i = 0; i < FP51_LIMBS - 1; i++) {
    right.re.limb[i + 1] = VADD(right.re.limb[i + 1], VSRA(right.re.limb[i], FP51_RADIX));
    right.im.limb[i + 1] = VADD(right.im.limb[i + 1], VSRA(right.im.limb[i], FP51_RADIX));
    right.re.limb[i] = VAND(right.re.limb[i], mask); right.im.limb[i] = VAND(right.im.limb[i], mask);
  }
  fp2_mul_8x1x1w(&c, &left, &right);             // re<2p, im<2.811p
  /* c.re<2p, c.im<(1+50/rho)p<3p. Use distinct component biases. */

  /* h = [r+,r-,s+,s-], re<4p and im<5.812p.
   * One carry pass handles both the sums and the differences. */
  for (int i = 0; i < FP51_LIMBS; i++) {
    __m512i ar = c.re.limb[i], ai = c.im.limb[i];
    __m512i tr = VPERM(ar, 0xb1), ti = VPERM(ai, 0xb1);
    __m512i zr = VMADD(ar, 0xaa, ar, tr), zi = VMADD(ai, 0xaa, ai, ti);
    zr = VMADD(zr, 0x55, tr, VSET1(P51_X2[i]));
    zi = VMADD(zi, 0x55, ti, VSET1(P51_X3[i]));
    h.re.limb[i] = VMSUB(zr, 0x55, zr, ar);
    h.im.limb[i] = VMSUB(zi, 0x55, zi, ai);
  }
  for (int i = 0; i < FP51_LIMBS - 1; i++) {
    h.re.limb[i + 1] = VADD(h.re.limb[i + 1], VSRA(h.re.limb[i], FP51_RADIX));
    h.im.limb[i + 1] = VADD(h.im.limb[i + 1], VSRA(h.im.limb[i], FP51_RADIX));
    h.re.limb[i] = VAND(h.re.limb[i], mask); h.im.limb[i] = VAND(h.im.limb[i], mask);
  }
  for (int i = 0; i < FP51_LIMBS; i++) {
    sq0_in.re.limb[i] = _mm512_permutex2var_epi64(left.re.limb[i], idx0, h.re.limb[i]);
    sq0_in.im.limb[i] = _mm512_permutex2var_epi64(left.im.limb[i], idx0, h.im.limb[i]);
  }                                              // [r+,s+,a,b]
  fp2_sqr6p_8x1x1w(&sq0, &sq0_in);                 // [N1,NT,a^2,b^2], re<3.318p, im<2.811p
  /* Raw doubling squares: re<3.318p, im<2.811p. Contract only re.
   * This gives sigma.re,eps.re<4p; sigma.im<5.622p, eps.im<5.812p. */
  fp_condsub_8x1w(&sq0.re, &sq0.re, P51_X2);

  /* u = [N1,NT,sigma,eps]. Preserve the addition numerators while forming
   * sigma=a^2+b^2 and eps=a^2-b^2+(2p,3p) in lanes 1:0 and 5:4. */
  for (int i = 0; i < FP51_LIMBS; i++) {
    __m512i ar = sq0.re.limb[i], ai = sq0.im.limb[i];
    __m512i tr = VPERM(ar, 0xb1), ti = VPERM(ai, 0xb1);
    __m512i zr = VMADD(ar, 0x22, ar, tr), zi = VMADD(ai, 0x22, ai, ti);
    zr = VMADD(zr, 0x11, tr, VSET1(P51_X2[i]));
    zi = VMADD(zi, 0x11, ti, VSET1(P51_X3[i]));
    u.re.limb[i] = VMSUB(zr, 0x11, zr, ar);
    u.im.limb[i] = VMSUB(zi, 0x11, zi, ai);
  }
  for (int i = 0; i < FP51_LIMBS - 1; i++) {
    u.re.limb[i + 1] = VADD(u.re.limb[i + 1], VSRA(u.re.limb[i], FP51_RADIX));
    u.im.limb[i + 1] = VADD(u.im.limb[i + 1], VSRA(u.im.limb[i], FP51_RADIX));
    u.re.limb[i] = VAND(u.re.limb[i], mask); u.im.limb[i] = VAND(u.im.limb[i], mask);
  }
  for (int i = 0; i < FP51_LIMBS; i++) {
    sq1_in.re.limb[i] = _mm512_permutex2var_epi64(u.re.limb[i], idx1, h.re.limb[i]);
    sq1_in.im.limb[i] = _mm512_permutex2var_epi64(u.im.limb[i], idx1, h.im.limb[i]);
  }                                              // [r-,s-,sigma,eps], re<4p, im<5.812p
  fp2_sqr6p_8x1x1w(sq1, &sq1_in);                  // [D1,DT,sigma^2,eps^2] <3p
  /* All sq1 slots: re<2.775p, im<2.684p. Preserve these bounds. */

  for (int i = 0; i < FP51_LIMBS; i++) {
    final_l.re.limb[i] = VMMOV(left_base[bit].re.limb[i], 0x22, u.re.limb[i]);
    final_l.im.limb[i] = VMMOV(left_base[bit].im.limb[i], 0x22, u.im.limb[i]);
    final_r.re.limb[i] = _mm512_permutex2var_epi64(u.re.limb[i], idxm, sq1->re.limb[i]);
    final_r.im.limb[i] = _mm512_permutex2var_epi64(u.im.limb[i], idxm, sq1->im.limb[i]);
  }                                              // [invP,invD,sigma,A] * [N1,NT,eps,eps^2]
  /* Fixed factors <2p restore X1/XT and A*eps^2 below 2p.
   * sigma*eps is correlated: real numerator in (-18.583,9)p^2,
   * imaginary numerator <28.864p^2, hence re<2p, im<2.046p. */
  fp2_mul_8x1x1w(F, &final_l, &final_r);
}

static void cubical_postmix_8x1w(vfp2_t *state_l_next, vfp2_t *state_r_next,
                                 const vfp2_t *sq1, const vfp2_t *F)
{
  const __m512i mask = VSET1(FP51_MASK);
  const __m512i idxp = VSET(5, 13, 5, 13, 1, 9, 1, 9);
  const __m512i idxq = VSET(4, 12, 4, 12, 0, 8, 0, 8);
  const __m512i idxr = VSET(15, 7, 14, 6, 11, 3, 10, 2);

  /* X=sigma^2-eps^2+3p <5.775p and Z=2*sigma*eps+A*eps^2 <6p.
   * Addition X<2p, Z<3p. Keep the 4*cDBL representative. */
  for (int i = 0; i < FP51_LIMBS; i++) {
    __m512i pr = _mm512_permutex2var_epi64(sq1->re.limb[i], idxp, F->re.limb[i]);
    __m512i pi = _mm512_permutex2var_epi64(sq1->im.limb[i], idxp, F->im.limb[i]);
    __m512i qr = _mm512_permutex2var_epi64(sq1->re.limb[i], idxq, F->re.limb[i]);
    __m512i qi = _mm512_permutex2var_epi64(sq1->im.limb[i], idxq, F->im.limb[i]);
    __m512i tr = VMADD(pr, 0x55, pr, pr), ti = VMADD(pi, 0x55, pi, pi);
    tr = VMADD(tr, 0xaa, tr, VSET1(P51_X3[i]));
    ti = VMADD(ti, 0xaa, ti, VSET1(P51_X3[i]));
    __m512i zr = VADD(tr, qr), zi = VADD(ti, qi);
    state_l_next->re.limb[i] = VMSUB(zr, 0xaa, tr, qr);
    state_l_next->im.limb[i] = VMSUB(zi, 0xaa, ti, qi);
    state_r_next->re.limb[i] = _mm512_permutex2var_epi64(sq1->re.limb[i], idxr, F->re.limb[i]);
    state_r_next->im.limb[i] = _mm512_permutex2var_epi64(sq1->im.limb[i], idxr, F->im.limb[i]);
  }                                              // left=[X0,Z0,X0,Z0], right=[X1,D1,XT,DT]
  for (int i = 0; i < FP51_LIMBS - 1; i++) {
    state_l_next->re.limb[i + 1] = VADD(state_l_next->re.limb[i + 1], VSRA(state_l_next->re.limb[i], FP51_RADIX));
    state_l_next->im.limb[i + 1] = VADD(state_l_next->im.limb[i + 1], VSRA(state_l_next->im.limb[i], FP51_RADIX));
    state_l_next->re.limb[i] = VAND(state_l_next->re.limb[i], mask);
    state_l_next->im.limb[i] = VAND(state_l_next->im.limb[i], mask);
  }
  /* Both coordinates <6p: subtract 3p, then 2p, to restore <2p. */
  fp_condsub_8x1w(&state_l_next->re, &state_l_next->re, P51_X3);
  fp_condsub_8x1w(&state_l_next->re, &state_l_next->re, P51_X2);
  fp_condsub_8x1w(&state_l_next->im, &state_l_next->im, P51_X3);
  fp_condsub_8x1w(&state_l_next->im, &state_l_next->im, P51_X2);
}


void cubical_ladder2x4x1x1w(ec_point_51t *QnP,
                                ec_point_51t *nP,
                                ec_point_51t *PnQ,
                                ec_point_51t *nQ,
                                const ec_point_51t *P,
                                const ec_point_51t *Q,
                                const ec_point_51t *PQ,
                                const fp2_vec_t *ixP,
                                const fp2_vec_t *ixQ,
                                const fp2_vec_t *ixPQ,
                                const fp2_vec_t *A,
                                const digit_t *m,
                                size_t mbitlen)
{
  vfp2_t state_l, state_r, sq1, F, m1_l_base[2];
  int prevbit = 0;

  (void)PQ;
  // Keep the production dlog ladder state packed so each bit only needs swap,
  // Hadamard, round, and postmix.
  // Packed-state layout used by the dlog path:
  //   state_l, lanes 7..0: < 1 | 0 | 1 | 0 | 1 | 0 | 1 | 0 >.
  //   state_r, lanes 7..0: < PX | PZ | QX | QZ | QX | QZ | PX | PZ >.
  for (int i = 0; i < FP51_LIMBS; i++) {
    state_l.re.limb[i] = _SET(ONE_51[i], 0, ONE_51[i], 0,
                              ONE_51[i], 0, ONE_51[i], 0);
    state_l.im.limb[i] = VZERO;
    state_r.re.limb[i] = _SET(P->X.re[i], P->Z.re[i], Q->X.re[i], Q->Z.re[i],
                              Q->X.re[i], Q->Z.re[i], P->X.re[i], P->Z.re[i]);
    state_r.im.limb[i] = _SET(P->X.im[i], P->Z.im[i], Q->X.im[i], Q->Z.im[i],
                              Q->X.im[i], Q->Z.im[i], P->X.im[i], P->Z.im[i]);
  }
  // m1_l_base[0/1] are the public bit=0/1 left templates:
  // lanes 7..0 = < ixP | ixQ/ixPQ | sigma | A | ixQ | ixP/ixPQ | sigma | A >,
  // with the sigma lanes filled later by CDBL2CADD_2x4x1x1w.
  for (int i = 0; i < FP51_LIMBS; i++) {
    m1_l_base[0].re.limb[i] = _SET(ixP->re[i], ixQ->re[i], 0, A->re[i],
                                   ixQ->re[i], ixP->re[i], 0, A->re[i]);
    m1_l_base[0].im.limb[i] = _SET(ixP->im[i], ixQ->im[i], 0, A->im[i],
                                   ixQ->im[i], ixP->im[i], 0, A->im[i]);
    m1_l_base[1].re.limb[i] = _SET(ixP->re[i], ixPQ->re[i], 0, A->re[i],
                                   ixQ->re[i], ixPQ->re[i], 0, A->re[i]);
    m1_l_base[1].im.limb[i] = _SET(ixP->im[i], ixPQ->im[i], 0, A->im[i],
                                   ixQ->im[i], ixPQ->im[i], 0, A->im[i]);
  }

  for (size_t i = mbitlen; i > 0; i--) {
    int bit = (m[(i - 1) >> 6] >> ((i - 1) & (RADIX - 1))) & 1;
    int swap = bit ^ prevbit;

    prevbit = bit;
    {
      vfp2_t old_l, old_r;
      const __mmask8 all_mask = ((uint8_t)(-(swap))) & 0xFF;
      const __mmask8 r_mask = ((uint8_t)(-(swap))) & 0xCC;

      // Conditional cubical ladder swap in the packed-state representation.
      // state_l takes selected pieces from old state_r, while state_r receives the
      // corresponding old state_l slots. Both masks cover whole point slots.
      old_l = state_l;
      old_r = state_r;

      for (int i = 0; i < FP51_LIMBS; i++) {
        state_l.re.limb[i] = VMPERM(state_l.re.limb[i], all_mask, old_r.re.limb[i], 0xee);
        state_l.im.limb[i] = VMPERM(state_l.im.limb[i], all_mask, old_r.im.limb[i], 0xee);
        state_r.re.limb[i] = VMMOV(state_r.re.limb[i], r_mask, old_l.re.limb[i]);
        state_r.im.limb[i] = VMMOV(state_r.im.limb[i], r_mask, old_l.im.limb[i]);
      }
    }
    CDBL2CADD_2x4x1x1w(&sq1, &F, &state_l, &state_r, m1_l_base, bit);
    cubical_postmix_8x1w(&state_l, &state_r, &sq1, &F);
  }

  {
    vfp2_t old_l, old_r;
    const __mmask8 all_mask = ((uint8_t)(-(prevbit))) & 0xFF;
    const __mmask8 r_mask = ((uint8_t)(-(prevbit))) & 0xCC;

    // Final cubical ladder swap in the packed-state representation.
    // state_l takes selected pieces from old state_r, while state_r receives the
    // corresponding old state_l slots. Both masks cover whole point slots.
    old_l = state_l;
    old_r = state_r;

    for (int i = 0; i < FP51_LIMBS; i++) {
      state_l.re.limb[i] = VMPERM(state_l.re.limb[i], all_mask, old_r.re.limb[i], 0xee);
      state_l.im.limb[i] = VMPERM(state_l.im.limb[i], all_mask, old_r.im.limb[i], 0xee);
      state_r.re.limb[i] = VMMOV(state_r.re.limb[i], r_mask, old_l.re.limb[i]);
      state_r.im.limb[i] = VMMOV(state_r.im.limb[i], r_mask, old_l.im.limb[i]);
    }
  }

  /* Recover the public <2p boundary once, after all loop feedback. */
  fp_condsub_8x1w(&state_l.re, &state_l.re, P51);
  fp_condsub_8x1w(&state_l.im, &state_l.im, P51);
  fp_condsub_8x1w(&state_r.re, &state_r.re, P51);
  fp_condsub_8x1w(&state_r.im, &state_r.im, P51);

  // Final packed lanes hold Q-nP/nP and P-nQ/nQ in state_r/state_l respectively.
  get_channel_8x1w(QnP->X.re, &state_r.re, 5);
  get_channel_8x1w(QnP->X.im, &state_r.im, 5);
  get_channel_8x1w(QnP->Z.re, &state_r.re, 4);
  get_channel_8x1w(QnP->Z.im, &state_r.im, 4);
  get_channel_8x1w(nP->X.re, &state_l.re, 7);
  get_channel_8x1w(nP->X.im, &state_l.im, 7);
  get_channel_8x1w(nP->Z.re, &state_l.re, 6);
  get_channel_8x1w(nP->Z.im, &state_l.im, 6);
  get_channel_8x1w(PnQ->X.re, &state_r.re, 1);
  get_channel_8x1w(PnQ->X.im, &state_r.im, 1);
  get_channel_8x1w(PnQ->Z.re, &state_r.re, 0);
  get_channel_8x1w(PnQ->Z.im, &state_r.im, 0);
  get_channel_8x1w(nQ->X.re, &state_l.re, 3);
  get_channel_8x1w(nQ->X.im, &state_l.im, 3);
  get_channel_8x1w(nQ->Z.re, &state_l.re, 2);
  get_channel_8x1w(nQ->Z.im, &state_l.im, 2);
}
