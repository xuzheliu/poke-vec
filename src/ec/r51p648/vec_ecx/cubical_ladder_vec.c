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

// Each X/Z pair has X<4p, Z<6p at the loop boundary.
// +8p gives X+Z<10p and X-Z+8p<12p; fresh-product pairs use +2p.
static void mp_hadamard_8x1w(fp8_t *r, const fp8_t *a, const uint64_t bias[FP51_LIMBS])
{
  const __m512i fp51_mask = VSET1(FP51_MASK);

  for (int i = 0; i < FP51_LIMBS; i++) {
    __m512i t = VSHUF(a->limb[i], 0x4E);
    __m512i ri = VMBLEND(0x55, a->limb[i], VSET1(bias[i]));

    ri = VADD(ri, t);
    r->limb[i] = VMSUB(ri, 0x55, ri, a->limb[i]);
  }

  for (int i = 0; i < FP51_LIMBS - 1; i++) {
    r->limb[i + 1] = VADD(r->limb[i + 1], VSRA(r->limb[i], FP51_RADIX));
    r->limb[i] = VAND(r->limb[i], fp51_mask);
  }
}

/* Fp2 slots 1 and 3 occupy lane pairs 5:4 and 1:0. */

static void CDBL2CADD_2x4x1x1w(vfp2_t *sq1, vfp2_t *F,
                               const vfp2_t *left_raw,
                               const vfp2_t *right_raw,
                               const vfp2_t left_base[2],
                               int bit)
{
  const vfp2_t *base = &left_base[bit];
  vfp2_t left, right;
  vfp2_t c, c_pair, prod_plus, prod_diff, prod_diff_pair, prod;
  vfp2_t sq0_in, sq0, se_pair, se_plus, se_diff, sigma_eps;
  vfp2_t sq1_in, final_l, final_r;

  {
      mp_hadamard_8x1w(&left.re, &left_raw->re, P51_X8);
      mp_hadamard_8x1w(&left.im, &left_raw->im, P51_X8);
  }
  {
      mp_hadamard_8x1w(&right.re, &right_raw->re, P51_X8);
      mp_hadamard_8x1w(&right.im, &right_raw->im, P51_X8);
  }
  for (int i = 0; i < FP51_LIMBS; i++) {
    left.re.limb[i] = VPERM(left.re.limb[i], 0xb1);
    left.im.limb[i] = VPERM(left.im.limb[i], 0xb1);
  }                                                    // left/right = round input Hadamards [12p]

  fp2_mul_8x1x1w(&c, &left, &right);                   // c = pairwise product terms [2p]

  for (int i = 0; i < FP51_LIMBS; i++) {
    c_pair.re.limb[i] = VPERM(c.re.limb[i], 0xb1);
    c_pair.im.limb[i] = VPERM(c.im.limb[i], 0xb1);
  }
  mp2_add_8x1x1w(&prod_plus, &c, &c_pair);         // prod_plus = c + pair(c) [4p]
  mp2_subadd2p_8x1x1w(&prod_diff, &c, &c_pair);       // prod_diff = c - pair(c) [4p]
  for (int i = 0; i < FP51_LIMBS; i++) {
    prod_diff_pair.re.limb[i] = VPERM(prod_diff.re.limb[i], 0xdd);
    prod_diff_pair.im.limb[i] = VPERM(prod_diff.im.limb[i], 0xdd);
    prod.re.limb[i] = VPERM(prod_plus.re.limb[i], 0xdd);
    prod.im.limb[i] = VPERM(prod_plus.im.limb[i], 0xdd);
    prod.re.limb[i] = VMBLEND(0x33, prod.re.limb[i], prod_diff_pair.re.limb[i]);
    prod.im.limb[i] = VMBLEND(0x33, prod.im.limb[i], prod_diff_pair.im.limb[i]);
  }                                                    // prod = product Hadamard [4p]

  for (int i = 0; i < FP51_LIMBS; i++) {
    sq0_in.re.limb[i] = VPERM(prod.re.limb[i], 0xee);
    sq0_in.im.limb[i] = VPERM(prod.im.limb[i], 0xee);
    sq0_in.re.limb[i] =
        VMPERM(sq0_in.re.limb[i], 0x33,
                                   left.re.limb[i], 0xeb);
    sq0_in.im.limb[i] =
        VMPERM(sq0_in.im.limb[i], 0x33,
                                   left.im.limb[i], 0xeb);
  }                                                    // sq0_in = prod/left square input
  fp2_sqr_8x1x1w(&sq0, &sq0_in);                       // sq0 [2p]

  for (int i = 0; i < FP51_LIMBS; i++) {
    se_pair.re.limb[i] = VPERM(sq0.re.limb[i], 0xb1);
    se_pair.im.limb[i] = VPERM(sq0.im.limb[i], 0xb1);
  }
  mp2_add_8x1x1w(&se_plus, &sq0, &se_pair);        // se_plus = sq0 + pair(sq0) [4p]
  mp2_subadd2p_8x1x1w(&se_diff, &sq0, &se_pair);      // se_diff = sq0 - pair(sq0) [4p]
  for (int i = 0; i < FP51_LIMBS; i++) {
    sigma_eps.re.limb[i] = VPERM(se_plus.re.limb[i], 0x55);
    sigma_eps.im.limb[i] = VPERM(se_plus.im.limb[i], 0x55);
    sigma_eps.re.limb[i] =
        VMPERM(sigma_eps.re.limb[i], 0x55,
                                   se_diff.re.limb[i], 0x55);
    sigma_eps.im.limb[i] =
        VMPERM(sigma_eps.im.limb[i], 0x55,
                                   se_diff.im.limb[i], 0x55);
  }                                                    // sigma_eps = sigma | eps [4p]

  for (int i = 0; i < FP51_LIMBS; i++) {
    sq1_in.re.limb[i] = VPERM(prod.re.limb[i], 0x44);
    sq1_in.im.limb[i] = VPERM(prod.im.limb[i], 0x44);
    sq1_in.re.limb[i] =
        VMMOV(sq1_in.re.limb[i], 0x33,
                              sigma_eps.re.limb[i]);
    sq1_in.im.limb[i] =
        VMMOV(sq1_in.im.limb[i], 0x33,
                              sigma_eps.im.limb[i]);
  }                                                    // sq1_in = prod/sigma_eps square input
  fp2_sqr_8x1x1w(sq1, &sq1_in);                         // sq1 [2p], consumed by postmix

  final_l = *base;
  for (int i = 0; i < FP51_LIMBS; i++) {
    final_l.re.limb[i] =
        VMMOV(final_l.re.limb[i], 0x22,
                              sigma_eps.re.limb[i]);
    final_l.im.limb[i] =
        VMMOV(final_l.im.limb[i], 0x22,
                              sigma_eps.im.limb[i]);
  }                                                    // final_l = public template with sigma lanes

  for (int i = 0; i < FP51_LIMBS; i++) {
    final_r.re.limb[i] = VPERM(sq0.re.limb[i], 0xee);
    final_r.im.limb[i] = VPERM(sq0.im.limb[i], 0xee);
    final_r.re.limb[i] =
        VMPERM(final_r.re.limb[i], 0x22,
                                   sigma_eps.re.limb[i], 0xe0);
    final_r.im.limb[i] =
        VMPERM(final_r.im.limb[i], 0x22,
                                   sigma_eps.im.limb[i], 0xe0);
    final_r.re.limb[i] =
        VMMOV(final_r.re.limb[i], 0x11,
                              sq1->re.limb[i]);
    final_r.im.limb[i] =
        VMMOV(final_r.im.limb[i], 0x11,
                              sq1->im.limb[i]);
  }                                                    // final_r = sq0/eps/sq1 mix

  fp2_mul_8x1x1w(F, &final_l, &final_r);              // F [2p], consumed by postmix
}

static void cubical_dblterms_8x1w(vfp2_t *dX, vfp2_t *dZ, const vfp2_t *sq1, const vfp2_t *F)
{
  vfp2_t t1, t2, t3;

  for (int i = 0; i < FP51_LIMBS; i++) {
    t1.re.limb[i] = VPERM(sq1->re.limb[i], 0xb1);    // t1 = pair reverse(sq1)
    t1.im.limb[i] = VPERM(sq1->im.limb[i], 0xb1);
  }
  mp2_subadd2p_8x1x1w(dX, sq1, &t1);                      // dX = sq1 - t1 + 2p <4p
  for (int i = 0; i < FP51_LIMBS; i++) {
    t2.re.limb[i] = VPERM(F->re.limb[i], 0xb1);      // t2 = pair reverse(F)
    t2.im.limb[i] = VPERM(F->im.limb[i], 0xb1);
  }
  mp2_add_8x1x1w(&t3, F, F);                         // t3 = 2F <4p
  mp2_add_8x1x1w(dZ, &t3, &t2);                      // dZ = 2F + t2 <6p
  // Keep the natural vector cDBL writeback, which is 4 times the scalar
  // cubicalDBL representative. Pairing callers compare this exact form against
  // biext_ladder_qq4_reference; the final Weil ratio is insensitive to this
  // matched projective scaling.
}

static void cubical_postmix_8x1w(vfp2_t *state_l_next, vfp2_t *state_r_next, const vfp2_t *sq1, const vfp2_t *F)
{
  vfp2_t dX, dZ;

  cubical_dblterms_8x1w(&dX, &dZ, sq1, F);
  for (int i = 0; i < FP51_LIMBS; i++) {
    state_l_next->re.limb[i] = VPERM(dX.re.limb[i], 0x55); // state_l_next = dX/dZ mix
    state_l_next->im.limb[i] = VPERM(dX.im.limb[i], 0x55);
    state_l_next->re.limb[i] =
        VMPERM(state_l_next->re.limb[i], 0x55,
                                   dZ.re.limb[i], 0x55);
    state_l_next->im.limb[i] =
        VMPERM(state_l_next->im.limb[i], 0x55,
                                   dZ.im.limb[i], 0x55);
  }

  for (int i = 0; i < FP51_LIMBS; i++) {
    state_r_next->re.limb[i] = VPERM(F->re.limb[i], 0xfa); // state_r_next = F/sq1 mix
    state_r_next->im.limb[i] = VPERM(F->im.limb[i], 0xfa);
    state_r_next->re.limb[i] =
        VMPERM(state_r_next->re.limb[i], 0x55,
                                   sq1->re.limb[i], 0xfa);
    state_r_next->im.limb[i] =
        VMPERM(state_r_next->im.limb[i], 0x55,
                                   sq1->im.limb[i], 0xfa);
  }
}

// INPUT  state_l lanes 7..0:
//   < S0.X | S0.Z | S0.X | S0.Z | S0'.X | S0'.Z | S0'.X | S0'.Z >
// INPUT  state_r lanes 7..0:
//   < S1.X | S1.Z | T.X  | T.Z  | S1'.X | S1'.Z | T'.X  | T'.Z  >
// OUTPUT state_l_next/state_r_next keep the same raw packed-state boundary layout.
static void CDBL2CADD_fused_2x4x1x1w(vfp2_t *state_l_next,
                                      vfp2_t *state_r_next,
                                      const vfp2_t *state_l,
                                      const vfp2_t *state_r,
                                      const vfp2_t m1_l_base[2],
                                      int bit)
{
  const vfp2_t *base = &m1_l_base[bit];
  const __mmask8 pair_second_slots = 0x55;
  const __mmask8 fp8_second_slots = 0x30 | 0x03;
  const __mmask8 fp8_im_slots = 0xaa;
  const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
  const __m512i d0_idx = VSET(6, 6, 7, 7, 2, 2, 3, 3);
  const __m512i add_l_idx = VSET(7, 7, 6, 6, 3, 3, 2, 2);
  const __m512i add_r_idx = VSET(7, 7, 5, 5, 3, 3, 1, 1);
  const __m512i a_idx = VSET(4, 4, 4, 4, 0, 0, 0, 0);
  const __m512i eps_idx = VSET(5, 4, 5, 4, 1, 0, 1, 0);
  const __m512i dbl_re_idx = VSET(6, 6, 6, 6, 2, 2, 2, 2);
  const __m512i dbl_im_idx = VSET(7, 7, 7, 7, 3, 3, 3, 3);
  const __m512i addx_re_idx = VSET(6, 6, 4, 4, 2, 2, 0, 0);
  const __m512i addx_im_idx = VSET(7, 7, 5, 5, 3, 3, 1, 1);
  vfp2_t left_h, right_h, c, c_pair, c_plus, c_diff, c_diff_pair, a0;
  fp8_t d0_in, d0, d0_pair, sigma_plus, sigma_diff, sigma_diff_pair, sigma_eps;
  fp8_t d1, add_l, add_r, add_x, a_pack, dbl_l, eps_pack, dbl_r, dbl_m;
  fp8_t d1_pair, dbl_x_pair, dbl_m_twice, dbl_m_pair, dbl_z_pair;

  // left_h  = < S0-, S0+, S0-, S0+ | S0'-, S0'+, S0'-, S0'+ >
  // right_h = < S1+, S1-, T+, T- | S1'+, S1'-, T'+, T'- >
  {
      mp_hadamard_8x1w(&left_h.re, &state_l->re, P51_X8);
      mp_hadamard_8x1w(&left_h.im, &state_l->im, P51_X8);
  }
  {
      mp_hadamard_8x1w(&right_h.re, &state_r->re, P51_X8);
      mp_hadamard_8x1w(&right_h.im, &state_r->im, P51_X8);
  }
  for (int i = 0; i < FP51_LIMBS; i++) {
    left_h.re.limb[i] = VPERM(left_h.re.limb[i], 0xb1);
    left_h.im.limb[i] = VPERM(left_h.im.limb[i], 0xb1);

    // D0 input = < S0+, S0-, S0'+, S0'- > in 4x2x1w fp2 slots.
    const __m512i d0_re = VPERMV(d0_idx, left_h.re.limb[i]);
    const __m512i d0_im = VPERMV(d0_idx, left_h.im.limb[i]);
    d0_in.limb[i] = VMBLEND(fp8_im_slots, d0_re, d0_im);
  }
  fp2_sqr_4x2x1w(&d0, &d0_in);                  // D0 = alpha0 | beta0 | alpha1 | beta1 [2p]

  fp2_mul_8x1x1w(&c, &left_h, &right_h);        // C = r00|r01|u00|u01|r10|r11|u10|u11 [2p]
  for (int i = 0; i < FP51_LIMBS; i++) {
    c_pair.re.limb[i] = VPERMV(pair_idx, c.re.limb[i]);
    c_pair.im.limb[i] = VPERMV(pair_idx, c.im.limb[i]);
  }
  mp2_add_8x1x1w(&c_plus, &c, &c_pair);     // C_plus = pair sums [4p], consumed by A0
  mp2_subadd2p_8x1x1w(&c_diff, &c, &c_pair);   // C_diff = pair diffs [4p], consumed by A0
  for (int i = 0; i < FP51_LIMBS; i++) {
    c_diff_pair.re.limb[i] = VPERMV(pair_idx, c_diff.re.limb[i]);
    c_diff_pair.im.limb[i] = VPERMV(pair_idx, c_diff.im.limb[i]);
    a0.re.limb[i] = VMBLEND(pair_second_slots, c_plus.re.limb[i], c_diff_pair.re.limb[i]);
    a0.im.limb[i] = VMBLEND(pair_second_slots, c_plus.im.limb[i], c_diff_pair.im.limb[i]);
  }                                             // A0 input = rp0|rm0|up0|um0|rp1|rm1|up1|um1 [4p]
  fp2_sqr_8x1x1w(&a0, &a0);                     // A0 [2p]

  for (int i = 0; i < FP51_LIMBS; i++) {
    d0_pair.limb[i] = VPERM(d0.limb[i], 0x4e);
  }
  mp_add8x1w(&sigma_plus, &d0, &d0_pair);   // sigma duplicated in each alpha/beta pair [4p]
  mp_subadd8x1w(&sigma_diff, &d0, &d0_pair, P51_X2); // eps and -eps [4p]
  for (int i = 0; i < FP51_LIMBS; i++) {
    sigma_diff_pair.limb[i] = VPERM(sigma_diff.limb[i], 0x4e);
    sigma_eps.limb[i] = VMBLEND(fp8_second_slots,
                                sigma_plus.limb[i],
                                sigma_diff_pair.limb[i]);
  }                                                 // sigma_eps = sigma0 | eps0 | sigma1 | eps1 [4p]
  fp2_sqr_4x2x1w(&d1, &sigma_eps);                  // D1 = sigma0^2 | eps0^2 | sigma1^2 | eps1^2 [2p]

  for (int i = 0; i < FP51_LIMBS; i++) {
    const __m512i add_l_re = VPERMV(add_l_idx, base->re.limb[i]);
    const __m512i add_l_im = VPERMV(add_l_idx, base->im.limb[i]);
    const __m512i add_r_re = VPERMV(add_r_idx, a0.re.limb[i]);
    const __m512i add_r_im = VPERMV(add_r_idx, a0.im.limb[i]);

    add_l.limb[i] = VMBLEND(fp8_im_slots, add_l_re, add_l_im);
    add_r.limb[i] = VMBLEND(fp8_im_slots, add_r_re, add_r_im);
  }                                                 // add_l*add_r = invP*rp0^2 | invD1*up0^2 | invQ*rp1^2 | invD2*up1^2
  fp2_mul_4x2x1w(&add_x, &add_l, &add_r);

  for (int i = 0; i < FP51_LIMBS; i++) {
    const __m512i a_re = VPERMV(a_idx, base->re.limb[i]);
    const __m512i a_im = VPERMV(a_idx, base->im.limb[i]);

    a_pack.limb[i] = VMBLEND(fp8_im_slots, a_re, a_im);
    dbl_l.limb[i] = VMBLEND(fp8_second_slots, sigma_eps.limb[i], a_pack.limb[i]);
    eps_pack.limb[i] = VPERMV(eps_idx, sigma_eps.limb[i]);
    dbl_r.limb[i] = VMBLEND(fp8_second_slots, eps_pack.limb[i], d1.limb[i]);
  }                                                 // dbl_l*dbl_r = se0 | A*eps0^2 | se1 | A*eps1^2
  fp2_mul_4x2x1w(&dbl_m, &dbl_l, &dbl_r);

  for (int i = 0; i < FP51_LIMBS; i++) {
    d1_pair.limb[i] = VPERM(d1.limb[i], 0x4e);
  }
  mp_subadd8x1w(&dbl_x_pair, &d1, &d1_pair, P51_X2);       // sigma^2 - eps^2 in slots 0 and 2 [4p]
  mp_add8x1w(&dbl_m_twice, &dbl_m, &dbl_m); // 2*se | 2*ae2 [4p]
  for (int i = 0; i < FP51_LIMBS; i++) {
    dbl_m_pair.limb[i] = VPERM(dbl_m.limb[i], 0x4e);
  }
  mp_add8x1w(&dbl_z_pair, &dbl_m_twice, &dbl_m_pair); // 2*se + ae2 in slots 0 and 2 [6p]

  for (int i = 0; i < FP51_LIMBS; i++) {
    const __m512i dbl_x_re = VPERMV(dbl_re_idx, dbl_x_pair.limb[i]);
    const __m512i dbl_x_im = VPERMV(dbl_im_idx, dbl_x_pair.limb[i]);
    const __m512i dbl_z_re = VPERMV(dbl_re_idx, dbl_z_pair.limb[i]);
    const __m512i dbl_z_im = VPERMV(dbl_im_idx, dbl_z_pair.limb[i]);
    const __m512i addx_re = VPERMV(addx_re_idx, add_x.limb[i]);
    const __m512i addx_im = VPERMV(addx_im_idx, add_x.limb[i]);

    state_l_next->re.limb[i] = VMBLEND(pair_second_slots, dbl_x_re, dbl_z_re);
    state_l_next->im.limb[i] = VMBLEND(pair_second_slots, dbl_x_im, dbl_z_im);
    state_r_next->re.limb[i] = VMBLEND(0xaa, a0.re.limb[i], addx_re);
    state_r_next->im.limb[i] = VMBLEND(0xaa, a0.im.limb[i], addx_im);
  }
}

void cubical_ladder2x_2x4x1x1w(ec_point_51t *QnP,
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

  // Final packed lanes hold Q-nP/nP and P-nQ/nQ in state_r/state_l respectively.
  // Restore the public <2p boundary once, after all ladder rounds.
  fp_condsub_8x1w(&state_l.re, &state_l.re, P51_X4);
  fp_condsub_8x1w(&state_l.re, &state_l.re, P51_X2);
  fp_condsub_8x1w(&state_l.im, &state_l.im, P51_X4);
  fp_condsub_8x1w(&state_l.im, &state_l.im, P51_X2);
  fp_condsub_8x1w(&state_r.re, &state_r.re, P51_X4);
  fp_condsub_8x1w(&state_r.re, &state_r.re, P51_X2);
  fp_condsub_8x1w(&state_r.im, &state_r.im, P51_X4);
  fp_condsub_8x1w(&state_r.im, &state_r.im, P51_X2);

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

void cubical_ladder2x_fused_2x4x1x1w(ec_point_51t *QnP,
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
  vfp2_t state_l, state_r, m1_l_base[2];
  int prevbit = 0;

  (void)PQ;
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
    CDBL2CADD_fused_2x4x1x1w(&state_l, &state_r, &state_l, &state_r, m1_l_base, bit);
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

  // Restore the public <2p boundary once, after all ladder rounds.
  fp_condsub_8x1w(&state_l.re, &state_l.re, P51_X4);
  fp_condsub_8x1w(&state_l.re, &state_l.re, P51_X2);
  fp_condsub_8x1w(&state_l.im, &state_l.im, P51_X4);
  fp_condsub_8x1w(&state_l.im, &state_l.im, P51_X2);
  fp_condsub_8x1w(&state_r.re, &state_r.re, P51_X4);
  fp_condsub_8x1w(&state_r.re, &state_r.re, P51_X2);
  fp_condsub_8x1w(&state_r.im, &state_r.im, P51_X4);
  fp_condsub_8x1w(&state_r.im, &state_r.im, P51_X2);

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
