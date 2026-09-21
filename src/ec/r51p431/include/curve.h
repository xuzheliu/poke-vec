#ifndef CURVE_H
#define CURVE_H

#include <stdint.h>
#include <string.h>

#include "fp.h"
#include "fpx.h"
#include "ec.h"
typedef struct ec_point_51t
{
    fp2_vec_t X;
    fp2_vec_t Z;
} ec_point_51t;
enum {
    XDBLMUL_1X4X2X1W_SCALAR_WORDS = 7,
    XDBLMUL_1X4X2X1W_SCALAR_MAXBITS = 64 * XDBLMUL_1X4X2X1W_SCALAR_WORDS
};
typedef struct xdbmul_1x4x2x1w_package_51t
{
    fp8_t M0_L;
    fp8_t M0_R;
    fp2_vec_t XD1[2];
    fp2_vec_t XD2[2];
    fp2_vec_t A_affine;
    ec_point_51t small_output;
    uint8_t r_table[2 * XDBLMUL_1X4X2X1W_SCALAR_MAXBITS];
    uint8_t k0;
    uint8_t l0;
    unsigned bits;
} xdbmul_1x4x2x1w_package_51t;
typedef xdbmul_1x4x2x1w_package_51t xdbmul_1x4x2x1w_package_t;
typedef struct vpoint_proj_t
{
    vfp2_t X;
    vfp2_t Z;
}vpoint_proj_t;
typedef struct ec_basis_51t
{
    ec_point_51t P;
    ec_point_51t Q;
    ec_point_51t PmQ;
} ec_basis_51t;
typedef struct ec_curve_51t
{
    fp2_vec_t A;
    fp2_vec_t C;
    ec_point_51t A24; // the point (A+2C:4C)
    bool is_A24_computed_and_normalized;
} ec_curve_51t;
void xMUL_4x2x1x1w(ec_point_51t *P1, ec_point_51t *P2,
                   ec_point_51t *P3, ec_point_51t *P4,
                   const digit_t w1[7], const digit_t w2[7],
                   unsigned kbits,
                   const fp2_vec_t *A24, const fp2_vec_t *_A24,
                   const fp2_vec_t *C24, const fp2_vec_t *_C24);
void xMULv3_4x2x1x1w(ec_point_51t *Q1, ec_point_51t *Q2,
                           ec_point_51t *Q3, ec_point_51t *Q4,
                           ec_point_51t *Q1p, ec_point_51t *Q2p,
                           ec_point_51t *Q3p, ec_point_51t *Q4p,
                           const ec_point_51t *P1, const ec_point_51t *P2,
                           const ec_point_51t *P3, const ec_point_51t *P4,
                           const digit_t w1[7], const digit_t w2[7],
                           unsigned kbits,
                           const fp2_vec_t *A24, const fp2_vec_t *_A24,
                           const fp2_vec_t *C24, const fp2_vec_t *_C24);
void lift_point_from_y_and_next_4x2x1w(fp8_t *SX,
                                       fp8_t *SY,
                                       fp8_t *SZ,
                                       const fp8_t *xP,
                                       const fp8_t *yP,
                                       const fp8_t *xS,
                                       const fp8_t *zS,
                                       const fp8_t *xSp,
                                       const fp8_t *zSp,
                                       const fp8_t *A);
void recover_y_from_p_and_pmQ_2x4x1w(fp8_t *yQ,
                                     const fp8_t *xP,
                                     const fp8_t *inv_2yP,
                                     const fp8_t *xQ,
                                     const fp8_t *xPmQ,
                                     const fp8_t *A);
void xDBL_4x1x2x1w(fp8_t *QX, fp8_t *QZ,
                   const fp8_t *PX, const fp8_t *PZ,
                   const fp8_t *A24, const fp8_t *C24);
void xDBLADD_4x2x1x1w(fp8_t *R0X, fp8_t *R0Z,
                       fp8_t *R1X, fp8_t *R1Z,
                       const fp8_t *XPQ, const fp8_t *ZPQ,
                       const fp8_t *A24, const fp8_t *C24);
void xADD_4x1x2x1w(fp8_t *RX, fp8_t *RZ,
                   const fp8_t *PX, const fp8_t *PZ,
                   const fp8_t *QX, const fp8_t *QZ,
                   const fp8_t *XD, const fp8_t *ZD);
int xDBLMUL_1x4x2x1w_package(xdbmul_1x4x2x1w_package_t *pack,
                             const ec_point_51t *P_norm,
                             const digit_t k[7],
                             const ec_point_51t *Q_norm,
                             const digit_t l[7],
                             const ec_point_51t *PpQ_norm,
                             const ec_point_51t *PmQ_norm,
                             unsigned kbits,
                             const fp2_vec_t *A_affine);
int xDBLMUL_1x4x2x1w_prepare(xdbmul_1x4x2x1w_package_t *pack,
                             const ec_point_51t *P,
                             const digit_t k[7],
                             const ec_point_51t *Q,
                             const digit_t l[7],
                             const ec_point_51t *PmQ,
                             unsigned kbits,
                             const fp2_vec_t *A24plus,
                             const fp2_vec_t *C24);
int xDBLMUL_1x4x2x1w(ec_point_51t *S,
                     const xdbmul_1x4x2x1w_package_t *pack);
// Prepare affine inputs for xDBLMUL_2x4x1x1w. The hot kernel expects
// P_norm, Q_norm, PpQ_norm, and PmQ_norm with Z = 1, and A_affine = A/C.
// Callers that already have these normalized values may bypass this helper.
int xDBLMUL_2x4x1x1w_prepare(ec_point_51t P_norm[2],
                             ec_point_51t Q_norm[2],
                             ec_point_51t PpQ_norm[2],
                             ec_point_51t PmQ_norm[2],
                             fp2_vec_t A_affine[2],
                             const ec_point_51t P[2],
                             const ec_point_51t Q[2],
                             const ec_point_51t PmQ[2],
                             const fp2_vec_t A24plus[2],
                             const fp2_vec_t C24[2]);
int xDBLMUL_2x4x1x1w(ec_point_51t S[2],
                     const ec_point_51t P_norm[2],
                     const digit_t k[2][7],
                     const ec_point_51t Q_norm[2],
                     const digit_t l[2][7],
                     const ec_point_51t PpQ_norm[2],
                     const ec_point_51t PmQ_norm[2],
                     const unsigned kbits[2],
                     const fp2_vec_t A_affine[2]);
int xDBLMUL_4x_4x2x1w(ec_point_51t S[4],
                      const ec_point_51t P[4],
                      const digit_t k[4][7],
                      const ec_point_51t Q[4],
                      const digit_t l[4][7],
                      const ec_point_51t PmQ[4],
                      unsigned kbits,
                      const fp2_vec_t A24plus[4],
                      const fp2_vec_t C24[4]);
// -----------------------------------------------------------------------------
void xADD_8x1x1x1w(vpoint_proj_t *P,const vpoint_proj_t *Q,const vfp2_t *XPQ, const vfp2_t *ZPQ);
void xDBL_8x1x1x1w(const vpoint_proj_t *P, vpoint_proj_t *Q, const vfp2_t *A24plus, const vfp2_t *C24);
void xMUL_8x1x1x1w(ec_point_51t Q[8],
                   const ec_point_51t P[8],
                   const digit_t k[8][7],
                   unsigned kbits,
                   const fp2_vec_t A24plus[8],
                   const fp2_vec_t C24[8]);
void xDBLMUL_8x1x1x1w(vpoint_proj_t *S,
                      const vpoint_proj_t *P, const uint64_t *k,
                      const vpoint_proj_t *Q, const uint64_t *l,
                      const vpoint_proj_t *PQ,
                      unsigned kbits,
                      const vfp2_t *A24plus, const vfp2_t *C24);
void vec_biscalar_8x1w(ec_point_51t *S, const ec_point_51t *P, const ec_point_51t *Q, const ec_point_51t *PmQ, const uint64_t *k,const uint64_t *l,const fp2_vec_t *A24plus, const fp2_vec_t *C24,
                                        unsigned kbits,
                                        const fp2_vec_t *_A24plus, const fp2_vec_t *_C24);
void eval_3_isog_8x1x1x1w(vpoint_proj_t *Q, const vfp2_t *coeff);


// -----------------------------------------------------------------------------
// (1x4x2x1)-way curve/isogeny arithmetic.

void xDBLADD_1x4x2x1w(fp8_t *x3z3x2z2, const fp8_t *z1x1_A);

// -----------------------------------------------------------------------------
// (4x2x1x1)-way curve arithmetic (based on (8x1x1)-way Fp2 arithmetic).

void xADD_4x2x1x1w(vfp2_t *R,
                    const vfp2_t *P,
                    const vfp2_t *Q,
                    const vfp2_t *xPQ);
void xDBL_4x2x1x1w(vfp2_t *Q,
                    const vfp2_t *P,
                    const vfp2_t *A24plus_C24);
void xDBLMUL_4x2x1x1w(vfp2_t *S,
                       const vfp2_t *P,
                       const digit_t k[4][7],
                       const vfp2_t *Q,
                       const digit_t l[4][7],
                       const vfp2_t *xPQ,
                       unsigned kbits,
                       const vfp2_t *A24plus_C24);

// -----------------------------------------------------------------------------
// (2x4x1x1)-way curve/isogeny arithmetic.

void xDBLADD_2x4x1x1w(vfp2_t *x3z3x2z2, const vfp2_t *z1x1_A);
void xMUL_2x4x1x1w(ec_point_51t *Q0, ec_point_51t *Q1,
                   const ec_point_51t *P0, const ec_point_51t *P1,
                   const digit_t k0[7], const digit_t k1[7],
                   unsigned kbits,
                   const fp2_vec_t *A0, const fp2_vec_t *A1);
void xADD_2x4x1x1w(vfp2_t *xQzQxPzP, const vfp2_t *zPQxPQ);
void vxadd_2x4x1x1w(ec_point_51t *R, ec_point_51t *_R, const ec_point_51t *P, const ec_point_51t *Q, const ec_point_51t *PQ,
                                         const ec_point_51t *_P, const ec_point_51t *_Q,const ec_point_51t *_PQ);
void ladder3pt_2x4x1x1w(ec_point_51t *R, ec_point_51t *_R, const ec_point_51t *P, const ec_point_51t *Q, const ec_point_51t *PQ,
                                         const ec_point_51t *_P, const ec_point_51t *_Q,const ec_point_51t *_PQ,
                                         fp2_vec_t *A,fp2_vec_t *_A,
                        const digit_t *m, size_t mbitlen);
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
                                size_t mbitlen);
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
                                      size_t mbitlen);
void cubical_ladder2x_mixed_2x4x1x1w(ec_point_51t *QnP,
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
                                     size_t mbitlen);
void ladder2x_direct_2x1x4x1w(ec_point_51t *QnP,
                                    ec_point_51t *nP,
                                    ec_point_51t *PnQ,
                                    ec_point_51t *nQ,
                                    const ec_point_51t *P,
                                    const ec_point_51t *Q,
                                    const ec_point_51t *PQ,
                                    const fp2_vec_t *ixP,
                                    const fp2_vec_t *ixQ,
                                    const fp2_vec_t *ixPQ,
                                    const fp2_vec_t *A24,
                                    const digit_t *m,
                                    size_t mbitlen);
void cladder_4x1x2x1w(ec_point_51t QnP[4],
                       ec_point_51t nP[4],
                       const ec_point_51t P[4],
                       const ec_point_51t Q[4],
                       const ec_point_51t PQ[4],
                       const fp2_vec_t ixP[4],
                       const fp2_vec_t ixQ[4],
                       const fp2_vec_t ixPQ[4],
                       const fp2_vec_t A24[4],
                       const digit_t *m,
                       size_t mbitlen);
void ladder_8x1x1x1w(ec_point_51t QnP[8],
                               ec_point_51t nP[8],
                               const ec_point_51t P[8],
                               const ec_point_51t Q[8],
                               const ec_point_51t PQ[8],
                               const fp2_vec_t ixP[8],
                               const fp2_vec_t ixQ[8],
                               const fp2_vec_t ixPQ[8],
                               const fp2_vec_t A24[8],
                               const digit_t *m,
                               size_t mbitlen);

typedef enum tate_ladder_layout_t
{
    TATE_LADDER_8X = 0,
    TATE_LADDER_4X2X = 1
} tate_ladder_layout_t;

typedef struct tate_dlog_profile_t
{
    uint64_t prepare;
    uint64_t ladder;
    uint64_t final_exponent;
    uint64_t field_dlog;
    uint64_t recovery;
    uint64_t recovery_anchor;
    uint64_t recovery_steps;
    uint64_t recovery_solve;
} tate_dlog_profile_t;

void ec_dlog_weil_5_pairing_parallel_51(digit_t *scalarP1,
                                        digit_t *scalarQ1,
                                        digit_t *scalarP2,
                                        digit_t *scalarQ2,
                                        ec_basis_51t *PQ,
                                        ec_basis_51t *basis,
                                        ec_point_51t *curve);
void ec_dlog_weil_35_pairing_parallel_51(digit_t *scalarP1,
                                         digit_t *scalarQ1,
                                         digit_t *scalarP2,
                                         digit_t *scalarQ2,
                                         ec_basis_51t *PQ,
                                         ec_basis_51t *basis,
                                         ec_point_51t *curve);
bool ec_dlog_tate_5_51(digit_t *scalarP1,
                       digit_t *scalarQ1,
                       digit_t *scalarP2,
                       digit_t *scalarQ2,
                       ec_basis_51t *PQ,
                       ec_basis_51t *basis,
                       ec_point_51t *curve,
                       tate_ladder_layout_t layout,
                       tate_dlog_profile_t *profile);
bool ec_dlog_tate_35_51(digit_t *scalarP1,
                        digit_t *scalarQ1,
                        digit_t *scalarP2,
                        digit_t *scalarQ2,
                        ec_basis_51t *PQ,
                        ec_basis_51t *basis,
                        ec_point_51t *curve,
                        tate_ladder_layout_t layout,
                        tate_dlog_profile_t *profile);
// -----------------------------------------------------------------------------
// (1x2x2x2)-way curve/isogeny arithmetic.
void xTPL_1x2x2x2w(const fp4_t *P, fp4_t *Q, const fp4_t *C24_A24plus);
void get_3_isog_1x2x2x2w(const fp4_t *P, fp4_t *C24_A24plus, fp4_t *coeff1_0);
void eval_3_isog_1x2x2x2w(fp4_t *Q, const fp4_t *coeff0_1);
void xTPLe(fp4_t *vP,ec_point_51t *Q,const fp4_t *C24_A24plus,const int e);

// -----------------------------------------------------------------------------
// (4x2x1x1)-way curve/isogeny arithmetic.
void eval_3_isog_4x2x1x1w(vfp2_t *Q, const vfp2_t *coeff0_1);

// -----------------------------------------------------------------------------
// (2x2x2x1)-way curve/isogeny arithmetic.
void eval_3_isog_2x2x2x1w(fp8_t *Q, const fp8_t *coeff0_1);
void vec_3isog(ec_point_51t *R,ec_point_51t *A24,ec_point_51t *pts , uint8_t e);
void vec_3isog_strategy(ec_point_51t *R, ec_point_51t *A24, ec_point_51t *pts, unsigned short eval_npts, uint8_t e);

static void get_channel_8x1w(fp_vec_t r, const fp8_t *a, const int ch)
{
  int i;

  for(i = 0; i < FP51_LIMBS; i++) {
    r[i] = ((uint64_t *)&a->limb[i])[ch];
  }
}
static void get_channel_4x2w(fp_vec_t r, const fp4_t *a, const int ch)
{
  int i;

  for(i = 0; i < 5-1; i++) {
    r[i] = ((uint64_t *)&a->zmm[i])[ch];
    r[i+5] = ((uint64_t *)&a->zmm[i])[ch+1];
  }
  r[i] = ((uint64_t *)&a->zmm[i])[ch];
}
// Convert scalar projective coordinates to the RADIX-51 Montgomery domain.
static void ec64to51(ec_point_51t *P, const ec_point_t *Q)
{
    mp_64to51(&P->X.re, &Q->x.re);
    mp_64to51(&P->X.im, &Q->x.im);
    mp_64to51(&P->Z.re, &Q->z.re);
    mp_64to51(&P->Z.im, &Q->z.im);
}

static int fp51_lt_p_vec_boundary(const fp_vec_t a)
{
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        if (a[i] < P51[i]) {
            return 1;
        }
        if (a[i] > P51[i]) {
            return 0;
        }
    }
    return 0;
}

static void fp51_sub_p_once_vec_boundary(fp_vec_t a)
{
    uint64_t borrow = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        const uint64_t bi = P51[i] + borrow;

        if (a[i] >= bi) {
            a[i] -= bi;
            borrow = 0;
        } else {
            a[i] = (a[i] + (1ULL << FP51_RADIX)) - bi;
            borrow = 1;
        }
    }
}

static void fp51_normalize_boundary(fp_vec_t out, const fp_vec_t in)
{
    memcpy(out, in, sizeof(fp_vec_t));
    for (int i = 0; i < 16 && !fp51_lt_p_vec_boundary(out); i++) {
        fp51_sub_p_once_vec_boundary(out);
    }
}

static void ec51to64(ec_point_t *Q, const ec_point_51t *P)
{
    fp_vec_t x_re, x_im, z_re, z_im;

    fp51_normalize_boundary(x_re, P->X.re);
    fp51_normalize_boundary(x_im, P->X.im);
    fp51_normalize_boundary(z_re, P->Z.re);
    fp51_normalize_boundary(z_im, P->Z.im);
    mp_51to64(&Q->x.re, &x_re);
    mp_51to64(&Q->x.im, &x_im);
    mp_51to64(&Q->z.re, &z_re);
    mp_51to64(&Q->z.im, &z_im);
}

#endif // CURVE_H
