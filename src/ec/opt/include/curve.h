#ifndef CURVE_H
#define CURVE_H

#include <stdint.h>
#include <string.h>

#include "fp.h"
#include "fp431_vec.h"
#include "ec.h"
typedef struct ec_point_52t
{
    fp2_52t X;
    fp2_52t Z;
}ec_point_52t;
enum {
    XDBLMUL_1X4X2X1W_SCALAR_WORDS = 7,
    XDBLMUL_1X4X2X1W_SCALAR_MAXBITS = 64 * XDBLMUL_1X4X2X1W_SCALAR_WORDS
};
typedef struct xdbmul_1x4x2x1w_package_t
{
    fp8_52 M0_L;
    fp8_52 M0_R;
    fp2_52t XD1[2];
    fp2_52t XD2[2];
    fp2_52t A_affine;
    ec_point_52t small_output;
    uint8_t r_table[2 * XDBLMUL_1X4X2X1W_SCALAR_MAXBITS];
    uint8_t k0;
    uint8_t l0;
    unsigned bits;
} xdbmul_1x4x2x1w_package_t;
typedef struct vpoint_proj_t
{
    vfp2_t X;
    vfp2_t Z;
}vpoint_proj_t;
typedef struct vpoint_proj_4t
{
    vfp2_4t X;
    vfp2_4t Z;
}vpoint_proj_4t;
typedef struct ec_basis_52t
{
    ec_point_52t P;
    ec_point_52t Q;
    ec_point_52t PmQ;
}ec_basis_52t;
typedef struct ec_curve_52t
{
    fp2_52t A;
    fp2_52t C;
    ec_point_52t A24; // the point (A+2C:4C)
    bool is_A24_computed_and_normalized;
}ec_curve_52t;
// (4x1x1x2)-way curve/isogeny arithmetic.
// change A24 to A24plus and C24
void xDBLADD_4x1x1x2w(vpoint_proj_4t *P, vpoint_proj_4t *Q,
                      const vfp2_4t *XPQ, const vfp2_4t *ZPQ,
                      const vfp2_4t *A24, const vfp2_4t *C24);
void xMUL_4x1x1x2w(ec_point_52t *P1, ec_point_52t *P2,
                   ec_point_52t *P3, ec_point_52t *P4,
                   const digit_t w1[7], const digit_t w2[7],
                   unsigned kbits,
                   const fp2_52t *A24, const fp2_52t *_A24,
                   const fp2_52t *C24, const fp2_52t *_C24);
void xMUL_4x2x1x1w(ec_point_52t *P1, ec_point_52t *P2,
                   ec_point_52t *P3, ec_point_52t *P4,
                   const digit_t w1[7], const digit_t w2[7],
                   unsigned kbits,
                   const fp2_52t *A24, const fp2_52t *_A24,
                   const fp2_52t *C24, const fp2_52t *_C24);
void xMULv3_4x2x1x1w(ec_point_52t *Q1, ec_point_52t *Q2,
                           ec_point_52t *Q3, ec_point_52t *Q4,
                           ec_point_52t *Q1p, ec_point_52t *Q2p,
                           ec_point_52t *Q3p, ec_point_52t *Q4p,
                           const ec_point_52t *P1, const ec_point_52t *P2,
                           const ec_point_52t *P3, const ec_point_52t *P4,
                           const digit_t w1[7], const digit_t w2[7],
                           unsigned kbits,
                           const fp2_52t *A24, const fp2_52t *_A24,
                           const fp2_52t *C24, const fp2_52t *_C24);
void lift_point_from_y_and_next_4x2x1w(fp8_52 *SX,
                                       fp8_52 *SY,
                                       fp8_52 *SZ,
                                       const fp8_52 *xP,
                                       const fp8_52 *yP,
                                       const fp8_52 *xS,
                                       const fp8_52 *zS,
                                       const fp8_52 *xSp,
                                       const fp8_52 *zSp,
                                       const fp8_52 *A);
void recover_y_from_p_and_pmQ_2x4x1w(fp8_52 *yQ,
                                     const fp8_52 *xP,
                                     const fp8_52 *inv_2yP,
                                     const fp8_52 *xQ,
                                     const fp8_52 *xPmQ,
                                     const fp8_52 *A);
void xDBL_4x2x1x1w(fp8_52 *QX, fp8_52 *QZ,
                   const fp8_52 *PX, const fp8_52 *PZ,
                   const fp8_52 *A24, const fp8_52 *C24);
void xDBLADD_4x2x1x1w(fp8_52 *R0X, fp8_52 *R0Z,
                       fp8_52 *R1X, fp8_52 *R1Z,
                       const fp8_52 *XPQ, const fp8_52 *ZPQ,
                       const fp8_52 *A24, const fp8_52 *C24);
void xADD_4x2x1x1w(fp8_52 *RX, fp8_52 *RZ,
                   const fp8_52 *PX, const fp8_52 *PZ,
                   const fp8_52 *QX, const fp8_52 *QZ,
                   const fp8_52 *XD, const fp8_52 *ZD);
int xDBLMUL_1x_4x2x1w(ec_point_52t *S,
                      const ec_point_52t *P,
                      const digit_t k[7],
                      const ec_point_52t *Q,
                      const digit_t l[7],
                      const ec_point_52t *PmQ,
                      unsigned kbits,
                      const fp2_52t *A24plus,
                      const fp2_52t *C24);
int xDBLMUL_1x4x2x1w_package(xdbmul_1x4x2x1w_package_t *pack,
                             const ec_point_52t *P_norm,
                             const digit_t k[7],
                             const ec_point_52t *Q_norm,
                             const digit_t l[7],
                             const ec_point_52t *PpQ_norm,
                             const ec_point_52t *PmQ_norm,
                             unsigned kbits,
                             const fp2_52t *A_affine);
int xDBLMUL_1x4x2x1w_prepare(xdbmul_1x4x2x1w_package_t *pack,
                             const ec_point_52t *P,
                             const digit_t k[7],
                             const ec_point_52t *Q,
                             const digit_t l[7],
                             const ec_point_52t *PmQ,
                             unsigned kbits,
                             const fp2_52t *A24plus,
                             const fp2_52t *C24);
int xDBLMUL_1x4x2x1w(ec_point_52t *S,
                     const xdbmul_1x4x2x1w_package_t *pack);
int xDBLMUL_2x_4x2x1w(ec_point_52t S[2],
                      const ec_point_52t P[2],
                      const digit_t k[2][7],
                      const ec_point_52t Q[2],
                      const digit_t l[2][7],
                      const ec_point_52t PmQ[2],
                      const unsigned kbits[2],
                      const fp2_52t A24plus[2],
                      const fp2_52t C24[2]);
// Prepare affine inputs for xDBLMUL_2x4x1x1w. The hot kernel expects
// P_norm, Q_norm, PpQ_norm, and PmQ_norm with Z = 1, and A_affine = A/C.
// Callers that already have these normalized values may bypass this helper.
int xDBLMUL_2x4x1x1w_prepare(ec_point_52t P_norm[2],
                             ec_point_52t Q_norm[2],
                             ec_point_52t PpQ_norm[2],
                             ec_point_52t PmQ_norm[2],
                             fp2_52t A_affine[2],
                             const ec_point_52t P[2],
                             const ec_point_52t Q[2],
                             const ec_point_52t PmQ[2],
                             const fp2_52t A24plus[2],
                             const fp2_52t C24[2]);
int xDBLMUL_2x4x1x1w(ec_point_52t S[2],
                     const ec_point_52t P_norm[2],
                     const digit_t k[2][7],
                     const ec_point_52t Q_norm[2],
                     const digit_t l[2][7],
                     const ec_point_52t PpQ_norm[2],
                     const ec_point_52t PmQ_norm[2],
                     const unsigned kbits[2],
                     const fp2_52t A_affine[2]);
int xDBLMUL_4x_4x2x1w(ec_point_52t S[4],
                      const ec_point_52t P[4],
                      const digit_t k[4][7],
                      const ec_point_52t Q[4],
                      const digit_t l[4][7],
                      const ec_point_52t PmQ[4],
                      unsigned kbits,
                      const fp2_52t A24plus[4],
                      const fp2_52t C24[4]);
// -----------------------------------------------------------------------------
void xADD_8x1x1x1w(vpoint_proj_t *P,const vpoint_proj_t *Q,const vfp2_t *XPQ, const vfp2_t *ZPQ);
void xDBL_8x1x1x1w(const vpoint_proj_t *P, vpoint_proj_t *Q, const vfp2_t *A24plus, const vfp2_t *C24);
void xMUL_8x1x1x1w(ec_point_52t Q[8],
                   const ec_point_52t P[8],
                   const digit_t k[8][7],
                   unsigned kbits,
                   const fp2_52t A24plus[8],
                   const fp2_52t C24[8]);
void xDBLMUL_8x1x1x1w(vpoint_proj_t *S,
                      const vpoint_proj_t *P, const uint64_t *k,
                      const vpoint_proj_t *Q, const uint64_t *l,
                      const vpoint_proj_t *PQ,
                      unsigned kbits,
                      const vfp2_t *A24plus, const vfp2_t *C24);
void vec_biscalar_8x1w(ec_point_52t *S, const ec_point_52t *P, const ec_point_52t *Q, const ec_point_52t *PmQ, const uint64_t *k,const uint64_t *l,const fp2_52t *A24plus, const fp2_52t *C24,
                                        unsigned kbits,
                                        const fp2_52t *_A24plus, const fp2_52t *_C24);
void eval_3_isog_8x1x1x1w(vpoint_proj_t *Q, const vfp2_t *coeff);


// -----------------------------------------------------------------------------
// (1x4x2x1)-way curve/isogeny arithmetic.

void xDBLADD_1x4x2x1w(fp8_52 *x3z3x2z2, const fp8_52 *z1x1_A);

// -----------------------------------------------------------------------------
// (2x4x1x1)-way curve/isogeny arithmetic.

void xDBLADD_2x4x1x1w(vfp2_t *x3z3x2z2, const vfp2_t *z1x1_A);
void xMUL_2x4x1x1w(ec_point_52t *Q0, ec_point_52t *Q1,
                   const ec_point_52t *P0, const ec_point_52t *P1,
                   const digit_t k0[7], const digit_t k1[7],
                   unsigned kbits,
                   const fp2_52t *A0, const fp2_52t *A1);
void xADD_2x4x1x1w(vfp2_t *xQzQxPzP, const vfp2_t *zPQxPQ);
void vxadd_2x4x1x1w(ec_point_52t *R, ec_point_52t *_R, const ec_point_52t *P, const ec_point_52t *Q, const ec_point_52t *PQ, 
                                         const ec_point_52t *_P, const ec_point_52t *_Q,const ec_point_52t *_PQ);
void ladder3pt_2x4x1x1w(ec_point_52t *R, ec_point_52t *_R, const ec_point_52t *P, const ec_point_52t *Q, const ec_point_52t *PQ, 
                                         const ec_point_52t *_P, const ec_point_52t *_Q,const ec_point_52t *_PQ,
                                         fp2_52t *A,fp2_52t *_A,
                        const digit_t *m, size_t mbitlen);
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
                                    size_t mbitlen);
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
                                  size_t mbitlen);
void cubical_ladder2x_direct_2x4x1w(ec_point_52t *QnP,
                                    ec_point_52t *nP,
                                    ec_point_52t *PnQ,
                                    ec_point_52t *nQ,
                                    const ec_point_52t *P,
                                    const ec_point_52t *Q,
                                    const ec_point_52t *PQ,
                                    const fp2_52t *ixP,
                                    const fp2_52t *ixQ,
                                    const fp2_52t *ixPQ,
                                    const fp2_52t *A24,
                                    const digit_t *m,
                                    size_t mbitlen);
void cubical_ladder8x_8x1x1x1w(ec_point_52t QnP[8],
                               ec_point_52t nP[8],
                               const ec_point_52t P[8],
                               const ec_point_52t Q[8],
                               const ec_point_52t PQ[8],
                               const fp2_52t ixP[8],
                               const fp2_52t ixQ[8],
                               const fp2_52t ixPQ[8],
                               const fp2_52t A24[8],
                               const digit_t *m,
                               size_t mbitlen);

void ec_dlog_weil_5_pairing_parallel_52(digit_t *scalarP1,
                                        digit_t *scalarQ1,
                                        digit_t *scalarP2,
                                        digit_t *scalarQ2,
                                        ec_basis_52t *PQ,
                                        ec_basis_52t *basis,
                                        ec_point_52t *curve);
void ec_dlog_weil_35_pairing_parallel_52(digit_t *scalarP1,
                                         digit_t *scalarQ1,
                                         digit_t *scalarP2,
                                         digit_t *scalarQ2,
                                         ec_basis_52t *PQ,
                                         ec_basis_52t *basis,
                                         ec_point_52t *curve);
// -----------------------------------------------------------------------------
// (1x2x2x2)-way curve/isogeny arithmetic.
void xTPL_1x2x2x2w(const fp4_52 *P, fp4_52 *Q, const fp4_52 *C24_A24plus);
void get_3_isog_1x2x2x2w(const fp4_52 *P, fp4_52 *C24_A24plus, fp4_52 *coeff1_0);
void eval_3_isog_1x2x2x2w(fp4_52 *Q, const fp4_52 *coeff0_1);
void xTPLe(fp4_52 *vP,ec_point_52t *Q,const fp4_52 *C24_A24plus,const int e);

// -----------------------------------------------------------------------------
// (4x2x1x1)-way curve/isogeny arithmetic.
void eval_3_isog_4x2x1x1w(vfp2_t *Q, const vfp2_t *coeff0_1);

// -----------------------------------------------------------------------------
// (2x2x2x1)-way curve/isogeny arithmetic.
void eval_3_isog_2x2x2x1w(fp8_52 *Q, const fp8_52 *coeff0_1);
void vec_3isog(ec_point_52t *R,ec_point_52t *A24,ec_point_52t *pts , uint8_t e);
void vec_3isog_strategy(ec_point_52t *R, ec_point_52t *A24, ec_point_52t *pts, unsigned short eval_npts, uint8_t e);

static void get_channel_8x1w(fp52_t r, const fp8_52 *a, const int ch) 
{
  int i;

  for(i = 0; i < FP52_LIMBS; i++) {
    r[i] = ((uint64_t *)&a->limb[i])[ch];
  }
}
static void get_channel_4x2w(fp52_t r, const fp4_52 *a, const int ch) 
{
  int i;

  for(i = 0; i < 5-1; i++) {
    r[i] = ((uint64_t *)&a->zmm[i])[ch];
    r[i+5] = ((uint64_t *)&a->zmm[i])[ch+1];
  }
  r[i] = ((uint64_t *)&a->zmm[i])[ch];
}
// RADIX64 <-> RADIX 52
// b[7] RADIX-64  a[9] RADIX-52
static void mp_52to64(fp_t *b, const fp52_t *a)
{
    __uint128_t acc = 0;
    unsigned acc_bits = 0;
    unsigned out = 0;

    // 吸入 9 个 52-bit limb
    for (unsigned i = 0; i < 9; i++) {
        acc |= ((__uint128_t)(*a)[i]) << acc_bits; 
        acc_bits += 52;

        // 吐出尽可能多的 64-bit limb
        while (acc_bits >= 64 && out < 7) {
            (*b)[out++] = (uint64_t)acc;    // 低 64 bit
            acc >>= 64;
            acc_bits -= 64;
        }
    }

    // out 应该正好是 7；但为了稳健，补齐
    while (out < 7) (*b)[out++] = 0;
    fp_mul(b,b,&montRdiv);
}
// a[9] RADIX-52 b[7] RADIX-64
// b[7]->a[9]
static void mp_64to52(fp52_t *a, const fp_t *b)
{
    fp_t tmp;
    fp_mul(&tmp,b,&montRmul);
    __uint128_t acc = 0;
    unsigned acc_bits = 0;
    unsigned out = 0;

    for (unsigned i = 0; i < 7; i++) {
        acc |= ((__uint128_t)(tmp)[i]) << acc_bits;
        acc_bits += 64;

        while (acc_bits >= 52 && out < 9) {
            (*a)[out++] = (uint64_t)acc & FP52_MASK;
            acc >>= 52;
            acc_bits -= 52;
        }
    }
    
    // out 应该是 9；不足则补齐（剩余 acc 低位 + 之后都是 0）
    while (out < 9) {
        (*a)[out++] = (uint64_t)acc & FP52_MASK;
        acc >>= 52;
    }
}
// TODO:除了转换表示 还要转换成合法的mont域中的表示 两个域中R的选取不同
static void ec64to52(ec_point_52t *P, const ec_point_t *Q)
{
    mp_64to52(&P->X.re, &Q->x.re);
    mp_64to52(&P->X.im, &Q->x.im);
    mp_64to52(&P->Z.re, &Q->z.re);
    mp_64to52(&P->Z.im, &Q->z.im);
}

static int fp52_lt_p_vec_boundary(const fp52_t a)
{
    for (int i = FP52_LIMBS - 1; i >= 0; i--) {
        if (a[i] < P52[i]) {
            return 1;
        }
        if (a[i] > P52[i]) {
            return 0;
        }
    }
    return 0;
}

static void fp52_sub_p_once_vec_boundary(fp52_t a)
{
    uint64_t borrow = 0;

    for (int i = 0; i < FP52_LIMBS; i++) {
        const uint64_t bi = P52[i] + borrow;

        if (a[i] >= bi) {
            a[i] -= bi;
            borrow = 0;
        } else {
            a[i] = (a[i] + (1ULL << FP52_RADIX)) - bi;
            borrow = 1;
        }
    }
}

static void fp52_normalize_lazy_vec_boundary(fp52_t out, const fp52_t in)
{
    memcpy(out, in, sizeof(fp52_t));
    for (int i = 0; i < 16 && !fp52_lt_p_vec_boundary(out); i++) {
        fp52_sub_p_once_vec_boundary(out);
    }
}

static void ec52to64(ec_point_t *Q, const ec_point_52t *P)
{
    fp52_t x_re, x_im, z_re, z_im;

    fp52_normalize_lazy_vec_boundary(x_re, P->X.re);
    fp52_normalize_lazy_vec_boundary(x_im, P->X.im);
    fp52_normalize_lazy_vec_boundary(z_re, P->Z.re);
    fp52_normalize_lazy_vec_boundary(z_im, P->Z.im);
    mp_52to64(&Q->x.re, &x_re);
    mp_52to64(&Q->x.im, &x_im);
    mp_52to64(&Q->z.re, &z_re);
    mp_52to64(&Q->z.im, &z_im);
}


#endif // CURVE_H
