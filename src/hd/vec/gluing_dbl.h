#ifndef POKE_GLUING_DBL_H
#define POKE_GLUING_DBL_H

#include <fpx.h>

/* n doublings of four Montgomery Jacobian points, with conversion to
 * modified Jacobian coordinates and back included. High lanes first:
 * xy = [X0,Y0,X1,Y1,X2,Y2,X3,Y3], tz = [0,Z0,0,Z1,0,Z2,0,Z3].
 * A = [A0,A1,A0,A1,A2,A3,A2,A3] contains normalized curve coefficients.
 * inv3 contains the Montgomery encoding of 1/3 in every lane; one is
 * eight Fp2 ones. Inputs and outputs have carried limbs and are <2p.
 * Outputs may exactly alias their respective inputs; output buffers
 * must be distinct. n=0 copies the inputs unchanged. */
void gluing_dblw_iter(vfp2_t *out_xy, vfp2_t *out_tz,
                      const vfp2_t *xy, const vfp2_t *tz,
                      const vfp2_t *A, const fp8_t *inv3,
                      const vfp2_t *one, unsigned n);

/* Prepare the four adjacent pairs (P,2P) and projective curve constants.
 * Input fp8_t lanes are [im0,re0,...,im3,re3]; output vfp2_t lanes are
 * [X0,Z0,...,X3,Z3]. All components are carried and <2p. */
void gluing_ladder_start(vfp2_t *P, vfp2_t *Q, vfp2_t *curve,
                         const fp8_t *X, const fp8_t *Z,
                         const fp8_t *A24, const fp8_t *C24);
/* Recover four Montgomery Jacobian points from (nP,(n+1)P).
 * xP/yP and A are affine, in the original fp8_t layout. */
void gluing_ladder_lift(fp8_t *X, fp8_t *Y, fp8_t *Z,
                        const vfp2_t *P, const vfp2_t *Q,
                        const fp8_t *xP, const fp8_t *yP, const fp8_t *A);

#endif
