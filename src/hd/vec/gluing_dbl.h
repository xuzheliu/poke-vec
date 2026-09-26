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

#endif
