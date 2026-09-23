#ifndef SQISIGN_SCHEDULE_H
#define SQISIGN_SCHEDULE_H

#include <fpx.h>

/* Experimental Algorithm 9/10 schedules from SQIsign on ARM, p. 15.
 * Each vfp2_t has eight Fp2 slots, with real/imaginary components in re/im.
 * Slot j uses physical lane 7-j in both components. Four points are packed:
 * xy = [X0,Y0,X1,Y1,X2,Y2,X3,Y3], tz = [T0,Z0,T1,Z1,T2,Z2,T3,Z3].
 * T is ignored for Montgomery Jacobian points; for modified Jacobian T=a*Z^4.
 * Coordinates are RADIX-51 Montgomery residues in [0,2p).
 * A = [A0,A1,A0,A1,A2,A3,A2,A3], with normalized curve C=1 per point.
 * inv3 is an fp8_t holding 1/3 in all lanes; one holds eight Fp2 ones.
 * Exact out_xy==xy and out_tz==tz aliasing is supported for kernels and
 * wrappers. The two output buffers must be distinct. */
void VectorizedBatchedDBL(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz,
                            const vfp2_t *A);
void VectorizedBatchedDBLW(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz);

/* All iteration wrappers consume and return Montgomery Jacobian points.
 * DBLIter repeats Algorithm 9. DBLWIter includes conversion to modified
 * Jacobian, n Algorithm 10 calls, and conversion back. DoubleIter follows
 * the official n=0 copy / n=1 DBL / n>1 DBLW-with-conversions policy.
 * Curve-dependent A/3 and 1-A^2/3 are computed inside each DBLWIter call.
 * DBLIter ignores inv3 and one; all iterations share a common signature.
 * Exact out_xy==xy and out_tz==tz aliasing is supported.
 * The two output buffers must be distinct. */
void VectorizedBatchedDBLIter(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz,
                            const vfp2_t *A, const fp8_t *inv3, const vfp2_t *one, unsigned n);
void VectorizedBatchedDBLWIter(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz,
                            const vfp2_t *A, const fp8_t *inv3, const vfp2_t *one, unsigned n);
void VectorizedBatchedDoubleIter(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz,
                            const vfp2_t *A, const fp8_t *inv3, const vfp2_t *one, unsigned n);

/* Algorithm 11's four-pair schedule with its V/lambda/U reduction boundaries,
 * adapted to the RADIX-51 field bounds. Same 4x2x1w coordinate-major layout
 * as jac_addcomponents_4x2x1w: slot j is physical re=6-2*j, im=7-2*j.
 * A contains normalized A/C per pair. Inputs/outputs have carried limbs
 * and components in [0,2p). Outputs must be distinct and disjoint from inputs.
 * Paper inputs repeat Q0/Q1 and A0/A1; independent per-pair inputs also work. */
void VectorizedBatchedAddComponents(fp8_t *U, fp8_t *V, fp8_t *W,
                                   const fp8_t *PX, const fp8_t *PY, const fp8_t *PZ,
                                   const fp8_t *QX, const fp8_t *QY, const fp8_t *QZ,
                                   const fp8_t *A);

#endif
