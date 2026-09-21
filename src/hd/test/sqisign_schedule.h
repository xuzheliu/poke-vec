#ifndef SQISIGN_SCHEDULE_H
#define SQISIGN_SCHEDULE_H

#include <fpx.h>

/* Experimental Algorithm 9/10 schedules from SQIsign on ARM, p. 15.
 * Each word has four Fp2 slots. Slot j uses physical lanes re=6-2*j,
 * im=7-2*j, matching the existing 4x2x1w field backend.
 * xy = [X0,Y0,X1,Y1], tz = [T0,Z0,T1,Z1]. T is ignored for Montgomery
 * Jacobian points; for modified Jacobian points T=a*Z^4.
 * Coordinates are RADIX-51 Montgomery residues in [0,2p).
 * A has Fp2 slots [A0,A1,A0,A1], with normalized curve C=1.
 * inv3 holds 1/3 in all eight base-field lanes; one holds four Fp2 ones. */
void VectorizedBatchedDBL(fp8_t *out_xy, fp8_t *out_tz, const fp8_t *xy, const fp8_t *tz,
                            const fp8_t *A);
void VectorizedBatchedDBLW(fp8_t *out_xy, fp8_t *out_tz, const fp8_t *xy, const fp8_t *tz);

/* All iteration wrappers consume and return Montgomery Jacobian points.
 * DBLIter repeats Algorithm 9. DBLWIter includes conversion to modified
 * Jacobian, n Algorithm 10 calls, and conversion back. DoubleIter follows
 * the official n=0 copy / n=1 DBL / n>1 DBLW-with-conversions policy.
 * Curve-dependent A/3 and 1-A^2/3 are computed inside each DBLWIter call.
 * DBLIter ignores inv3 and one; all iterations share a common signature.
 * Exact out_xy==xy and out_tz==tz aliasing is supported.
 * The two output buffers must be distinct. */
void VectorizedBatchedDBLIter(fp8_t *out_xy, fp8_t *out_tz, const fp8_t *xy, const fp8_t *tz,
                            const fp8_t *A, const fp8_t *inv3, const fp8_t *one, unsigned n);
void VectorizedBatchedDBLWIter(fp8_t *out_xy, fp8_t *out_tz, const fp8_t *xy, const fp8_t *tz,
                            const fp8_t *A, const fp8_t *inv3, const fp8_t *one, unsigned n);
void VectorizedBatchedDoubleIter(fp8_t *out_xy, fp8_t *out_tz, const fp8_t *xy, const fp8_t *tz,
                            const fp8_t *A, const fp8_t *inv3, const fp8_t *one, unsigned n);

#endif
