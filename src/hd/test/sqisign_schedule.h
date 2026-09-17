#ifndef SQISIGN_SCHEDULE_H
#define SQISIGN_SCHEDULE_H

#include <fp2_51.h>

/* Experimental Algorithm 9/10 schedules from SQIsign on ARM, p. 15.
 * Each word has four Fp2 slots. Slot j uses physical lanes re=6-2*j,
 * im=7-2*j, matching the existing 4x2x1w field backend.
 * xy = [X0,Y0,X1,Y1], tz = [T0,Z0,T1,Z1]. T is ignored for Montgomery
 * Jacobian points; for modified Jacobian points T=a*Z^4.
 * Coordinates are RADIX-51 Montgomery residues in [0,2p). */
typedef struct {
    fp8_51 xy;
    fp8_51 tz;
} sqisign_jac_pair_t;

typedef struct {
    fp8_51 A;       /* Fp2 slots [A0,A1,A0,A1], normalized curve C=1. */
    fp8_51 inv3;    /* Eight base-field lanes holding the constant 1/3. */
    fp8_51 one;     /* Four Fp2 slots holding 1. */
} sqisign_curve_pair_t;

void sqisign_schedule_curve_init(sqisign_curve_pair_t *curve,
                                 const fp2_t *A0,
                                 const fp2_t *A1);

void VectorizedBatchedDBL(sqisign_jac_pair_t *out,
                          const sqisign_jac_pair_t *in,
                          const sqisign_curve_pair_t *curve);
void VectorizedBatchedDBLW(sqisign_jac_pair_t *out,
                           const sqisign_jac_pair_t *in);

/* All iteration wrappers consume and return Montgomery Jacobian points.
 * DBLIter repeats Algorithm 9. DBLWIter includes conversion to modified
 * Jacobian, n Algorithm 10 calls, and conversion back. DoubleIter follows
 * the official n=0 copy / n=1 DBL / n>1 DBLW-with-conversions policy.
 * Curve-dependent A/3 and 1-A^2/3 are computed inside each DBLWIter call.
 * Exact out==in aliasing is supported by every arithmetic entry point. */
void VectorizedBatchedDBLIter(sqisign_jac_pair_t *out,
                              const sqisign_jac_pair_t *in,
                              const sqisign_curve_pair_t *curve,
                              unsigned n);
void VectorizedBatchedDBLWIter(sqisign_jac_pair_t *out,
                               const sqisign_jac_pair_t *in,
                               const sqisign_curve_pair_t *curve,
                               unsigned n);
void VectorizedBatchedDoubleIter(sqisign_jac_pair_t *out,
                                const sqisign_jac_pair_t *in,
                                const sqisign_curve_pair_t *curve,
                                unsigned n);

#endif
