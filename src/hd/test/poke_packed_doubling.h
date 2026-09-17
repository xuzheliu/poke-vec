#ifndef POKE_PACKED_DOUBLING_H
#define POKE_PACKED_DOUBLING_H

#include <fp2_51.h>

/* Experiment-only POKE coordinate-major schedules. Four independent Fp2
 * lanes use the production 4x2x1w layout (re=6-2*j, im=7-2*j).
 * A24=A+2C and C24=4C. All inputs/outputs have components below 2p in
 * RADIX-51 Montgomery representation. No scalar E0 dispatch is performed.
 * Exact output/input aliasing follows the production xDBL/xDBLADD ABI. */
void PokePackedDBL(fp8_51 *QX, fp8_51 *QZ,
                   const fp8_51 *PX, const fp8_51 *PZ,
                   const fp8_51 *A24, const fp8_51 *C24);
void PokePackedDBLADD(fp8_51 *R0X, fp8_51 *R0Z,
                      fp8_51 *R1X, fp8_51 *R1Z,
                      const fp8_51 *XPQ, const fp8_51 *ZPQ,
                      const fp8_51 *A24, const fp8_51 *C24);

#endif
