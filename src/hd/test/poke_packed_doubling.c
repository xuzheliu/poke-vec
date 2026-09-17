#include "poke_packed_doubling.h"
#include <fp2_r51_vec.h>

/* Experimental version of the four-point coordinate-major xDBL/xDBLADD DAG
 * in src/ec/<RADIX-51 backend>/vec_ecx/curve.c. This keeps field operation
 * order and four Fp2 slots, with no per-step curve unpack, A=0 test or scalar
 * fallback. The standard formula handles A=0 in the same projective model.
 *
 * Inputs have carried RADIX-51 limbs and components below 2p. Linear sums
 * and +2p differences can remain below 4p until M/S consumes them. At level
 * 5, R/p is about 27.614, so multiplying TWO complex operands below 4p can
 * make the imaginary integer product reach 32p^2 > pR. Tighten one operand
 * at just those multiplications: the product is then below 16p^2, and signed
 * REDC returns below 2p. The 431/648-bit backends have R/p > 32 and need no
 * such tightening. No canonicalization to p is introduced. The level-5
 * square uses canonical base multiplication, so its doubled imaginary part
 * is below 2p without further correction.
 */
static inline void
tighten_wide_multiply_operand(fp8_51 *x)
{
#if FP51_LIMBS == 17
    fp8_51_cond_sub2p(x, x);
#else
    (void)x;
#endif
}

void
PokePackedDBL(fp8_51 *QX, fp8_51 *QZ,
              const fp8_51 *PX, const fp8_51 *PZ,
              const fp8_51 *A24, const fp8_51 *C24)
{
    fp8_51 t0, t1, t2, t3;
    const fp8_51 inX = *PX;
    const fp8_51 inZ = *PZ;

    fp2_51_add4x2x1_raw(&t0, &inX, &inZ);              /* X+Z <4p */
    fp2_51_sub4x2x1_add2p(&t1, &inX, &inZ);            /* X-Z <4p */
    fp2_51_sqr4x2x1(QX, &t0);                         /* AA <2p */
    fp2_51_sqr4x2x1(QZ, &t1);                         /* BB <2p */
    fp2_51_sub4x2x1_add2p(&t2, QX, QZ);                /* E=AA-BB <4p */
    fp2_51_mul4x2x1(QZ, QZ, C24);                     /* C24*BB <2p */
    fp2_51_mul4x2x1(QX, QX, QZ);                      /* C24*AA*BB <2p */
    fp2_51_mul4x2x1(&t3, A24, &t2);                   /* A24*E <2p */
    fp2_51_add4x2x1_raw(&t3, &t3, QZ);                /* A24*E+C24*BB <4p */
    tighten_wide_multiply_operand(&t3);
    fp2_51_mul4x2x1(QZ, &t3, &t2);                    /* Z(2P) <2p */
}

void
PokePackedDBLADD(fp8_51 *R0X, fp8_51 *R0Z,
                 fp8_51 *R1X, fp8_51 *R1Z,
                 const fp8_51 *XPQ, const fp8_51 *ZPQ,
                 const fp8_51 *A24, const fp8_51 *C24)
{
    fp8_51 t0, t1, t2;

    fp2_51_add4x2x1_raw(&t0, R0X, R0Z);               /* X0+Z0 <4p */
    fp2_51_sub4x2x1_add2p(&t1, R0X, R0Z);             /* X0-Z0 <4p */
    fp2_51_sqr4x2x1(R0X, &t0);                       /* AA <2p */
    fp2_51_sub4x2x1_add2p(&t2, R1X, R1Z);             /* X1-Z1 <4p */
    fp2_51_add4x2x1_raw(R1X, R1X, R1Z);               /* X1+Z1 <4p */
    tighten_wide_multiply_operand(&t2);
    fp2_51_mul4x2x1(&t0, &t0, &t2);                  /* u <2p */
    fp2_51_sqr4x2x1(R0Z, &t1);                       /* BB <2p */
    tighten_wide_multiply_operand(R1X);
    fp2_51_mul4x2x1(&t1, &t1, R1X);                  /* v <2p */
    fp2_51_sub4x2x1_add2p(&t2, R0X, R0Z);             /* E=AA-BB <4p */
    fp2_51_mul4x2x1(R0Z, R0Z, C24);                  /* C24*BB <2p */
    fp2_51_mul4x2x1(R0X, R0X, R0Z);                  /* X(2P) <2p */
    fp2_51_mul4x2x1(R1X, A24, &t2);                  /* A24*E <2p */
    fp2_51_sub4x2x1_add2p(R1Z, &t0, &t1);             /* u-v <4p */
    fp2_51_add4x2x1_raw(R0Z, R1X, R0Z);               /* A24*E+C24*BB <4p */
    fp2_51_add4x2x1_raw(R1X, &t0, &t1);               /* u+v <4p */
    tighten_wide_multiply_operand(R0Z);
    fp2_51_mul4x2x1(R0Z, R0Z, &t2);                  /* Z(2P) <2p */
    fp2_51_sqr4x2x1(R1Z, R1Z);                       /* (u-v)^2 <2p */
    fp2_51_sqr4x2x1(R1X, R1X);                       /* (u+v)^2 <2p */
    fp2_51_mul4x2x1(R1Z, R1Z, XPQ);                  /* Z(P+Q) <2p */
    fp2_51_mul4x2x1(R1X, R1X, ZPQ);                  /* X(P+Q) <2p */
}
