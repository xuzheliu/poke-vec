#include "fp431_r51_vec.h"

#include <stdint.h>

/* ============================================================================
 * 8-way and 4-way vectorized finite field arithmetic for GF(p431)
 * ============================================================================ */

void
fp8_51_load(fp8_51 *r, const uint64_t a[FP51_LIMBS])
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = VSET1((long long)a[i]);
    }
}

void
fp8_51_pack(fp8_51 *r, const fp51_t arr[8])
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = VSET(
            (long long)(arr[7][i] & FP51_MASK),
            (long long)(arr[6][i] & FP51_MASK),
            (long long)(arr[5][i] & FP51_MASK),
            (long long)(arr[4][i] & FP51_MASK),
            (long long)(arr[3][i] & FP51_MASK),
            (long long)(arr[2][i] & FP51_MASK),
            (long long)(arr[1][i] & FP51_MASK),
            (long long)(arr[0][i] & FP51_MASK));
    }
}

void
fp8_51_unpack(fp51_t arr[8], const fp8_51 *a)
{
    uint64_t temp[8];

    for (int i = 0; i < FP51_LIMBS; i++) {
        _mm512_storeu_si512((__m512i *)temp, a->limb[i]);
        for (int j = 0; j < 8; j++) {
            arr[j][i] = temp[j];
        }
    }
}

void
fp8_51_product(__m512i z[19], const fp8_51 *a, const fp8_51 *b)
{
    #pragma unroll
    for (int i = 0; i < 19; i++) {
        z[i] = VZERO;
    }

    #pragma unroll
    for (int i = 0; i < FP51_LIMBS; i++) {
        #pragma unroll
        for (int j = 0; j < FP51_LIMBS; j++) {
            z[i + j] = VMACLO(z[i + j], a->limb[i], b->limb[j]);
            z[i + j + 1] = VMACHI51(z[i + j + 1], a->limb[i], b->limb[j]);
        }
    }
}

void
fp8_51_prod_norm(__m512i z[19])
{
    __m512i c, smask;

    #pragma unroll
    for (int i = 0; i < 18; i++) {
        c = VSRA(z[i], FP51_RADIX);
        z[i] = VAND(z[i], FP51_VEC_MASK);
        z[i + 1] = VADD(z[i + 1], c);
    }

    smask = VSRA(z[18], 63);
    z[9] = VADD(z[9], VAND(VSET1(P51[0]), smask));
    z[10] = VADD(z[10], VAND(VSET1(P51[1]), smask));
    z[11] = VADD(z[11], VAND(VSET1(P51[2]), smask));
    z[12] = VADD(z[12], VAND(VSET1(P51[3]), smask));
    z[13] = VADD(z[13], VAND(VSET1(P51[4]), smask));
    z[14] = VADD(z[14], VAND(VSET1(P51[5]), smask));
    z[15] = VADD(z[15], VAND(VSET1(P51[6]), smask));
    z[16] = VADD(z[16], VAND(VSET1(P51[7]), smask));
    z[17] = VADD(z[17], VAND(VSET1(P51[8]), smask));

    #pragma unroll
    for (int i = 9; i < 18; i++) {
        c = VSHR(z[i], FP51_RADIX);
        z[i] = VAND(z[i], FP51_VEC_MASK);
        z[i + 1] = VADD(z[i + 1], c);
    }
    z[18] = VAND(z[18], FP51_VEC_MASK);
}

void
fp8_51_mul(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    const __m512i a0 = a->limb[0], a1 = a->limb[1], a2 = a->limb[2];
    const __m512i a3 = a->limb[3], a4 = a->limb[4], a5 = a->limb[5];
    const __m512i a6 = a->limb[6], a7 = a->limb[7], a8 = a->limb[8];
    const __m512i b0 = b->limb[0], b1 = b->limb[1], b2 = b->limb[2];
    const __m512i b3 = b->limb[3], b4 = b->limb[4], b5 = b->limb[5];
    const __m512i b6 = b->limb[6], b7 = b->limb[7], b8 = b->limb[8];
    __m512i z0 = VZERO, z1 = VZERO, z2 = VZERO, z3 = VZERO, z4 = VZERO;
    __m512i z5 = VZERO, z6 = VZERO, z7 = VZERO, z8 = VZERO, z9 = VZERO;
    __m512i z10 = VZERO, z11 = VZERO, z12 = VZERO, z13 = VZERO, z14 = VZERO;
    __m512i z15 = VZERO, z16 = VZERO, z17 = VZERO, z18 = VZERO;
    __m512i u;
    const __m512i pc0 = VSET1(P51[2] + 1), pc1 = VSET1(P51[3]);
    const __m512i pc2 = VSET1(P51[4]),     pc3 = VSET1(P51[5]);
    const __m512i pc4 = VSET1(P51[6]),     pc5 = VSET1(P51[7]);
    const __m512i pc6 = VSET1(P51[8]);

    /*
     * Schoolbook product, grouped by output limb.  Each line keeps the
     * VMACLO/VMACHI halves of one a_i*b_j term together: low 52 bits go to
     * z[i+j], high bits to z[i+j+1].
     */
    z0 = VMACLO(z0, a0, b0);  z1 = VMACHI51(z1, a0, b0);

    z1 = VMACLO(z1, a0, b1);  z2 = VMACHI51(z2, a0, b1);
    z1 = VMACLO(z1, a1, b0);  z2 = VMACHI51(z2, a1, b0);

    z2 = VMACLO(z2, a0, b2);  z3 = VMACHI51(z3, a0, b2);
    z2 = VMACLO(z2, a1, b1);  z3 = VMACHI51(z3, a1, b1);
    z2 = VMACLO(z2, a2, b0);  z3 = VMACHI51(z3, a2, b0);

    z3 = VMACLO(z3, a0, b3);  z4 = VMACHI51(z4, a0, b3);
    z3 = VMACLO(z3, a1, b2);  z4 = VMACHI51(z4, a1, b2);
    z3 = VMACLO(z3, a2, b1);  z4 = VMACHI51(z4, a2, b1);
    z3 = VMACLO(z3, a3, b0);  z4 = VMACHI51(z4, a3, b0);

    z4 = VMACLO(z4, a0, b4);  z5 = VMACHI51(z5, a0, b4);
    z4 = VMACLO(z4, a1, b3);  z5 = VMACHI51(z5, a1, b3);
    z4 = VMACLO(z4, a2, b2);  z5 = VMACHI51(z5, a2, b2);
    z4 = VMACLO(z4, a3, b1);  z5 = VMACHI51(z5, a3, b1);
    z4 = VMACLO(z4, a4, b0);  z5 = VMACHI51(z5, a4, b0);

    z5 = VMACLO(z5, a0, b5);  z6 = VMACHI51(z6, a0, b5);
    z5 = VMACLO(z5, a1, b4);  z6 = VMACHI51(z6, a1, b4);
    z5 = VMACLO(z5, a2, b3);  z6 = VMACHI51(z6, a2, b3);
    z5 = VMACLO(z5, a3, b2);  z6 = VMACHI51(z6, a3, b2);
    z5 = VMACLO(z5, a4, b1);  z6 = VMACHI51(z6, a4, b1);
    z5 = VMACLO(z5, a5, b0);  z6 = VMACHI51(z6, a5, b0);

    z6 = VMACLO(z6, a0, b6);  z7 = VMACHI51(z7, a0, b6);
    z6 = VMACLO(z6, a1, b5);  z7 = VMACHI51(z7, a1, b5);
    z6 = VMACLO(z6, a2, b4);  z7 = VMACHI51(z7, a2, b4);
    z6 = VMACLO(z6, a3, b3);  z7 = VMACHI51(z7, a3, b3);
    z6 = VMACLO(z6, a4, b2);  z7 = VMACHI51(z7, a4, b2);
    z6 = VMACLO(z6, a5, b1);  z7 = VMACHI51(z7, a5, b1);
    z6 = VMACLO(z6, a6, b0);  z7 = VMACHI51(z7, a6, b0);

    z7 = VMACLO(z7, a0, b7);  z8 = VMACHI51(z8, a0, b7);
    z7 = VMACLO(z7, a1, b6);  z8 = VMACHI51(z8, a1, b6);
    z7 = VMACLO(z7, a2, b5);  z8 = VMACHI51(z8, a2, b5);
    z7 = VMACLO(z7, a3, b4);  z8 = VMACHI51(z8, a3, b4);
    z7 = VMACLO(z7, a4, b3);  z8 = VMACHI51(z8, a4, b3);
    z7 = VMACLO(z7, a5, b2);  z8 = VMACHI51(z8, a5, b2);
    z7 = VMACLO(z7, a6, b1);  z8 = VMACHI51(z8, a6, b1);
    z7 = VMACLO(z7, a7, b0);  z8 = VMACHI51(z8, a7, b0);

    z8 = VMACLO(z8, a0, b8);  z9 = VMACHI51(z9, a0, b8);
    z8 = VMACLO(z8, a1, b7);  z9 = VMACHI51(z9, a1, b7);
    z8 = VMACLO(z8, a2, b6);  z9 = VMACHI51(z9, a2, b6);
    z8 = VMACLO(z8, a3, b5);  z9 = VMACHI51(z9, a3, b5);
    z8 = VMACLO(z8, a4, b4);  z9 = VMACHI51(z9, a4, b4);
    z8 = VMACLO(z8, a5, b3);  z9 = VMACHI51(z9, a5, b3);
    z8 = VMACLO(z8, a6, b2);  z9 = VMACHI51(z9, a6, b2);
    z8 = VMACLO(z8, a7, b1);  z9 = VMACHI51(z9, a7, b1);
    z8 = VMACLO(z8, a8, b0);  z9 = VMACHI51(z9, a8, b0);

    z9 = VMACLO(z9, a1, b8);  z10 = VMACHI51(z10, a1, b8);
    z9 = VMACLO(z9, a2, b7);  z10 = VMACHI51(z10, a2, b7);
    z9 = VMACLO(z9, a3, b6);  z10 = VMACHI51(z10, a3, b6);
    z9 = VMACLO(z9, a4, b5);  z10 = VMACHI51(z10, a4, b5);
    z9 = VMACLO(z9, a5, b4);  z10 = VMACHI51(z10, a5, b4);
    z9 = VMACLO(z9, a6, b3);  z10 = VMACHI51(z10, a6, b3);
    z9 = VMACLO(z9, a7, b2);  z10 = VMACHI51(z10, a7, b2);
    z9 = VMACLO(z9, a8, b1);  z10 = VMACHI51(z10, a8, b1);

    z10 = VMACLO(z10, a2, b8);  z11 = VMACHI51(z11, a2, b8);
    z10 = VMACLO(z10, a3, b7);  z11 = VMACHI51(z11, a3, b7);
    z10 = VMACLO(z10, a4, b6);  z11 = VMACHI51(z11, a4, b6);
    z10 = VMACLO(z10, a5, b5);  z11 = VMACHI51(z11, a5, b5);
    z10 = VMACLO(z10, a6, b4);  z11 = VMACHI51(z11, a6, b4);
    z10 = VMACLO(z10, a7, b3);  z11 = VMACHI51(z11, a7, b3);
    z10 = VMACLO(z10, a8, b2);  z11 = VMACHI51(z11, a8, b2);

    z11 = VMACLO(z11, a3, b8);  z12 = VMACHI51(z12, a3, b8);
    z11 = VMACLO(z11, a4, b7);  z12 = VMACHI51(z12, a4, b7);
    z11 = VMACLO(z11, a5, b6);  z12 = VMACHI51(z12, a5, b6);
    z11 = VMACLO(z11, a6, b5);  z12 = VMACHI51(z12, a6, b5);
    z11 = VMACLO(z11, a7, b4);  z12 = VMACHI51(z12, a7, b4);
    z11 = VMACLO(z11, a8, b3);  z12 = VMACHI51(z12, a8, b3);

    z12 = VMACLO(z12, a4, b8);  z13 = VMACHI51(z13, a4, b8);
    z12 = VMACLO(z12, a5, b7);  z13 = VMACHI51(z13, a5, b7);
    z12 = VMACLO(z12, a6, b6);  z13 = VMACHI51(z13, a6, b6);
    z12 = VMACLO(z12, a7, b5);  z13 = VMACHI51(z13, a7, b5);
    z12 = VMACLO(z12, a8, b4);  z13 = VMACHI51(z13, a8, b4);

    z13 = VMACLO(z13, a5, b8);  z14 = VMACHI51(z14, a5, b8);
    z13 = VMACLO(z13, a6, b7);  z14 = VMACHI51(z14, a6, b7);
    z13 = VMACLO(z13, a7, b6);  z14 = VMACHI51(z14, a7, b6);
    z13 = VMACLO(z13, a8, b5);  z14 = VMACHI51(z14, a8, b5);

    z14 = VMACLO(z14, a6, b8);  z15 = VMACHI51(z15, a6, b8);
    z14 = VMACLO(z14, a7, b7);  z15 = VMACHI51(z15, a7, b7);
    z14 = VMACLO(z14, a8, b6);  z15 = VMACHI51(z15, a8, b6);

    z15 = VMACLO(z15, a7, b8);  z16 = VMACHI51(z16, a7, b8);
    z15 = VMACLO(z15, a8, b7);  z16 = VMACHI51(z16, a8, b7);

    z16 = VMACLO(z16, a8, b8);  z17 = VMACHI51(z17, a8, b8);

    /*
     * Normalize the wide product once before REDC.  Each line carries z_i
     * into z_{i+1}, then masks z_i back to one RADIX-51 limb.
     */
    z1 = VADD(z1, VSHR(z0, FP51_RADIX));  z0 = VAND(z0, FP51_VEC_MASK);
    z2 = VADD(z2, VSHR(z1, FP51_RADIX));  z1 = VAND(z1, FP51_VEC_MASK);
    z3 = VADD(z3, VSHR(z2, FP51_RADIX));  z2 = VAND(z2, FP51_VEC_MASK);
    z4 = VADD(z4, VSHR(z3, FP51_RADIX));  z3 = VAND(z3, FP51_VEC_MASK);
    z5 = VADD(z5, VSHR(z4, FP51_RADIX));  z4 = VAND(z4, FP51_VEC_MASK);
    z6 = VADD(z6, VSHR(z5, FP51_RADIX));  z5 = VAND(z5, FP51_VEC_MASK);
    z7 = VADD(z7, VSHR(z6, FP51_RADIX));  z6 = VAND(z6, FP51_VEC_MASK);
    z8 = VADD(z8, VSHR(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z9 = VADD(z9, VSHR(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);

    /*
     * Nine Montgomery folds.  Since p0 = -1 and p1 = 0 in RADIX-51, u = z_k
     * cancels the active low limb; pc0..pc6 encode p[2]+1, p[3], ..., p[8].
     * The multiply-add lines are followed immediately by the matching carry
     * scan, again with carry/mask work paired on one line.
     */
    u = z0;
    z2 = VMACLO(z2, u, pc0);  z3 = VMACHI51(z3, u, pc0);
    z3 = VMACLO(z3, u, pc1);  z4 = VMACHI51(z4, u, pc1);
    z4 = VMACLO(z4, u, pc2);  z5 = VMACHI51(z5, u, pc2);
    z5 = VMACLO(z5, u, pc3);  z6 = VMACHI51(z6, u, pc3);
    z6 = VMACLO(z6, u, pc4);  z7 = VMACHI51(z7, u, pc4);
    z7 = VMACLO(z7, u, pc5);  z8 = VMACHI51(z8, u, pc5);
    z8 = VMACLO(z8, u, pc6);  z9 = VMACHI51(z9, u, pc6);
    z3 = VADD(z3, VSHR(z2, FP51_RADIX));  z2 = VAND(z2, FP51_VEC_MASK);
    z4 = VADD(z4, VSHR(z3, FP51_RADIX));  z3 = VAND(z3, FP51_VEC_MASK);
    z5 = VADD(z5, VSHR(z4, FP51_RADIX));  z4 = VAND(z4, FP51_VEC_MASK);
    z6 = VADD(z6, VSHR(z5, FP51_RADIX));  z5 = VAND(z5, FP51_VEC_MASK);
    z7 = VADD(z7, VSHR(z6, FP51_RADIX));  z6 = VAND(z6, FP51_VEC_MASK);
    z8 = VADD(z8, VSHR(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z9 = VADD(z9, VSHR(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);

    u = z1;
    z3 = VMACLO(z3, u, pc0);  z4 = VMACHI51(z4, u, pc0);
    z4 = VMACLO(z4, u, pc1);  z5 = VMACHI51(z5, u, pc1);
    z5 = VMACLO(z5, u, pc2);  z6 = VMACHI51(z6, u, pc2);
    z6 = VMACLO(z6, u, pc3);  z7 = VMACHI51(z7, u, pc3);
    z7 = VMACLO(z7, u, pc4);  z8 = VMACHI51(z8, u, pc4);
    z8 = VMACLO(z8, u, pc5);  z9 = VMACHI51(z9, u, pc5);
    z9 = VMACLO(z9, u, pc6);  z10 = VMACHI51(z10, u, pc6);
    z4 = VADD(z4, VSHR(z3, FP51_RADIX));  z3 = VAND(z3, FP51_VEC_MASK);
    z5 = VADD(z5, VSHR(z4, FP51_RADIX));  z4 = VAND(z4, FP51_VEC_MASK);
    z6 = VADD(z6, VSHR(z5, FP51_RADIX));  z5 = VAND(z5, FP51_VEC_MASK);
    z7 = VADD(z7, VSHR(z6, FP51_RADIX));  z6 = VAND(z6, FP51_VEC_MASK);
    z8 = VADD(z8, VSHR(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z9 = VADD(z9, VSHR(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);

    u = z2;
    z4 = VMACLO(z4, u, pc0);  z5 = VMACHI51(z5, u, pc0);
    z5 = VMACLO(z5, u, pc1);  z6 = VMACHI51(z6, u, pc1);
    z6 = VMACLO(z6, u, pc2);  z7 = VMACHI51(z7, u, pc2);
    z7 = VMACLO(z7, u, pc3);  z8 = VMACHI51(z8, u, pc3);
    z8 = VMACLO(z8, u, pc4);  z9 = VMACHI51(z9, u, pc4);
    z9 = VMACLO(z9, u, pc5);  z10 = VMACHI51(z10, u, pc5);
    z10 = VMACLO(z10, u, pc6);  z11 = VMACHI51(z11, u, pc6);
    z5 = VADD(z5, VSHR(z4, FP51_RADIX));  z4 = VAND(z4, FP51_VEC_MASK);
    z6 = VADD(z6, VSHR(z5, FP51_RADIX));  z5 = VAND(z5, FP51_VEC_MASK);
    z7 = VADD(z7, VSHR(z6, FP51_RADIX));  z6 = VAND(z6, FP51_VEC_MASK);
    z8 = VADD(z8, VSHR(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z9 = VADD(z9, VSHR(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);

    u = z3;
    z5 = VMACLO(z5, u, pc0);  z6 = VMACHI51(z6, u, pc0);
    z6 = VMACLO(z6, u, pc1);  z7 = VMACHI51(z7, u, pc1);
    z7 = VMACLO(z7, u, pc2);  z8 = VMACHI51(z8, u, pc2);
    z8 = VMACLO(z8, u, pc3);  z9 = VMACHI51(z9, u, pc3);
    z9 = VMACLO(z9, u, pc4);  z10 = VMACHI51(z10, u, pc4);
    z10 = VMACLO(z10, u, pc5);  z11 = VMACHI51(z11, u, pc5);
    z11 = VMACLO(z11, u, pc6);  z12 = VMACHI51(z12, u, pc6);
    z6 = VADD(z6, VSHR(z5, FP51_RADIX));  z5 = VAND(z5, FP51_VEC_MASK);
    z7 = VADD(z7, VSHR(z6, FP51_RADIX));  z6 = VAND(z6, FP51_VEC_MASK);
    z8 = VADD(z8, VSHR(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z9 = VADD(z9, VSHR(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);

    u = z4;
    z6 = VMACLO(z6, u, pc0);  z7 = VMACHI51(z7, u, pc0);
    z7 = VMACLO(z7, u, pc1);  z8 = VMACHI51(z8, u, pc1);
    z8 = VMACLO(z8, u, pc2);  z9 = VMACHI51(z9, u, pc2);
    z9 = VMACLO(z9, u, pc3);  z10 = VMACHI51(z10, u, pc3);
    z10 = VMACLO(z10, u, pc4);  z11 = VMACHI51(z11, u, pc4);
    z11 = VMACLO(z11, u, pc5);  z12 = VMACHI51(z12, u, pc5);
    z12 = VMACLO(z12, u, pc6);  z13 = VMACHI51(z13, u, pc6);
    z7 = VADD(z7, VSHR(z6, FP51_RADIX));  z6 = VAND(z6, FP51_VEC_MASK);
    z8 = VADD(z8, VSHR(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z9 = VADD(z9, VSHR(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);

    u = z5;
    z7 = VMACLO(z7, u, pc0);  z8 = VMACHI51(z8, u, pc0);
    z8 = VMACLO(z8, u, pc1);  z9 = VMACHI51(z9, u, pc1);
    z9 = VMACLO(z9, u, pc2);  z10 = VMACHI51(z10, u, pc2);
    z10 = VMACLO(z10, u, pc3);  z11 = VMACHI51(z11, u, pc3);
    z11 = VMACLO(z11, u, pc4);  z12 = VMACHI51(z12, u, pc4);
    z12 = VMACLO(z12, u, pc5);  z13 = VMACHI51(z13, u, pc5);
    z13 = VMACLO(z13, u, pc6);  z14 = VMACHI51(z14, u, pc6);
    z8 = VADD(z8, VSHR(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z9 = VADD(z9, VSHR(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);

    u = z6;
    z8 = VMACLO(z8, u, pc0);  z9 = VMACHI51(z9, u, pc0);
    z9 = VMACLO(z9, u, pc1);  z10 = VMACHI51(z10, u, pc1);
    z10 = VMACLO(z10, u, pc2);  z11 = VMACHI51(z11, u, pc2);
    z11 = VMACLO(z11, u, pc3);  z12 = VMACHI51(z12, u, pc3);
    z12 = VMACLO(z12, u, pc4);  z13 = VMACHI51(z13, u, pc4);
    z13 = VMACLO(z13, u, pc5);  z14 = VMACHI51(z14, u, pc5);
    z14 = VMACLO(z14, u, pc6);  z15 = VMACHI51(z15, u, pc6);
    z9 = VADD(z9, VSHR(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);

    u = z7;
    z9 = VMACLO(z9, u, pc0);  z10 = VMACHI51(z10, u, pc0);
    z10 = VMACLO(z10, u, pc1);  z11 = VMACHI51(z11, u, pc1);
    z11 = VMACLO(z11, u, pc2);  z12 = VMACHI51(z12, u, pc2);
    z12 = VMACLO(z12, u, pc3);  z13 = VMACHI51(z13, u, pc3);
    z13 = VMACLO(z13, u, pc4);  z14 = VMACHI51(z14, u, pc4);
    z14 = VMACLO(z14, u, pc5);  z15 = VMACHI51(z15, u, pc5);
    z15 = VMACLO(z15, u, pc6);  z16 = VMACHI51(z16, u, pc6);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);

    u = z8;
    z10 = VMACLO(z10, u, pc0);  z11 = VMACHI51(z11, u, pc0);
    z11 = VMACLO(z11, u, pc1);  z12 = VMACHI51(z12, u, pc1);
    z12 = VMACLO(z12, u, pc2);  z13 = VMACHI51(z13, u, pc2);
    z13 = VMACLO(z13, u, pc3);  z14 = VMACHI51(z14, u, pc3);
    z14 = VMACLO(z14, u, pc4);  z15 = VMACHI51(z15, u, pc4);
    z15 = VMACLO(z15, u, pc5);  z16 = VMACHI51(z16, u, pc5);
    z16 = VMACLO(z16, u, pc6);  z17 = VMACHI51(z17, u, pc6);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);

    /* After the nine folds the high half is the Montgomery residue. */
    r->limb[0] = z9;   r->limb[1] = z10;  r->limb[2] = z11;
    r->limb[3] = z12;  r->limb[4] = z13;  r->limb[5] = z14;
    r->limb[6] = z15;  r->limb[7] = z16;  r->limb[8] = z17;
}

void
fp8_51_sqr_product(__m512i z[19], const fp8_51 *a)
{
    __m512i ad[FP51_LIMBS];
    __m512i t0, t1;

    z[0] = VZERO; z[1] = VZERO; z[2] = VZERO;
    z[3] = VZERO; z[4] = VZERO; z[5] = VZERO;
    z[6] = VZERO; z[7] = VZERO; z[8] = VZERO;
    z[9] = VZERO; z[10] = VZERO;z[11] = VZERO;
    z[12] = VZERO;z[13] = VZERO; z[14] = VZERO;
    z[15] = VZERO;z[16] = VZERO; z[17] = VZERO;
    z[18] = VZERO;

    ad[0] = a->limb[0]; ad[1] = a->limb[1]; ad[2] = a->limb[2];
    ad[3] = a->limb[3]; ad[4] = a->limb[4]; ad[5] = a->limb[5];
    ad[6] = a->limb[6]; ad[7] = a->limb[7]; ad[8] = a->limb[8];

    /*
     * Logical square product.  Diagonal terms contribute once; off-diagonal
     * terms contribute twice.  Paired rows keep low/high madd52 halves and the
     * doubled low/high accumulations adjacent.
     */
    z[0] = VMACLO(z[0], ad[0], ad[0]);  z[1] = VMACHI51(z[1], ad[0], ad[0]);
    t0 = VMACLO(VZERO, ad[0], ad[1]);  t1 = VMACHI51(VZERO, ad[0], ad[1]);
    z[1] = VADD(z[1], VADD(t0, t0));  z[2] = VADD(z[2], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[0], ad[2]);  t1 = VMACHI51(VZERO, ad[0], ad[2]);
    z[2] = VADD(z[2], VADD(t0, t0));  z[3] = VADD(z[3], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[0], ad[3]);  t1 = VMACHI51(VZERO, ad[0], ad[3]);
    z[3] = VADD(z[3], VADD(t0, t0));  z[4] = VADD(z[4], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[0], ad[4]);  t1 = VMACHI51(VZERO, ad[0], ad[4]);
    z[4] = VADD(z[4], VADD(t0, t0));  z[5] = VADD(z[5], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[0], ad[5]);  t1 = VMACHI51(VZERO, ad[0], ad[5]);
    z[5] = VADD(z[5], VADD(t0, t0));  z[6] = VADD(z[6], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[0], ad[6]);  t1 = VMACHI51(VZERO, ad[0], ad[6]);
    z[6] = VADD(z[6], VADD(t0, t0));  z[7] = VADD(z[7], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[0], ad[7]);  t1 = VMACHI51(VZERO, ad[0], ad[7]);
    z[7] = VADD(z[7], VADD(t0, t0));  z[8] = VADD(z[8], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[0], ad[8]);  t1 = VMACHI51(VZERO, ad[0], ad[8]);
    z[8] = VADD(z[8], VADD(t0, t0));  z[9] = VADD(z[9], VADD(t1, t1));

    z[2] = VMACLO(z[2], ad[1], ad[1]);  z[3] = VMACHI51(z[3], ad[1], ad[1]);
    t0 = VMACLO(VZERO, ad[1], ad[2]);  t1 = VMACHI51(VZERO, ad[1], ad[2]);
    z[3] = VADD(z[3], VADD(t0, t0));  z[4] = VADD(z[4], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[1], ad[3]);  t1 = VMACHI51(VZERO, ad[1], ad[3]);
    z[4] = VADD(z[4], VADD(t0, t0));  z[5] = VADD(z[5], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[1], ad[4]);  t1 = VMACHI51(VZERO, ad[1], ad[4]);
    z[5] = VADD(z[5], VADD(t0, t0));  z[6] = VADD(z[6], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[1], ad[5]);  t1 = VMACHI51(VZERO, ad[1], ad[5]);
    z[6] = VADD(z[6], VADD(t0, t0));  z[7] = VADD(z[7], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[1], ad[6]);  t1 = VMACHI51(VZERO, ad[1], ad[6]);
    z[7] = VADD(z[7], VADD(t0, t0));  z[8] = VADD(z[8], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[1], ad[7]);  t1 = VMACHI51(VZERO, ad[1], ad[7]);
    z[8] = VADD(z[8], VADD(t0, t0));  z[9] = VADD(z[9], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[1], ad[8]);  t1 = VMACHI51(VZERO, ad[1], ad[8]);
    z[9] = VADD(z[9], VADD(t0, t0));  z[10] = VADD(z[10], VADD(t1, t1));

    z[4] = VMACLO(z[4], ad[2], ad[2]);  z[5] = VMACHI51(z[5], ad[2], ad[2]);
    t0 = VMACLO(VZERO, ad[2], ad[3]);  t1 = VMACHI51(VZERO, ad[2], ad[3]);
    z[5] = VADD(z[5], VADD(t0, t0));  z[6] = VADD(z[6], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[2], ad[4]);  t1 = VMACHI51(VZERO, ad[2], ad[4]);
    z[6] = VADD(z[6], VADD(t0, t0));  z[7] = VADD(z[7], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[2], ad[5]);  t1 = VMACHI51(VZERO, ad[2], ad[5]);
    z[7] = VADD(z[7], VADD(t0, t0));  z[8] = VADD(z[8], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[2], ad[6]);  t1 = VMACHI51(VZERO, ad[2], ad[6]);
    z[8] = VADD(z[8], VADD(t0, t0));  z[9] = VADD(z[9], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[2], ad[7]);  t1 = VMACHI51(VZERO, ad[2], ad[7]);
    z[9] = VADD(z[9], VADD(t0, t0));  z[10] = VADD(z[10], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[2], ad[8]);  t1 = VMACHI51(VZERO, ad[2], ad[8]);
    z[10] = VADD(z[10], VADD(t0, t0));  z[11] = VADD(z[11], VADD(t1, t1));

    z[6] = VMACLO(z[6], ad[3], ad[3]);  z[7] = VMACHI51(z[7], ad[3], ad[3]);
    t0 = VMACLO(VZERO, ad[3], ad[4]);  t1 = VMACHI51(VZERO, ad[3], ad[4]);
    z[7] = VADD(z[7], VADD(t0, t0));  z[8] = VADD(z[8], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[3], ad[5]);  t1 = VMACHI51(VZERO, ad[3], ad[5]);
    z[8] = VADD(z[8], VADD(t0, t0));  z[9] = VADD(z[9], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[3], ad[6]);  t1 = VMACHI51(VZERO, ad[3], ad[6]);
    z[9] = VADD(z[9], VADD(t0, t0));  z[10] = VADD(z[10], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[3], ad[7]);  t1 = VMACHI51(VZERO, ad[3], ad[7]);
    z[10] = VADD(z[10], VADD(t0, t0));  z[11] = VADD(z[11], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[3], ad[8]);  t1 = VMACHI51(VZERO, ad[3], ad[8]);
    z[11] = VADD(z[11], VADD(t0, t0));  z[12] = VADD(z[12], VADD(t1, t1));

    z[8] = VMACLO(z[8], ad[4], ad[4]);  z[9] = VMACHI51(z[9], ad[4], ad[4]);
    t0 = VMACLO(VZERO, ad[4], ad[5]);  t1 = VMACHI51(VZERO, ad[4], ad[5]);
    z[9] = VADD(z[9], VADD(t0, t0));  z[10] = VADD(z[10], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[4], ad[6]);  t1 = VMACHI51(VZERO, ad[4], ad[6]);
    z[10] = VADD(z[10], VADD(t0, t0));  z[11] = VADD(z[11], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[4], ad[7]);  t1 = VMACHI51(VZERO, ad[4], ad[7]);
    z[11] = VADD(z[11], VADD(t0, t0));  z[12] = VADD(z[12], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[4], ad[8]);  t1 = VMACHI51(VZERO, ad[4], ad[8]);
    z[12] = VADD(z[12], VADD(t0, t0));  z[13] = VADD(z[13], VADD(t1, t1));

    z[10] = VMACLO(z[10], ad[5], ad[5]);  z[11] = VMACHI51(z[11], ad[5], ad[5]);
    t0 = VMACLO(VZERO, ad[5], ad[6]);  t1 = VMACHI51(VZERO, ad[5], ad[6]);
    z[11] = VADD(z[11], VADD(t0, t0));  z[12] = VADD(z[12], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[5], ad[7]);  t1 = VMACHI51(VZERO, ad[5], ad[7]);
    z[12] = VADD(z[12], VADD(t0, t0));  z[13] = VADD(z[13], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[5], ad[8]);  t1 = VMACHI51(VZERO, ad[5], ad[8]);
    z[13] = VADD(z[13], VADD(t0, t0));  z[14] = VADD(z[14], VADD(t1, t1));

    z[12] = VMACLO(z[12], ad[6], ad[6]);  z[13] = VMACHI51(z[13], ad[6], ad[6]);
    t0 = VMACLO(VZERO, ad[6], ad[7]);  t1 = VMACHI51(VZERO, ad[6], ad[7]);
    z[13] = VADD(z[13], VADD(t0, t0));  z[14] = VADD(z[14], VADD(t1, t1));
    t0 = VMACLO(VZERO, ad[6], ad[8]);  t1 = VMACHI51(VZERO, ad[6], ad[8]);
    z[14] = VADD(z[14], VADD(t0, t0));  z[15] = VADD(z[15], VADD(t1, t1));

    z[14] = VMACLO(z[14], ad[7], ad[7]);  z[15] = VMACHI51(z[15], ad[7], ad[7]);
    t0 = VMACLO(VZERO, ad[7], ad[8]);  t1 = VMACHI51(VZERO, ad[7], ad[8]);
    z[15] = VADD(z[15], VADD(t0, t0));  z[16] = VADD(z[16], VADD(t1, t1));

    z[16] = VMACLO(z[16], ad[8], ad[8]);  z[17] = VMACHI51(z[17], ad[8], ad[8]);
}



void
fp8_51_rdc(fp8_51 *r, const __m512i in[19])
{
    __m512i z[19];
    __m512i u, fp8_h;
    const __m512i pc0 = VSET1(P51[2] + 1);
    const __m512i pc1 = VSET1(P51[3]);
    const __m512i pc2 = VSET1(P51[4]);
    const __m512i pc3 = VSET1(P51[5]);
    const __m512i pc4 = VSET1(P51[6]);
    const __m512i pc5 = VSET1(P51[7]);
    const __m512i pc6 = VSET1(P51[8]);

    z[0] = in[0];           z[1] = in[1];           z[2] = in[2];
    z[3] = in[3];           z[4] = in[4];           z[5] = in[5];
    z[6] = in[6];           z[7] = in[7];           z[8] = in[8];
    z[9] = in[9];           z[10] = in[10];         z[11] = in[11];
    z[12] = in[12];         z[13] = in[13];         z[14] = in[14];
    z[15] = in[15];         z[16] = in[16];         z[17] = in[17];
    z[18] = in[18];

    // Normalize once before REDC; carry propagation and limb masking stay paired.
    z[1] = VADD(z[1], VSHR(z[0], FP51_RADIX));  z[0] = VAND(z[0], FP51_VEC_MASK);
    z[2] = VADD(z[2], VSHR(z[1], FP51_RADIX));  z[1] = VAND(z[1], FP51_VEC_MASK);
    z[3] = VADD(z[3], VSHR(z[2], FP51_RADIX));  z[2] = VAND(z[2], FP51_VEC_MASK);
    z[4] = VADD(z[4], VSHR(z[3], FP51_RADIX));  z[3] = VAND(z[3], FP51_VEC_MASK);
    z[5] = VADD(z[5], VSHR(z[4], FP51_RADIX));  z[4] = VAND(z[4], FP51_VEC_MASK);
    z[6] = VADD(z[6], VSHR(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    /*
     * Fold each active low limb with p+1; p0 = -1 and p1 = 0 in RADIX-51.
     * Each row is one modulus term: low half, high half, then high-half add.
     */
    u = VAND(z[0], FP51_VEC_MASK);
    z[2] = VMACLO(z[2], u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z[3] = VADD(z[3], fp8_h);
    z[3] = VMACLO(z[3], u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z[4] = VADD(z[4], fp8_h);
    z[4] = VMACLO(z[4], u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z[5] = VADD(z[5], fp8_h);
    z[5] = VMACLO(z[5], u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z[6] = VADD(z[6], fp8_h);
    z[6] = VMACLO(z[6], u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z[7] = VADD(z[7], fp8_h);
    z[7] = VMACLO(z[7], u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z[8] = VADD(z[8], fp8_h);
    z[8] = VMACLO(z[8], u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z[9] = VADD(z[9], fp8_h);
    z[3] = VADD(z[3], VSHR(z[2], FP51_RADIX));  z[2] = VAND(z[2], FP51_VEC_MASK);
    z[4] = VADD(z[4], VSHR(z[3], FP51_RADIX));  z[3] = VAND(z[3], FP51_VEC_MASK);
    z[5] = VADD(z[5], VSHR(z[4], FP51_RADIX));  z[4] = VAND(z[4], FP51_VEC_MASK);
    z[6] = VADD(z[6], VSHR(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[1], FP51_VEC_MASK);
    z[3] = VMACLO(z[3], u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z[4] = VADD(z[4], fp8_h);
    z[4] = VMACLO(z[4], u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z[5] = VADD(z[5], fp8_h);
    z[5] = VMACLO(z[5], u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z[6] = VADD(z[6], fp8_h);
    z[6] = VMACLO(z[6], u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z[7] = VADD(z[7], fp8_h);
    z[7] = VMACLO(z[7], u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z[8] = VADD(z[8], fp8_h);
    z[8] = VMACLO(z[8], u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z[9] = VADD(z[9], fp8_h);
    z[9] = VMACLO(z[9], u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z[10] = VADD(z[10], fp8_h);
    z[4] = VADD(z[4], VSHR(z[3], FP51_RADIX));  z[3] = VAND(z[3], FP51_VEC_MASK);
    z[5] = VADD(z[5], VSHR(z[4], FP51_RADIX));  z[4] = VAND(z[4], FP51_VEC_MASK);
    z[6] = VADD(z[6], VSHR(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[2], FP51_VEC_MASK);
    z[4] = VMACLO(z[4], u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z[5] = VADD(z[5], fp8_h);
    z[5] = VMACLO(z[5], u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z[6] = VADD(z[6], fp8_h);
    z[6] = VMACLO(z[6], u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z[7] = VADD(z[7], fp8_h);
    z[7] = VMACLO(z[7], u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z[8] = VADD(z[8], fp8_h);
    z[8] = VMACLO(z[8], u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z[9] = VADD(z[9], fp8_h);
    z[9] = VMACLO(z[9], u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z[10] = VADD(z[10], fp8_h);
    z[10] = VMACLO(z[10], u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z[11] = VADD(z[11], fp8_h);
    z[5] = VADD(z[5], VSHR(z[4], FP51_RADIX));  z[4] = VAND(z[4], FP51_VEC_MASK);
    z[6] = VADD(z[6], VSHR(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[3], FP51_VEC_MASK);
    z[5] = VMACLO(z[5], u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z[6] = VADD(z[6], fp8_h);
    z[6] = VMACLO(z[6], u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z[7] = VADD(z[7], fp8_h);
    z[7] = VMACLO(z[7], u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z[8] = VADD(z[8], fp8_h);
    z[8] = VMACLO(z[8], u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z[9] = VADD(z[9], fp8_h);
    z[9] = VMACLO(z[9], u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z[10] = VADD(z[10], fp8_h);
    z[10] = VMACLO(z[10], u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z[11] = VADD(z[11], fp8_h);
    z[11] = VMACLO(z[11], u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z[12] = VADD(z[12], fp8_h);
    z[6] = VADD(z[6], VSHR(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[4], FP51_VEC_MASK);
    z[6] = VMACLO(z[6], u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z[7] = VADD(z[7], fp8_h);
    z[7] = VMACLO(z[7], u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z[8] = VADD(z[8], fp8_h);
    z[8] = VMACLO(z[8], u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z[9] = VADD(z[9], fp8_h);
    z[9] = VMACLO(z[9], u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z[10] = VADD(z[10], fp8_h);
    z[10] = VMACLO(z[10], u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z[11] = VADD(z[11], fp8_h);
    z[11] = VMACLO(z[11], u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z[12] = VADD(z[12], fp8_h);
    z[12] = VMACLO(z[12], u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z[13] = VADD(z[13], fp8_h);
    z[7] = VADD(z[7], VSHR(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[5], FP51_VEC_MASK);
    z[7] = VMACLO(z[7], u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z[8] = VADD(z[8], fp8_h);
    z[8] = VMACLO(z[8], u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z[9] = VADD(z[9], fp8_h);
    z[9] = VMACLO(z[9], u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z[10] = VADD(z[10], fp8_h);
    z[10] = VMACLO(z[10], u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z[11] = VADD(z[11], fp8_h);
    z[11] = VMACLO(z[11], u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z[12] = VADD(z[12], fp8_h);
    z[12] = VMACLO(z[12], u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z[13] = VADD(z[13], fp8_h);
    z[13] = VMACLO(z[13], u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z[14] = VADD(z[14], fp8_h);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[6], FP51_VEC_MASK);
    z[8] = VMACLO(z[8], u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z[9] = VADD(z[9], fp8_h);
    z[9] = VMACLO(z[9], u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z[10] = VADD(z[10], fp8_h);
    z[10] = VMACLO(z[10], u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z[11] = VADD(z[11], fp8_h);
    z[11] = VMACLO(z[11], u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z[12] = VADD(z[12], fp8_h);
    z[12] = VMACLO(z[12], u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z[13] = VADD(z[13], fp8_h);
    z[13] = VMACLO(z[13], u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z[14] = VADD(z[14], fp8_h);
    z[14] = VMACLO(z[14], u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z[15] = VADD(z[15], fp8_h);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[7], FP51_VEC_MASK);
    z[9] = VMACLO(z[9], u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z[10] = VADD(z[10], fp8_h);
    z[10] = VMACLO(z[10], u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z[11] = VADD(z[11], fp8_h);
    z[11] = VMACLO(z[11], u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z[12] = VADD(z[12], fp8_h);
    z[12] = VMACLO(z[12], u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z[13] = VADD(z[13], fp8_h);
    z[13] = VMACLO(z[13], u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z[14] = VADD(z[14], fp8_h);
    z[14] = VMACLO(z[14], u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z[15] = VADD(z[15], fp8_h);
    z[15] = VMACLO(z[15], u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z[16] = VADD(z[16], fp8_h);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[8], FP51_VEC_MASK);
    z[10] = VMACLO(z[10], u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z[11] = VADD(z[11], fp8_h);
    z[11] = VMACLO(z[11], u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z[12] = VADD(z[12], fp8_h);
    z[12] = VMACLO(z[12], u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z[13] = VADD(z[13], fp8_h);
    z[13] = VMACLO(z[13], u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z[14] = VADD(z[14], fp8_h);
    z[14] = VMACLO(z[14], u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z[15] = VADD(z[15], fp8_h);
    z[15] = VMACLO(z[15], u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z[16] = VADD(z[16], fp8_h);
    z[16] = VMACLO(z[16], u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z[17] = VADD(z[17], fp8_h);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    r->limb[0] = z[9];   r->limb[1] = z[10];  r->limb[2] = z[11];
    r->limb[3] = z[12];  r->limb[4] = z[13];  r->limb[5] = z[14];
    r->limb[6] = z[15];  r->limb[7] = z[16];  r->limb[8] = z[17];
}

void
fp8_51_rdc_signed(fp8_51 *r, const __m512i in[19])
{
    __m512i z[19];
    __m512i u, fp8_h, smask;
    const __m512i pc0 = VSET1(P51[2] + 1);
    const __m512i pc1 = VSET1(P51[3]);
    const __m512i pc2 = VSET1(P51[4]);
    const __m512i pc3 = VSET1(P51[5]);
    const __m512i pc4 = VSET1(P51[6]);
    const __m512i pc5 = VSET1(P51[7]);
    const __m512i pc6 = VSET1(P51[8]);

    z[0] = in[0];           z[1] = in[1];           z[2] = in[2];
    z[3] = in[3];           z[4] = in[4];           z[5] = in[5];
    z[6] = in[6];           z[7] = in[7];           z[8] = in[8];
    z[9] = in[9];           z[10] = in[10];         z[11] = in[11];
    z[12] = in[12];         z[13] = in[13];         z[14] = in[14];
    z[15] = in[15];         z[16] = in[16];         z[17] = in[17];
    z[18] = in[18];

    /*
     * Normalize signed product-domain differences before REDC.  The top-limb
     * sign selects one pR add without touching the unsigned fast path.
     */
    z[1] = VADD(z[1], VSRA(z[0], FP51_RADIX));  z[0] = VAND(z[0], FP51_VEC_MASK);
    z[2] = VADD(z[2], VSRA(z[1], FP51_RADIX));  z[1] = VAND(z[1], FP51_VEC_MASK);
    z[3] = VADD(z[3], VSRA(z[2], FP51_RADIX));  z[2] = VAND(z[2], FP51_VEC_MASK);
    z[4] = VADD(z[4], VSRA(z[3], FP51_RADIX));  z[3] = VAND(z[3], FP51_VEC_MASK);
    z[5] = VADD(z[5], VSRA(z[4], FP51_RADIX));  z[4] = VAND(z[4], FP51_VEC_MASK);
    z[6] = VADD(z[6], VSRA(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[7] = VADD(z[7], VSRA(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[8] = VADD(z[8], VSRA(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSRA(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSRA(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSRA(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSRA(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSRA(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSRA(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSRA(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSRA(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSRA(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSRA(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);

    smask = VSRA(z[18], 63);
    z[9] = VADD(z[9], VAND(VSET1(P51[0]), smask));
    z[10] = VADD(z[10], VAND(VSET1(P51[1]), smask));
    z[11] = VADD(z[11], VAND(VSET1(P51[2]), smask));
    z[12] = VADD(z[12], VAND(VSET1(P51[3]), smask));
    z[13] = VADD(z[13], VAND(VSET1(P51[4]), smask));
    z[14] = VADD(z[14], VAND(VSET1(P51[5]), smask));
    z[15] = VADD(z[15], VAND(VSET1(P51[6]), smask));
    z[16] = VADD(z[16], VAND(VSET1(P51[7]), smask));
    z[17] = VADD(z[17], VAND(VSET1(P51[8]), smask));

    /*
     * Fold each active low limb with p+1; p0 = -1 and p1 = 0 in RADIX-51.
     * Each row is one modulus term: low half, high half, then high-half add.
     */
    u = VAND(z[0], FP51_VEC_MASK);
    z[2] = VMACLO(z[2], u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z[3] = VADD(z[3], fp8_h);
    z[3] = VMACLO(z[3], u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z[4] = VADD(z[4], fp8_h);
    z[4] = VMACLO(z[4], u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z[5] = VADD(z[5], fp8_h);
    z[5] = VMACLO(z[5], u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z[6] = VADD(z[6], fp8_h);
    z[6] = VMACLO(z[6], u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z[7] = VADD(z[7], fp8_h);
    z[7] = VMACLO(z[7], u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z[8] = VADD(z[8], fp8_h);
    z[8] = VMACLO(z[8], u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z[9] = VADD(z[9], fp8_h);
    z[3] = VADD(z[3], VSHR(z[2], FP51_RADIX));  z[2] = VAND(z[2], FP51_VEC_MASK);
    z[4] = VADD(z[4], VSHR(z[3], FP51_RADIX));  z[3] = VAND(z[3], FP51_VEC_MASK);
    z[5] = VADD(z[5], VSHR(z[4], FP51_RADIX));  z[4] = VAND(z[4], FP51_VEC_MASK);
    z[6] = VADD(z[6], VSHR(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[1], FP51_VEC_MASK);
    z[3] = VMACLO(z[3], u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z[4] = VADD(z[4], fp8_h);
    z[4] = VMACLO(z[4], u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z[5] = VADD(z[5], fp8_h);
    z[5] = VMACLO(z[5], u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z[6] = VADD(z[6], fp8_h);
    z[6] = VMACLO(z[6], u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z[7] = VADD(z[7], fp8_h);
    z[7] = VMACLO(z[7], u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z[8] = VADD(z[8], fp8_h);
    z[8] = VMACLO(z[8], u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z[9] = VADD(z[9], fp8_h);
    z[9] = VMACLO(z[9], u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z[10] = VADD(z[10], fp8_h);
    z[4] = VADD(z[4], VSHR(z[3], FP51_RADIX));  z[3] = VAND(z[3], FP51_VEC_MASK);
    z[5] = VADD(z[5], VSHR(z[4], FP51_RADIX));  z[4] = VAND(z[4], FP51_VEC_MASK);
    z[6] = VADD(z[6], VSHR(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[2], FP51_VEC_MASK);
    z[4] = VMACLO(z[4], u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z[5] = VADD(z[5], fp8_h);
    z[5] = VMACLO(z[5], u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z[6] = VADD(z[6], fp8_h);
    z[6] = VMACLO(z[6], u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z[7] = VADD(z[7], fp8_h);
    z[7] = VMACLO(z[7], u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z[8] = VADD(z[8], fp8_h);
    z[8] = VMACLO(z[8], u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z[9] = VADD(z[9], fp8_h);
    z[9] = VMACLO(z[9], u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z[10] = VADD(z[10], fp8_h);
    z[10] = VMACLO(z[10], u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z[11] = VADD(z[11], fp8_h);
    z[5] = VADD(z[5], VSHR(z[4], FP51_RADIX));  z[4] = VAND(z[4], FP51_VEC_MASK);
    z[6] = VADD(z[6], VSHR(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[3], FP51_VEC_MASK);
    z[5] = VMACLO(z[5], u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z[6] = VADD(z[6], fp8_h);
    z[6] = VMACLO(z[6], u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z[7] = VADD(z[7], fp8_h);
    z[7] = VMACLO(z[7], u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z[8] = VADD(z[8], fp8_h);
    z[8] = VMACLO(z[8], u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z[9] = VADD(z[9], fp8_h);
    z[9] = VMACLO(z[9], u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z[10] = VADD(z[10], fp8_h);
    z[10] = VMACLO(z[10], u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z[11] = VADD(z[11], fp8_h);
    z[11] = VMACLO(z[11], u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z[12] = VADD(z[12], fp8_h);
    z[6] = VADD(z[6], VSHR(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[4], FP51_VEC_MASK);
    z[6] = VMACLO(z[6], u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z[7] = VADD(z[7], fp8_h);
    z[7] = VMACLO(z[7], u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z[8] = VADD(z[8], fp8_h);
    z[8] = VMACLO(z[8], u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z[9] = VADD(z[9], fp8_h);
    z[9] = VMACLO(z[9], u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z[10] = VADD(z[10], fp8_h);
    z[10] = VMACLO(z[10], u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z[11] = VADD(z[11], fp8_h);
    z[11] = VMACLO(z[11], u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z[12] = VADD(z[12], fp8_h);
    z[12] = VMACLO(z[12], u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z[13] = VADD(z[13], fp8_h);
    z[7] = VADD(z[7], VSHR(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[5], FP51_VEC_MASK);
    z[7] = VMACLO(z[7], u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z[8] = VADD(z[8], fp8_h);
    z[8] = VMACLO(z[8], u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z[9] = VADD(z[9], fp8_h);
    z[9] = VMACLO(z[9], u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z[10] = VADD(z[10], fp8_h);
    z[10] = VMACLO(z[10], u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z[11] = VADD(z[11], fp8_h);
    z[11] = VMACLO(z[11], u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z[12] = VADD(z[12], fp8_h);
    z[12] = VMACLO(z[12], u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z[13] = VADD(z[13], fp8_h);
    z[13] = VMACLO(z[13], u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z[14] = VADD(z[14], fp8_h);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[6], FP51_VEC_MASK);
    z[8] = VMACLO(z[8], u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z[9] = VADD(z[9], fp8_h);
    z[9] = VMACLO(z[9], u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z[10] = VADD(z[10], fp8_h);
    z[10] = VMACLO(z[10], u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z[11] = VADD(z[11], fp8_h);
    z[11] = VMACLO(z[11], u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z[12] = VADD(z[12], fp8_h);
    z[12] = VMACLO(z[12], u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z[13] = VADD(z[13], fp8_h);
    z[13] = VMACLO(z[13], u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z[14] = VADD(z[14], fp8_h);
    z[14] = VMACLO(z[14], u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z[15] = VADD(z[15], fp8_h);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[7], FP51_VEC_MASK);
    z[9] = VMACLO(z[9], u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z[10] = VADD(z[10], fp8_h);
    z[10] = VMACLO(z[10], u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z[11] = VADD(z[11], fp8_h);
    z[11] = VMACLO(z[11], u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z[12] = VADD(z[12], fp8_h);
    z[12] = VMACLO(z[12], u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z[13] = VADD(z[13], fp8_h);
    z[13] = VMACLO(z[13], u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z[14] = VADD(z[14], fp8_h);
    z[14] = VMACLO(z[14], u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z[15] = VADD(z[15], fp8_h);
    z[15] = VMACLO(z[15], u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z[16] = VADD(z[16], fp8_h);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[8], FP51_VEC_MASK);
    z[10] = VMACLO(z[10], u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z[11] = VADD(z[11], fp8_h);
    z[11] = VMACLO(z[11], u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z[12] = VADD(z[12], fp8_h);
    z[12] = VMACLO(z[12], u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z[13] = VADD(z[13], fp8_h);
    z[13] = VMACLO(z[13], u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z[14] = VADD(z[14], fp8_h);
    z[14] = VMACLO(z[14], u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z[15] = VADD(z[15], fp8_h);
    z[15] = VMACLO(z[15], u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z[16] = VADD(z[16], fp8_h);
    z[16] = VMACLO(z[16], u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z[17] = VADD(z[17], fp8_h);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    r->limb[0] = z[9];   r->limb[1] = z[10];  r->limb[2] = z[11];
    r->limb[3] = z[12];  r->limb[4] = z[13];  r->limb[5] = z[14];
    r->limb[6] = z[15];  r->limb[7] = z[16];  r->limb[8] = z[17];
}

void
fp8_51_rdcsgn(fp8_51 *r, __m512i z[19])
{
    __m512i u, smask;
    __m512i h3 = VZERO, h4 = VZERO, h5 = VZERO, h6 = VZERO, h7 = VZERO;
    __m512i h8 = VZERO, h9 = VZERO, h10 = VZERO, h11 = VZERO;
    __m512i h12 = VZERO, h13 = VZERO, h14 = VZERO, h15 = VZERO;
    __m512i h16 = VZERO, h17 = VZERO;
    const __m512i pc0 = VSET1(P51[2] + 1);
    const __m512i pc1 = VSET1(P51[3]);
    const __m512i pc2 = VSET1(P51[4]);
    const __m512i pc3 = VSET1(P51[5]);
    const __m512i pc4 = VSET1(P51[6]);
    const __m512i pc5 = VSET1(P51[7]);
    const __m512i pc6 = VSET1(P51[8]);

    /*
     * Signed product-domain REDC.  The carry scan below is the mp_subaddfast
     * boundary: normalize just enough to get the top sign, add pR on negative
     * lanes, then leave high-half carry work to the fold.
     */
    z[1] = VADD(z[1], VSRA(z[0], FP51_RADIX));  z[0] = VAND(z[0], FP51_VEC_MASK);
    z[2] = VADD(z[2], VSRA(z[1], FP51_RADIX));  z[1] = VAND(z[1], FP51_VEC_MASK);
    z[3] = VADD(z[3], VSRA(z[2], FP51_RADIX));  z[2] = VAND(z[2], FP51_VEC_MASK);
    z[4] = VADD(z[4], VSRA(z[3], FP51_RADIX));  z[3] = VAND(z[3], FP51_VEC_MASK);
    z[5] = VADD(z[5], VSRA(z[4], FP51_RADIX));  z[4] = VAND(z[4], FP51_VEC_MASK);
    z[6] = VADD(z[6], VSRA(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[7] = VADD(z[7], VSRA(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[8] = VADD(z[8], VSRA(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSRA(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSRA(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSRA(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSRA(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSRA(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSRA(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSRA(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSRA(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSRA(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSRA(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);

    smask = VSRA(z[18], 63);
    z[9] = VADD(z[9], VAND(VSET1(P51[0]), smask));
    z[10] = VADD(z[10], VAND(VSET1(P51[1]), smask));
    z[11] = VADD(z[11], VAND(VSET1(P51[2]), smask));
    z[12] = VADD(z[12], VAND(VSET1(P51[3]), smask));
    z[13] = VADD(z[13], VAND(VSET1(P51[4]), smask));
    z[14] = VADD(z[14], VAND(VSET1(P51[5]), smask));
    z[15] = VADD(z[15], VAND(VSET1(P51[6]), smask));
    z[16] = VADD(z[16], VAND(VSET1(P51[7]), smask));
    z[17] = VADD(z[17], VAND(VSET1(P51[8]), smask));

    /*
     * P431 RADIX-51 fold with p+1.  Since P51[0]+1 and the resulting carry
     * through P51[1] both vanish, each u fold starts at limb i+2 with
     * pc0=P51[2]+1.  High halves stay in h* until their limb is about to be
     * read or finally carried.
     */
    u = VAND(z[0], FP51_VEC_MASK);
    z[2] = VMACLO(z[2], u, pc0);  h3 = VMACHI51(h3, u, pc0);
    z[3] = VMACLO(z[3], u, pc1);  h4 = VMACHI51(h4, u, pc1);
    z[4] = VMACLO(z[4], u, pc2);  h5 = VMACHI51(h5, u, pc2);
    z[5] = VMACLO(z[5], u, pc3);  h6 = VMACHI51(h6, u, pc3);
    z[6] = VMACLO(z[6], u, pc4);  h7 = VMACHI51(h7, u, pc4);
    z[7] = VMACLO(z[7], u, pc5);  h8 = VMACHI51(h8, u, pc5);
    z[8] = VMACLO(z[8], u, pc6);  h9 = VMACHI51(h9, u, pc6);
    z[3] = VADD(z[3], VSHR(z[2], FP51_RADIX));  z[2] = VAND(z[2], FP51_VEC_MASK);
    z[3] = VADD(z[3], h3);

    u = VAND(z[1], FP51_VEC_MASK);
    z[3] = VMACLO(z[3], u, pc0);  h4 = VMACHI51(h4, u, pc0);
    z[4] = VMACLO(z[4], u, pc1);  h5 = VMACHI51(h5, u, pc1);
    z[5] = VMACLO(z[5], u, pc2);  h6 = VMACHI51(h6, u, pc2);
    z[6] = VMACLO(z[6], u, pc3);  h7 = VMACHI51(h7, u, pc3);
    z[7] = VMACLO(z[7], u, pc4);  h8 = VMACHI51(h8, u, pc4);
    z[8] = VMACLO(z[8], u, pc5);  h9 = VMACHI51(h9, u, pc5);
    z[9] = VMACLO(z[9], u, pc6);  h10 = VMACHI51(h10, u, pc6);
    z[4] = VADD(z[4], VSHR(z[3], FP51_RADIX));  z[3] = VAND(z[3], FP51_VEC_MASK);
    z[4] = VADD(z[4], h4);

    u = VAND(z[2], FP51_VEC_MASK);
    z[4] = VMACLO(z[4], u, pc0);  h5 = VMACHI51(h5, u, pc0);
    z[5] = VMACLO(z[5], u, pc1);  h6 = VMACHI51(h6, u, pc1);
    z[6] = VMACLO(z[6], u, pc2);  h7 = VMACHI51(h7, u, pc2);
    z[7] = VMACLO(z[7], u, pc3);  h8 = VMACHI51(h8, u, pc3);
    z[8] = VMACLO(z[8], u, pc4);  h9 = VMACHI51(h9, u, pc4);
    z[9] = VMACLO(z[9], u, pc5);  h10 = VMACHI51(h10, u, pc5);
    z[10] = VMACLO(z[10], u, pc6);  h11 = VMACHI51(h11, u, pc6);
    z[5] = VADD(z[5], VSHR(z[4], FP51_RADIX));  z[4] = VAND(z[4], FP51_VEC_MASK);
    z[5] = VADD(z[5], h5);

    u = VAND(z[3], FP51_VEC_MASK);
    z[5] = VMACLO(z[5], u, pc0);  h6 = VMACHI51(h6, u, pc0);
    z[6] = VMACLO(z[6], u, pc1);  h7 = VMACHI51(h7, u, pc1);
    z[7] = VMACLO(z[7], u, pc2);  h8 = VMACHI51(h8, u, pc2);
    z[8] = VMACLO(z[8], u, pc3);  h9 = VMACHI51(h9, u, pc3);
    z[9] = VMACLO(z[9], u, pc4);  h10 = VMACHI51(h10, u, pc4);
    z[10] = VMACLO(z[10], u, pc5);  h11 = VMACHI51(h11, u, pc5);
    z[11] = VMACLO(z[11], u, pc6);  h12 = VMACHI51(h12, u, pc6);
    z[6] = VADD(z[6], VSHR(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[6] = VADD(z[6], h6);

    u = VAND(z[4], FP51_VEC_MASK);
    z[6] = VMACLO(z[6], u, pc0);  h7 = VMACHI51(h7, u, pc0);
    z[7] = VMACLO(z[7], u, pc1);  h8 = VMACHI51(h8, u, pc1);
    z[8] = VMACLO(z[8], u, pc2);  h9 = VMACHI51(h9, u, pc2);
    z[9] = VMACLO(z[9], u, pc3);  h10 = VMACHI51(h10, u, pc3);
    z[10] = VMACLO(z[10], u, pc4);  h11 = VMACHI51(h11, u, pc4);
    z[11] = VMACLO(z[11], u, pc5);  h12 = VMACHI51(h12, u, pc5);
    z[12] = VMACLO(z[12], u, pc6);  h13 = VMACHI51(h13, u, pc6);
    z[7] = VADD(z[7], VSHR(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[7] = VADD(z[7], h7);

    u = VAND(z[5], FP51_VEC_MASK);
    z[7] = VMACLO(z[7], u, pc0);  h8 = VMACHI51(h8, u, pc0);
    z[8] = VMACLO(z[8], u, pc1);  h9 = VMACHI51(h9, u, pc1);
    z[9] = VMACLO(z[9], u, pc2);  h10 = VMACHI51(h10, u, pc2);
    z[10] = VMACLO(z[10], u, pc3);  h11 = VMACHI51(h11, u, pc3);
    z[11] = VMACLO(z[11], u, pc4);  h12 = VMACHI51(h12, u, pc4);
    z[12] = VMACLO(z[12], u, pc5);  h13 = VMACHI51(h13, u, pc5);
    z[13] = VMACLO(z[13], u, pc6);  h14 = VMACHI51(h14, u, pc6);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[8] = VADD(z[8], h8);

    u = VAND(z[6], FP51_VEC_MASK);
    z[8] = VMACLO(z[8], u, pc0);  h9 = VMACHI51(h9, u, pc0);
    z[9] = VMACLO(z[9], u, pc1);  h10 = VMACHI51(h10, u, pc1);
    z[10] = VMACLO(z[10], u, pc2);  h11 = VMACHI51(h11, u, pc2);
    z[11] = VMACLO(z[11], u, pc3);  h12 = VMACHI51(h12, u, pc3);
    z[12] = VMACLO(z[12], u, pc4);  h13 = VMACHI51(h13, u, pc4);
    z[13] = VMACLO(z[13], u, pc5);  h14 = VMACHI51(h14, u, pc5);
    z[14] = VMACLO(z[14], u, pc6);  h15 = VMACHI51(h15, u, pc6);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[9] = VADD(z[9], h9);

    u = VAND(z[7], FP51_VEC_MASK);
    z[9] = VMACLO(z[9], u, pc0);  h10 = VMACHI51(h10, u, pc0);
    z[10] = VMACLO(z[10], u, pc1);  h11 = VMACHI51(h11, u, pc1);
    z[11] = VMACLO(z[11], u, pc2);  h12 = VMACHI51(h12, u, pc2);
    z[12] = VMACLO(z[12], u, pc3);  h13 = VMACHI51(h13, u, pc3);
    z[13] = VMACLO(z[13], u, pc4);  h14 = VMACHI51(h14, u, pc4);
    z[14] = VMACLO(z[14], u, pc5);  h15 = VMACHI51(h15, u, pc5);
    z[15] = VMACLO(z[15], u, pc6);  h16 = VMACHI51(h16, u, pc6);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[10] = VADD(z[10], h10);

    u = VAND(z[8], FP51_VEC_MASK);
    z[10] = VMACLO(z[10], u, pc0);  h11 = VMACHI51(h11, u, pc0);
    z[11] = VMACLO(z[11], u, pc1);  h12 = VMACHI51(h12, u, pc1);
    z[12] = VMACLO(z[12], u, pc2);  h13 = VMACHI51(h13, u, pc2);
    z[13] = VMACLO(z[13], u, pc3);  h14 = VMACHI51(h14, u, pc3);
    z[14] = VMACLO(z[14], u, pc4);  h15 = VMACHI51(h15, u, pc4);
    z[15] = VMACLO(z[15], u, pc5);  h16 = VMACHI51(h16, u, pc5);
    z[16] = VMACLO(z[16], u, pc6);  h17 = VMACHI51(h17, u, pc6);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[11] = VADD(z[11], h11);

    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[12] = VADD(z[12], h12);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[13] = VADD(z[13], h13);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[14] = VADD(z[14], h14);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[15] = VADD(z[15], h15);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[16] = VADD(z[16], h16);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[17] = VADD(z[17], h17);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    r->limb[0] = z[9];   r->limb[1] = z[10];  r->limb[2] = z[11];
    r->limb[3] = z[12];  r->limb[4] = z[13];  r->limb[5] = z[14];
    r->limb[6] = z[15];  r->limb[7] = z[16];  r->limb[8] = z[17];
}

void
fp8_51_sqr(fp8_51 *r, const fp8_51 *a)
{
    __m512i z[19];

    fp8_51_sqr_product(z, a);
    fp8_51_rdc(r, z);
}

void
fp4_51_pack(fp4_51 *r, const fp51_t arr[4])
{
    r->zmm[0] = VSET(arr[3][5] & FP51_MASK, arr[3][0] & FP51_MASK,
                     arr[2][5] & FP51_MASK, arr[2][0] & FP51_MASK,
                     arr[1][5] & FP51_MASK, arr[1][0] & FP51_MASK,
                     arr[0][5] & FP51_MASK, arr[0][0] & FP51_MASK);
    r->zmm[1] = VSET(arr[3][6] & FP51_MASK, arr[3][1] & FP51_MASK,
                     arr[2][6] & FP51_MASK, arr[2][1] & FP51_MASK,
                     arr[1][6] & FP51_MASK, arr[1][1] & FP51_MASK,
                     arr[0][6] & FP51_MASK, arr[0][1] & FP51_MASK);
    r->zmm[2] = VSET(arr[3][7] & FP51_MASK, arr[3][2] & FP51_MASK,
                     arr[2][7] & FP51_MASK, arr[2][2] & FP51_MASK,
                     arr[1][7] & FP51_MASK, arr[1][2] & FP51_MASK,
                     arr[0][7] & FP51_MASK, arr[0][2] & FP51_MASK);
    r->zmm[3] = VSET(arr[3][8] & FP51_MASK, arr[3][3] & FP51_MASK,
                     arr[2][8] & FP51_MASK, arr[2][3] & FP51_MASK,
                     arr[1][8] & FP51_MASK, arr[1][3] & FP51_MASK,
                     arr[0][8] & FP51_MASK, arr[0][3] & FP51_MASK);
    r->zmm[4] = VSET(0, arr[3][4] & FP51_MASK, 0, arr[2][4] & FP51_MASK,
                     0, arr[1][4] & FP51_MASK, 0, arr[0][4] & FP51_MASK);
}

void
fp4_51_unpack(fp51_t arr[4], const fp4_51 *a)
{
    arr[0][0] = a->zmm[0][0];  arr[0][5] = a->zmm[0][1];
    arr[1][0] = a->zmm[0][2];  arr[1][5] = a->zmm[0][3];
    arr[2][0] = a->zmm[0][4];  arr[2][5] = a->zmm[0][5];
    arr[3][0] = a->zmm[0][6];  arr[3][5] = a->zmm[0][7];

    arr[0][1] = a->zmm[1][0];  arr[0][6] = a->zmm[1][1];
    arr[1][1] = a->zmm[1][2];  arr[1][6] = a->zmm[1][3];
    arr[2][1] = a->zmm[1][4];  arr[2][6] = a->zmm[1][5];
    arr[3][1] = a->zmm[1][6];  arr[3][6] = a->zmm[1][7];

    arr[0][2] = a->zmm[2][0];  arr[0][7] = a->zmm[2][1];
    arr[1][2] = a->zmm[2][2];  arr[1][7] = a->zmm[2][3];
    arr[2][2] = a->zmm[2][4];  arr[2][7] = a->zmm[2][5];
    arr[3][2] = a->zmm[2][6];  arr[3][7] = a->zmm[2][7];

    arr[0][3] = a->zmm[3][0];  arr[0][8] = a->zmm[3][1];
    arr[1][3] = a->zmm[3][2];  arr[1][8] = a->zmm[3][3];
    arr[2][3] = a->zmm[3][4];  arr[2][8] = a->zmm[3][5];
    arr[3][3] = a->zmm[3][6];  arr[3][8] = a->zmm[3][7];

    arr[0][4] = a->zmm[4][0];  arr[1][4] = a->zmm[4][2];
    arr[2][4] = a->zmm[4][4];  arr[3][4] = a->zmm[4][6];
}

void
fp4_51_product(__m512i z[19], const fp4_51 *a, const fp4_51 *b)
{
    const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    __m512i a0, a1, a2, a3, a4, a5, a6, a7, a8;
    __m512i b0, b1, b2, b3, b4, b5, b6, b7, b8;
    __m512i h0 = VZERO, h1 = VZERO, h2 = VZERO, h3 = VZERO, h4 = VZERO;
    __m512i h5 = VZERO, h6 = VZERO, h7 = VZERO, h8 = VZERO, h9 = VZERO;
    __m512i h10 = VZERO, h11 = VZERO, h12 = VZERO, h13 = VZERO, h14 = VZERO;
    __m512i h15 = VZERO, h16 = VZERO;

    z[0] = VZERO;           z[1] = VZERO;           z[2] = VZERO;
    z[3] = VZERO;           z[4] = VZERO;           z[5] = VZERO;
    z[6] = VZERO;           z[7] = VZERO;           z[8] = VZERO;
    z[9] = VZERO;           z[10] = VZERO;          z[11] = VZERO;
    z[12] = VZERO;          z[13] = VZERO;          z[14] = VZERO;
    z[15] = VZERO;          z[16] = VZERO;          z[17] = VZERO;
    z[18] = VZERO;

    a0 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[0]); a0 = VOR(a0, VPERMV(pair_idx, a0));
    a1 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[1]); a1 = VOR(a1, VPERMV(pair_idx, a1));
    a2 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[2]); a2 = VOR(a2, VPERMV(pair_idx, a2));
    a3 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[3]); a3 = VOR(a3, VPERMV(pair_idx, a3));
    a4 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[4]); a4 = VOR(a4, VPERMV(pair_idx, a4));
    a5 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[0]); a5 = VOR(a5, VPERMV(pair_idx, a5));
    a6 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[1]); a6 = VOR(a6, VPERMV(pair_idx, a6));
    a7 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[2]); a7 = VOR(a7, VPERMV(pair_idx, a7));
    a8 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[3]); a8 = VOR(a8, VPERMV(pair_idx, a8));

    b0 = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[0]); b0 = VOR(b0, VPERMV(pair_idx, b0));
    b1 = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[1]); b1 = VOR(b1, VPERMV(pair_idx, b1));
    b2 = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[2]); b2 = VOR(b2, VPERMV(pair_idx, b2));
    b3 = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[3]); b3 = VOR(b3, VPERMV(pair_idx, b3));
    b4 = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[4]); b4 = VOR(b4, VPERMV(pair_idx, b4));
    b5 = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[0]); b5 = VOR(b5, VPERMV(pair_idx, b5));
    b6 = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[1]); b6 = VOR(b6, VPERMV(pair_idx, b6));
    b7 = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[2]); b7 = VOR(b7, VPERMV(pair_idx, b7));
    b8 = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[3]); b8 = VOR(b8, VPERMV(pair_idx, b8));

    /*
     * Schoolbook product, grouped by output limb.  h_i collects the high half
     * for the same product terms, then the high-half sweep adds h_i to z[i+1].
     */
    z[0] = VMACLO(z[0], a0, b0);  h0 = VMACHI51(h0, a0, b0);

    z[1] = VMACLO(z[1], a0, b1);  h1 = VMACHI51(h1, a0, b1);
    z[1] = VMACLO(z[1], a1, b0);  h1 = VMACHI51(h1, a1, b0);

    z[2] = VMACLO(z[2], a0, b2);  h2 = VMACHI51(h2, a0, b2);
    z[2] = VMACLO(z[2], a1, b1);  h2 = VMACHI51(h2, a1, b1);
    z[2] = VMACLO(z[2], a2, b0);  h2 = VMACHI51(h2, a2, b0);

    z[3] = VMACLO(z[3], a0, b3);  h3 = VMACHI51(h3, a0, b3);
    z[3] = VMACLO(z[3], a1, b2);  h3 = VMACHI51(h3, a1, b2);
    z[3] = VMACLO(z[3], a2, b1);  h3 = VMACHI51(h3, a2, b1);
    z[3] = VMACLO(z[3], a3, b0);  h3 = VMACHI51(h3, a3, b0);

    z[4] = VMACLO(z[4], a0, b4);  h4 = VMACHI51(h4, a0, b4);
    z[4] = VMACLO(z[4], a1, b3);  h4 = VMACHI51(h4, a1, b3);
    z[4] = VMACLO(z[4], a2, b2);  h4 = VMACHI51(h4, a2, b2);
    z[4] = VMACLO(z[4], a3, b1);  h4 = VMACHI51(h4, a3, b1);
    z[4] = VMACLO(z[4], a4, b0);  h4 = VMACHI51(h4, a4, b0);

    z[5] = VMACLO(z[5], a0, b5);  h5 = VMACHI51(h5, a0, b5);
    z[5] = VMACLO(z[5], a1, b4);  h5 = VMACHI51(h5, a1, b4);
    z[5] = VMACLO(z[5], a2, b3);  h5 = VMACHI51(h5, a2, b3);
    z[5] = VMACLO(z[5], a3, b2);  h5 = VMACHI51(h5, a3, b2);
    z[5] = VMACLO(z[5], a4, b1);  h5 = VMACHI51(h5, a4, b1);
    z[5] = VMACLO(z[5], a5, b0);  h5 = VMACHI51(h5, a5, b0);

    z[6] = VMACLO(z[6], a0, b6);  h6 = VMACHI51(h6, a0, b6);
    z[6] = VMACLO(z[6], a1, b5);  h6 = VMACHI51(h6, a1, b5);
    z[6] = VMACLO(z[6], a2, b4);  h6 = VMACHI51(h6, a2, b4);
    z[6] = VMACLO(z[6], a3, b3);  h6 = VMACHI51(h6, a3, b3);
    z[6] = VMACLO(z[6], a4, b2);  h6 = VMACHI51(h6, a4, b2);
    z[6] = VMACLO(z[6], a5, b1);  h6 = VMACHI51(h6, a5, b1);
    z[6] = VMACLO(z[6], a6, b0);  h6 = VMACHI51(h6, a6, b0);

    z[7] = VMACLO(z[7], a0, b7);  h7 = VMACHI51(h7, a0, b7);
    z[7] = VMACLO(z[7], a1, b6);  h7 = VMACHI51(h7, a1, b6);
    z[7] = VMACLO(z[7], a2, b5);  h7 = VMACHI51(h7, a2, b5);
    z[7] = VMACLO(z[7], a3, b4);  h7 = VMACHI51(h7, a3, b4);
    z[7] = VMACLO(z[7], a4, b3);  h7 = VMACHI51(h7, a4, b3);
    z[7] = VMACLO(z[7], a5, b2);  h7 = VMACHI51(h7, a5, b2);
    z[7] = VMACLO(z[7], a6, b1);  h7 = VMACHI51(h7, a6, b1);
    z[7] = VMACLO(z[7], a7, b0);  h7 = VMACHI51(h7, a7, b0);

    z[8] = VMACLO(z[8], a0, b8);  h8 = VMACHI51(h8, a0, b8);
    z[8] = VMACLO(z[8], a1, b7);  h8 = VMACHI51(h8, a1, b7);
    z[8] = VMACLO(z[8], a2, b6);  h8 = VMACHI51(h8, a2, b6);
    z[8] = VMACLO(z[8], a3, b5);  h8 = VMACHI51(h8, a3, b5);
    z[8] = VMACLO(z[8], a4, b4);  h8 = VMACHI51(h8, a4, b4);
    z[8] = VMACLO(z[8], a5, b3);  h8 = VMACHI51(h8, a5, b3);
    z[8] = VMACLO(z[8], a6, b2);  h8 = VMACHI51(h8, a6, b2);
    z[8] = VMACLO(z[8], a7, b1);  h8 = VMACHI51(h8, a7, b1);
    z[8] = VMACLO(z[8], a8, b0);  h8 = VMACHI51(h8, a8, b0);

    z[9] = VMACLO(z[9], a1, b8);  h9 = VMACHI51(h9, a1, b8);
    z[9] = VMACLO(z[9], a2, b7);  h9 = VMACHI51(h9, a2, b7);
    z[9] = VMACLO(z[9], a3, b6);  h9 = VMACHI51(h9, a3, b6);
    z[9] = VMACLO(z[9], a4, b5);  h9 = VMACHI51(h9, a4, b5);
    z[9] = VMACLO(z[9], a5, b4);  h9 = VMACHI51(h9, a5, b4);
    z[9] = VMACLO(z[9], a6, b3);  h9 = VMACHI51(h9, a6, b3);
    z[9] = VMACLO(z[9], a7, b2);  h9 = VMACHI51(h9, a7, b2);
    z[9] = VMACLO(z[9], a8, b1);  h9 = VMACHI51(h9, a8, b1);

    z[10] = VMACLO(z[10], a2, b8);  h10 = VMACHI51(h10, a2, b8);
    z[10] = VMACLO(z[10], a3, b7);  h10 = VMACHI51(h10, a3, b7);
    z[10] = VMACLO(z[10], a4, b6);  h10 = VMACHI51(h10, a4, b6);
    z[10] = VMACLO(z[10], a5, b5);  h10 = VMACHI51(h10, a5, b5);
    z[10] = VMACLO(z[10], a6, b4);  h10 = VMACHI51(h10, a6, b4);
    z[10] = VMACLO(z[10], a7, b3);  h10 = VMACHI51(h10, a7, b3);
    z[10] = VMACLO(z[10], a8, b2);  h10 = VMACHI51(h10, a8, b2);

    z[11] = VMACLO(z[11], a3, b8);  h11 = VMACHI51(h11, a3, b8);
    z[11] = VMACLO(z[11], a4, b7);  h11 = VMACHI51(h11, a4, b7);
    z[11] = VMACLO(z[11], a5, b6);  h11 = VMACHI51(h11, a5, b6);
    z[11] = VMACLO(z[11], a6, b5);  h11 = VMACHI51(h11, a6, b5);
    z[11] = VMACLO(z[11], a7, b4);  h11 = VMACHI51(h11, a7, b4);
    z[11] = VMACLO(z[11], a8, b3);  h11 = VMACHI51(h11, a8, b3);

    z[12] = VMACLO(z[12], a4, b8);  h12 = VMACHI51(h12, a4, b8);
    z[12] = VMACLO(z[12], a5, b7);  h12 = VMACHI51(h12, a5, b7);
    z[12] = VMACLO(z[12], a6, b6);  h12 = VMACHI51(h12, a6, b6);
    z[12] = VMACLO(z[12], a7, b5);  h12 = VMACHI51(h12, a7, b5);
    z[12] = VMACLO(z[12], a8, b4);  h12 = VMACHI51(h12, a8, b4);

    z[13] = VMACLO(z[13], a5, b8);  h13 = VMACHI51(h13, a5, b8);
    z[13] = VMACLO(z[13], a6, b7);  h13 = VMACHI51(h13, a6, b7);
    z[13] = VMACLO(z[13], a7, b6);  h13 = VMACHI51(h13, a7, b6);
    z[13] = VMACLO(z[13], a8, b5);  h13 = VMACHI51(h13, a8, b5);

    z[14] = VMACLO(z[14], a6, b8);  h14 = VMACHI51(h14, a6, b8);
    z[14] = VMACLO(z[14], a7, b7);  h14 = VMACHI51(h14, a7, b7);
    z[14] = VMACLO(z[14], a8, b6);  h14 = VMACHI51(h14, a8, b6);

    z[15] = VMACLO(z[15], a7, b8);  h15 = VMACHI51(h15, a7, b8);
    z[15] = VMACLO(z[15], a8, b7);  h15 = VMACHI51(h15, a8, b7);

    z[16] = VMACLO(z[16], a8, b8);  h16 = VMACHI51(h16, a8, b8);

    z[1] = VADD(z[1], h0);    z[2] = VADD(z[2], h1);    z[3] = VADD(z[3], h2);
    z[4] = VADD(z[4], h3);    z[5] = VADD(z[5], h4);    z[6] = VADD(z[6], h5);
    z[7] = VADD(z[7], h6);    z[8] = VADD(z[8], h7);    z[9] = VADD(z[9], h8);
    z[10] = VADD(z[10], h9);  z[11] = VADD(z[11], h10); z[12] = VADD(z[12], h11);
    z[13] = VADD(z[13], h12); z[14] = VADD(z[14], h13); z[15] = VADD(z[15], h14);
    z[16] = VADD(z[16], h15); z[17] = VADD(z[17], h16);
}

void
fp4_51_sqr_product(__m512i z[19], const fp4_51 *a)
{
    const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    __m512i a0, a1, a2, a3, a4, a5, a6, a7, a8;
    __m512i t0, t1;
    __m512i h0 = VZERO, h1 = VZERO, h2 = VZERO, h3 = VZERO, h4 = VZERO;
    __m512i h5 = VZERO, h6 = VZERO, h7 = VZERO, h8 = VZERO, h9 = VZERO;
    __m512i h10 = VZERO, h11 = VZERO, h12 = VZERO, h13 = VZERO, h14 = VZERO;
    __m512i h15 = VZERO, h16 = VZERO;

    z[0] = VZERO;           z[1] = VZERO;           z[2] = VZERO;
    z[3] = VZERO;           z[4] = VZERO;           z[5] = VZERO;
    z[6] = VZERO;           z[7] = VZERO;           z[8] = VZERO;
    z[9] = VZERO;           z[10] = VZERO;          z[11] = VZERO;
    z[12] = VZERO;          z[13] = VZERO;          z[14] = VZERO;
    z[15] = VZERO;          z[16] = VZERO;          z[17] = VZERO;
    z[18] = VZERO;

    a0 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[0]); a0 = VOR(a0, VPERMV(pair_idx, a0));
    a1 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[1]); a1 = VOR(a1, VPERMV(pair_idx, a1));
    a2 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[2]); a2 = VOR(a2, VPERMV(pair_idx, a2));
    a3 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[3]); a3 = VOR(a3, VPERMV(pair_idx, a3));
    a4 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[4]); a4 = VOR(a4, VPERMV(pair_idx, a4));
    a5 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[0]); a5 = VOR(a5, VPERMV(pair_idx, a5));
    a6 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[1]); a6 = VOR(a6, VPERMV(pair_idx, a6));
    a7 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[2]); a7 = VOR(a7, VPERMV(pair_idx, a7));
    a8 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[3]); a8 = VOR(a8, VPERMV(pair_idx, a8));

    /*
     * Logical square product in the unpacked 4x2 limb view.  Rows are paired
     * exactly like fp8_51_sqr_product, with h_i carrying the high halves.
     */
    z[0] = VMACLO(z[0], a0, a0);  h0 = VMACHI51(h0, a0, a0);
    t0 = VMACLO(VZERO, a0, a1);  t1 = VMACHI51(VZERO, a0, a1);
    z[1] = VADD(z[1], VADD(t0, t0));  h1 = VADD(h1, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a2);  t1 = VMACHI51(VZERO, a0, a2);
    z[2] = VADD(z[2], VADD(t0, t0));  h2 = VADD(h2, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a3);  t1 = VMACHI51(VZERO, a0, a3);
    z[3] = VADD(z[3], VADD(t0, t0));  h3 = VADD(h3, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a4);  t1 = VMACHI51(VZERO, a0, a4);
    z[4] = VADD(z[4], VADD(t0, t0));  h4 = VADD(h4, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a5);  t1 = VMACHI51(VZERO, a0, a5);
    z[5] = VADD(z[5], VADD(t0, t0));  h5 = VADD(h5, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a6);  t1 = VMACHI51(VZERO, a0, a6);
    z[6] = VADD(z[6], VADD(t0, t0));  h6 = VADD(h6, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a7);  t1 = VMACHI51(VZERO, a0, a7);
    z[7] = VADD(z[7], VADD(t0, t0));  h7 = VADD(h7, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a8);  t1 = VMACHI51(VZERO, a0, a8);
    z[8] = VADD(z[8], VADD(t0, t0));  h8 = VADD(h8, VADD(t1, t1));

    z[2] = VMACLO(z[2], a1, a1);  h2 = VMACHI51(h2, a1, a1);
    t0 = VMACLO(VZERO, a1, a2);  t1 = VMACHI51(VZERO, a1, a2);
    z[3] = VADD(z[3], VADD(t0, t0));  h3 = VADD(h3, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a3);  t1 = VMACHI51(VZERO, a1, a3);
    z[4] = VADD(z[4], VADD(t0, t0));  h4 = VADD(h4, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a4);  t1 = VMACHI51(VZERO, a1, a4);
    z[5] = VADD(z[5], VADD(t0, t0));  h5 = VADD(h5, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a5);  t1 = VMACHI51(VZERO, a1, a5);
    z[6] = VADD(z[6], VADD(t0, t0));  h6 = VADD(h6, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a6);  t1 = VMACHI51(VZERO, a1, a6);
    z[7] = VADD(z[7], VADD(t0, t0));  h7 = VADD(h7, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a7);  t1 = VMACHI51(VZERO, a1, a7);
    z[8] = VADD(z[8], VADD(t0, t0));  h8 = VADD(h8, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a8);  t1 = VMACHI51(VZERO, a1, a8);
    z[9] = VADD(z[9], VADD(t0, t0));  h9 = VADD(h9, VADD(t1, t1));

    z[4] = VMACLO(z[4], a2, a2);  h4 = VMACHI51(h4, a2, a2);
    t0 = VMACLO(VZERO, a2, a3);  t1 = VMACHI51(VZERO, a2, a3);
    z[5] = VADD(z[5], VADD(t0, t0));  h5 = VADD(h5, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a4);  t1 = VMACHI51(VZERO, a2, a4);
    z[6] = VADD(z[6], VADD(t0, t0));  h6 = VADD(h6, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a5);  t1 = VMACHI51(VZERO, a2, a5);
    z[7] = VADD(z[7], VADD(t0, t0));  h7 = VADD(h7, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a6);  t1 = VMACHI51(VZERO, a2, a6);
    z[8] = VADD(z[8], VADD(t0, t0));  h8 = VADD(h8, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a7);  t1 = VMACHI51(VZERO, a2, a7);
    z[9] = VADD(z[9], VADD(t0, t0));  h9 = VADD(h9, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a8);  t1 = VMACHI51(VZERO, a2, a8);
    z[10] = VADD(z[10], VADD(t0, t0));  h10 = VADD(h10, VADD(t1, t1));

    z[6] = VMACLO(z[6], a3, a3);  h6 = VMACHI51(h6, a3, a3);
    t0 = VMACLO(VZERO, a3, a4);  t1 = VMACHI51(VZERO, a3, a4);
    z[7] = VADD(z[7], VADD(t0, t0));  h7 = VADD(h7, VADD(t1, t1));
    t0 = VMACLO(VZERO, a3, a5);  t1 = VMACHI51(VZERO, a3, a5);
    z[8] = VADD(z[8], VADD(t0, t0));  h8 = VADD(h8, VADD(t1, t1));
    t0 = VMACLO(VZERO, a3, a6);  t1 = VMACHI51(VZERO, a3, a6);
    z[9] = VADD(z[9], VADD(t0, t0));  h9 = VADD(h9, VADD(t1, t1));
    t0 = VMACLO(VZERO, a3, a7);  t1 = VMACHI51(VZERO, a3, a7);
    z[10] = VADD(z[10], VADD(t0, t0));  h10 = VADD(h10, VADD(t1, t1));
    t0 = VMACLO(VZERO, a3, a8);  t1 = VMACHI51(VZERO, a3, a8);
    z[11] = VADD(z[11], VADD(t0, t0));  h11 = VADD(h11, VADD(t1, t1));

    z[8] = VMACLO(z[8], a4, a4);  h8 = VMACHI51(h8, a4, a4);
    t0 = VMACLO(VZERO, a4, a5);  t1 = VMACHI51(VZERO, a4, a5);
    z[9] = VADD(z[9], VADD(t0, t0));  h9 = VADD(h9, VADD(t1, t1));
    t0 = VMACLO(VZERO, a4, a6);  t1 = VMACHI51(VZERO, a4, a6);
    z[10] = VADD(z[10], VADD(t0, t0));  h10 = VADD(h10, VADD(t1, t1));
    t0 = VMACLO(VZERO, a4, a7);  t1 = VMACHI51(VZERO, a4, a7);
    z[11] = VADD(z[11], VADD(t0, t0));  h11 = VADD(h11, VADD(t1, t1));
    t0 = VMACLO(VZERO, a4, a8);  t1 = VMACHI51(VZERO, a4, a8);
    z[12] = VADD(z[12], VADD(t0, t0));  h12 = VADD(h12, VADD(t1, t1));

    z[10] = VMACLO(z[10], a5, a5);  h10 = VMACHI51(h10, a5, a5);
    t0 = VMACLO(VZERO, a5, a6);  t1 = VMACHI51(VZERO, a5, a6);
    z[11] = VADD(z[11], VADD(t0, t0));  h11 = VADD(h11, VADD(t1, t1));
    t0 = VMACLO(VZERO, a5, a7);  t1 = VMACHI51(VZERO, a5, a7);
    z[12] = VADD(z[12], VADD(t0, t0));  h12 = VADD(h12, VADD(t1, t1));
    t0 = VMACLO(VZERO, a5, a8);  t1 = VMACHI51(VZERO, a5, a8);
    z[13] = VADD(z[13], VADD(t0, t0));  h13 = VADD(h13, VADD(t1, t1));

    z[12] = VMACLO(z[12], a6, a6);  h12 = VMACHI51(h12, a6, a6);
    t0 = VMACLO(VZERO, a6, a7);  t1 = VMACHI51(VZERO, a6, a7);
    z[13] = VADD(z[13], VADD(t0, t0));  h13 = VADD(h13, VADD(t1, t1));
    t0 = VMACLO(VZERO, a6, a8);  t1 = VMACHI51(VZERO, a6, a8);
    z[14] = VADD(z[14], VADD(t0, t0));  h14 = VADD(h14, VADD(t1, t1));

    z[14] = VMACLO(z[14], a7, a7);  h14 = VMACHI51(h14, a7, a7);
    t0 = VMACLO(VZERO, a7, a8);  t1 = VMACHI51(VZERO, a7, a8);
    z[15] = VADD(z[15], VADD(t0, t0));  h15 = VADD(h15, VADD(t1, t1));

    z[16] = VMACLO(z[16], a8, a8);  h16 = VMACHI51(h16, a8, a8);

    z[1] = VADD(z[1], h0);    z[2] = VADD(z[2], h1);    z[3] = VADD(z[3], h2);
    z[4] = VADD(z[4], h3);    z[5] = VADD(z[5], h4);    z[6] = VADD(z[6], h5);
    z[7] = VADD(z[7], h6);    z[8] = VADD(z[8], h7);    z[9] = VADD(z[9], h8);
    z[10] = VADD(z[10], h9);  z[11] = VADD(z[11], h10); z[12] = VADD(z[12], h11);
    z[13] = VADD(z[13], h12); z[14] = VADD(z[14], h13); z[15] = VADD(z[15], h14);
    z[16] = VADD(z[16], h15); z[17] = VADD(z[17], h16);
}

void
fp4_51_rdc(fp4_51 *r, const __m512i in[19])
{
    __m512i z[19];
    __m512i u, fp4_h;
    const __m512i pc0 = VSET1(P51[2] + 1); const __m512i pc1 = VSET1(P51[3]);
    const __m512i pc2 = VSET1(P51[4]); const __m512i pc3 = VSET1(P51[5]);
    const __m512i pc4 = VSET1(P51[6]); const __m512i pc5 = VSET1(P51[7]);
    const __m512i pc6 = VSET1(P51[8]);

    z[0] = in[0];           z[1] = in[1];           z[2] = in[2];
    z[3] = in[3];           z[4] = in[4];           z[5] = in[5];
    z[6] = in[6];           z[7] = in[7];           z[8] = in[8];
    z[9] = in[9];           z[10] = in[10];         z[11] = in[11];
    z[12] = in[12];         z[13] = in[13];         z[14] = in[14];
    z[15] = in[15];         z[16] = in[16];         z[17] = in[17];
    z[18] = in[18];

    // Normalize before REDC; carry propagation and limb masking stay paired.
    z[1] = VADD(z[1], VSHR(z[0], FP51_RADIX));  z[0] = VAND(z[0], FP51_VEC_MASK);
    z[2] = VADD(z[2], VSHR(z[1], FP51_RADIX));  z[1] = VAND(z[1], FP51_VEC_MASK);
    z[3] = VADD(z[3], VSHR(z[2], FP51_RADIX));  z[2] = VAND(z[2], FP51_VEC_MASK);
    z[4] = VADD(z[4], VSHR(z[3], FP51_RADIX));  z[3] = VAND(z[3], FP51_VEC_MASK);
    z[5] = VADD(z[5], VSHR(z[4], FP51_RADIX));  z[4] = VAND(z[4], FP51_VEC_MASK);
    z[6] = VADD(z[6], VSHR(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[0], FP51_VEC_MASK);
    z[2] = VMACLO(z[2], u, pc0);  fp4_h = VMACHI51(VZERO, u, pc0);  z[3] = VADD(z[3], fp4_h);
    z[3] = VMACLO(z[3], u, pc1);  fp4_h = VMACHI51(VZERO, u, pc1);  z[4] = VADD(z[4], fp4_h);
    z[4] = VMACLO(z[4], u, pc2);  fp4_h = VMACHI51(VZERO, u, pc2);  z[5] = VADD(z[5], fp4_h);
    z[5] = VMACLO(z[5], u, pc3);  fp4_h = VMACHI51(VZERO, u, pc3);  z[6] = VADD(z[6], fp4_h);
    z[6] = VMACLO(z[6], u, pc4);  fp4_h = VMACHI51(VZERO, u, pc4);  z[7] = VADD(z[7], fp4_h);
    z[7] = VMACLO(z[7], u, pc5);  fp4_h = VMACHI51(VZERO, u, pc5);  z[8] = VADD(z[8], fp4_h);
    z[8] = VMACLO(z[8], u, pc6);  fp4_h = VMACHI51(VZERO, u, pc6);  z[9] = VADD(z[9], fp4_h);
    z[3] = VADD(z[3], VSHR(z[2], FP51_RADIX));  z[2] = VAND(z[2], FP51_VEC_MASK);
    z[4] = VADD(z[4], VSHR(z[3], FP51_RADIX));  z[3] = VAND(z[3], FP51_VEC_MASK);
    z[5] = VADD(z[5], VSHR(z[4], FP51_RADIX));  z[4] = VAND(z[4], FP51_VEC_MASK);
    z[6] = VADD(z[6], VSHR(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[1], FP51_VEC_MASK);
    z[3] = VMACLO(z[3], u, pc0);  fp4_h = VMACHI51(VZERO, u, pc0);  z[4] = VADD(z[4], fp4_h);
    z[4] = VMACLO(z[4], u, pc1);  fp4_h = VMACHI51(VZERO, u, pc1);  z[5] = VADD(z[5], fp4_h);
    z[5] = VMACLO(z[5], u, pc2);  fp4_h = VMACHI51(VZERO, u, pc2);  z[6] = VADD(z[6], fp4_h);
    z[6] = VMACLO(z[6], u, pc3);  fp4_h = VMACHI51(VZERO, u, pc3);  z[7] = VADD(z[7], fp4_h);
    z[7] = VMACLO(z[7], u, pc4);  fp4_h = VMACHI51(VZERO, u, pc4);  z[8] = VADD(z[8], fp4_h);
    z[8] = VMACLO(z[8], u, pc5);  fp4_h = VMACHI51(VZERO, u, pc5);  z[9] = VADD(z[9], fp4_h);
    z[9] = VMACLO(z[9], u, pc6);  fp4_h = VMACHI51(VZERO, u, pc6);  z[10] = VADD(z[10], fp4_h);
    z[4] = VADD(z[4], VSHR(z[3], FP51_RADIX));  z[3] = VAND(z[3], FP51_VEC_MASK);
    z[5] = VADD(z[5], VSHR(z[4], FP51_RADIX));  z[4] = VAND(z[4], FP51_VEC_MASK);
    z[6] = VADD(z[6], VSHR(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[2], FP51_VEC_MASK);
    z[4] = VMACLO(z[4], u, pc0);  fp4_h = VMACHI51(VZERO, u, pc0);  z[5] = VADD(z[5], fp4_h);
    z[5] = VMACLO(z[5], u, pc1);  fp4_h = VMACHI51(VZERO, u, pc1);  z[6] = VADD(z[6], fp4_h);
    z[6] = VMACLO(z[6], u, pc2);  fp4_h = VMACHI51(VZERO, u, pc2);  z[7] = VADD(z[7], fp4_h);
    z[7] = VMACLO(z[7], u, pc3);  fp4_h = VMACHI51(VZERO, u, pc3);  z[8] = VADD(z[8], fp4_h);
    z[8] = VMACLO(z[8], u, pc4);  fp4_h = VMACHI51(VZERO, u, pc4);  z[9] = VADD(z[9], fp4_h);
    z[9] = VMACLO(z[9], u, pc5);  fp4_h = VMACHI51(VZERO, u, pc5);  z[10] = VADD(z[10], fp4_h);
    z[10] = VMACLO(z[10], u, pc6);  fp4_h = VMACHI51(VZERO, u, pc6);  z[11] = VADD(z[11], fp4_h);
    z[5] = VADD(z[5], VSHR(z[4], FP51_RADIX));  z[4] = VAND(z[4], FP51_VEC_MASK);
    z[6] = VADD(z[6], VSHR(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[3], FP51_VEC_MASK);
    z[5] = VMACLO(z[5], u, pc0);  fp4_h = VMACHI51(VZERO, u, pc0);  z[6] = VADD(z[6], fp4_h);
    z[6] = VMACLO(z[6], u, pc1);  fp4_h = VMACHI51(VZERO, u, pc1);  z[7] = VADD(z[7], fp4_h);
    z[7] = VMACLO(z[7], u, pc2);  fp4_h = VMACHI51(VZERO, u, pc2);  z[8] = VADD(z[8], fp4_h);
    z[8] = VMACLO(z[8], u, pc3);  fp4_h = VMACHI51(VZERO, u, pc3);  z[9] = VADD(z[9], fp4_h);
    z[9] = VMACLO(z[9], u, pc4);  fp4_h = VMACHI51(VZERO, u, pc4);  z[10] = VADD(z[10], fp4_h);
    z[10] = VMACLO(z[10], u, pc5);  fp4_h = VMACHI51(VZERO, u, pc5);  z[11] = VADD(z[11], fp4_h);
    z[11] = VMACLO(z[11], u, pc6);  fp4_h = VMACHI51(VZERO, u, pc6);  z[12] = VADD(z[12], fp4_h);
    z[6] = VADD(z[6], VSHR(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[4], FP51_VEC_MASK);
    z[6] = VMACLO(z[6], u, pc0);  fp4_h = VMACHI51(VZERO, u, pc0);  z[7] = VADD(z[7], fp4_h);
    z[7] = VMACLO(z[7], u, pc1);  fp4_h = VMACHI51(VZERO, u, pc1);  z[8] = VADD(z[8], fp4_h);
    z[8] = VMACLO(z[8], u, pc2);  fp4_h = VMACHI51(VZERO, u, pc2);  z[9] = VADD(z[9], fp4_h);
    z[9] = VMACLO(z[9], u, pc3);  fp4_h = VMACHI51(VZERO, u, pc3);  z[10] = VADD(z[10], fp4_h);
    z[10] = VMACLO(z[10], u, pc4);  fp4_h = VMACHI51(VZERO, u, pc4);  z[11] = VADD(z[11], fp4_h);
    z[11] = VMACLO(z[11], u, pc5);  fp4_h = VMACHI51(VZERO, u, pc5);  z[12] = VADD(z[12], fp4_h);
    z[12] = VMACLO(z[12], u, pc6);  fp4_h = VMACHI51(VZERO, u, pc6);  z[13] = VADD(z[13], fp4_h);
    z[7] = VADD(z[7], VSHR(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[5], FP51_VEC_MASK);
    z[7] = VMACLO(z[7], u, pc0);  fp4_h = VMACHI51(VZERO, u, pc0);  z[8] = VADD(z[8], fp4_h);
    z[8] = VMACLO(z[8], u, pc1);  fp4_h = VMACHI51(VZERO, u, pc1);  z[9] = VADD(z[9], fp4_h);
    z[9] = VMACLO(z[9], u, pc2);  fp4_h = VMACHI51(VZERO, u, pc2);  z[10] = VADD(z[10], fp4_h);
    z[10] = VMACLO(z[10], u, pc3);  fp4_h = VMACHI51(VZERO, u, pc3);  z[11] = VADD(z[11], fp4_h);
    z[11] = VMACLO(z[11], u, pc4);  fp4_h = VMACHI51(VZERO, u, pc4);  z[12] = VADD(z[12], fp4_h);
    z[12] = VMACLO(z[12], u, pc5);  fp4_h = VMACHI51(VZERO, u, pc5);  z[13] = VADD(z[13], fp4_h);
    z[13] = VMACLO(z[13], u, pc6);  fp4_h = VMACHI51(VZERO, u, pc6);  z[14] = VADD(z[14], fp4_h);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[6], FP51_VEC_MASK);
    z[8] = VMACLO(z[8], u, pc0);  fp4_h = VMACHI51(VZERO, u, pc0);  z[9] = VADD(z[9], fp4_h);
    z[9] = VMACLO(z[9], u, pc1);  fp4_h = VMACHI51(VZERO, u, pc1);  z[10] = VADD(z[10], fp4_h);
    z[10] = VMACLO(z[10], u, pc2);  fp4_h = VMACHI51(VZERO, u, pc2);  z[11] = VADD(z[11], fp4_h);
    z[11] = VMACLO(z[11], u, pc3);  fp4_h = VMACHI51(VZERO, u, pc3);  z[12] = VADD(z[12], fp4_h);
    z[12] = VMACLO(z[12], u, pc4);  fp4_h = VMACHI51(VZERO, u, pc4);  z[13] = VADD(z[13], fp4_h);
    z[13] = VMACLO(z[13], u, pc5);  fp4_h = VMACHI51(VZERO, u, pc5);  z[14] = VADD(z[14], fp4_h);
    z[14] = VMACLO(z[14], u, pc6);  fp4_h = VMACHI51(VZERO, u, pc6);  z[15] = VADD(z[15], fp4_h);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[7], FP51_VEC_MASK);
    z[9] = VMACLO(z[9], u, pc0);  fp4_h = VMACHI51(VZERO, u, pc0);  z[10] = VADD(z[10], fp4_h);
    z[10] = VMACLO(z[10], u, pc1);  fp4_h = VMACHI51(VZERO, u, pc1);  z[11] = VADD(z[11], fp4_h);
    z[11] = VMACLO(z[11], u, pc2);  fp4_h = VMACHI51(VZERO, u, pc2);  z[12] = VADD(z[12], fp4_h);
    z[12] = VMACLO(z[12], u, pc3);  fp4_h = VMACHI51(VZERO, u, pc3);  z[13] = VADD(z[13], fp4_h);
    z[13] = VMACLO(z[13], u, pc4);  fp4_h = VMACHI51(VZERO, u, pc4);  z[14] = VADD(z[14], fp4_h);
    z[14] = VMACLO(z[14], u, pc5);  fp4_h = VMACHI51(VZERO, u, pc5);  z[15] = VADD(z[15], fp4_h);
    z[15] = VMACLO(z[15], u, pc6);  fp4_h = VMACHI51(VZERO, u, pc6);  z[16] = VADD(z[16], fp4_h);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    u = VAND(z[8], FP51_VEC_MASK);
    z[10] = VMACLO(z[10], u, pc0);  fp4_h = VMACHI51(VZERO, u, pc0);  z[11] = VADD(z[11], fp4_h);
    z[11] = VMACLO(z[11], u, pc1);  fp4_h = VMACHI51(VZERO, u, pc1);  z[12] = VADD(z[12], fp4_h);
    z[12] = VMACLO(z[12], u, pc2);  fp4_h = VMACHI51(VZERO, u, pc2);  z[13] = VADD(z[13], fp4_h);
    z[13] = VMACLO(z[13], u, pc3);  fp4_h = VMACHI51(VZERO, u, pc3);  z[14] = VADD(z[14], fp4_h);
    z[14] = VMACLO(z[14], u, pc4);  fp4_h = VMACHI51(VZERO, u, pc4);  z[15] = VADD(z[15], fp4_h);
    z[15] = VMACLO(z[15], u, pc5);  fp4_h = VMACHI51(VZERO, u, pc5);  z[16] = VADD(z[16], fp4_h);
    z[16] = VMACLO(z[16], u, pc6);  fp4_h = VMACHI51(VZERO, u, pc6);  z[17] = VADD(z[17], fp4_h);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    r->zmm[0] = VMBLEND(MASK_HI, z[9], z[14]);   r->zmm[1] = VMBLEND(MASK_HI, z[10], z[15]);
    r->zmm[2] = VMBLEND(MASK_HI, z[11], z[16]);  r->zmm[3] = VMBLEND(MASK_HI, z[12], z[17]);
    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, z[13]);
}

void
fp4_51_mul(fp4_51 *r, const fp4_51 *a, const fp4_51 *b)
{
    __m512i z[19];

    fp4_51_product(z, a, b);
    fp4_51_rdc(r, z);
}

void
fp4_51_sqr(fp4_51 *r, const fp4_51 *a)
{
    __m512i z[19];

    fp4_51_sqr_product(z, a);
    fp4_51_rdc(r, z);
}
