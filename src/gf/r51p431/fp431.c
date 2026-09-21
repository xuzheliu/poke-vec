#include "fpx.h"

#include <stdint.h>

/* ============================================================================
 * 8-way and 4-way vectorized finite field arithmetic for GF(p431)
 * ============================================================================ */

void
fp8_mul_product(__m512i z[19], const fp8_t *a, const fp8_t *b)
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
fp8_montgomery_mul(fp8_t *r, const fp8_t *a, const fp8_t *b)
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
    __m512i h1 = VZERO, h2 = VZERO, h3 = VZERO, h4 = VZERO;
    __m512i h5 = VZERO, h6 = VZERO, h7 = VZERO;
    __m512i h8 = VZERO, h9 = VZERO, h10 = VZERO, h11 = VZERO;
    __m512i h12 = VZERO, h13 = VZERO, h14 = VZERO, h15 = VZERO;
    __m512i h16 = VZERO, h17 = VZERO;
    const __m512i pc0 = VSET1(P51[2] + 1), pc1 = VSET1(P51[3]);
    const __m512i pc2 = VSET1(P51[4]),     pc3 = VSET1(P51[5]);
    const __m512i pc4 = VSET1(P51[6]),     pc5 = VSET1(P51[7]);
    const __m512i pc6 = VSET1(P51[8]);

    z0 = VMACLO(z0, a0, b0);  h1 = VMACHI(h1, a0, b0);

    z1 = VMACLO(z1, a0, b1);  h2 = VMACHI(h2, a0, b1);
    z1 = VMACLO(z1, a1, b0);  h2 = VMACHI(h2, a1, b0);

    z2 = VMACLO(z2, a0, b2);  h3 = VMACHI(h3, a0, b2);
    z2 = VMACLO(z2, a1, b1);  h3 = VMACHI(h3, a1, b1);
    z2 = VMACLO(z2, a2, b0);  h3 = VMACHI(h3, a2, b0);

    z3 = VMACLO(z3, a0, b3);  h4 = VMACHI(h4, a0, b3);
    z3 = VMACLO(z3, a1, b2);  h4 = VMACHI(h4, a1, b2);
    z3 = VMACLO(z3, a2, b1);  h4 = VMACHI(h4, a2, b1);
    z3 = VMACLO(z3, a3, b0);  h4 = VMACHI(h4, a3, b0);

    z4 = VMACLO(z4, a0, b4);  h5 = VMACHI(h5, a0, b4);
    z4 = VMACLO(z4, a1, b3);  h5 = VMACHI(h5, a1, b3);
    z4 = VMACLO(z4, a2, b2);  h5 = VMACHI(h5, a2, b2);
    z4 = VMACLO(z4, a3, b1);  h5 = VMACHI(h5, a3, b1);
    z4 = VMACLO(z4, a4, b0);  h5 = VMACHI(h5, a4, b0);

    z5 = VMACLO(z5, a0, b5);  h6 = VMACHI(h6, a0, b5);
    z5 = VMACLO(z5, a1, b4);  h6 = VMACHI(h6, a1, b4);
    z5 = VMACLO(z5, a2, b3);  h6 = VMACHI(h6, a2, b3);
    z5 = VMACLO(z5, a3, b2);  h6 = VMACHI(h6, a3, b2);
    z5 = VMACLO(z5, a4, b1);  h6 = VMACHI(h6, a4, b1);
    z5 = VMACLO(z5, a5, b0);  h6 = VMACHI(h6, a5, b0);

    z6 = VMACLO(z6, a0, b6);  h7 = VMACHI(h7, a0, b6);
    z6 = VMACLO(z6, a1, b5);  h7 = VMACHI(h7, a1, b5);
    z6 = VMACLO(z6, a2, b4);  h7 = VMACHI(h7, a2, b4);
    z6 = VMACLO(z6, a3, b3);  h7 = VMACHI(h7, a3, b3);
    z6 = VMACLO(z6, a4, b2);  h7 = VMACHI(h7, a4, b2);
    z6 = VMACLO(z6, a5, b1);  h7 = VMACHI(h7, a5, b1);
    z6 = VMACLO(z6, a6, b0);  h7 = VMACHI(h7, a6, b0);

    z7 = VMACLO(z7, a0, b7);  h8 = VMACHI(h8, a0, b7);
    z7 = VMACLO(z7, a1, b6);  h8 = VMACHI(h8, a1, b6);
    z7 = VMACLO(z7, a2, b5);  h8 = VMACHI(h8, a2, b5);
    z7 = VMACLO(z7, a3, b4);  h8 = VMACHI(h8, a3, b4);
    z7 = VMACLO(z7, a4, b3);  h8 = VMACHI(h8, a4, b3);
    z7 = VMACLO(z7, a5, b2);  h8 = VMACHI(h8, a5, b2);
    z7 = VMACLO(z7, a6, b1);  h8 = VMACHI(h8, a6, b1);
    z7 = VMACLO(z7, a7, b0);  h8 = VMACHI(h8, a7, b0);

    z8 = VMACLO(z8, a0, b8);  h9 = VMACHI(h9, a0, b8);
    z8 = VMACLO(z8, a1, b7);  h9 = VMACHI(h9, a1, b7);
    z8 = VMACLO(z8, a2, b6);  h9 = VMACHI(h9, a2, b6);
    z8 = VMACLO(z8, a3, b5);  h9 = VMACHI(h9, a3, b5);
    z8 = VMACLO(z8, a4, b4);  h9 = VMACHI(h9, a4, b4);
    z8 = VMACLO(z8, a5, b3);  h9 = VMACHI(h9, a5, b3);
    z8 = VMACLO(z8, a6, b2);  h9 = VMACHI(h9, a6, b2);
    z8 = VMACLO(z8, a7, b1);  h9 = VMACHI(h9, a7, b1);
    z8 = VMACLO(z8, a8, b0);  h9 = VMACHI(h9, a8, b0);

    /*
     * P431 p+1 fold starts at limb i+2, so only z0 and z1 need to be
     * normalized before the first fold.  Later high halves are folded in just
     * before the corresponding limb is consumed or emitted.
     */
    z1 = VADD(z1, VADD(h1, h1));
    z2 = VADD(z2, VADD(h2, h2));
    z1 = VADD(z1, VSHR(z0, FP51_RADIX));  z0 = VAND(z0, FP51_VEC_MASK);
    z2 = VADD(z2, VSHR(z1, FP51_RADIX));  z1 = VAND(z1, FP51_VEC_MASK);

    /*
     * Nine carry-light Montgomery folds.  High halves stay in h* until their
     * limb is about to be read; each fold only carries into the next active
     * low limb instead of scanning through z18.
     */
    u = z0;
    z2 = VMACLO(z2, u, pc0);  h3 = VMACHI(h3, u, pc0);
    z3 = VMACLO(z3, u, pc1);  h4 = VMACHI(h4, u, pc1);
    z4 = VMACLO(z4, u, pc2);  h5 = VMACHI(h5, u, pc2);
    z5 = VMACLO(z5, u, pc3);  h6 = VMACHI(h6, u, pc3);
    z6 = VMACLO(z6, u, pc4);  h7 = VMACHI(h7, u, pc4);
    z7 = VMACLO(z7, u, pc5);  h8 = VMACHI(h8, u, pc5);
    z8 = VMACLO(z8, u, pc6);  h9 = VMACHI(h9, u, pc6);
    z3 = VADD(z3, VSHR(z2, FP51_RADIX));  z2 = VAND(z2, FP51_VEC_MASK);
    z3 = VADD(z3, VADD(h3, h3));

    z9 = VMACLO(z9, a1, b8);  h10 = VMACHI(h10, a1, b8);
    z9 = VMACLO(z9, a2, b7);  h10 = VMACHI(h10, a2, b7);
    z9 = VMACLO(z9, a3, b6);  h10 = VMACHI(h10, a3, b6);
    z9 = VMACLO(z9, a4, b5);  h10 = VMACHI(h10, a4, b5);
    z9 = VMACLO(z9, a5, b4);  h10 = VMACHI(h10, a5, b4);
    z9 = VMACLO(z9, a6, b3);  h10 = VMACHI(h10, a6, b3);
    z9 = VMACLO(z9, a7, b2);  h10 = VMACHI(h10, a7, b2);
    z9 = VMACLO(z9, a8, b1);  h10 = VMACHI(h10, a8, b1);

    u = z1;
    z3 = VMACLO(z3, u, pc0);  h4 = VMACHI(h4, u, pc0);
    z4 = VMACLO(z4, u, pc1);  h5 = VMACHI(h5, u, pc1);
    z5 = VMACLO(z5, u, pc2);  h6 = VMACHI(h6, u, pc2);
    z6 = VMACLO(z6, u, pc3);  h7 = VMACHI(h7, u, pc3);
    z7 = VMACLO(z7, u, pc4);  h8 = VMACHI(h8, u, pc4);
    z8 = VMACLO(z8, u, pc5);  h9 = VMACHI(h9, u, pc5);
    z9 = VMACLO(z9, u, pc6);  h10 = VMACHI(h10, u, pc6);
    z4 = VADD(z4, VSHR(z3, FP51_RADIX));  z3 = VAND(z3, FP51_VEC_MASK);
    z4 = VADD(z4, VADD(h4, h4));

    z10 = VMACLO(z10, a2, b8);  h11 = VMACHI(h11, a2, b8);
    z10 = VMACLO(z10, a3, b7);  h11 = VMACHI(h11, a3, b7);
    z10 = VMACLO(z10, a4, b6);  h11 = VMACHI(h11, a4, b6);
    z10 = VMACLO(z10, a5, b5);  h11 = VMACHI(h11, a5, b5);
    z10 = VMACLO(z10, a6, b4);  h11 = VMACHI(h11, a6, b4);
    z10 = VMACLO(z10, a7, b3);  h11 = VMACHI(h11, a7, b3);
    z10 = VMACLO(z10, a8, b2);  h11 = VMACHI(h11, a8, b2);

    u = z2;
    z4 = VMACLO(z4, u, pc0);  h5 = VMACHI(h5, u, pc0);
    z5 = VMACLO(z5, u, pc1);  h6 = VMACHI(h6, u, pc1);
    z6 = VMACLO(z6, u, pc2);  h7 = VMACHI(h7, u, pc2);
    z7 = VMACLO(z7, u, pc3);  h8 = VMACHI(h8, u, pc3);
    z8 = VMACLO(z8, u, pc4);  h9 = VMACHI(h9, u, pc4);
    z9 = VMACLO(z9, u, pc5);  h10 = VMACHI(h10, u, pc5);
    z10 = VMACLO(z10, u, pc6);  h11 = VMACHI(h11, u, pc6);
    z5 = VADD(z5, VSHR(z4, FP51_RADIX));  z4 = VAND(z4, FP51_VEC_MASK);
    z5 = VADD(z5, VADD(h5, h5));

    z11 = VMACLO(z11, a3, b8);  h12 = VMACHI(h12, a3, b8);
    z11 = VMACLO(z11, a4, b7);  h12 = VMACHI(h12, a4, b7);
    z11 = VMACLO(z11, a5, b6);  h12 = VMACHI(h12, a5, b6);
    z11 = VMACLO(z11, a6, b5);  h12 = VMACHI(h12, a6, b5);
    z11 = VMACLO(z11, a7, b4);  h12 = VMACHI(h12, a7, b4);
    z11 = VMACLO(z11, a8, b3);  h12 = VMACHI(h12, a8, b3);

    u = z3;
    z5 = VMACLO(z5, u, pc0);  h6 = VMACHI(h6, u, pc0);
    z6 = VMACLO(z6, u, pc1);  h7 = VMACHI(h7, u, pc1);
    z7 = VMACLO(z7, u, pc2);  h8 = VMACHI(h8, u, pc2);
    z8 = VMACLO(z8, u, pc3);  h9 = VMACHI(h9, u, pc3);
    z9 = VMACLO(z9, u, pc4);  h10 = VMACHI(h10, u, pc4);
    z10 = VMACLO(z10, u, pc5);  h11 = VMACHI(h11, u, pc5);
    z11 = VMACLO(z11, u, pc6);  h12 = VMACHI(h12, u, pc6);
    z6 = VADD(z6, VSHR(z5, FP51_RADIX));  z5 = VAND(z5, FP51_VEC_MASK);
    z6 = VADD(z6, VADD(h6, h6));

    z12 = VMACLO(z12, a4, b8);  h13 = VMACHI(h13, a4, b8);
    z12 = VMACLO(z12, a5, b7);  h13 = VMACHI(h13, a5, b7);
    z12 = VMACLO(z12, a6, b6);  h13 = VMACHI(h13, a6, b6);
    z12 = VMACLO(z12, a7, b5);  h13 = VMACHI(h13, a7, b5);
    z12 = VMACLO(z12, a8, b4);  h13 = VMACHI(h13, a8, b4);

    u = z4;
    z6 = VMACLO(z6, u, pc0);  h7 = VMACHI(h7, u, pc0);
    z7 = VMACLO(z7, u, pc1);  h8 = VMACHI(h8, u, pc1);
    z8 = VMACLO(z8, u, pc2);  h9 = VMACHI(h9, u, pc2);
    z9 = VMACLO(z9, u, pc3);  h10 = VMACHI(h10, u, pc3);
    z10 = VMACLO(z10, u, pc4);  h11 = VMACHI(h11, u, pc4);
    z11 = VMACLO(z11, u, pc5);  h12 = VMACHI(h12, u, pc5);
    z12 = VMACLO(z12, u, pc6);  h13 = VMACHI(h13, u, pc6);
    z7 = VADD(z7, VSHR(z6, FP51_RADIX));  z6 = VAND(z6, FP51_VEC_MASK);
    z7 = VADD(z7, VADD(h7, h7));

    z13 = VMACLO(z13, a5, b8);  h14 = VMACHI(h14, a5, b8);
    z13 = VMACLO(z13, a6, b7);  h14 = VMACHI(h14, a6, b7);
    z13 = VMACLO(z13, a7, b6);  h14 = VMACHI(h14, a7, b6);
    z13 = VMACLO(z13, a8, b5);  h14 = VMACHI(h14, a8, b5);

    u = z5;
    z7 = VMACLO(z7, u, pc0);  h8 = VMACHI(h8, u, pc0);
    z8 = VMACLO(z8, u, pc1);  h9 = VMACHI(h9, u, pc1);
    z9 = VMACLO(z9, u, pc2);  h10 = VMACHI(h10, u, pc2);
    z10 = VMACLO(z10, u, pc3);  h11 = VMACHI(h11, u, pc3);
    z11 = VMACLO(z11, u, pc4);  h12 = VMACHI(h12, u, pc4);
    z12 = VMACLO(z12, u, pc5);  h13 = VMACHI(h13, u, pc5);
    z13 = VMACLO(z13, u, pc6);  h14 = VMACHI(h14, u, pc6);
    z8 = VADD(z8, VSHR(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z8 = VADD(z8, VADD(h8, h8));

    z14 = VMACLO(z14, a6, b8);  h15 = VMACHI(h15, a6, b8);
    z14 = VMACLO(z14, a7, b7);  h15 = VMACHI(h15, a7, b7);
    z14 = VMACLO(z14, a8, b6);  h15 = VMACHI(h15, a8, b6);

    u = z6;
    z8 = VMACLO(z8, u, pc0);  h9 = VMACHI(h9, u, pc0);
    z9 = VMACLO(z9, u, pc1);  h10 = VMACHI(h10, u, pc1);
    z10 = VMACLO(z10, u, pc2);  h11 = VMACHI(h11, u, pc2);
    z11 = VMACLO(z11, u, pc3);  h12 = VMACHI(h12, u, pc3);
    z12 = VMACLO(z12, u, pc4);  h13 = VMACHI(h13, u, pc4);
    z13 = VMACLO(z13, u, pc5);  h14 = VMACHI(h14, u, pc5);
    z14 = VMACLO(z14, u, pc6);  h15 = VMACHI(h15, u, pc6);
    z9 = VADD(z9, VSHR(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z9 = VADD(z9, VADD(h9, h9));

    z15 = VMACLO(z15, a7, b8);  h16 = VMACHI(h16, a7, b8);
    z15 = VMACLO(z15, a8, b7);  h16 = VMACHI(h16, a8, b7);

    u = z7;
    z9 = VMACLO(z9, u, pc0);  h10 = VMACHI(h10, u, pc0);
    z10 = VMACLO(z10, u, pc1);  h11 = VMACHI(h11, u, pc1);
    z11 = VMACLO(z11, u, pc2);  h12 = VMACHI(h12, u, pc2);
    z12 = VMACLO(z12, u, pc3);  h13 = VMACHI(h13, u, pc3);
    z13 = VMACLO(z13, u, pc4);  h14 = VMACHI(h14, u, pc4);
    z14 = VMACLO(z14, u, pc5);  h15 = VMACHI(h15, u, pc5);
    z15 = VMACLO(z15, u, pc6);  h16 = VMACHI(h16, u, pc6);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z10 = VADD(z10, VADD(h10, h10));

    z16 = VMACLO(z16, a8, b8);  h17 = VMACHI(h17, a8, b8);

    u = z8;
    z10 = VMACLO(z10, u, pc0);  h11 = VMACHI(h11, u, pc0);
    z11 = VMACLO(z11, u, pc1);  h12 = VMACHI(h12, u, pc1);
    z12 = VMACLO(z12, u, pc2);  h13 = VMACHI(h13, u, pc2);
    z13 = VMACLO(z13, u, pc3);  h14 = VMACHI(h14, u, pc3);
    z14 = VMACLO(z14, u, pc4);  h15 = VMACHI(h15, u, pc4);
    z15 = VMACLO(z15, u, pc5);  h16 = VMACHI(h16, u, pc5);
    z16 = VMACLO(z16, u, pc6);  h17 = VMACHI(h17, u, pc6);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z11 = VADD(z11, VADD(h11, h11));

    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z12 = VADD(z12, VADD(h12, h12));
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z13 = VADD(z13, VADD(h13, h13));
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z14 = VADD(z14, VADD(h14, h14));
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z15 = VADD(z15, VADD(h15, h15));
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z16 = VADD(z16, VADD(h16, h16));
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z17 = VADD(z17, VADD(h17, h17));
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);
    z18 = VAND(z18, FP51_VEC_MASK);

    /* After the nine folds the high half is the Montgomery residue. */
    r->limb[0] = z9;   r->limb[1] = z10;  r->limb[2] = z11;
    r->limb[3] = z12;  r->limb[4] = z13;  r->limb[5] = z14;
    r->limb[6] = z15;  r->limb[7] = z16;  r->limb[8] = z17;
}

void
fp8_rdc(fp8_t *r, const __m512i in[19])
{
    __m512i u;
    __m512i z[19];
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

    z[0] = in[0];           z[1] = in[1];           z[2] = in[2];
    z[3] = in[3];           z[4] = in[4];           z[5] = in[5];
    z[6] = in[6];           z[7] = in[7];           z[8] = in[8];
    z[9] = in[9];           z[10] = in[10];         z[11] = in[11];
    z[12] = in[12];         z[13] = in[13];         z[14] = in[14];
    z[15] = in[15];         z[16] = in[16];         z[17] = in[17];
    z[18] = in[18];

    /*
     * Plain product-domain REDC.  AVXSIKE mp_subaddfast/mp_mixaddsub already
     * fixes negative residues by adding pR before this boundary, so this path
     * only normalizes the low Montgomery half needed for u0..u8 and does not
     * repeat the signed top-limb scan or conditional pR correction.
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

    u = z[0];
    z[2] = VMACLO(z[2], u, pc0);  h3 = VMACHI(h3, u, pc0);
    z[3] = VMACLO(z[3], u, pc1);  h4 = VMACHI(h4, u, pc1);
    z[4] = VMACLO(z[4], u, pc2);  h5 = VMACHI(h5, u, pc2);
    z[5] = VMACLO(z[5], u, pc3);  h6 = VMACHI(h6, u, pc3);
    z[6] = VMACLO(z[6], u, pc4);  h7 = VMACHI(h7, u, pc4);
    z[7] = VMACLO(z[7], u, pc5);  h8 = VMACHI(h8, u, pc5);
    z[8] = VMACLO(z[8], u, pc6);  h9 = VMACHI(h9, u, pc6);
    z[3] = VADD(z[3], VSHR(z[2], FP51_RADIX));  z[2] = VAND(z[2], FP51_VEC_MASK);
    z[3] = VADD(z[3], VADD(h3, h3));

    u = z[1];
    z[3] = VMACLO(z[3], u, pc0);  h4 = VMACHI(h4, u, pc0);
    z[4] = VMACLO(z[4], u, pc1);  h5 = VMACHI(h5, u, pc1);
    z[5] = VMACLO(z[5], u, pc2);  h6 = VMACHI(h6, u, pc2);
    z[6] = VMACLO(z[6], u, pc3);  h7 = VMACHI(h7, u, pc3);
    z[7] = VMACLO(z[7], u, pc4);  h8 = VMACHI(h8, u, pc4);
    z[8] = VMACLO(z[8], u, pc5);  h9 = VMACHI(h9, u, pc5);
    z[9] = VMACLO(z[9], u, pc6);  h10 = VMACHI(h10, u, pc6);
    z[4] = VADD(z[4], VSHR(z[3], FP51_RADIX));  z[3] = VAND(z[3], FP51_VEC_MASK);
    z[4] = VADD(z[4], VADD(h4, h4));

    u = z[2];
    z[4] = VMACLO(z[4], u, pc0);  h5 = VMACHI(h5, u, pc0);
    z[5] = VMACLO(z[5], u, pc1);  h6 = VMACHI(h6, u, pc1);
    z[6] = VMACLO(z[6], u, pc2);  h7 = VMACHI(h7, u, pc2);
    z[7] = VMACLO(z[7], u, pc3);  h8 = VMACHI(h8, u, pc3);
    z[8] = VMACLO(z[8], u, pc4);  h9 = VMACHI(h9, u, pc4);
    z[9] = VMACLO(z[9], u, pc5);  h10 = VMACHI(h10, u, pc5);
    z[10] = VMACLO(z[10], u, pc6);  h11 = VMACHI(h11, u, pc6);
    z[5] = VADD(z[5], VSHR(z[4], FP51_RADIX));  z[4] = VAND(z[4], FP51_VEC_MASK);
    z[5] = VADD(z[5], VADD(h5, h5));

    u = z[3];
    z[5] = VMACLO(z[5], u, pc0);  h6 = VMACHI(h6, u, pc0);
    z[6] = VMACLO(z[6], u, pc1);  h7 = VMACHI(h7, u, pc1);
    z[7] = VMACLO(z[7], u, pc2);  h8 = VMACHI(h8, u, pc2);
    z[8] = VMACLO(z[8], u, pc3);  h9 = VMACHI(h9, u, pc3);
    z[9] = VMACLO(z[9], u, pc4);  h10 = VMACHI(h10, u, pc4);
    z[10] = VMACLO(z[10], u, pc5);  h11 = VMACHI(h11, u, pc5);
    z[11] = VMACLO(z[11], u, pc6);  h12 = VMACHI(h12, u, pc6);
    z[6] = VADD(z[6], VSHR(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[6] = VADD(z[6], VADD(h6, h6));

    u = z[4];
    z[6] = VMACLO(z[6], u, pc0);  h7 = VMACHI(h7, u, pc0);
    z[7] = VMACLO(z[7], u, pc1);  h8 = VMACHI(h8, u, pc1);
    z[8] = VMACLO(z[8], u, pc2);  h9 = VMACHI(h9, u, pc2);
    z[9] = VMACLO(z[9], u, pc3);  h10 = VMACHI(h10, u, pc3);
    z[10] = VMACLO(z[10], u, pc4);  h11 = VMACHI(h11, u, pc4);
    z[11] = VMACLO(z[11], u, pc5);  h12 = VMACHI(h12, u, pc5);
    z[12] = VMACLO(z[12], u, pc6);  h13 = VMACHI(h13, u, pc6);
    z[7] = VADD(z[7], VSHR(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[7] = VADD(z[7], VADD(h7, h7));

    u = z[5];
    z[7] = VMACLO(z[7], u, pc0);  h8 = VMACHI(h8, u, pc0);
    z[8] = VMACLO(z[8], u, pc1);  h9 = VMACHI(h9, u, pc1);
    z[9] = VMACLO(z[9], u, pc2);  h10 = VMACHI(h10, u, pc2);
    z[10] = VMACLO(z[10], u, pc3);  h11 = VMACHI(h11, u, pc3);
    z[11] = VMACLO(z[11], u, pc4);  h12 = VMACHI(h12, u, pc4);
    z[12] = VMACLO(z[12], u, pc5);  h13 = VMACHI(h13, u, pc5);
    z[13] = VMACLO(z[13], u, pc6);  h14 = VMACHI(h14, u, pc6);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[8] = VADD(z[8], VADD(h8, h8));

    u = z[6];
    z[8] = VMACLO(z[8], u, pc0);  h9 = VMACHI(h9, u, pc0);
    z[9] = VMACLO(z[9], u, pc1);  h10 = VMACHI(h10, u, pc1);
    z[10] = VMACLO(z[10], u, pc2);  h11 = VMACHI(h11, u, pc2);
    z[11] = VMACLO(z[11], u, pc3);  h12 = VMACHI(h12, u, pc3);
    z[12] = VMACLO(z[12], u, pc4);  h13 = VMACHI(h13, u, pc4);
    z[13] = VMACLO(z[13], u, pc5);  h14 = VMACHI(h14, u, pc5);
    z[14] = VMACLO(z[14], u, pc6);  h15 = VMACHI(h15, u, pc6);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[9] = VADD(z[9], VADD(h9, h9));

    u = z[7];
    z[9] = VMACLO(z[9], u, pc0);  h10 = VMACHI(h10, u, pc0);
    z[10] = VMACLO(z[10], u, pc1);  h11 = VMACHI(h11, u, pc1);
    z[11] = VMACLO(z[11], u, pc2);  h12 = VMACHI(h12, u, pc2);
    z[12] = VMACLO(z[12], u, pc3);  h13 = VMACHI(h13, u, pc3);
    z[13] = VMACLO(z[13], u, pc4);  h14 = VMACHI(h14, u, pc4);
    z[14] = VMACLO(z[14], u, pc5);  h15 = VMACHI(h15, u, pc5);
    z[15] = VMACLO(z[15], u, pc6);  h16 = VMACHI(h16, u, pc6);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[10] = VADD(z[10], VADD(h10, h10));

    u = z[8];
    z[10] = VMACLO(z[10], u, pc0);  h11 = VMACHI(h11, u, pc0);
    z[11] = VMACLO(z[11], u, pc1);  h12 = VMACHI(h12, u, pc1);
    z[12] = VMACLO(z[12], u, pc2);  h13 = VMACHI(h13, u, pc2);
    z[13] = VMACLO(z[13], u, pc3);  h14 = VMACHI(h14, u, pc3);
    z[14] = VMACLO(z[14], u, pc4);  h15 = VMACHI(h15, u, pc4);
    z[15] = VMACLO(z[15], u, pc5);  h16 = VMACHI(h16, u, pc5);
    z[16] = VMACLO(z[16], u, pc6);  h17 = VMACHI(h17, u, pc6);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[11] = VADD(z[11], VADD(h11, h11));

    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[12] = VADD(z[12], VADD(h12, h12));
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[13] = VADD(z[13], VADD(h13, h13));
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[14] = VADD(z[14], VADD(h14, h14));
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[15] = VADD(z[15], VADD(h15, h15));
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[16] = VADD(z[16], VADD(h16, h16));
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[17] = VADD(z[17], VADD(h17, h17));
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    r->limb[0] = z[9];   r->limb[1] = z[10];  r->limb[2] = z[11];
    r->limb[3] = z[12];  r->limb[4] = z[13];  r->limb[5] = z[14];
    r->limb[6] = z[15];  r->limb[7] = z[16];  r->limb[8] = z[17];
}

void
fp8_rdcsgn(fp8_t *r, __m512i z[19])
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
    z[2] = VMACLO(z[2], u, pc0);  h3 = VMACHI(h3, u, pc0);
    z[3] = VMACLO(z[3], u, pc1);  h4 = VMACHI(h4, u, pc1);
    z[4] = VMACLO(z[4], u, pc2);  h5 = VMACHI(h5, u, pc2);
    z[5] = VMACLO(z[5], u, pc3);  h6 = VMACHI(h6, u, pc3);
    z[6] = VMACLO(z[6], u, pc4);  h7 = VMACHI(h7, u, pc4);
    z[7] = VMACLO(z[7], u, pc5);  h8 = VMACHI(h8, u, pc5);
    z[8] = VMACLO(z[8], u, pc6);  h9 = VMACHI(h9, u, pc6);
    z[3] = VADD(z[3], VSHR(z[2], FP51_RADIX));  z[2] = VAND(z[2], FP51_VEC_MASK);
    z[3] = VADD(z[3], VADD(h3, h3));

    u = VAND(z[1], FP51_VEC_MASK);
    z[3] = VMACLO(z[3], u, pc0);  h4 = VMACHI(h4, u, pc0);
    z[4] = VMACLO(z[4], u, pc1);  h5 = VMACHI(h5, u, pc1);
    z[5] = VMACLO(z[5], u, pc2);  h6 = VMACHI(h6, u, pc2);
    z[6] = VMACLO(z[6], u, pc3);  h7 = VMACHI(h7, u, pc3);
    z[7] = VMACLO(z[7], u, pc4);  h8 = VMACHI(h8, u, pc4);
    z[8] = VMACLO(z[8], u, pc5);  h9 = VMACHI(h9, u, pc5);
    z[9] = VMACLO(z[9], u, pc6);  h10 = VMACHI(h10, u, pc6);
    z[4] = VADD(z[4], VSHR(z[3], FP51_RADIX));  z[3] = VAND(z[3], FP51_VEC_MASK);
    z[4] = VADD(z[4], VADD(h4, h4));

    u = VAND(z[2], FP51_VEC_MASK);
    z[4] = VMACLO(z[4], u, pc0);  h5 = VMACHI(h5, u, pc0);
    z[5] = VMACLO(z[5], u, pc1);  h6 = VMACHI(h6, u, pc1);
    z[6] = VMACLO(z[6], u, pc2);  h7 = VMACHI(h7, u, pc2);
    z[7] = VMACLO(z[7], u, pc3);  h8 = VMACHI(h8, u, pc3);
    z[8] = VMACLO(z[8], u, pc4);  h9 = VMACHI(h9, u, pc4);
    z[9] = VMACLO(z[9], u, pc5);  h10 = VMACHI(h10, u, pc5);
    z[10] = VMACLO(z[10], u, pc6);  h11 = VMACHI(h11, u, pc6);
    z[5] = VADD(z[5], VSHR(z[4], FP51_RADIX));  z[4] = VAND(z[4], FP51_VEC_MASK);
    z[5] = VADD(z[5], VADD(h5, h5));

    u = VAND(z[3], FP51_VEC_MASK);
    z[5] = VMACLO(z[5], u, pc0);  h6 = VMACHI(h6, u, pc0);
    z[6] = VMACLO(z[6], u, pc1);  h7 = VMACHI(h7, u, pc1);
    z[7] = VMACLO(z[7], u, pc2);  h8 = VMACHI(h8, u, pc2);
    z[8] = VMACLO(z[8], u, pc3);  h9 = VMACHI(h9, u, pc3);
    z[9] = VMACLO(z[9], u, pc4);  h10 = VMACHI(h10, u, pc4);
    z[10] = VMACLO(z[10], u, pc5);  h11 = VMACHI(h11, u, pc5);
    z[11] = VMACLO(z[11], u, pc6);  h12 = VMACHI(h12, u, pc6);
    z[6] = VADD(z[6], VSHR(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[6] = VADD(z[6], VADD(h6, h6));

    u = VAND(z[4], FP51_VEC_MASK);
    z[6] = VMACLO(z[6], u, pc0);  h7 = VMACHI(h7, u, pc0);
    z[7] = VMACLO(z[7], u, pc1);  h8 = VMACHI(h8, u, pc1);
    z[8] = VMACLO(z[8], u, pc2);  h9 = VMACHI(h9, u, pc2);
    z[9] = VMACLO(z[9], u, pc3);  h10 = VMACHI(h10, u, pc3);
    z[10] = VMACLO(z[10], u, pc4);  h11 = VMACHI(h11, u, pc4);
    z[11] = VMACLO(z[11], u, pc5);  h12 = VMACHI(h12, u, pc5);
    z[12] = VMACLO(z[12], u, pc6);  h13 = VMACHI(h13, u, pc6);
    z[7] = VADD(z[7], VSHR(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[7] = VADD(z[7], VADD(h7, h7));

    u = VAND(z[5], FP51_VEC_MASK);
    z[7] = VMACLO(z[7], u, pc0);  h8 = VMACHI(h8, u, pc0);
    z[8] = VMACLO(z[8], u, pc1);  h9 = VMACHI(h9, u, pc1);
    z[9] = VMACLO(z[9], u, pc2);  h10 = VMACHI(h10, u, pc2);
    z[10] = VMACLO(z[10], u, pc3);  h11 = VMACHI(h11, u, pc3);
    z[11] = VMACLO(z[11], u, pc4);  h12 = VMACHI(h12, u, pc4);
    z[12] = VMACLO(z[12], u, pc5);  h13 = VMACHI(h13, u, pc5);
    z[13] = VMACLO(z[13], u, pc6);  h14 = VMACHI(h14, u, pc6);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[8] = VADD(z[8], VADD(h8, h8));

    u = VAND(z[6], FP51_VEC_MASK);
    z[8] = VMACLO(z[8], u, pc0);  h9 = VMACHI(h9, u, pc0);
    z[9] = VMACLO(z[9], u, pc1);  h10 = VMACHI(h10, u, pc1);
    z[10] = VMACLO(z[10], u, pc2);  h11 = VMACHI(h11, u, pc2);
    z[11] = VMACLO(z[11], u, pc3);  h12 = VMACHI(h12, u, pc3);
    z[12] = VMACLO(z[12], u, pc4);  h13 = VMACHI(h13, u, pc4);
    z[13] = VMACLO(z[13], u, pc5);  h14 = VMACHI(h14, u, pc5);
    z[14] = VMACLO(z[14], u, pc6);  h15 = VMACHI(h15, u, pc6);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[9] = VADD(z[9], VADD(h9, h9));

    u = VAND(z[7], FP51_VEC_MASK);
    z[9] = VMACLO(z[9], u, pc0);  h10 = VMACHI(h10, u, pc0);
    z[10] = VMACLO(z[10], u, pc1);  h11 = VMACHI(h11, u, pc1);
    z[11] = VMACLO(z[11], u, pc2);  h12 = VMACHI(h12, u, pc2);
    z[12] = VMACLO(z[12], u, pc3);  h13 = VMACHI(h13, u, pc3);
    z[13] = VMACLO(z[13], u, pc4);  h14 = VMACHI(h14, u, pc4);
    z[14] = VMACLO(z[14], u, pc5);  h15 = VMACHI(h15, u, pc5);
    z[15] = VMACLO(z[15], u, pc6);  h16 = VMACHI(h16, u, pc6);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[10] = VADD(z[10], VADD(h10, h10));

    u = VAND(z[8], FP51_VEC_MASK);
    z[10] = VMACLO(z[10], u, pc0);  h11 = VMACHI(h11, u, pc0);
    z[11] = VMACLO(z[11], u, pc1);  h12 = VMACHI(h12, u, pc1);
    z[12] = VMACLO(z[12], u, pc2);  h13 = VMACHI(h13, u, pc2);
    z[13] = VMACLO(z[13], u, pc3);  h14 = VMACHI(h14, u, pc3);
    z[14] = VMACLO(z[14], u, pc4);  h15 = VMACHI(h15, u, pc4);
    z[15] = VMACLO(z[15], u, pc5);  h16 = VMACHI(h16, u, pc5);
    z[16] = VMACLO(z[16], u, pc6);  h17 = VMACHI(h17, u, pc6);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[11] = VADD(z[11], VADD(h11, h11));

    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[12] = VADD(z[12], VADD(h12, h12));
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[13] = VADD(z[13], VADD(h13, h13));
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[14] = VADD(z[14], VADD(h14, h14));
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[15] = VADD(z[15], VADD(h15, h15));
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[16] = VADD(z[16], VADD(h16, h16));
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[17] = VADD(z[17], VADD(h17, h17));
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    r->limb[0] = z[9];   r->limb[1] = z[10];  r->limb[2] = z[11];
    r->limb[3] = z[12];  r->limb[4] = z[13];  r->limb[5] = z[14];
    r->limb[6] = z[15];  r->limb[7] = z[16];  r->limb[8] = z[17];
}

void
fp4_product_raw(__m512i z[FP51_PRODUCT_LIMBS],
                  __m512i h[FP51_PRODUCT_HIGH_LIMBS],
                  const fp4_t *a, const fp4_t *b)
{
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

    // Duplicate each low/high limb into both lanes of its field-element pair.
    a0 = VSHUF(a->zmm[0], 0x44);
    a1 = VSHUF(a->zmm[1], 0x44);
    a2 = VSHUF(a->zmm[2], 0x44);
    a3 = VSHUF(a->zmm[3], 0x44);
    a4 = VSHUF(a->zmm[4], 0x44);
    a5 = VSHUF(a->zmm[0], 0xee);
    a6 = VSHUF(a->zmm[1], 0xee);
    a7 = VSHUF(a->zmm[2], 0xee);
    a8 = VSHUF(a->zmm[3], 0xee);

    b0 = VSHUF(b->zmm[0], 0x44);
    b1 = VSHUF(b->zmm[1], 0x44);
    b2 = VSHUF(b->zmm[2], 0x44);
    b3 = VSHUF(b->zmm[3], 0x44);
    b4 = VSHUF(b->zmm[4], 0x44);
    b5 = VSHUF(b->zmm[0], 0xee);
    b6 = VSHUF(b->zmm[1], 0xee);
    b7 = VSHUF(b->zmm[2], 0xee);
    b8 = VSHUF(b->zmm[3], 0xee);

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

    h[0] = h0;
    h[1] = h1;
    h[2] = h2;
    h[3] = h3;
    h[4] = h4;
    h[5] = h5;
    h[6] = h6;
    h[7] = h7;
    h[8] = h8;
    h[9] = h9;
    h[10] = h10;
    h[11] = h11;
    h[12] = h12;
    h[13] = h13;
    h[14] = h14;
    h[15] = h15;
    h[16] = h16;
}

static inline __attribute__((always_inline)) void
fp4_fold(fp4_t *r, __m512i z[19])
{
    __m512i u;
    __m512i h3 = VZERO, h4 = VZERO, h5 = VZERO, h6 = VZERO, h7 = VZERO;
    __m512i h8 = VZERO, h9 = VZERO, h10 = VZERO, h11 = VZERO;
    __m512i h12 = VZERO, h13 = VZERO, h14 = VZERO, h15 = VZERO;
    __m512i h16 = VZERO, h17 = VZERO;
    const __m512i pc0 = VSET1(P51[2] + 1); const __m512i pc1 = VSET1(P51[3]);
    const __m512i pc2 = VSET1(P51[4]); const __m512i pc3 = VSET1(P51[5]);
    const __m512i pc4 = VSET1(P51[6]); const __m512i pc5 = VSET1(P51[7]);
    const __m512i pc6 = VSET1(P51[8]);

    /*
     * P431 RADIX-51 fold with p+1.  P51[0]+1 and the carry through P51[1]
     * vanish, so each low-limb fold starts at i+2.  The h* registers keep
     * high halves until their limb is about to be read.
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

    r->zmm[0] = VMBLEND(MASK_HI, z[9], z[14]);   r->zmm[1] = VMBLEND(MASK_HI, z[10], z[15]);
    r->zmm[2] = VMBLEND(MASK_HI, z[11], z[16]);  r->zmm[3] = VMBLEND(MASK_HI, z[12], z[17]);
    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, z[13]);
}

__attribute__((always_inline)) void
fp4_redc(fp4_t *r, __m512i z[19])
{
    /*
     * Ordinary products are non-negative, so only the low Montgomery half has
     * to be normalized before the u_i reads.  The fold itself carries z9..z18
     * as those limbs become active.
     */
    z[1] = VADD(z[1], VSHR(z[0], FP51_RADIX));  z[0] = VAND(z[0], FP51_VEC_MASK);
    z[2] = VADD(z[2], VSHR(z[1], FP51_RADIX));  z[1] = VAND(z[1], FP51_VEC_MASK);
    z[3] = VADD(z[3], VSHR(z[2], FP51_RADIX));  z[2] = VAND(z[2], FP51_VEC_MASK);
    z[4] = VADD(z[4], VSHR(z[3], FP51_RADIX));  z[3] = VAND(z[3], FP51_VEC_MASK);
    z[5] = VADD(z[5], VSHR(z[4], FP51_RADIX));  z[4] = VAND(z[4], FP51_VEC_MASK);
    z[6] = VADD(z[6], VSHR(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);

    fp4_fold(r, z);
}

void
fp4_rdcsgn(fp4_t *r, __m512i z[19])
{
    __m512i smask;

    /*
     * Signed product-domain boundary for 2x2x2 Fp2.  Normalize enough to read
     * the top sign, add pR on negative lanes, then enter the same RADIX-51 fold.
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

    fp4_fold(r, z);
}

void
fp4_mont_mul(fp4_t *r, const fp4_t *a, const fp4_t *b)
{
    __m512i z[FP51_PRODUCT_LIMBS];
    __m512i h[FP51_PRODUCT_HIGH_LIMBS];

    fp4_product_raw(z, h, a, b);
    for (int i = 0; i < FP51_PRODUCT_HIGH_LIMBS; i++) {
        z[i + 1] = VADD(z[i + 1], h[i]);
    }
    fp4_redc(r, z);
}
