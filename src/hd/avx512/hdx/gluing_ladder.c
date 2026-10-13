#include <curve.h>
#include "gluing_dbl.h"

void
gluing_ladder_start(vfp2_t *P, vfp2_t *Q, vfp2_t *curve,
                     const fp8_t *X, const fp8_t *Z,
                     const fp8_t *A24, const fp8_t *C24)
{
    const __m512i re = VSET(6,14,4,12,2,10,0,8);
    const __m512i im = VSET(7,15,5,13,3,11,1,9);
    for (int i = 0; i < FP51_LIMBS; i++) {
        P->re.limb[i] = _mm512_permutex2var_epi64(X->limb[i],re,Z->limb[i]);
        P->im.limb[i] = _mm512_permutex2var_epi64(X->limb[i],im,Z->limb[i]);
        curve->re.limb[i] = _mm512_permutex2var_epi64(A24->limb[i],re,C24->limb[i]);
        curve->im.limb[i] = _mm512_permutex2var_epi64(A24->limb[i],im,C24->limb[i]);
    }
    xDBL_4x2x1x1w(Q,P,curve);
}

void
gluing_ladder_lift(fp8_t *X, fp8_t *Y, fp8_t *Z,
                    const vfp2_t *P, const vfp2_t *Q,
                    const fp8_t *xP, const fp8_t *yP, const fp8_t *A)
{
    fp8_t PX, PZ, QX, QZ;
    const __m512i x = VSET(15,7,13,5,11,3,9,1);
    const __m512i z = VSET(14,6,12,4,10,2,8,0);
    for (int i = 0; i < FP51_LIMBS; i++) {
        PX.limb[i] = _mm512_permutex2var_epi64(P->re.limb[i],x,P->im.limb[i]);
        PZ.limb[i] = _mm512_permutex2var_epi64(P->re.limb[i],z,P->im.limb[i]);
        QX.limb[i] = _mm512_permutex2var_epi64(Q->re.limb[i],x,Q->im.limb[i]);
        QZ.limb[i] = _mm512_permutex2var_epi64(Q->re.limb[i],z,Q->im.limb[i]);
    }
    lift_point_from_y_and_next_4x2x1w(X,Y,Z,xP,yP,&PX,&PZ,&QX,&QZ,A);
}
