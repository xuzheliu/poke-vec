#include "eval.h"
typedef struct {
    fp8_t PX, PY, PZ, QX, QY, QZ, A, U, V, W;
    vfp2_t yyxx, N[THETA_MATRIX_COLUMNS];
} gluing_compare_inputs_t;

static void
gluing_compare_rescale(jac_point_t *P, unsigned seed)
{
    fp2_t lambda, lambda2, lambda3;
    fp2_set_pair(&lambda, (digit_t)(17 + seed), (digit_t)(31 + 3 * seed));
    fp2_sqr(&lambda2, &lambda);
    fp2_mul(&lambda3, &lambda2, &lambda);
    fp2_mul(&P->x, &P->x, &lambda2);
    fp2_mul(&P->y, &P->y, &lambda3);
    fp2_mul(&P->z, &P->z, &lambda);
}

/* Exercise the advertised [0,2p) input contract with representatives in [p,2p). */
static void
gluing_compare_add_p(fp8_t *a)
{
    uint64_t limbs[FP51_LIMBS][8];
    for (int lane = 0; lane < 8; lane++) {
        fp_vec_t value, reduced;
        uint64_t carry = 0;
        get_channel_8x1w(value, a, lane);
        fp51_normalize_lazy_local(reduced, value);
        for (int i = 0; i < FP51_LIMBS; i++) {
            const uint64_t sum = reduced[i] + P51[i] + carry;
            limbs[i][lane] = sum & ((UINT64_C(1) << FP51_RADIX) - 1);
            carry = sum >> FP51_RADIX;
        }
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        a->limb[i] = _mm512_loadu_si512(limbs[i]);
    }
}

static int
make_gluing_compare_inputs(gluing_compare_inputs_t *in,
                          theta_point_t want[2], int round)
{
    theta_gluing_t phi;
    jac_point_t P[4], Q[4];
    fp2_t A[4], yy[2], xx[2];
    add_components_t comp[4];

    if (!make_real_gluing_eval_fixture(&phi, P, Q, A, yy, xx)) {
        return 0;
    }
    if (round != 0) {
        for (int lane = 0; lane < 4; lane++) {
            gluing_compare_rescale(&P[lane], (unsigned)(11 * round + lane));
            gluing_compare_rescale(&Q[lane], (unsigned)(23 * round + lane));
        }
    }
    legacy_components_from_jac(comp, A, &phi, P, Q);
    if (round >= 3) {
        /* Matrix linearity holds for arbitrary columns, too. */
        make_matrix(&phi, round + 19);
    }
    for (int point = 0; point < 2; point++) {
        if (fp2_is_zero(&yy[point]) || fp2_is_zero(&xx[point])) {
            puts("FULL fixture FAIL zero scaling factor");
            return 0;
        }
    }
    ref_gluing_eval_components(want, comp, yy, xx, &phi);
    for (int point = 0; point < 2; point++) {
        int nonzero = 0;
        for (int coord = 0; coord < 4; coord++)
            nonzero |= !fp2_is_zero(theta_coord_const(&want[point], coord));
        if (!nonzero) {
            puts("FULL fixture FAIL zero theta output");
            return 0;
        }
    }
    pack_jac_4x2x1w(&in->PX, &in->PY, &in->PZ, P);
    pack_jac_4x2x1w(&in->QX, &in->QY, &in->QZ, Q);
    pack_fp2_4x2x1w(&in->A, A);
    pack_change_matrix_2x(in->N, &phi);
    pack_yyxx_2x(&in->yyxx, yy, xx);
    jac_addcomponents_4x2x1w(&in->U, &in->V, &in->W,
                            &in->PX, &in->PY, &in->PZ,
                            &in->QX, &in->QY, &in->QZ, &in->A);
    if (round & 1) {
        fp8_t *packed[] = { &in->PX, &in->PY, &in->PZ,
            &in->QX, &in->QY, &in->QZ, &in->A, &in->U, &in->V, &in->W,
            &in->yyxx.re, &in->yyxx.im };
        for (size_t i = 0; i < sizeof(packed) / sizeof(packed[0]); i++) {
            gluing_compare_add_p(packed[i]);
        }
        for (int col = 0; col < THETA_MATRIX_COLUMNS; col++) {
            gluing_compare_add_p(&in->N[col].re);
            gluing_compare_add_p(&in->N[col].im);
        }
    }
    return 1;
}

static int
gluing_compare_double_order(const void *left, const void *right)
{
    const double a = *(const double *)left;
    const double b = *(const double *)right;
    return (a > b) - (a < b);
}
static double
gluing_compare_median(double *samples, int count)
{
    qsort(samples, (size_t)count, sizeof(*samples), gluing_compare_double_order);
    if (count & 1) {
        return samples[count / 2];
    }
    return (samples[count / 2 - 1] + samples[count / 2]) / 2.0;
}
static int
audit_raw(const theta_point_2x51_t *out)
{
    for(int part=0;part<2;part++) for(int lane=0;lane<8;lane++) {
        fp_vec_t a;
        get_channel_8x1w(a,part?&out->c.im:&out->c.re,lane);
        for(int k=0;k<FP51_LIMBS;k++) if(a[k]>>FP51_RADIX) return 0;
        int below=0;
        for(int k=FP51_LIMBS-1;k>=0;k--) if(a[k]!=P51_X2[k]) {below=a[k]<P51_X2[k];break;}
        if(!below) return 0;
    }
    return 1;
}
