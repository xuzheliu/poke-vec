#ifdef HD_FAIR_LEVEL
/* Prepared four- and two-torsion coordinates to the complete change matrix. */
#include "hd-fair.h"
#include "basis-vector.h"

extern int hd_gluing_fixture(theta_couple_curve_t *, theta_couple_jac_point_t[2],
                            theta_couple_jac_point_t[2]);

static void
basis_scalar(theta_gluing_t *out, const ec_point_t P[4], const ec_point_t Q[4])
{
    fp2_t xw[4], uz[4], xu[4], wz[4], inverse[8];
    fp2_t m[4][2][2], t[2][2], a, b;

    /* Sixteen products, preserving uz for m11 after the inverse. */
    for (int i = 0; i < 4; i++) {
        fp2_mul(&xw[i], &P[i].x, &Q[i].z);
        fp2_mul(&uz[i], &Q[i].x, &P[i].z);
        fp2_mul(&xu[i], &P[i].x, &Q[i].x);
        fp2_mul(&wz[i], &Q[i].z, &P[i].z);
        inverse[i] = P[i].z;
        fp2_sub(&inverse[i + 4], &xw[i], &uz[i]);
    }
    fp2_batched_inv(inverse, 8); /* BatchInv8 = 21M + I. */
    /* Sixteen products for the four translation matrices. */
    for (int i = 0; i < 4; i++) {
        fp2_mul(&m[i][1][0], &xu[i], &inverse[i + 4]);
        fp2_mul(&a, &P[i].x, &inverse[i]);
        fp2_sub(&m[i][1][0], &m[i][1][0], &a);
        fp2_mul(&m[i][1][1], &uz[i], &inverse[i + 4]);
        fp2_neg(&m[i][0][0], &m[i][1][1]);
        fp2_mul(&m[i][0][1], &wz[i], &inverse[i + 4]);
        fp2_neg(&m[i][0][1], &m[i][0][1]);
    }
    /* Eight products for the first columns of m11*m21 and m12*m22. */
    for (int i = 0; i < 2; i++) {
        for (int row = 0; row < 2; row++) {
            fp2_mul(&a, &m[i][row][0], &m[i + 2][0][0]);
            fp2_mul(&b, &m[i][row][1], &m[i + 2][1][0]);
            fp2_add(&t[i][row], &a, &b);
        }
    }
    /* Twelve products for the first row of N. */
    for (int j = 0; j < 4; j++) {
        fp2_t *v = gluing_matrix_coord(out, 0, j);
        fp2_mul(v, &t[0][j / 2], &t[1][j % 2]);
        fp2_mul(&a, &m[2][j / 2][0], &m[3][j % 2][0]);
        fp2_add(v, v, &a);
        fp2_mul(&a, &m[0][j / 2][0], &m[1][j % 2][0]);
        fp2_add(v, v, &a);
    }
    fp2_set_one(&a); fp2_add(&out->M00, &out->M00, &a);
    /* Twenty-four products for the remaining rows. */
    for (int j = 0; j < 4; j++) {
        fp2_mul(&a, &m[3][j % 2][0], gluing_matrix_coord(out, 0, j & 2));
        fp2_mul(&b, &m[3][j % 2][1], gluing_matrix_coord(out, 0, (j & 2) + 1));
        fp2_add(gluing_matrix_coord(out, 1, j), &a, &b);
    }
    for (int row = 2; row < 4; row++) {
        for (int j = 0; j < 4; j++) {
            fp2_mul(&a, &m[0][j / 2][0], gluing_matrix_coord(out, row - 2, j % 2));
            fp2_mul(&b, &m[0][j / 2][1], gluing_matrix_coord(out, row - 2, j % 2 + 2));
            fp2_add(gluing_matrix_coord(out, row, j), &a, &b);
        }
    }
}

int
hd_basis_fair(int reps, int samples, int warmup)
{
    theta_couple_curve_t E;
    theta_couple_jac_point_t K[2], inputs[2];
    if (!hd_gluing_fixture(&E, K, inputs)) return 1;
    for (int fixture = 0; fixture < 2; fixture++) {
        theta_gluing_t oracle = {0}, scalar = {0}, got = {0};
        theta_couple_point_t K8[2], K4[2];
        ec_point_t P[4], Q[4];
        fp2_t x4[4], z4[4], x2[4], z2[4], scale;
        fp8_t X4, Z4, X2, Z2;
        vfp2_t N[4];
        couple_jac_to_xz(&K8[0], &K[0]); couple_jac_to_xz(&K8[1], &K[1]);
        double_couple_point(&K4[0], &E, &K8[0]);
        double_couple_point(&K4[1], &E, &K8[1]);
        P[0] = K4[0].P1; P[1] = K4[0].P2; P[2] = K4[1].P1; P[3] = K4[1].P2;
        for (int i = 0; i < 4; i++) {
            if (fixture) {
                fp2_set_pair(&scale, 17 + i, 29 + i);
                fp2_mul(&P[i].x, &P[i].x, &scale); fp2_mul(&P[i].z, &P[i].z, &scale);
            }
            ec_dbl(&Q[i], (i & 1) ? &E.E2 : &E.E1, &P[i]);
            x4[i] = P[i].x; z4[i] = P[i].z; x2[i] = Q[i].x; z2[i] = Q[i].z;
        }
        oracle.domain = E;
        oracle.K1_4.P1 = P[0]; oracle.K1_4.P2 = P[1];
        oracle.K2_4.P1 = P[2]; oracle.K2_4.P2 = P[3];
        ref_change_of_basis_fragment(&oracle);
        pack_fp2_4x2x1w(&X4, x4); pack_fp2_4x2x1w(&Z4, z4);
        pack_fp2_4x2x1w(&X2, x2); pack_fp2_4x2x1w(&Z2, z2);
        basis_scalar(&scalar, P, Q); basis_vector(N, &X4, &Z4, &X2, &Z2);
        if (!compare_change_matrix(&scalar, &oracle)) return 1;
        for (int col = 0; col < 4; col++) {
            for (int lane = 0; lane < 8; lane++) {
                fp2_vec_t v;
                fp2_t value;
                get_channel_8x1w(v.re, &N[col].re, 7 - lane);
                get_channel_8x1w(v.im, &N[col].im, 7 - lane);
                for (int j = 0; j < FP51_LIMBS; j++)
                    if ((v.re[j] | v.im[j]) >> FP51_RADIX) return 1;
                for (int part = 0; part < 2; part++) {
                    fp_vec_t raw;
                    memcpy(raw, part ? v.im : v.re, sizeof raw);
                    int bound = lane % 4 == 0 ? 3 : 2;
                    for (int j = 1; j < bound && !fp51_lt_p_local(raw); j++) fp51_sub_p_once_local(raw);
                    if (!fp51_lt_p_local(raw)) return 1;
                }
                fp2_51to64_lazy(&value, &v);
                if (!fp2_is_equal(&value, gluing_matrix_coord(&oracle, lane % 4, col))) return 1;
                *gluing_matrix_coord(&got, lane % 4, col) = value;
            }
        }
        if (!compare_change_matrix(&got, &oracle)) return 1;
        uint64_t hash = UINT64_C(14695981039346656037);
        for (int i = 0; i < 4; i++) {
            const fp2_t *values[4] = {&P[i].x, &P[i].z, &Q[i].x, &Q[i].z};
            for (int j = 0; j < 4; j++) {
                const unsigned char *bytes = (const unsigned char *)values[j];
                for (size_t b = 0; b < sizeof(fp2_t); b++) {
                    hash ^= bytes[b]; hash *= UINT64_C(1099511628211);
                }
            }
        }
        char fixture_name[96];
        snprintf(fixture_name, sizeof fixture_name, "seed-basis-v1-%s-%016" PRIx64,
                 fixture ? "rescaled" : "chain", hash);
        for (int sample = -warmup; sample < samples; sample++) {
            for (int side = 0; side < 2; side++) {
                int vector = side ^ (sample & 1);
                uint64_t start = HD_FAIR_BEGIN();
                if (vector) {
                    for (int r = 0; r < reps; r++) {
                        basis_vector(N, &X4, &Z4, &X2, &Z2); HD_FAIR_KEEP(N);
                    }
                } else {
                    for (int r = 0; r < reps; r++) {
                        basis_scalar(&scalar, P, Q); HD_FAIR_KEEP(scalar);
                    }
                }
                uint64_t ticks = HD_FAIR_END(start);
                if (sample >= 0) hd_fair_row("changeofbasis", vector ? "vector" : "asm",
                    "matrix-N", "prepared-K4-K2-BatchInv8-included",
                    fixture_name, sample,
                    (sample & 1) ? "BA" : "AB", ticks, reps, 1);
            }
        }
    }
    return 0;
}

#endif
