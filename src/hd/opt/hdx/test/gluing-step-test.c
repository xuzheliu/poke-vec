#include <bench.h>
#include <curve.h>
#include <hd.h>
#include <hd_opt.h>
#include <theta_isogenies.h>

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

void base_change(theta_point_t *out, const theta_gluing_t *phi, const theta_couple_point_t *T);

static volatile uint64_t bench_sink;

static fp2_t *
theta_coord(theta_point_t *P, int idx)
{
    switch (idx) {
    case 0:
        return &P->x;
    case 1:
        return &P->y;
    case 2:
        return &P->z;
    default:
        return &P->t;
    }
}

static const fp2_t *
theta_coord_const(const theta_point_t *P, int idx)
{
    switch (idx) {
    case 0:
        return &P->x;
    case 1:
        return &P->y;
    case 2:
        return &P->z;
    default:
        return &P->t;
    }
}

static fp2_t *
gluing_matrix_coord(theta_gluing_t *phi, int row, int col)
{
    switch (4 * row + col) {
    case 0:
        return &phi->M00;
    case 1:
        return &phi->M01;
    case 2:
        return &phi->M02;
    case 3:
        return &phi->M03;
    case 4:
        return &phi->M10;
    case 5:
        return &phi->M11;
    case 6:
        return &phi->M12;
    case 7:
        return &phi->M13;
    case 8:
        return &phi->M20;
    case 9:
        return &phi->M21;
    case 10:
        return &phi->M22;
    case 11:
        return &phi->M23;
    case 12:
        return &phi->M30;
    case 13:
        return &phi->M31;
    case 14:
        return &phi->M32;
    default:
        return &phi->M33;
    }
}

static const fp2_t *
gluing_matrix_coord_const(const theta_gluing_t *phi, int row, int col)
{
    switch (4 * row + col) {
    case 0:
        return &phi->M00;
    case 1:
        return &phi->M01;
    case 2:
        return &phi->M02;
    case 3:
        return &phi->M03;
    case 4:
        return &phi->M10;
    case 5:
        return &phi->M11;
    case 6:
        return &phi->M12;
    case 7:
        return &phi->M13;
    case 8:
        return &phi->M20;
    case 9:
        return &phi->M21;
    case 10:
        return &phi->M22;
    case 11:
        return &phi->M23;
    case 12:
        return &phi->M30;
    case 13:
        return &phi->M31;
    case 14:
        return &phi->M32;
    default:
        return &phi->M33;
    }
}

static void
fp2_set_pair(fp2_t *x, digit_t re, digit_t im)
{
    fp_set_small(&x->re, re);
    fp_set_small(&x->im, im);
}

static void
fp2_64to52(fp2_52t *out, const fp2_t *in)
{
    mp_64to52(&out->re, &in->re);
    mp_64to52(&out->im, &in->im);
}

static void
fp2_52to64(fp2_t *out, const fp2_52t *in)
{
    mp_52to64(&out->re, &in->re);
    mp_52to64(&out->im, &in->im);
}

static void
pack_product_point_2x(theta_product_point_2x52_t *out, const theta_couple_point_t T[2])
{
    fp2_t x1[2], z1[2], x2[2], z2[2];
    fp2_52t X1[2], Z1[2], X2[2], Z2[2];

    for (int p = 0; p < 2; p++) {
        if (fp2_is_zero(&T[p].P1.x) && fp2_is_zero(&T[p].P1.z)) {
            fp2_set_one(&x1[p]);
        } else {
            fp2_copy(&x1[p], &T[p].P1.x);
        }
        if (fp2_is_zero(&T[p].P2.x) && fp2_is_zero(&T[p].P2.z)) {
            fp2_set_one(&x2[p]);
        } else {
            fp2_copy(&x2[p], &T[p].P2.x);
        }
        fp2_copy(&z1[p], &T[p].P1.z);
        fp2_copy(&z2[p], &T[p].P2.z);
        fp2_64to52(&X1[p], &x1[p]);
        fp2_64to52(&Z1[p], &z1[p]);
        fp2_64to52(&X2[p], &x2[p]);
        fp2_64to52(&Z2[p], &z2[p]);
    }

    for (int i = 0; i < FP52_LIMBS; i++) {
        out->left.re.limb[i] = _SET(X1[0].re[i], X1[0].re[i], Z1[0].re[i], Z1[0].re[i],
                                    X1[1].re[i], X1[1].re[i], Z1[1].re[i], Z1[1].re[i]);
        out->left.im.limb[i] = _SET(X1[0].im[i], X1[0].im[i], Z1[0].im[i], Z1[0].im[i],
                                    X1[1].im[i], X1[1].im[i], Z1[1].im[i], Z1[1].im[i]);
        out->right.re.limb[i] = _SET(X2[0].re[i], Z2[0].re[i], X2[0].re[i], Z2[0].re[i],
                                     X2[1].re[i], Z2[1].re[i], X2[1].re[i], Z2[1].re[i]);
        out->right.im.limb[i] = _SET(X2[0].im[i], Z2[0].im[i], X2[0].im[i], Z2[0].im[i],
                                     X2[1].im[i], Z2[1].im[i], X2[1].im[i], Z2[1].im[i]);
    }
}

static void
pack_change_matrix_2x(theta_change_matrix_2x52_t *out, const theta_gluing_t *phi)
{
    fp2_52t M[4][4];

    for (int row = 0; row < 4; row++) {
        for (int col = 0; col < 4; col++) {
            fp2_64to52(&M[row][col], gluing_matrix_coord_const(phi, row, col));
        }
    }
    for (int col = 0; col < 4; col++) {
        for (int i = 0; i < FP52_LIMBS; i++) {
            out->column[col].re.limb[i] = _SET(M[0][col].re[i], M[1][col].re[i], M[2][col].re[i], M[3][col].re[i],
                                               M[0][col].re[i], M[1][col].re[i], M[2][col].re[i], M[3][col].re[i]);
            out->column[col].im.limb[i] = _SET(M[0][col].im[i], M[1][col].im[i], M[2][col].im[i], M[3][col].im[i],
                                               M[0][col].im[i], M[1][col].im[i], M[2][col].im[i], M[3][col].im[i]);
        }
    }
}

static void
unpack_2x(theta_point_t P[2], const theta_point_2x52_t *in)
{
    const int ch[2][4] = { { 7, 6, 5, 4 }, { 3, 2, 1, 0 } };
    fp2_52t p[2][4];

    for (int point = 0; point < 2; point++) {
        for (int coord = 0; coord < 4; coord++) {
            get_channel_8x1w(p[point][coord].re, &in->c.re, ch[point][coord]);
            get_channel_8x1w(p[point][coord].im, &in->c.im, ch[point][coord]);
            fp2_52to64(theta_coord(&P[point], coord), &p[point][coord]);
        }
    }
}

static int
compare_theta_pair(const theta_point_t got[2], const theta_point_t want[2])
{
    for (int point = 0; point < 2; point++) {
        for (int coord = 0; coord < 4; coord++) {
            if (!fp2_is_equal(theta_coord_const(&got[point], coord), theta_coord_const(&want[point], coord))) {
                printf("ProductToTheta2x mismatch point=%d coord=%d\n", point, coord);
                return 0;
            }
        }
    }
    return 1;
}

static uint64_t
bench_scalar_base_change(const theta_gluing_t *phi, const theta_couple_point_t T[2], int reps)
{
    theta_point_t out[2];
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        base_change(&out[0], phi, &T[0]);
        base_change(&out[1], phi, &T[1]);
        bench_sink ^= out[0].x.re[0];
        bench_sink ^= out[1].x.re[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_gluing_2x(const theta_product_point_2x52_t *packed_T,
                const theta_change_matrix_2x52_t *packed_N,
                int reps)
{
    theta_point_2x52_t out;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        gluing_product_to_theta_2x(&out, packed_T, packed_N);
        bench_sink ^= ((uint64_t *)&out.c.re.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static void
make_matrix(theta_gluing_t *phi, int round)
{
    memset(phi, 0, sizeof(*phi));
    for (int row = 0; row < 4; row++) {
        for (int col = 0; col < 4; col++) {
            fp2_set_pair(gluing_matrix_coord(phi, row, col),
                         (digit_t)(3 + 17 * round + 11 * row + 5 * col),
                         (digit_t)(7 + 19 * round + 13 * row + 3 * col));
        }
    }
}

static void
make_product_points(theta_couple_point_t T[2], int round)
{
    memset(T, 0, 2 * sizeof(*T));
    fp2_set_pair(&T[0].P1.x, (digit_t)(2 + round), (digit_t)(3 + 2 * round));
    fp2_set_pair(&T[0].P1.z, (digit_t)(5 + 3 * round), (digit_t)(7 + round));
    fp2_set_pair(&T[0].P2.x, (digit_t)(11 + round), (digit_t)(13 + 2 * round));
    fp2_set_pair(&T[0].P2.z, (digit_t)(17 + 3 * round), (digit_t)(19 + round));

    if (round == 1) {
        fp2_set_zero(&T[1].P1.x);
        fp2_set_zero(&T[1].P1.z);
    } else {
        fp2_set_pair(&T[1].P1.x, (digit_t)(23 + round), (digit_t)(29 + 2 * round));
        fp2_set_pair(&T[1].P1.z, (digit_t)(31 + 3 * round), (digit_t)(37 + round));
    }
    fp2_set_pair(&T[1].P2.x, (digit_t)(41 + round), (digit_t)(43 + 2 * round));
    fp2_set_pair(&T[1].P2.z, (digit_t)(47 + 3 * round), (digit_t)(53 + round));
}

int
main(int argc, char **argv)
{
    int reps = argc > 1 ? atoi(argv[1]) : 20000;
    theta_gluing_t phi;
    theta_couple_point_t T[2];
    theta_point_t want[2], got[2];
    theta_product_point_2x52_t packed_T;
    theta_change_matrix_2x52_t packed_N;
    theta_point_2x52_t packed_out;

    for (int round = 0; round < 6; round++) {
        make_matrix(&phi, round);
        make_product_points(T, round);

        base_change(&want[0], &phi, &T[0]);
        base_change(&want[1], &phi, &T[1]);

        pack_product_point_2x(&packed_T, T);
        pack_change_matrix_2x(&packed_N, &phi);
        gluing_product_to_theta_2x(&packed_out, &packed_T, &packed_N);
        unpack_2x(got, &packed_out);

        if (!compare_theta_pair(got, want)) {
            printf("round=%d\n", round);
            return 1;
        }
    }
    printf("hd gluing ProductToTheta2x matches ref base_change\n");

    make_matrix(&phi, 0);
    make_product_points(T, 0);
    pack_product_point_2x(&packed_T, T);
    pack_change_matrix_2x(&packed_N, &phi);

    uint64_t scalar_cycles = bench_scalar_base_change(&phi, T, reps);
    uint64_t gluing_2x_cycles = bench_gluing_2x(&packed_T, &packed_N, reps);
    double scalar_batch = (double)scalar_cycles / (double)reps;
    double gluing_2x_batch = (double)gluing_2x_cycles / (double)reps;

    printf("hd gluing_step avg %s: ref_scalar_2point_batch=%.2f ref_scalar_point=%.2f gluing_2x_batch=%.2f gluing_2x_point=%.2f speedup=%.2fx reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           scalar_batch,
           scalar_batch / 2.0,
           gluing_2x_batch,
           gluing_2x_batch / 2.0,
           scalar_batch / gluing_2x_batch,
           reps,
           bench_sink);
    return 0;
}
