#include "hd_opt.h"

static void
gluing_broadcast_product_coord_2x(vfp2_t *out, const vfp2_t *product, int coord)
{
    __m512i idx;

    switch (coord) {
    case 0:
        idx = VSET(7, 7, 7, 7, 3, 3, 3, 3);
        break;
    case 1:
        idx = VSET(6, 6, 6, 6, 2, 2, 2, 2);
        break;
    case 2:
        idx = VSET(5, 5, 5, 5, 1, 1, 1, 1);
        break;
    default:
        idx = VSET(4, 4, 4, 4, 0, 0, 0, 0);
        break;
    }

    for (int i = 0; i < FP52_LIMBS; i++) {
        out->re.limb[i] = VPERMV(idx, product->re.limb[i]);
        out->im.limb[i] = VPERMV(idx, product->im.limb[i]);
    }
}

// INPUT  P.left/P.right : packed operands for two product points.
// OUTPUT out            : channels 7..0 = x0 | y0 | z0 | t0 | x1 | y1 | z1 | t1.
void
gluing_product_to_theta_2x(theta_point_2x52_t *out,
                           const theta_product_point_2x52_t *P,
                           const theta_change_matrix_2x52_t *N)
{
    vfp2_t product, coord, acc, term;

    fp2_mul_8x1x1w(&product, &P->left, &P->right);

    gluing_broadcast_product_coord_2x(&coord, &product, 0);
    fp2_mul_8x1x1w(&acc, &coord, &N->column[0]);

    gluing_broadcast_product_coord_2x(&coord, &product, 1);
    fp2_mul_8x1x1w(&term, &coord, &N->column[1]);
    fp2_add_8x1x1w(&acc, &acc, &term);

    gluing_broadcast_product_coord_2x(&coord, &product, 2);
    fp2_mul_8x1x1w(&term, &coord, &N->column[2]);
    fp2_add_8x1x1w(&acc, &acc, &term);

    gluing_broadcast_product_coord_2x(&coord, &product, 3);
    fp2_mul_8x1x1w(&term, &coord, &N->column[3]);
    fp2_add_8x1x1w(&out->c, &acc, &term);
}
