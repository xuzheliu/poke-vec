#ifndef POKE_MODIFIED_H
#define POKE_MODIFIED_H

#include <stddef.h>

#include <ec.h>
#include <intbig.h>

void poke_modified_ladder3pt(ec_point_t *result,
                             const digit_t *scalar,
                             size_t scalar_bits,
                             const ec_point_t *P,
                             const ec_point_t *Q,
                             const ec_point_t *PmQ,
                             const ec_curve_t *curve);

int matrix_application_three_basis_modified(ec_basis_t *basis,
                                            ec_curve_t *curve,
                                            ibz_mat_2x2_t *matrix,
                                            int exponent);

#endif
