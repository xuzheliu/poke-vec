#include <curve_extras.h>
#include <ec.h>
#include <endomorphism_action.h>
#include <id2iso.h>
#include <poke_modified.h>
#include <quaternion.h>
#include <torsion_constants.h>

#include <stdio.h>

static void
set_matrix(ibz_mat_2x2_t *mat, const int64_t entries[4])
{
    ibz_set(&(*mat)[0][0], entries[0]);
    ibz_set(&(*mat)[0][1], entries[1]);
    ibz_set(&(*mat)[1][0], entries[2]);
    ibz_set(&(*mat)[1][1], entries[3]);
}

static int
points_are_equal(const ec_point_t *left, const ec_point_t *right)
{
    if (ec_is_zero(left) || ec_is_zero(right)) {
        return ec_is_zero(left) && ec_is_zero(right);
    }
    return ec_is_equal(left, right);
}

static int
bases_are_equal(const ec_basis_t *left, const ec_basis_t *right)
{
    return points_are_equal(&left->P, &right->P) &&
           points_are_equal(&left->Q, &right->Q) &&
           points_are_equal(&left->PmQ, &right->PmQ);
}

int
main(void)
{
    static const int64_t cases[][4] = {
        { 1, 0, 0, 1 },
        { 0, 1, 1, 0 },
        { 2, -1, 3, 5 },
        { 0, 0, 0, 0 },
    };

    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        ec_basis_t expected = BASIS_THREE;
        ec_basis_t actual = BASIS_THREE;
        ec_curve_t expected_curve = CURVE_E0;
        ec_curve_t actual_curve = CURVE_E0;
        ibz_mat_2x2_t expected_matrix;
        ibz_mat_2x2_t actual_matrix;

        ibz_mat_2x2_init(&expected_matrix);
        ibz_mat_2x2_init(&actual_matrix);
        set_matrix(&expected_matrix, cases[i]);
        set_matrix(&actual_matrix, cases[i]);

        matrix_application_three_basis(&expected,
                                       &expected_curve,
                                       &expected_matrix,
                                       POWER_OF_3);
        if (!matrix_application_three_basis_modified(&actual,
                                                     &actual_curve,
                                                     &actual_matrix,
                                                     POWER_OF_3)) {
            printf("modified matrix application failed for case %zu\n", i);
            return 1;
        }
        if (!bases_are_equal(&actual, &expected)) {
            printf("modified matrix application mismatch for case %zu "
                   "(P=%d Q=%d PmQ=%d; expected/input=%d,%d,%d; "
                   "actual/input=%d,%d,%d)\n",
                   i,
                   ec_is_equal(&actual.P, &expected.P),
                   ec_is_equal(&actual.Q, &expected.Q),
                   ec_is_equal(&actual.PmQ, &expected.PmQ),
                   ec_is_equal(&expected.P, &BASIS_THREE.P),
                   ec_is_equal(&expected.Q, &BASIS_THREE.Q),
                   ec_is_equal(&expected.PmQ, &BASIS_THREE.PmQ),
                   ec_is_equal(&actual.P, &BASIS_THREE.P),
                   ec_is_equal(&actual.Q, &BASIS_THREE.Q),
                   ec_is_equal(&actual.PmQ, &BASIS_THREE.PmQ));
            return 1;
        }

        ibz_mat_2x2_finalize(&actual_matrix);
        ibz_mat_2x2_finalize(&expected_matrix);
    }

    printf("modified x-only three-basis matrix application: PASS\n");
    return 0;
}
