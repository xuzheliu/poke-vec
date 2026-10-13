#include "hd-fair.h"
#include "split-vector.h"

/* Same ten public matrices and fixed-order selection as the vector entry. */
static const int8_t split_coeff[10][16] = {
    {1,2,1,2, 1,-2,-1,2, 1,2,-1,-2, -1,2,-1,2},
    {1,0,0,0, 0,0,0,1, 0,0,1,0, 0,-1,0,0},
    {1,0,0,0, 0,1,0,0, 0,0,0,1, 0,0,-1,0},
    {1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,-1},
    {1,1,1,1, 1,-1,-1,1, 1,1,-1,-1, -1,1,-1,1},
    {1,0,0,0, 0,1,0,0, 0,0,0,1, 0,0,1,0},
    {1,1,1,1, 1,-1,1,-1, 1,-1,-1,1, -1,-1,1,1},
    {1,1,1,1, 1,-1,1,-1, 1,-1,-1,1, 1,1,-1,-1},
    {1,1,1,1, 1,-1,1,-1, 1,1,-1,-1, -1,1,1,-1},
    {1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1}
};

static uint32_t
split_mask(const theta_point_t *A)
{
    static const int even[10][2] = {{0,0},{0,1},{0,2},{0,3},{1,0},{1,2},{2,0},{2,1},{3,0},{3,3}};
    static const int chi[4][4] = {{1,1,1,1},{1,-1,1,-1},{1,1,-1,-1},{1,-1,-1,1}};
    fp2_t products[4][4], sum;
    uint32_t mask = 0;
    /* Four squares and six distinct cross-products, reused by all ten tests. */
    for (int i = 0; i < 4; i++) {
        fp2_sqr(&products[i][i], theta_coord_const(A, i));
        for (int j = i + 1; j < 4; j++) {
            fp2_mul(&products[i][j], theta_coord_const(A, i), theta_coord_const(A, j));
            products[j][i] = products[i][j];
        }
    }
    for (int i = 0; i < 10; i++) {
        fp2_set_zero(&sum);
        for (int j = 0; j < 4; j++) {
            if (chi[even[i][0]][j] > 0) fp2_add(&sum, &sum, &products[j][j ^ even[i][1]]);
            else fp2_sub(&sum, &sum, &products[j][j ^ even[i][1]]);
        }
        mask |= (uint32_t)!!fp2_is_zero(&sum) << i;
    }
    return mask;
}

static void
split_matrix(fp2_t M[4][4], uint32_t mask, const fp2_t constants[5])
{
    for (int row = 0; row < 4; row++)
        for (int col = 0; col < 4; col++) fp2_set_zero(&M[row][col]);
    for (int k = 0; k < 10; k++) {
        uint32_t select = 0u - ((mask >> k) & 1u);
        for (int row = 0; row < 4; row++)
            for (int col = 0; col < 4; col++)
                fp2_select(&M[row][col], &M[row][col],
                    &constants[split_coeff[k][4 * row + col] + 2], select);
    }
}

static void
split_action(theta_point_t *out, const theta_point_t *P, const fp2_t M[4][4])
{
    theta_point_t result;
    fp2_t t;
    for (int row = 0; row < 4; row++) {
        fp2_t *v = theta_coord(&result, row);
        fp2_mul(v, theta_coord_const(P, 0), &M[row][0]);
        for (int col = 1; col < 4; col++) {
            fp2_mul(&t, theta_coord_const(P, col), &M[row][col]);
            fp2_add(v, v, &t);
        }
    }
    *out = result;
}

static void
split_scalar(ec_point_t curves[2], theta_couple_point_t points[6],
             const theta_point_t *A, const theta_point_t P[6], const fp2_t constants[5])
{
    fp2_t M[4][4];
    theta_structure_t B;
    theta_point_t parameters, Q;
    split_matrix(M, split_mask(A), constants);
    split_action(&B.null_point, A, M);
    theta_to_product_scalar(&parameters, &B.null_point); /* 6S, common y^4 reused. */
    curves[0].x = parameters.x; curves[0].z = parameters.y;
    curves[1].x = parameters.z; curves[1].z = parameters.t;
    for (int i = 0; i < 6; i++) {
        split_action(&Q, &P[i], M);
        theta_point_to_montgomery_point(&points[i], &Q, &B);
    }
}

static int
split_check(const theta_point_t *A, const theta_point_t P[6], const fp2_t constants[5])
{
    theta_structure_t domain = {0};
    theta_splitting_t oracle = {0};
    theta_couple_curve_t curve;
    theta_couple_point_t want[6], scalar[6], got[6];
    ec_point_t scalar_curve[2];
    ec_point_51t curves[2], point1[6], point2[6];
    theta_point_2x51_t packed_A, slots[3];
    theta_point_t pair[2], Q;
    domain.null_point = *A;
    int index = splitting_comput(&oracle, &domain);
    /* The scalar sqrt may return -i. Match the vector's fixed +i coordinate
     * convention before comparing coordinates, retaining the oracle formulas. */
    if (index == 1 && fp2_is_equal(&oracle.M01, &constants[0])) {
        fp2_t *entries[16] = {
            &oracle.M00, &oracle.M01, &oracle.M02, &oracle.M03,
            &oracle.M10, &oracle.M11, &oracle.M12, &oracle.M13,
            &oracle.M20, &oracle.M21, &oracle.M22, &oracle.M23,
            &oracle.M30, &oracle.M31, &oracle.M32, &oracle.M33
        };
        for (int i = 0; i < 16; i++) fp2_conj(entries[i], entries[i]);
        apply_isomorphism(&oracle.B.null_point, &oracle, A);
    }
    uint32_t mask = split_mask(A);
    if (index < 1 || mask != (1u << (index - 1))) return 0;
    pair[0] = pair[1] = *A;
    pack_2x(&packed_A, pair);
    if (get_index_splitting_zero_mask_1x(&packed_A) != mask) return 0;
    /* The chain's null has only its high half live. */
    for (int i = 0; i < FP51_LIMBS; i++) {
        packed_A.c.re.limb[i] = VZMOV(0xf0, packed_A.c.re.limb[i]);
        packed_A.c.im.limb[i] = VZMOV(0xf0, packed_A.c.im.limb[i]);
    }
    for (int i = 0; i < 3; i++) pack_2x(&slots[i], &P[2 * i]);
    split_vector(curves, point1, point2, &packed_A, slots);
    split_scalar(scalar_curve, scalar, A, P, constants);
    for (int i = 0; i < 14; i++) {
        const ec_point_51t *p = i < 2 ? &curves[i] : i < 8 ? &point1[i - 2] : &point2[i - 8];
        const fp2_vec_t *coords[2] = {&p->X, &p->Z};
        for (int c = 0; c < 2; c++) {
            for (int part = 0; part < 2; part++) {
                fp_vec_t raw;
                memcpy(raw, part ? coords[c]->im : coords[c]->re, sizeof raw);
                for (int j = 0; j < FP51_LIMBS; j++) if (raw[j] >> FP51_RADIX) return 0;
                if (!fp51_lt_p_local(raw)) fp51_sub_p_once_local(raw);
                if (!fp51_lt_p_local(raw)) return 0;
            }
        }
    }
    theta_product_structure_to_elliptic_product(&curve, &oracle.B);
    if (!compare_curve_to_product_curve51("split vector curve", curves, &curve)) return 0;
    for (int i = 0; i < 2; i++) {
        const ec_curve_t *E = i ? &curve.E2 : &curve.E1;
        fp2_t left, right;
        fp2_mul(&left, &scalar_curve[i].x, &E->C);
        fp2_mul(&right, &scalar_curve[i].z, &E->A);
        if (!fp2_is_equal(&left, &right) || fp2_is_zero(&scalar_curve[i].z)) return 0;
    }
    for (int i = 0; i < 6; i++) {
        apply_isomorphism(&Q, &oracle, &P[i]);
        theta_point_to_montgomery_point(&want[i], &Q, &oracle.B);
        for (int e = 0; e < 2; e++) {
            ec_point_51t *v = e ? &point2[i] : &point1[i];
            for (int j = 0; j < FP51_LIMBS; j++)
                if ((v->X.re[j] | v->X.im[j] | v->Z.re[j] | v->Z.im[j]) >> FP51_RADIX) return 0;
        }
        montgomery51_to_couple(&got[i], &point1[i], &point2[i]);
        for (int e = 0; e < 2; e++) {
            ec_point_t *g = e ? &got[i].P2 : &got[i].P1;
            ec_point_t *s = e ? &scalar[i].P2 : &scalar[i].P1;
            if ((fp2_is_zero(&g->x) && fp2_is_zero(&g->z)) ||
                (fp2_is_zero(&s->x) && fp2_is_zero(&s->z))) return 0;
        }
    }
    return compare_montgomery_products("split scalar oracle", scalar, want, 6) &&
           compare_montgomery_products("split vector oracle", got, want, 6);
}

/* Preflight only: move one legal product back through each public matrix.
 * The timed fixtures remain the actual terminal chain state and its rescaling. */
static int
split_classes(const theta_point_t *A, const theta_point_t P[6], const fp2_t constants[5])
{
    fp2_t M[4][4], inverse[4][4], aug[4][8], factor, product;
    theta_point_t B, Q[6], T, R[6];
    split_matrix(M, split_mask(A), constants);
    split_action(&B, A, M);
    for (int i = 0; i < 6; i++) split_action(&Q[i], &P[i], M);
    for (int candidate = 0; candidate < 10; candidate++) {
        split_matrix(M, 1u << candidate, constants);
        for (int i = 0; i < 4; i++) {
            for (int j = 0; j < 4; j++) {
                aug[i][j] = M[i][j];
                fp2_set_zero(&aug[i][j + 4]);
            }
            fp2_set_one(&aug[i][i + 4]);
        }
        for (int col = 0; col < 4; col++) {
            int pivot = col;
            while (pivot < 4 && fp2_is_zero(&aug[pivot][col])) pivot++;
            if (pivot == 4) return 0;
            for (int j = 0; j < 8; j++) {
                product = aug[col][j]; aug[col][j] = aug[pivot][j]; aug[pivot][j] = product;
            }
            factor = aug[col][col]; fp2_inv(&factor);
            for (int j = 0; j < 8; j++) fp2_mul(&aug[col][j], &aug[col][j], &factor);
            for (int row = 0; row < 4; row++) {
                if (row == col) continue;
                factor = aug[row][col];
                for (int j = 0; j < 8; j++) {
                    fp2_mul(&product, &factor, &aug[col][j]);
                    fp2_sub(&aug[row][j], &aug[row][j], &product);
                }
            }
        }
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++) inverse[i][j] = aug[i][j + 4];
        split_action(&T, &B, inverse);
        for (int i = 0; i < 6; i++) split_action(&R[i], &Q[i], inverse);
        if (split_mask(&T) != (1u << candidate) || !split_check(&T, R, constants)) {
            fprintf(stderr, "splitting class preflight failed candidate=%d\n", candidate);
            return 0;
        }
    }
    return 1;
}

int
hd_splitting_fair(int reps, int samples, int warmup)
{
    hd_chain_fixture_t input;
    unsigned char seed[48] = "poke-hd-fair-splitting-v1";
    fp2_t constants[5];
    fp2_set_pair(&constants[4], 0, 1); fp2_neg(&constants[0], &constants[4]);
    fp2_set_one(&constants[3]); fp2_neg(&constants[1], &constants[3]); fp2_set_zero(&constants[2]);
    randombytes_init(seed, NULL, 256);
    if (!make_opt_chain_fixture(&input)) return 1;
    split_capture_seen = 0;
    split_capture_active = 1;
    int ok = check_theta_chain_gluing_handoff(&input);
    split_capture_active = 0;
    if (!ok || !split_capture_seen) return 1;
    for (int fixture = 0; fixture < 2; fixture++) {
        theta_point_t A[2], P[6];
        theta_point_2x51_t packed_A, slots[3];
        ec_point_51t curves[2], point1[6], point2[6];
        ec_point_t scalar_curve[2];
        theta_couple_point_t scalar[6];
        unpack_2x(A, &split_capture_null);
        for (int i = 0; i < 3; i++) unpack_2x(&P[2 * i], &split_capture_slots[i]);
        if (!fixture && !split_classes(&A[0], P, constants)) return 1;
        if (fixture) {
            fp2_t scale;
            for (int i = 0; i < 7; i++) {
                fp2_set_pair(&scale, 17 + i, 31 + i);
                theta_point_t *p = i ? &P[i - 1] : &A[0];
                for (int j = 0; j < 4; j++) fp2_mul(theta_coord(p, j), theta_coord(p, j), &scale);
            }
        }
        if (!split_check(&A[0], P, constants)) {
            fprintf(stderr, "splitting complete preflight failed fixture=%d\n", fixture); return 1;
        }
        uint64_t hash = fair_generic_hash_point(UINT64_C(14695981039346656037), &A[0]);
        for (int i = 0; i < 6; i++) hash = fair_generic_hash_point(hash, &P[i]);
        char fixture_name[96];
        snprintf(fixture_name, sizeof fixture_name, "seed-splitting-v1-%s-%016" PRIx64,
                 fixture ? "rescaled" : "chain", hash);
        A[1] = A[0]; pack_2x(&packed_A, A);
        for (int j = 0; j < FP51_LIMBS; j++) {
            packed_A.c.re.limb[j] = VZMOV(0xf0, packed_A.c.re.limb[j]);
            packed_A.c.im.limb[j] = VZMOV(0xf0, packed_A.c.im.limb[j]);
        }
        for (int i = 0; i < 3; i++) pack_2x(&slots[i], &P[2 * i]);
        for (int sample = -warmup; sample < samples; sample++) {
            for (int side = 0; side < 2; side++) {
                int vector = side ^ (sample & 1);
                uint64_t start = HD_FAIR_BEGIN();
                if (vector) {
                    for (int r = 0; r < reps; r++) {
                        split_vector(curves, point1, point2, &packed_A, slots);
                        HD_FAIR_KEEP(curves); HD_FAIR_KEEP(point1); HD_FAIR_KEEP(point2);
                    }
                } else {
                    for (int r = 0; r < reps; r++) {
                        split_scalar(scalar_curve, scalar, &A[0], P, constants);
                        HD_FAIR_KEEP(scalar_curve); HD_FAIR_KEEP(scalar);
                    }
                }
                uint64_t ticks = HD_FAIR_END(start);
                if (sample >= 0) hd_fair_row("splitting-isogeny", vector ? "vector" : "asm",
                    "two-curves-six-xonly-pairs", "prepared-theta-writeback-included",
                    fixture_name, sample,
                    (sample & 1) ? "BA" : "AB", ticks, reps, 6);
            }
        }
    }
    return 0;
}
