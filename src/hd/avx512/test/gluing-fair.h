/* Included after the backend's correctness helpers. */
#ifndef HD_GLUING_FAIR_H
#define HD_GLUING_FAIR_H
#ifdef HD_FAIR_LEVEL
#include "hd-fair.h"

/* Legal projective outputs cannot be the all-zero tuple. Keep the broader
 * legacy comparator unchanged for its synthetic algebra fixtures. */
static int
gluing_fair_pair_nonzero(const theta_point_t P[2])
{
    for (int point = 0; point < 2; point++) {
        if (fp2_is_zero(&P[point].x) && fp2_is_zero(&P[point].y) &&
            fp2_is_zero(&P[point].z) && fp2_is_zero(&P[point].t)) {
            fprintf(stderr, "fair gluing all-zero projective output point=%d\n", point);
            return 0;
        }
    }
    return 1;
}

static int
gluing_fair_pair_equal(const theta_point_t got[2], const theta_point_t want[2])
{
    return gluing_fair_pair_nonzero(got) && gluing_fair_pair_nonzero(want) &&
           compare_theta_pair(got, want);
}

static int
gluing_fair_pair_projective(const theta_point_t got[2], const theta_point_t want[2])
{
    return gluing_fair_pair_nonzero(got) && gluing_fair_pair_nonzero(want) &&
           compare_theta_pair_projective(got, want);
}

#if HD_FAIR_LEVEL == 5
extern int hd_gluing_fixture(theta_couple_curve_t *E,
                            theta_couple_jac_point_t K[2],
                            theta_couple_jac_point_t P[2]);
#endif

/* Scalar schedules consume the same mathematical coordinates and prepared
 * N/I/J as the vector entries. Scalar record generation is only an oracle. */
static void
gluing_scalar_product(theta_point_t *out, const theta_couple_point_t *P,
                       const theta_gluing_t *N)
{
    fp2_t tensor[4];
    fp2_mul(&tensor[0], &P->P1.x, &P->P2.x);
    fp2_mul(&tensor[1], &P->P1.x, &P->P2.z);
    fp2_mul(&tensor[2], &P->P1.z, &P->P2.x);
    fp2_mul(&tensor[3], &P->P1.z, &P->P2.z);
    apply_change_matrix(out, N, tensor);
}

static void
gluing_scalar_codomain(fp2_t L[8], const theta_couple_point_t P[2],
                        const theta_gluing_t *N)
{
    theta_point_t F[2];
    gluing_scalar_product(&F[0], &P[0], N);
    gluing_scalar_product(&F[1], &P[1], N);
    to_squared_theta(&F[0], &F[0]); to_squared_theta(&F[1], &F[1]);
    fp2_mul(&L[0], &F[0].x, &F[1].x); /* alpha */
    fp2_mul(&L[1], &F[0].y, &F[1].x); /* beta */
    fp2_mul(&L[2], &F[0].x, &F[1].z); /* gamma */
    fp2_set_zero(&L[3]);
    fp2_mul(&L[4], &F[0].y, &F[1].z); /* alpha_inv, projective */
    L[5] = L[2]; L[6] = L[1];
    fp2_mul(&L[7], &F[0].z, &F[1].x); /* eta */
#if HD_FAIR_LEVEL == 5
    /* Level V returns eta in lane 3 and zero in lane 7. */
    L[3] = L[7]; fp2_set_zero(&L[7]);
#endif
}

static void
gluing_scalar_eval(theta_point_t out[2], const jac_point_t P[4],
                    const jac_point_t Q[4], const ec_curve_t curves[4],
                    const fp2_t yy[2], const fp2_t xx[2], const theta_gluing_t *N)
{
    add_components_t comp[4];
    for (int lane = 0; lane < 4; ++lane)
        jac_to_xz_add_components(&comp[lane], &P[lane], &Q[lane], &curves[lane]);
    ref_gluing_eval_components(out, comp, yy, xx, N);
}

static void
gluing_scalar_special(theta_point_t out[2], const theta_couple_point_t P[2],
                       const theta_point_t *I, const theta_gluing_t *N)
{
    for (int point = 0; point < 2; ++point) {
        theta_point_t t;
        gluing_scalar_product(&t, &P[point], N);
        to_squared_theta(&t, &t);
        for (int c = 0; c < 4; ++c)
            fp2_mul(theta_coord(&t, c), theta_coord(&t, c), theta_coord_const(I, c));
        hadamard(&out[point], &t);
    }
}

/* This is the native vector return boundary. Exporting L is preflight-only. */
#if HD_FAIR_LEVEL == 5
#define GLUING_FAIR_CODOMAIN(L,P,N) gluing_codomain1x8x1x1w(L, NULL, P, N)
#else
#define GLUING_FAIR_CODOMAIN(L,P,N) gluing_codomain1x8x1x1w(L, P, N)
#endif

static void
gluing_fair_unpack_L(fp2_t lanes[8], const vfp2_t *L)
{
    fp2_vec_t lane;
    for (int i = 0; i < 8; i++) {
        get_channel_8x1w(lane.re, &L->re, 7 - i);
        get_channel_8x1w(lane.im, &L->im, 7 - i);
        fp2_51to64_lazy(&lanes[i], &lane);
    }
}

/* Replay the raw construction intermediates only during preflight. Check
 * carry/range contracts before any scalar export can normalize them. */
static int
gluing_fair_intermediates(const vfp2_t product[THETA_PRODUCT_2X_WORDS],
                          const vfp2_t N[THETA_MATRIX_COLUMNS],
                          const theta_gluing_t *phi)
{
    theta_point_2x51_t packed, frame;
    theta_point_t got[2], want[2];
    want[0] = want[1] = phi->precomputation;
    pack_theta_point_2x(&frame, want);
    gluing_product_to_theta_2x(&packed, product, N);
    if (!check_vfp2_lt8p_local("fair raw ProductToTheta", &packed.c) ||
        !check_gluing_consumer(&packed, &frame.c)) return 0;
    unpack_2x(got, &packed);
    want[0] = phi->T1_8; want[1] = phi->T2_8;
    if (!gluing_fair_pair_projective(got, want)) return 0;
#if HD_FAIR_LEVEL == 5
    vfp2_t L;
    theta_point_2x51_t squared;
    gluing_codomain1x8x1x1w(&L, &squared, product, N);
    if (!check_vfp2_lt8p_local("fair raw squared theta", &squared.c) ||
        !fp8_is_lt_np_local(&squared.c.re, 4) ||
        !fp8_is_lt_np_local(&squared.c.im, 4) ||
        !check_vfp2_lt8p_local("fair raw codomain L", &L)) return 0;
    unpack_2x(got, &squared);
    to_squared_theta(&want[0], &phi->T1_8);
    to_squared_theta(&want[1], &phi->T2_8);
    if (!gluing_fair_pair_projective(got, want)) return 0;
#endif
    return 1;
}

int
hd_gluing_fair(int reps, int samples, int warmup)
{
    if (reps < 1 || samples < 1 || warmup < 0) return 1;
    const char *codomain_case = "gluing-codomain-fixed-N";
    const char *codomain_cache = "prepared-native-N";
    for (int validate = 1; validate >= 0; validate--)
    for (int fixture = 0; fixture < 2; fixture++) {
#if HD_FAIR_LEVEL == 5
        const char *fixture_name = fixture ? "seed-poke-hd-fair-gluing-v1-rescaled" : "seed-poke-hd-fair-gluing-v1";
#else
        const char *fixture_name = fixture ? "real-rescaled" : "real-basis";
#endif
        theta_gluing_t phi;
        jac_point_t P[4], K[4];
        fp2_t A[4], yy[2], xx[2];
        theta_couple_jac_point_t inputs[2], kernels[2];
        gluing_compare_inputs_t in;
        theta_point_t want[2], got[2], scalar_out[2];
        theta_point_2x51_t vector_out, sqisign_out;
#if HD_FAIR_LEVEL == 5
        theta_couple_curve_t fixture_domain;
        if (!hd_gluing_fixture(&fixture_domain, kernels, inputs)) return 1;
        gluing_comput(&phi, &fixture_domain, &kernels[0], &kernels[1]);
        phi.domain = fixture_domain;
        P[0] = inputs[0].P1; P[1] = inputs[0].P2;
        P[2] = inputs[1].P1; P[3] = inputs[1].P2;
        K[0] = K[2] = kernels[0].P1; K[1] = K[3] = kernels[0].P2;
        A[0] = A[2] = phi.domain.E1.A; A[1] = A[3] = phi.domain.E2.A;
        theta_point_t fixture_F[2];
        to_squared_theta(&fixture_F[0], &phi.T1_8);
        to_squared_theta(&fixture_F[1], &phi.T2_8);
        fp2_mul(&yy[0], theta_coord(&fixture_F[0], 1 ^ phi.zero_idx), theta_coord(&fixture_F[1], 3 ^ phi.zero_idx));
        fp2_mul(&xx[0], theta_coord(&fixture_F[0], 3 ^ phi.zero_idx), theta_coord(&fixture_F[1], 1 ^ phi.zero_idx));
        yy[1] = yy[0]; xx[1] = xx[0];
#else
        if (!make_real_gluing_eval_fixture(&phi, P, K, A, yy, xx)) return 1;
#endif
        if (fixture) {
            for (int i = 0; i < 4; i++) gluing_compare_rescale(&P[i], 37 + i);
        }
        inputs[0].P1 = P[0]; inputs[0].P2 = P[1];
        inputs[1].P1 = P[2]; inputs[1].P2 = P[3];
#if HD_FAIR_LEVEL != 5
        kernels[0].P1 = K[0]; kernels[0].P2 = K[1];
        kernels[1].P1 = K[1]; kernels[1].P2 = K[0];
#endif
        if (fixture) {
            gluing_compare_rescale(&kernels[0].P1, 71);
            gluing_compare_rescale(&kernels[0].P2, 72);
            gluing_compare_rescale(&kernels[1].P1, 73);
            gluing_compare_rescale(&kernels[1].P2, 74);
        }
        if (phi.zero_idx != 3) {
            fprintf(stderr, "fair gluing requires native zero3 fixture; got %d\n", phi.zero_idx);
            return 1;
        }
        theta_point_t check_squared[2];
        to_squared_theta(&check_squared[0], &phi.T1_8);
        to_squared_theta(&check_squared[1], &phi.T2_8);
        for (int point = 0; point < 2; point++) {
            int zeros = 0;
            for (int coord = 0; coord < 4; coord++) zeros += !!fp2_is_zero(theta_coord(&check_squared[point], coord));
            if (zeros != 1) { fprintf(stderr, "fair gluing kernel has %d squared zero coordinates\n", zeros); return 1; }
        }
        /* Both native representations are prepared before either timer. */
        pack_jac_4x2x1w(&in.PX, &in.PY, &in.PZ, P);
        pack_jac_4x2x1w(&in.QX, &in.QY, &in.QZ, K);
        pack_fp2_4x2x1w(&in.A, A);
        pack_yyxx_2x(&in.yyxx, yy, xx);
        pack_change_matrix_2x(in.N, &phi);
        ec_curve_t curves[4];
        for (int lane = 0; lane < 4; ++lane) {
            curves[lane] = (lane & 1) ? phi.domain.E2 : phi.domain.E1;
            curves[lane].A = A[lane]; fp2_set_one(&curves[lane].C);
        }
        gluing_eval_basis(&want[0], &want[1], &inputs[0], &inputs[1], &phi.domain, &phi);
        gluing_eval_2x(&vector_out, &in.PX, &in.PY, &in.PZ, &in.QX, &in.QY, &in.QZ, &in.A, &in.yyxx, in.N);
        unpack_2x(got, &vector_out);
        if (!gluing_fair_pair_projective(got, want) || !check_gluing_consumer(&vector_out, &in.yyxx)) return 1;
        gluing_scalar_eval(scalar_out, P, K, curves, yy, xx, &phi);
        if (!gluing_fair_pair_equal(got, scalar_out) ||
            !gluing_fair_pair_projective(scalar_out, want)) return 1;
        VectorizedBatchedGluingEvalBasis(&sqisign_out, &in.PX, &in.PY, &in.PZ, &in.QX, &in.QY, &in.QZ, &in.A, &in.yyxx, in.N);
        unpack_2x(got, &sqisign_out);
        if (!gluing_fair_pair_projective(got, want) || !check_gluing_consumer(&sqisign_out, &in.yyxx)) return 1;

        jac_addcomponents_4x2x1w(&in.U, &in.V, &in.W, &in.PX, &in.PY, &in.PZ, &in.QX, &in.QY, &in.QZ, &in.A);
        gluing_eval_components_2x(&vector_out, &in.U, &in.V, &in.W, &in.yyxx, in.N);
        unpack_2x(got, &vector_out);
        if (!gluing_fair_pair_projective(got, want) || !check_gluing_consumer(&vector_out, &in.yyxx)) return 1;
        gluing_eval_components_sqisign_2x(&sqisign_out, &in.U, &in.V, &in.W, &in.yyxx, in.N);
        unpack_2x(got, &sqisign_out);
        if (!gluing_fair_pair_projective(got, want) || !check_gluing_consumer(&sqisign_out, &in.yyxx)) return 1;

        theta_couple_point_t special[2], xz[2];
        vfp2_t packed_special[THETA_PRODUCT_2X_WORDS], product[THETA_PRODUCT_2X_WORDS], L;
        theta_point_2x51_t I;
        fp2_t scalar_L[8];
        couple_jac_to_xz(&special[0], &inputs[0]);
        couple_jac_to_xz(&special[1], &inputs[1]);
        fp2_set_one(&special[0].P2.x); fp2_set_zero(&special[0].P2.z);
        fp2_set_one(&special[1].P1.x); fp2_set_zero(&special[1].P1.z);
        pack_product_point_2x(packed_special, special);
        got[0] = got[1] = phi.precomputation;
        pack_theta_point_2x(&I, got);
        gluing_eval_point_special_case(&want[0], &special[0], &phi);
        gluing_eval_point_special_case(&want[1], &special[1], &phi);
        gluing_eval_special_2x(&vector_out, packed_special, &I, in.N);
        unpack_2x(got, &vector_out);
        if (!gluing_fair_pair_projective(got, want) || !check_gluing_consumer(&vector_out, &I.c)) return 1;
        gluing_scalar_special(scalar_out, special, &phi.precomputation, &phi);
        if (!gluing_fair_pair_equal(got, scalar_out)) return 1;
        /* The vector codomain returns L, without inversion or record export. */
        couple_jac_to_xz(&xz[0], &kernels[0]);
        couple_jac_to_xz(&xz[1], &kernels[1]);
        pack_product_point_2x(product, xz);
        base_change(&scalar_out[0], &phi, &xz[0]);
        base_change(&scalar_out[1], &phi, &xz[1]);
        theta_gluing_t fixed_reference = phi;
        fixed_reference.T1_8 = scalar_out[0]; fixed_reference.T2_8 = scalar_out[1];
        if (!gluing_fair_intermediates(product, in.N, &fixed_reference)) return 1;
        fp2_t vector_L[8], oracle_L[8];
        ref_gluing_codomain_lanes(oracle_L, scalar_out);
        gluing_scalar_codomain(scalar_L, xz, &phi);
        GLUING_FAIR_CODOMAIN(&L, product, in.N);
        if (!check_vfp2_lt8p_local("codomain L", &L)) return 1;
        gluing_fair_unpack_L(vector_L, &L);
        for (int i = 0; i < 8; ++i) {
            if (!fp2_is_equal(&scalar_L[i], &oracle_L[i]) ||
                !fp2_is_equal(&scalar_L[i], &vector_L[i])) {
                fprintf(stderr, "fair gluing codomain mismatch lane=%d fixture=%d\n", i, fixture);
                return 1;
            }
        }
        /* Materialize projective null/I only in preflight, then exercise the
         * actual square consumer with this native L-derived frame. */
        theta_point_t null, frame;
        null.x = vector_L[0]; null.y = vector_L[1]; null.z = vector_L[2];
        fp2_set_zero(&null.t); hadamard(&null, &null);
        frame.x = vector_L[4]; frame.y = vector_L[2]; frame.z = vector_L[1];
        fp2_set_zero(&frame.t);
        got[0] = null; got[1] = frame;
        want[0] = want[1] = frame; pack_theta_point_2x(&I, want);
        want[0] = want[1] = null; pack_theta_point_2x(&vector_out, want);
        if (!gluing_fair_pair_nonzero(got) || !check_gluing_consumer(&vector_out, &I.c)) return 1;
        /* Restore the special-evaluation frame for the timed special entry. */
        want[0] = want[1] = phi.precomputation; pack_theta_point_2x(&I, want);
        if (validate) continue;
        for (int sample = -warmup; sample < samples; sample++) {
            const int reverse = (sample < 0 ? -sample : sample) & 1;
            const char *order = reverse ? "BA" : "AB";
            uint64_t ticks[2], start;
            for (int competitor = 0; competitor < 2; competitor++) {
                for (int pass = 0; pass < 2; pass++) {
                    int vector = pass ^ reverse;
                    start = HD_FAIR_BEGIN();
                    if (!vector && competitor) {
                        for (int r = 0; r < reps; r++) {
                            gluing_eval_2x(&vector_out, &in.PX, &in.PY, &in.PZ, &in.QX, &in.QY, &in.QZ, &in.A, &in.yyxx, in.N);
                            HD_FAIR_KEEP(vector_out);
                        }
                    } else if (!vector) {
                        for (int r = 0; r < reps; r++) {
                            gluing_scalar_eval(scalar_out, P, K, curves, yy, xx, &phi);
                            HD_FAIR_KEEP(scalar_out);
                        }
                    } else if (!competitor) {
                        for (int r = 0; r < reps; r++) {
                            gluing_eval_2x(&vector_out, &in.PX, &in.PY, &in.PZ, &in.QX, &in.QY, &in.QZ, &in.A, &in.yyxx, in.N);
                            HD_FAIR_KEEP(vector_out);
                        }
                    } else {
                        for (int r = 0; r < reps; r++) {
                            VectorizedBatchedGluingEvalBasis(&sqisign_out, &in.PX, &in.PY, &in.PZ, &in.QX, &in.QY, &in.QZ, &in.A, &in.yyxx, in.N);
                            HD_FAIR_KEEP(sqisign_out);
                        }
                    }
                    ticks[vector] = HD_FAIR_END(start);
                }
                if (sample >= 0) {
                    const char *name = competitor ? "gluing-eval-general-sqisign" : "gluing-eval-general";
                    hd_fair_row(name, competitor ? "vector" : "asm", "theta-standard", "prepared-native-N-and-frame", fixture_name, sample, order, ticks[0], reps, 2);
                    hd_fair_row(name, competitor ? "sqisign" : "vector", "theta-standard", "prepared-native-N-and-frame", fixture_name, sample, order, ticks[1], reps, 2);
                }
            }
            for (int pass = 0; pass < 2; pass++) {
                int sqisign = pass ^ reverse;
                start = HD_FAIR_BEGIN();
                if (sqisign) {
                    for (int r = 0; r < reps; r++) {
                        gluing_eval_components_sqisign_2x(&sqisign_out, &in.U, &in.V, &in.W, &in.yyxx, in.N);
                        HD_FAIR_KEEP(sqisign_out);
                    }
                } else {
                    for (int r = 0; r < reps; r++) {
                        gluing_eval_components_2x(&vector_out, &in.U, &in.V, &in.W, &in.yyxx, in.N);
                        HD_FAIR_KEEP(vector_out);
                    }
                }
                ticks[sqisign] = HD_FAIR_END(start);
            }
            if (sample >= 0) {
                hd_fair_row("gluing-eval-core-sqisign", "vector", "theta-standard", "U-V-W+N+J;packed-input", fixture_name, sample, order, ticks[0], reps, 2);
                hd_fair_row("gluing-eval-core-sqisign", "sqisign", "theta-standard", "U-V-W+N+J;packed-input", fixture_name, sample, order, ticks[1], reps, 2);
            }
            for (int pass = 0; pass < 2; pass++) {
                int vector = pass ^ reverse;
                start = HD_FAIR_BEGIN();
                if (vector) {
                    for (int r = 0; r < reps; r++) {
                        gluing_eval_special_2x(&vector_out, packed_special, &I, in.N);
                        HD_FAIR_KEEP(vector_out);
                    }
                } else {
                    for (int r = 0; r < reps; r++) {
                        gluing_scalar_special(scalar_out, special, &phi.precomputation, &phi);
                        HD_FAIR_KEEP(scalar_out);
                    }
                }
                ticks[vector] = HD_FAIR_END(start);
            }
            if (sample >= 0) {
                hd_fair_row("gluing-eval-special", "asm", "theta-standard", "prepared-native-N-and-I", fixture_name, sample, order, ticks[0], reps, 2);
                hd_fair_row("gluing-eval-special", "vector", "theta-standard", "prepared-native-N-and-I", fixture_name, sample, order, ticks[1], reps, 2);
            }
            for (int pass = 0; pass < 2; pass++) {
                int vector = pass ^ reverse;
                start = HD_FAIR_BEGIN();
                if (vector) {
                    for (int r = 0; r < reps; r++) {
                        GLUING_FAIR_CODOMAIN(&L, product, in.N);
                        HD_FAIR_KEEP(L);
                    }
                } else {
                    for (int r = 0; r < reps; r++) {
                        gluing_scalar_codomain(scalar_L, xz, &phi);
                        HD_FAIR_KEEP(scalar_L);
                    }
                }
                ticks[vector] = HD_FAIR_END(start);
            }
            if (sample >= 0) {
                hd_fair_row(codomain_case, "asm", "projective-L", codomain_cache, fixture_name, sample, order, ticks[0], reps, 1);
                hd_fair_row(codomain_case, "vector", "projective-L", codomain_cache, fixture_name, sample, order, ticks[1], reps, 1);
            }
        }
    }
    return 0;
}
#undef GLUING_FAIR_CODOMAIN
#endif /* HD_FAIR_LEVEL */
#endif
