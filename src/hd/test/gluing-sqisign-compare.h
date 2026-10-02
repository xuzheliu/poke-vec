/* Shared RADIX-51 tests; included after each backend's fixture helpers. */
#ifndef HD_GLUING_SQISIGN_COMPARE_H
#define HD_GLUING_SQISIGN_COMPARE_H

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
    ref_gluing_eval_components(want, comp, yy, xx, &phi);
    pack_jac_4x2x1w(&in->PX, &in->PY, &in->PZ, P);
    pack_jac_4x2x1w(&in->QX, &in->QY, &in->QZ, Q);
    pack_fp2_4x2x1w(&in->A, A);
    pack_change_matrix_2x(in->N, &phi);
    pack_yyxx_2x(&in->yyxx, yy, xx);
    jac_addcomponents_4x2x1w(&in->U, &in->V, &in->W,
                            &in->PX, &in->PY, &in->PZ,
                            &in->QX, &in->QY, &in->QZ, &in->A);
    fp2_t u[4], v[4], w[4];
    unpack_fp2_4x2x1w(u, &in->U);
    unpack_fp2_4x2x1w(v, &in->V);
    unpack_fp2_4x2x1w(w, &in->W);
    for (int lane = 0; lane < 4; lane++) {
        if (!fp2_is_equal(&u[lane], &comp[lane].u) ||
            !fp2_is_equal(&v[lane], &comp[lane].v) ||
            !fp2_is_equal(&w[lane], &comp[lane].w)) {
            printf("ADDComponents scalar oracle round=%d lane=%d\n", round, lane);
            return 0;
        }
    }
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
check_VectorizedBatchedGluingEvalBasis(void)
{
    gluing_compare_inputs_t in;
    theta_point_t got[2], want[2];
    theta_point_2x51_t out;

    for (int round = 0; round < 6; round++) {
        if (!make_gluing_compare_inputs(&in, want, round)) {
            return 0;
        }
        VectorizedBatchedGluingEvalBasis(&out,
            &in.PX, &in.PY, &in.PZ, &in.QX, &in.QY, &in.QZ,
            &in.A, &in.yyxx, in.N);
        unpack_2x(got, &out);
        if (!compare_theta_pair(got, want)) {
            printf("VectorizedBatchedGluingEvalBasis scalar oracle round=%d\n", round);
            return 0;
        }
        gluing_eval_components_sqisign_2x(&out, &in.U, &in.V, &in.W,
                                         &in.yyxx, in.N);
        unpack_2x(got, &out);
        if (!compare_theta_pair(got, want)) {
            printf("VectorizedBatchedGluingEvalBasis components round=%d\n", round);
            return 0;
        }
    }
    return 1;
}

typedef void (*gluing_compare_core_fn)(theta_point_2x51_t *,
    const fp8_t *, const fp8_t *, const fp8_t *, const vfp2_t *, const vfp2_t *);
typedef void (*gluing_compare_full_fn)(theta_point_2x51_t *,
    const fp8_t *, const fp8_t *, const fp8_t *,
    const fp8_t *, const fp8_t *, const fp8_t *,
    const fp8_t *, const vfp2_t *, const vfp2_t *);

static uint64_t
gluing_compare_time_core(gluing_compare_core_fn fn, const gluing_compare_inputs_t *in)
{
    theta_point_2x51_t out;
    int64_t start = cpucycles();
    fn(&out, &in->U, &in->V, &in->W, &in->yyxx, in->N);
    uint64_t elapsed = (uint64_t)(cpucycles() - start);
    bench_sink ^= ((uint64_t *)&out.c.re.limb[0])[0];
    bench_sink ^= ((uint64_t *)&out.c.im.limb[0])[0];
    return elapsed;
}

static uint64_t
gluing_compare_time_full(gluing_compare_full_fn fn, const gluing_compare_inputs_t *in)
{
    theta_point_2x51_t out;
    int64_t start = cpucycles();
    fn(&out, &in->PX, &in->PY, &in->PZ,
       &in->QX, &in->QY, &in->QZ, &in->A, &in->yyxx, in->N);
    uint64_t elapsed = (uint64_t)(cpucycles() - start);
    bench_sink ^= ((uint64_t *)&out.c.re.limb[0])[0];
    bench_sink ^= ((uint64_t *)&out.c.im.limb[0])[0];
    return elapsed;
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
bench_VectorizedBatchedGluingEvalBasis(int reps)
{
    gluing_compare_inputs_t in;
    theta_point_t want[2];
    double *samples = malloc(3 * (size_t)reps * sizeof(*samples));
    if (samples == NULL) {
        return 0;
    }
    if (!make_gluing_compare_inputs(&in, want, 0)) {
        free(samples);
        return 0;
    }
    double *poke = samples, *sqisign = samples + reps, *ratio = samples + 2 * reps;
    const gluing_compare_core_fn core[2] = {
        gluing_eval_components_2x, gluing_eval_components_sqisign_2x
    };
    const gluing_compare_full_fn full[2] = {
        gluing_eval_2x, VectorizedBatchedGluingEvalBasis
    };

    for (int stage = 0; stage < 2; stage++) {
        int wins[3] = { 0, 0, 0 };
        for (int pair = -4; pair < reps; pair++) {
            uint64_t elapsed[2];
            for (int position = 0; position < 2; position++) {
                const int which = (pair + 4 + position) & 1;
                elapsed[which] = stage
                    ? gluing_compare_time_full(full[which], &in)
                    : gluing_compare_time_core(core[which], &in);
            }
            if (pair >= 0) {
                poke[pair] = (double)elapsed[0];
                sqisign[pair] = (double)elapsed[1];
                ratio[pair] = sqisign[pair] / poke[pair];
                wins[elapsed[0] < elapsed[1] ? 0 : elapsed[1] < elapsed[0] ? 1 : 2]++;
            }
        }
        const double poke_median = gluing_compare_median(poke, reps);
        const double sqisign_median = gluing_compare_median(sqisign, reps);
        const double ratio_median = gluing_compare_median(ratio, reps);
        printf("hd gluing_eval algorithm-compare %s paired median %s: "
               "boundary=%s fixture=real poke_uplusminus=%.2f "
               "VectorizedBatchedGluingEvalBasis=%.2f paired_sqisign_over_poke=%.4fx "
               "sqisign_nv_columns=3 warmup=paired-both warmup_pairs=4 "
               "order=paired-AB/BA pairs=%d poke_wins=%d sqisign_wins=%d ties=%d "
               "sink=%" PRIu64 "\n",
               stage ? "full" : "core", BENCH_UNITS,
               stage ? "packed_PQZA+yyxx+N->packed_theta2x"
                     : "addcomponents_4x2x1w+yyxx+N->packed_theta2x",
               poke_median, sqisign_median, ratio_median,
               reps, wins[0], wins[1], wins[2], bench_sink);
    }
    free(samples);
    return 1;
}

#endif
