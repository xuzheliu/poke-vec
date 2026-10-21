#define HD_TEST_BENCH 1
#include "hd-test.h"

#define HD_KEEP(x) __asm__ volatile("" : : "m"(x) : "memory")
#if !HD_RADIX52
#ifndef POKE_HD_FAIR_H
#define POKE_HD_FAIR_H

/* Native x86 TSC ticks, not core cycles. The fences bracket execution;
 * memory clobbers also prevent the compiler moving work past the clock. */
static inline uint64_t
hd_fair_clock(void)
{
    uint32_t lo, hi;
    __asm__ volatile("lfence\n\trdtsc\n\tlfence"
                     : "=a"(lo), "=d"(hi) : : "memory");
    return ((uint64_t)hi << 32) | lo;
}

#define HD_FAIR_BEGIN() hd_fair_clock()
#define HD_FAIR_END(start) (hd_fair_clock() - (start))
/* Observe every output byte, without instructions or volatile sink traffic.
 * The clobber prevents repeated calls on identical inputs being hoisted. */
#define HD_FAIR_KEEP(object) HD_KEEP(object)

static inline void
hd_fair_row(const char *name, const char *backend, const char *frame,
            const char *cache, const char *fixture, int sample,
            const char *order, uint64_t ticks, int reps, int outputs)
{
    printf("{\"kind\":\"hd_sample\",\"level\":%d,\"case\":\"%s\","
           "\"backend\":\"%s\",\"frame\":\"%s\",\"cache\":\"%s\","
           "\"fixture\":\"%s\",\"sample\":%d,\"order\":\"%s\","
           "\"ticks\":%" PRIu64 ",\"reps\":%d,\"outputs\":%d,"
           "\"unit\":\"tsc_ticks\"}\n",
           HD_FAIR_LEVEL, name, backend, frame, cache, fixture,
           sample, order, ticks, reps, outputs);
}

#endif

#endif

#if !HD_RADIX52
static int
compare_double(const void *left, const void *right)
{
    const double a = *(const double *)left;
    const double b = *(const double *)right;
    return (a > b) - (a < b);
}
#endif

#if !HD_RADIX52
static double
median(double *samples, unsigned count)
{
    qsort(samples, count, sizeof(*samples), compare_double);
    if (count & 1U) {
        return samples[count / 2];
    }
    return (samples[count / 2 - 1] + samples[count / 2]) * 0.5;
}
#endif

#if !HD_RADIX52
static uint64_t
measure_add_components(const add_components_input_t *in, add_components_fn method)
{
    fp8_t U, V, W;
    const uint64_t start = (uint64_t)cpucycles();
    for (unsigned i = 0; i < ADD_COMPONENTS_INNER; i++)
        method(&U, &V, &W, &in->P.X, &in->P.Y, &in->P.Z,
               &in->Q.X, &in->Q.Y, &in->Q.Z, &in->A);
    const uint64_t elapsed = (uint64_t)cpucycles() - start;
    HD_KEEP(U);
    HD_KEEP(V);
    HD_KEEP(W);
    return elapsed;
}
#endif

#if !HD_RADIX52
static int
benchmark_add_components(const schedule_fixture_t *fixture, unsigned pairs)
{
    jac_point_t P[LANES], Q[LANES];
    ec_curve_t curves[LANES];
    add_components_input_t in;
    prepare_add_components(&in, P, Q, curves, fixture, 2, 1);
    double *samples = malloc((size_t)pairs * 3 * sizeof(*samples));
    if (samples == NULL)
        return 0;
    double *poke = samples, *sqisign = samples + pairs, *ratio = samples + 2 * pairs;
    const add_components_fn methods[] = {
        jac_addcomponents_4x2x1w, schedule_add
    };
    for (unsigned pair = 0; pair < pairs + 4; pair++) {
        uint64_t elapsed[2];
        for (unsigned turn = 0; turn < 2; turn++) {
            const unsigned method = (pair + turn) & 1U;
            elapsed[method] = measure_add_components(&in, methods[method]);
        }
        if (pair >= 4) {
            const unsigned index = pair - 4;
            poke[index] = (double)elapsed[0] / ADD_COMPONENTS_INNER;
            sqisign[index] = (double)elapsed[1] / ADD_COMPONENTS_INNER;
            ratio[index] = (double)elapsed[1] / (double)elapsed[0];
        }
    }
    if (getenv("POKE_BENCH_RAW") != NULL) {
        for (unsigned pair = 0; pair < pairs; pair++) {
            printf("bench_pair kind=addcomponents fixture=%s index=%u inner=%u a=%.17g b=%.17g\n",
                   fixture->name, pair, ADD_COMPONENTS_INNER, poke[pair], sqisign[pair]);
        }
    }
    printf("sqisign ADDComponents paired median backend=%s fixture=%s lanes=4 shared_Q=1 "
           "boundary=packed_Jacobian_P_Q_A->packed_U_V_W "
           "field=4x2x1w mul_calls=11 sqr_calls=5 "
           "poke=%.2f alg11=%.2f paired_alg11_over_poke=%.5f "
           "pairs=%u inner=%u units=%s order=AB/BA warmup_pairs=4 "
           "includes=kernel_reductions excludes=input_pack\n",
           BACKEND_NAME, fixture->name, median(poke, pairs), median(sqisign, pairs),
           median(ratio, pairs), pairs, ADD_COMPONENTS_INNER, BENCH_UNITS);
    free(samples);
    return 1;
}
#endif

#if !HD_RADIX52
static uint64_t
measure_stack(jac_pack_t out[STACK_CAPACITY], const stack_job_t *job,
              double_iter_fn method, int packed)
{
    const uint64_t start = (uint64_t)cpucycles();
    if (packed) {
        run_poke_stack_packed(out, job);
    } else if (method == NULL) {
        run_poke_stack(out, job);
    } else {
        run_sqisign_stack(out, job, method);
    }
    __asm__ volatile("" : : "m"(*(jac_pack_t (*)[job->segments+1])out) : "memory");
    const uint64_t elapsed = (uint64_t)cpucycles() - start;
    for (unsigned slot = 0; slot <= job->segments; slot++) {
        HD_KEEP(out);
    }
    return elapsed;
}
#endif

#if !HD_RADIX52
static int
benchmark_pair(const stack_job_t *job, const char *name, double_iter_fn method,
               unsigned pairs)
{
    jac_pack_t output[STACK_CAPACITY];
    double *samples = malloc((size_t)pairs * 3 * sizeof(*samples));
    if (samples == NULL) {
        return 0;
    }
    double *poke = samples, *sqisign = samples + pairs, *ratio = samples + 2 * pairs;
    for (unsigned i = 0; i < 4; i++) {
        if (i & 1U) {
            measure_stack(output, job, method, 0);
            measure_stack(output, job, NULL, 1);
        } else {
            measure_stack(output, job, NULL, 1);
            measure_stack(output, job, method, 0);
        }
    }
    for (unsigned pair = 0; pair < pairs; pair++) {
        if (pair & 1U) {
            sqisign[pair] = (double)measure_stack(output, job, method, 0);
            poke[pair] = (double)measure_stack(output, job, NULL, 1);
        } else {
            poke[pair] = (double)measure_stack(output, job, NULL, 1);
            sqisign[pair] = (double)measure_stack(output, job, method, 0);
        }
        ratio[pair] = sqisign[pair] / poke[pair];
    }
    unsigned one_segments = 0;
    for (unsigned i = 0; i < job->segments; i++) {
        one_segments += (job->strategy[i] == 1);
    }
    if (getenv("POKE_BENCH_RAW") != NULL) {
        for (unsigned pair = 0; pair < pairs; pair++) {
            printf("bench_pair kind=stack fixture=%s strategy=%s algorithm=%s index=%u inner=1 a=%.17g b=%.17g\n",
                   job->fixture->name, job->strategy_name, name, pair, poke[pair], sqisign[pair]);
        }
    }
    printf("sqisign stack paired median backend=%s fixture=%s strategy=%s algorithm=%s baseline=xDBLADD_4x2x1x1w+recovery "
           "e=%u lanes=4 stack_len=%u doublings_per_lane=%u one_step_segments=%u "
           "multi_step_segments=%u poke_xDBLADD_lift=%.2f sqisign=%.2f "
           "paired_sqisign_over_poke=%.5f pairs=%u units=%s order=AB/BA warmup_pairs=4\n",
           BACKEND_NAME, job->fixture->name, job->strategy_name, name,
           job->e,
           job->segments + 1, job->doublings, one_segments, job->segments - one_segments,
           median(poke, pairs), median(sqisign, pairs), median(ratio, pairs), pairs, BENCH_UNITS);
    free(samples);
    return 1;
}
#endif

#if !HD_RADIX52
static int
benchmark_strategies(const schedule_fixture_t *fixture, unsigned pairs)
{
    const struct {
        const char *name;
        const int *steps;
        unsigned length;
    } cases[] = {
        { "strategies[2]", strategies[2], sizeof(strategies[2]) / sizeof(int) },
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        stack_job_t job;
        if (!prepare_job(&job, fixture, cases[i].name, cases[i].steps, cases[i].length, POWER_OF_2 - 2))
            return 0;
        printf("POKE stack workload backend=%s e=%u strategy=%s segments=", BACKEND_NAME, job.e, job.strategy_name);
        for (unsigned slot = 0; slot < job.segments; slot++)
            printf("%s%d", slot ? "," : "", job.strategy[slot]);
        printf(" initial_xDBL=1 xDBLADD=%u recoveries=%u SQ_four_point_segments=%u\n",
               job.doublings, job.segments + 1, job.segments);
        if (!benchmark_pair(&job, "xDBLADD_4x1x2x1w+recovery", NULL, pairs) ||
            !benchmark_pair(&job, "production_DBLW", gluing_dblw_iter, pairs) ||
            !benchmark_pair(&job, "VectorizedBatchedDBL", schedule_dbl_iter, pairs) ||
            !benchmark_pair(&job, "VectorizedBatchedDBLW", schedule_dblw_iter, pairs) ||
            !benchmark_pair(&job, "VectorizedBatchedDoubleIter", schedule_double, pairs)) {
            return 0;
        }
    }
    return 1;
}
#endif

#if !HD_RADIX52
int
hd_schedule(int argc, char **argv)
{
    schedule_fixture_t fixtures[3];
    unsigned pairs = 0;
    int bench_components = 0;
    if (argc > 1) {
        bench_components = !strcmp(argv[1], "--bench-all") ? 2 :
                           !strcmp(argv[1], "--bench-addcomponents");
        if ((!bench_components && strcmp(argv[1], "--bench") != 0) || argc > 3) {
            fprintf(stderr, "usage: %s [--bench|--bench-addcomponents [pairs]]\n", argv[0]);
            return 2;
        }
        pairs = 31;
        if (argc == 3) {
            char *end;
            errno = 0;
            const unsigned long requested = strtoul(argv[2], &end, 10);
            if (errno || *end || argv[2][0] == '-' || requested == 0 || requested > 100000) {
                fprintf(stderr, "pairs must be between 1 and 100000\n");
                return 2;
            }
            pairs = (unsigned)requested;
        }
    }
    if (!schedule_check(fixtures)) return 1;
    printf("SQIsign-on-ARM schedule correctness PASS backend=%s\n", BACKEND_NAME);
    if (pairs && bench_components) {
        for (int i = 0; i < 2; i++)
            if (!benchmark_add_components(&fixtures[i], pairs))
                return 1;
        if (!benchmark_add_components(&fixtures[2], pairs))
            return 1;
        if (bench_components == 1) {
            printf("sink=%" PRIu64 "\n", bench_sink);
            return 0;
        }
    }
    if (pairs) {
        printf("timing baseline=xDBLADD_4x2x1x1w+recovery boundary=packed_projective_kernel+affine_seed+prepared_curve->all_Montgomery_Jacobian_stack_points "
               "includes=initial_xDBL,stack_doublings,recovery_or_per_segment_WS_conversion,point_and_curve_layout_conversion,all_stack_XYZ_writes "
               "excludes=common_affine_seed_lift,RADIX64_to_51_conversion,common_fp8_pack,constant_one_and_third "
               "official_policy=n0_copy,n1_DBL,n_ge2_DBLW "
               "nonzero_A_fixture=synthetic_curve_points_not_protocol_keys\n");
        for (int i = 0; i < 2; i++) {
            if (!benchmark_strategies(&fixtures[i], pairs)) {
                return 1;
            }
        }
        printf("sink=%" PRIu64 "\n", bench_sink);
    }
    return 0;
}
#endif

static uint64_t
chain_scalar_strategy(const chain_fixture_t *fixture, int reps)
{
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        theta_chain_t chain;
        theta_couple_point_t out[CHAIN_EVAL_POINTS];

        if (!run_ref_chain(&chain, fixture)) {
            bench_sink ^= 1;
            continue;
        }
        eval_ref_chain(out, &chain, fixture);
        HD_KEEP(out);
        {
        free((&chain)->steps);
            (&chain)->steps = NULL;
    }
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
chain_strategy_bench(const chain_fixture_t *fixture,
                                         int reps,
                                         const int *strategy)
{
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        vfp2_t out[HD_OPT_CHAIN_FIXED_SLOTS];
        fp8_t out_curve;
        int ok;

        ok = theta_chain_compute1x(out,
                                   &out_curve,
                                   &fixture->kernel_X,
                                   &fixture->kernel_Z,
                                   &fixture->A24,
                                   &fixture->C24,
                                   &fixture->A_lift,
                                   &fixture->xP,
                                   &fixture->yP,
                                   fixture->eval51,
                                   POWER_OF_2 - 2,
                                   strategy);
        HD_KEEP(ok);
        if (ok) {
            HD_KEEP(out_curve);
            HD_KEEP(out);
        }
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
chain_prepared_output(const chain_fixture_t *fixture, int reps)
{
    chain_fixture_t work = *fixture;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        vfp2_t out[HD_OPT_CHAIN_FIXED_SLOTS];
        ec_point_51t out_curve51[2], out_point1_51[CHAIN_EVAL_POINTS], out_point2_51[CHAIN_EVAL_POINTS];
        fp8_t out_curve;
        int ok;

        ok = chain_fixture_prepare(&work);
        if (ok) {
            ok = theta_chain_compute1x(out,
                                       &out_curve,
                                       &work.kernel_X,
                                       &work.kernel_Z,
                                       &work.A24,
                                       &work.C24,
                                       &work.A_lift,
                                       &work.xP,
                                       &work.yP,
                                       work.eval51,
                                       POWER_OF_2 - 2,
                                       strategies[2]);
        }
        if (ok) {
#if HD_RADIX52
            theta_chain_writeback_ec_point_51(out_curve51,
                                              out_point1_51,
                                              out_point2_51,
                                              &out_curve,
                                              out);
#else
            chain_writeback_ec_point_51(out_curve51,
                                              out_point1_51,
                                              out_point2_51,
                                              &out_curve,
                                              out);
#endif
            HD_KEEP(out_curve51);
            HD_KEEP(out_point1_51);
            HD_KEEP(out_point2_51);
        }
        HD_KEEP(ok);
    }
    return (uint64_t)(cpucycles() - start);
}

static int
chain_bench(hd_bench_case_t which, int reps)
{
    static chain_fixture_t fixture;
    static int ready;
    if (!ready && !make_opt_chain_fixture(&fixture)) {
        fprintf(stderr, "theta-chain benchmark fixture setup failed\n");
        return 1;
    }
    ready = 1;
    if (which == HD_BENCH_THETA_CHAIN_CORE) {
        uint64_t ticks = chain_strategy_bench(&fixture, reps, strategies[2]);
        printf("hd theta-chain-core avg %s: vector_compute1x=%.2f chain_reps=%d\n",
               BENCH_UNITS, (double)ticks / reps, reps);
        return 0;
    }
    if (which != HD_BENCH_THETA_CHAIN_SAME_INPUT) return 2;
    uint64_t scalar[reps], vector[reps], scalar_sum = 0, vector_sum = 0;
    for (int r = -BENCH_WARMUP; r < reps; r++) {
        uint64_t a, b;
        if (r & 1) {
            b = chain_prepared_output(&fixture, 1);
            a = chain_scalar_strategy(&fixture, 1);
        } else {
            a = chain_scalar_strategy(&fixture, 1);
            b = chain_prepared_output(&fixture, 1);
        }
        if (r >= 0) {
            scalar[r] = a; vector[r] = b;
            scalar_sum += a; vector_sum += b;
        }
    }
    bench_samples_ex("theta_ref", scalar, reps, 1, BENCH_WARMUP);
    bench_samples_ex("theta_vector", vector, reps, 1, BENCH_WARMUP);
    printf("hd theta-chain-same-input avg %s: ref_strategy_6eval=%.2f "
           "vector_prepare_compute_writeback=%.2f speedup=%.2fx chain_reps=%d\n",
           BENCH_UNITS, (double)scalar_sum / reps, (double)vector_sum / reps,
           (double)scalar_sum / vector_sum, reps);
    return 0;
}

#if !HD_RADIX52
/* Included after the fixture helpers: every input is captured from a valid chain. */

#include <rng.h>

/* Each expansion contains direct calls. The warm-up and measured repetitions use
 * identical output observability, without a volatile store in the timed region. */
#define GF_NAMED_PAIR(NAME,CACHE,N,ANAME,BNAME,A,B) do { \
    for (int gf_s = -fair_generic_warmup; gf_s < fair_generic_samples; ++gf_s) { \
        int gf_r = fair_generic_reps; \
        const char *gf_order = (gf_s & 1) ? "BA" : "AB"; \
        for (int gf_side = 0; gf_side < 2; ++gf_side) { \
            int gf_b = gf_side ^ (gf_s & 1); \
            uint64_t gf_t = HD_FAIR_BEGIN(); \
            if (!gf_b) { for (int gf_i = 0; gf_i < gf_r; ++gf_i) { A; } } \
            else { for (int gf_i = 0; gf_i < gf_r; ++gf_i) { B; } } \
            uint64_t gf_ticks = HD_FAIR_END(gf_t); \
            if (gf_s >= 0) hd_fair_row(NAME, gf_b ? BNAME : ANAME, frame, CACHE, fixture, gf_s, gf_order, gf_ticks, gf_r, N); \
        } \
    } \
} while (0)
#define GF_PAIR(NAME,CACHE,N,A,B) GF_NAMED_PAIR(NAME,CACHE,N,"asm","vector",A,B)

/* Scalar ASM-field schedules with the vector entries' mathematical outputs.
 * Representation conversion and independent production oracles stay outside
 * timing. No theta_isogeny_t or theta_structure_t is constructed here. */
static void
generic_scalar_codomain(theta_point_t *B, theta_point_t *I,
                        const theta_point_t T[2], int final_h)
{
    theta_point_t R, S;
    fp2_t r1s2, r2s1, s3s4;
    to_squared_theta(&R, &T[0]); to_squared_theta(&S, &T[1]);
    fp2_mul(&r1s2, &R.x, &S.y);
    fp2_mul(&r2s1, &R.y, &S.x);
    fp2_mul(&s3s4, &S.z, &S.t);
    fp2_mul(&B->x, &r1s2, &S.x); fp2_mul(&B->y, &r2s1, &S.y);
    fp2_mul(&B->z, &r1s2, &S.z); fp2_mul(&B->t, &r2s1, &S.t);
    fp2_mul(&I->x, &s3s4, &R.y); fp2_mul(&I->y, &s3s4, &R.x);
    fp2_mul(&I->z, &r2s1, &S.t); fp2_mul(&I->t, &r1s2, &S.z);
    if (final_h) hadamard(B, B);
}

static void
generic_scalar_eval(theta_point_t *out, const theta_point_t *P,
                    const theta_point_t *I, int final_h)
{
    theta_point_t t;
    to_squared_theta(&t, P);
    fp2_mul(&out->x, &t.x, &I->x); fp2_mul(&out->y, &t.y, &I->y);
    fp2_mul(&out->z, &t.z, &I->z); fp2_mul(&out->t, &t.t, &I->t);
    if (final_h) hadamard(out, out);
}

static void
generic_scalar_precomp(theta_point_t *N, theta_point_t *D, const theta_point_t *A)
{
    theta_point_t H;
    fp2_t ab, cd, AB, CD;
    to_squared_theta(&H, A);
    fp2_mul(&ab, &A->x, &A->y); fp2_mul(&cd, &A->z, &A->t);
    fp2_mul(&AB, &H.x, &H.y); fp2_mul(&CD, &H.z, &H.t);
    fp2_mul(&N->x, &cd, &A->y); fp2_mul(&N->y, &cd, &A->x);
    fp2_mul(&N->z, &ab, &A->t); fp2_mul(&N->t, &ab, &A->z);
    fp2_mul(&D->x, &CD, &H.y); fp2_mul(&D->y, &CD, &H.x);
    fp2_mul(&D->z, &AB, &H.t); fp2_mul(&D->t, &AB, &H.z);
}

static void
generic_scalar_double(theta_point_t *out, const theta_point_t *P,
                      const theta_point_t *N, const theta_point_t *D)
{
    theta_point_t t;
    to_squared_theta(&t, P);
    fp2_sqr(&t.x, &t.x); fp2_sqr(&t.y, &t.y);
    fp2_sqr(&t.z, &t.z); fp2_sqr(&t.t, &t.t);
    fp2_mul(&t.x, &t.x, &D->x); fp2_mul(&t.y, &t.y, &D->y);
    fp2_mul(&t.z, &t.z, &D->z); fp2_mul(&t.t, &t.t, &D->t);
    hadamard(&t, &t);
    fp2_mul(&out->x, &t.x, &N->x); fp2_mul(&out->y, &t.y, &N->y);
    fp2_mul(&out->z, &t.z, &N->z); fp2_mul(&out->t, &t.t, &N->t);
}

/* Check the carried radix-51 representation before conversion can normalize it. */
static int fair_generic_raw(const fp8_t *x)
{
    fp_vec_t lane;
    for (int c = 0; c < 8; ++c) {
        get_channel_8x1w(lane, x, c);
        for (int j = 0; j < FP51_LIMBS; ++j)
            if (lane[j] >> FP51_RADIX) return 0;
        for (int j = 0; j < 7 && !fp51_lt_p(lane); ++j) fp51_subp(lane);
        if (!fp51_lt_p(lane)) return 0;
    }
    return 1;
}
static int fair_generic_raw2(const vfp2_t *x)
{
    return fair_generic_raw(&x->re) && fair_generic_raw(&x->im);
}
static int fair_generic_lt2(const vfp2_t *x)
{
    return fair_generic_raw2(x) && fp8_is_lt2p(&x->re) && fp8_is_lt2p(&x->im);
}

static int
fair_generic_points(const theta_point_t *got, const theta_point_t *want, size_t n)
{
    for (size_t i = 0; i < n; ++i) {
        int got_nonzero = 0, want_nonzero = 0;
        for (int c = 0; c < 4; ++c) {
            got_nonzero |= fp2_is_zero(theta_coord_const(&got[i], c)) == 0;
            want_nonzero |= fp2_is_zero(theta_coord_const(&want[i], c)) == 0;
        }
        if (!got_nonzero || !want_nonzero) {
            fprintf(stderr, "fair generic invalid all-zero projective tuple point=%zu got=%d want=%d\n",
                    i, got_nonzero, want_nonzero);
            return 0;
        }
        if (!theta_equal("fair generic", &got[i], &want[i], (int)i)) return 0;
    }
    return 1;
}

/* FNV-1a over initialized coordinates only: no structure padding or cache
 * fields. This is a reproducibility identifier, not a cryptographic digest. */
static uint64_t fair_generic_hash_point(uint64_t h, const theta_point_t *p)
{
    for (int c = 0; c < 4; ++c) {
        const fp2_t *v = theta_coord_const(p, c);
        const unsigned char *parts[2] = {(const unsigned char *)&v->re,
                                          (const unsigned char *)&v->im};
        for (int part = 0; part < 2; ++part)
            for (size_t j = 0; j < sizeof(v->re); ++j) {
                h ^= parts[part][j];
                h *= UINT64_C(1099511628211);
            }
    }
    return h;
}

static int
fair_generic_state(theta_structure_t *domain, const theta_point_t *k1, const theta_point_t *k2,
                   const theta_point_2x51_t *kernel, const vfp2_t *dual,
                   const theta_point_2x51_t *slots, size_t count, int final_h, int round)
{
    const char *frame = final_h ? "hadamard" : "no_h";
    if (!fair_generic_raw2(&kernel->c) || !fair_generic_lt2(dual)) return 0;
    for (size_t j = 0; j < count/2; ++j) if (!fair_generic_raw2(&slots[j].c)) return 0;
    uint64_t state_hash = UINT64_C(14695981039346656037);
    state_hash = fair_generic_hash_point(state_hash, &domain->null_point);
    state_hash = fair_generic_hash_point(state_hash, k1);
    state_hash = fair_generic_hash_point(state_hash, k2);
    for (size_t j = 0; j < count/2; ++j) {
        theta_point_t pair[2];
        unpack_2x(pair, &slots[j]);
        state_hash = fair_generic_hash_point(state_hash, &pair[0]);
        state_hash = fair_generic_hash_point(state_hash, &pair[1]);
    }
    char fixture[160];
    snprintf(fixture, sizeof fixture,
             "seed-poke-hd-fair-generic-v1-zero48-round-%d-points-%zu-fnv64-%016" PRIx64,
             round, count, state_hash);
    theta_isogeny_t ref;
    theta_point_2x51_t I2, BI;
    fp8_t A4;
    theta_point_t got[2], want[2];
    theta_structure_t oracle_domain = *domain;
    oracle_domain.precomputation = 0;
    theta_isogeny_comput(&ref, &oracle_domain, k1, k2, 0, final_h);
    theta_point_t T[2] = {*k1, *k2}, B, eval_I;
    generic_scalar_codomain(&B, &eval_I, T, final_h);
    if (!fair_generic_points(&B, &ref.codomain.null_point, 1) ||
        !fair_generic_points(&eval_I, &ref.precomputation, 1)) return 0;
    generic_codomain_8torsion1x4x2x1w(final_h ? NULL : &BI, kernel, NULL, 0, final_h,
                                    &I2, final_h ? &A4 : NULL);
    if (!fair_generic_lt2(&I2.c) || !(final_h ? fair_generic_raw(&A4) : fair_generic_lt2(&BI.c))) return 0;
    if (final_h) unpack_1x4(&got[0], &A4); else unpack_2x(got, &BI);
    unpack_2x(want, &I2);
    if (!fair_generic_points(got, &B, 1) ||
        !fair_generic_points(want, &eval_I, 1) ||
        !fair_generic_points(want + 1, &eval_I, 1)) return 0;
    /* One published codomain boundary: normal direct B/I. The terminal
     * no-H codomain remains an independently checked correctness case. */
    if (final_h) {
        GF_PAIR("generic-codomain", "direct", 1,
            { generic_scalar_codomain(&B, &eval_I, T, 1); HD_FAIR_KEEP(B); HD_FAIR_KEEP(eval_I); },
            { generic_codomain_8torsion1x4x2x1w(NULL, kernel, NULL, 0, 1, &I2, &A4); HD_FAIR_KEEP(I2); HD_FAIR_KEEP(A4); });
    }

    /* Native packing, preparation and conversions are outside the timers. */
    theta_point_t P[8], I[8], S[8], G[8];
    theta_point_2x51_t P2[4], O2[4];
    vfp2_t P4[2][THETA_POINT_4X_WORDS], I4[2][THETA_POINT_4X_WORDS], O4[2][THETA_POINT_4X_WORDS];
    vfp2_t P8[THETA_COORDS], I8[THETA_COORDS], O8[THETA_COORDS];
    for (int j = 0; j < 4; ++j) {
        /* The terminal dispatcher has six points: reuse two legitimate points
         * for the separate eight-point throughput experiment. */
        unpack_2x(P + 2*j, &slots[j % (count/2)]);
        pack_2x(&P2[j], P + 2*j);
    }
    for (int j = 0; j < 8; ++j) {
        I[j] = ref.precomputation;
        theta_isogeny_eval(&S[j], &ref, &P[j]);
        generic_scalar_eval(&G[j], &P[j], &eval_I, final_h);
    }
    if (!fair_generic_points(G, S, 8)) return 0;
    pack_2x(&I2, I);
    for (int j = 0; j < 2; ++j) { pack_4x(P4[j], P + 4*j); pack_4x(I4[j], I + 4*j); }
    pack_8x(P8, P); pack_8x(I8, I);
    for (int n = 2; n <= 8; n *= 2) {
        for (int j = 0; j < n/2; ++j) {
            if (final_h) generic_eval_2x(&O2[j], &P2[j], &I2);
            else generic_eval_2x_no_h(&O2[j], &P2[j], &I2);
            if (!(final_h ? fair_generic_raw2(&O2[j].c) : fair_generic_lt2(&O2[j].c))) return 0;
            unpack_2x(G + 2*j, &O2[j]);
        }
        if (!fair_generic_points(G, S, n)) return 0;
        GF_PAIR("generic-eval-2x", "prepared", n,
            { for (int j = 0; j < n; ++j) generic_scalar_eval(&G[j], &P[j], &eval_I, final_h); HD_FAIR_KEEP(G); },
            { for (int j = 0; j < n/2; ++j) { if (final_h) generic_eval_2x(&O2[j], &P2[j], &I2); else generic_eval_2x_no_h(&O2[j], &P2[j], &I2); } HD_FAIR_KEEP(O2); });
    }
    for (int n = 4; n <= 8; n *= 2) {
        for (int j = 0; j < n/4; ++j) {
            if (final_h) generic_eval_4x(O4[j], P4[j], I4[j]);
            else generic_eval_4x_no_h(O4[j], P4[j], I4[j]);
            for (int q = 0; q < THETA_POINT_4X_WORDS; ++q) if (!(final_h ? fair_generic_raw2(&O4[j][q]) : fair_generic_lt2(&O4[j][q]))) return 0;
            unpack_4x(G + 4*j, O4[j]);
        }
        if (!fair_generic_points(G, S, n)) return 0;
        GF_PAIR("generic-eval-4x", "prepared", n,
            { for (int j = 0; j < n; ++j) generic_scalar_eval(&G[j], &P[j], &eval_I, final_h); HD_FAIR_KEEP(G); },
            { for (int j = 0; j < n/4; ++j) { if (final_h) generic_eval_4x(O4[j], P4[j], I4[j]); else generic_eval_4x_no_h(O4[j], P4[j], I4[j]); } HD_FAIR_KEEP(O4); });
    }
    GF_NAMED_PAIR("generic-equal8-2x-vs-4x", "prepared", 8, "vector2", "vector4",
        { for (int j = 0; j < 4; ++j) { if (final_h) generic_eval_2x(&O2[j], &P2[j], &I2); else generic_eval_2x_no_h(&O2[j], &P2[j], &I2); } HD_FAIR_KEEP(O2); },
        { for (int j = 0; j < 2; ++j) { if (final_h) generic_eval_4x(O4[j], P4[j], I4[j]); else generic_eval_4x_no_h(O4[j], P4[j], I4[j]); } HD_FAIR_KEEP(O4); });
    if (final_h) { /* There is no public native 8x no_h entry point. */
        generic_eval_8x(O8, P8, I8);
        for (int q = 0; q < THETA_COORDS; ++q) if (!fair_generic_raw2(&O8[q])) return 0;
        unpack_8x(G, O8);
        if (!fair_generic_points(G, S, 8)) return 0;
        GF_PAIR("generic-eval-8x", "prepared", 8,
            { for (int j = 0; j < 8; ++j) generic_scalar_eval(&G[j], &P[j], &eval_I, final_h); HD_FAIR_KEEP(G); },
            { generic_eval_8x(O8, P8, I8); HD_FAIR_KEEP(O8); });
        GF_NAMED_PAIR("generic-equal8-2x-vs-8x", "prepared", 8, "vector2", "vector8",
            { for (int j = 0; j < 4; ++j) generic_eval_2x(&O2[j], &P2[j], &I2); HD_FAIR_KEEP(O2); },
            { generic_eval_8x(O8, P8, I8); HD_FAIR_KEEP(O8); });
    }
    /* Dispatcher is in-place. Restore each input before its clock interval. */
    theta_point_2x51_t hp[HD_OPT_CHAIN_FIXED_SLOTS + HD_OPT_CHAIN_MAX_STACK];
    theta_point_t hp_in[2*(HD_OPT_CHAIN_FIXED_SLOTS + HD_OPT_CHAIN_MAX_STACK)];
    theta_point_t hp_out[2*(HD_OPT_CHAIN_FIXED_SLOTS + HD_OPT_CHAIN_MAX_STACK)];
    theta_point_t hp_got[2*(HD_OPT_CHAIN_FIXED_SLOTS + HD_OPT_CHAIN_MAX_STACK)];
    for (size_t j = 0; j < count/2; ++j) unpack_2x(hp_in + 2*j, slots + j);
    memcpy(hp, slots, count/2*sizeof(*hp));
    if (final_h) generic_eval_hp(hp, count, &I2); else generic_eval_hp_no_h(hp, count, &I2);
    for (size_t j = 0; j < count; ++j) theta_isogeny_eval(&hp_out[j], &ref, &hp_in[j]);
    for (size_t j = 0; j < count/2; ++j) if (!(final_h ? fair_generic_raw2(&hp[j].c) : fair_generic_lt2(&hp[j].c))) return 0;
    for (size_t j = 0; j < count/2; ++j) unpack_2x(hp_got + 2*j, hp + j);
    if (!fair_generic_points(hp_got, hp_out, count)) return 0;
    for (int sample = -fair_generic_warmup; sample < fair_generic_samples; ++sample) {
        for (int side = 0; side < 2; ++side) {
            const int vector = side ^ (sample & 1);
            uint64_t ticks = 0;
            for (int rep = 0; rep < fair_generic_reps; ++rep) {
                if (vector) {
                    memcpy(hp, slots, count/2*sizeof(*hp));
                    const uint64_t start = HD_FAIR_BEGIN();
                    if (final_h) generic_eval_hp(hp, count, &I2); else generic_eval_hp_no_h(hp, count, &I2);
                    HD_FAIR_KEEP(hp);
                    ticks += HD_FAIR_END(start);
                } else {
                    memcpy(hp_out, hp_in, count*sizeof(*hp_out));
                    const uint64_t start = HD_FAIR_BEGIN();
                    for (size_t j = 0; j < count; ++j)
                        generic_scalar_eval(&hp_out[j], &hp_out[j], &eval_I, final_h);
                    HD_FAIR_KEEP(hp_out);
                    ticks += HD_FAIR_END(start);
                }
            }
            if (sample >= 0)
                hd_fair_row("generic-dispatch", vector ? "vector" : "asm", frame,
                            "reset-excluded", fixture, sample, (sample & 1) ? "BA" : "AB",
                            ticks, fair_generic_reps, (int)count);
        }
    }

    theta_structure_t DA[2] = {*domain, *domain}, pre = *domain;
    vfp2_t DP, NP;
    fp8_t AN, NN, DD;
    pack_1x4(&AN, &domain->null_point);
    pre.precomputation = 0; theta_precomputation(&pre);
    theta_precomp_1x4x2x1w_3m1s(&NN, &DD, &AN);
    if (!fair_generic_raw(&NN) || !fair_generic_raw(&DD) || !fp8_is_lt2p(&NN) || !fp8_is_lt2p(&DD)) return 0;
    unpack_1x4(&got[0], &NN); unpack_1x4(&got[1], &DD);
    make_unscaled_precomp(&want[0], &want[1], &pre);
    if (!fair_generic_points(got, want, 2)) return 0;
    theta_point_t scalar_N, scalar_D;
    generic_scalar_precomp(&scalar_N, &scalar_D, &domain->null_point);
    if (!fair_generic_points(&scalar_N, &want[0], 1) ||
        !fair_generic_points(&scalar_D, &want[1], 1)) return 0;
    GF_PAIR("generic-precomp", "prepared-null", 1,
        { generic_scalar_precomp(&scalar_N, &scalar_D, &domain->null_point); HD_FAIR_KEEP(scalar_N); HD_FAIR_KEEP(scalar_D); },
        { theta_precomp_1x4x2x1w_3m1s(&NN, &DD, &AN); HD_FAIR_KEEP(NN); HD_FAIR_KEEP(DD); });
    /* The terminal domain has an exceptional doubling map (zero tuple even
     * on its kernel). Production does not double there; do not benchmark it. */
    if (!final_h) return 1;
    theta_precomputation(&DA[0]); theta_precomputation(&DA[1]);
    /* Use the chain kernel pair as legitimate torsion doubling inputs. */
    P[0] = *k1; P[1] = *k2;
    pack_2x(&P2[0], P);
    pack_dbl_precomp_2x(&DP, &NP, DA);
    theta_dbl_2x(&O2[0], &P2[0], &DP, &NP);
    if (!fair_generic_lt2(&O2[0].c)) return 0;
    unpack_2x(G, &O2[0]);
    double_point(&S[0], &DA[0], &P[0]); double_point(&S[1], &DA[1], &P[1]);
    if (!fair_generic_points(G, S, 2)) return 0;
    generic_scalar_double(&G[0], &P[0], &scalar_N, &scalar_D);
    generic_scalar_double(&G[1], &P[1], &scalar_N, &scalar_D);
    if (!fair_generic_points(G, S, 2)) return 0;
    GF_PAIR("generic-double", "prepared", 2,
        { generic_scalar_double(&G[0], &P[0], &scalar_N, &scalar_D); generic_scalar_double(&G[1], &P[1], &scalar_N, &scalar_D); HD_FAIR_KEEP(G); },
        { theta_dbl_2x(&O2[0], &P2[0], &DP, &NP); HD_FAIR_KEEP(O2[0]); });
    return 1;
}

int hd_generic_fair(int reps, int samples, int warmup)
{
    chain_fixture_t fixture;
    if (reps <= 0 || samples <= 0 || warmup < 0) return 1;
    /* Exact entropy input: the ASCII identifier followed by zero bytes to 48.
     * Reset only the benchmark RNG; correctness targets retain system entropy. */
    unsigned char seed[48] = "poke-hd-fair-generic-v1";
    randombytes_init(seed, NULL, 256);
    if (!make_opt_chain_fixture(&fixture)) return 1;
    fair_generic_reps = reps; fair_generic_samples = samples; fair_generic_warmup = warmup;
    memset(fair_generic_counts_seen, 0, sizeof fair_generic_counts_seen);
    fair_generic_active = 1;
    int ok = chain_gluing_check(&fixture);
    fair_generic_active = 0;
    return ok ? 0 : 1;
}
#undef GF_PAIR

#undef GF_NAMED_PAIR

/* Shared test-only production fixture for the gluing microbenchmarks. */
int
hd_gluing_fixture(theta_couple_curve_t *E, theta_couple_jac_point_t K[2],
                   theta_couple_jac_point_t P[2])
{
    unsigned char seed[48] = "poke-hd-fair-gluing-v1";
    chain_fixture_t fixture;
    ec_basis_t basis1, basis2;
    randombytes_init(seed, NULL, 256);
    if (!make_opt_chain_fixture(&fixture)) return 0;
    *E = fixture.E12;
    basis1.P = fixture.T1.P1; basis1.Q = fixture.T2.P1; basis1.PmQ = fixture.T1m2.P1;
    basis2.P = fixture.T1.P2; basis2.Q = fixture.T2.P2; basis2.PmQ = fixture.T1m2.P2;
    lift_basis(&P[0].P1, &P[1].P1, &basis1, &E->E1);
    lift_basis(&P[0].P2, &P[1].P2, &basis2, &E->E2);
    /* Same exponent as the first gluing handoff of the production chain. */
    double_couple_jac_point_iter(&K[0], POWER_OF_2 - 3, E, &P[0]);
    double_couple_jac_point_iter(&K[1], POWER_OF_2 - 3, E, &P[1]);
    return 1;
}

#endif

#if !HD_RADIX52

static void
split_select(vfp2_t matrix[4], uint32_t selector)
{
    static const uint64_t planes[10] = {
        UINT64_C(0x01405415a220088a),
        UINT64_C(0x0000000040000218),
        UINT64_C(0x0000000020000148),
        UINT64_C(0x0000000010000248),
        UINT64_C(0x00000000a3605c9f),
        UINT64_C(0x0000000000002148),
        UINT64_C(0x00000000c65039af),
        UINT64_C(0x000000003650c9af),
        UINT64_C(0x0000000093506caf),
        UINT64_C(0x0000000000001248)
    };
    uint64_t code = 0, borrow = 0;
    __mmask8 pos[4], neg[4], ipos[4], ineg[4];

    for (int k = 0; k < 10; k++) {
        uint64_t mask = 0 - (uint64_t)((selector >> k) & 1u);
        code |= planes[k] & mask;
    }
    for (int row = 0; row < 4; row++) {
        uint8_t p = (code >> (4 * row)) & 15u;
        uint8_t n = (code >> (16 + 4 * row)) & 15u;
        uint8_t ip = (code >> (32 + 4 * row)) & 15u;
        uint8_t in = (code >> (48 + 4 * row)) & 15u;
        pos[row] = p | (p << 4);
        neg[row] = n | (n << 4);
        ipos[row] = ip | (ip << 4);
        ineg[row] = in | (in << 4);
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        uint64_t t = P51[i] - ONE_51[i];
        uint64_t minus = (t - borrow) & FP51_MASK;
        borrow = (P51[i] < ONE_51[i]) | (t < borrow);
        __m512i one = VSET1(ONE_51[i]), neg_one = VSET1(minus);
        for (int row = 0; row < 4; row++) {
            matrix[row].re.limb[i] = VMBLEND(neg[row], VZMOV(pos[row], one), neg_one);
            matrix[row].im.limb[i] = VMBLEND(ineg[row], VZMOV(ipos[row], one), neg_one);
        }
    }
}

static void
split_apply(theta_point_2x51_t *out,
                                      const theta_point_2x51_t *P,
                                      const vfp2_t matrix[4])
{
    const __m512i pair_swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i half_swap = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __mmask8 row_mask[4] = { 0x88, 0x44, 0x22, 0x11 };
#if HD_FAIR_LEVEL == 5
    vfp2_t Pwork = P->c;
#endif
    vfp2_t prod, pair, sum, cross, row_sum;

    for (int i = 0; i < FP51_LIMBS; i++) {
        out->c.re.limb[i] = VZERO;
        out->c.im.limb[i] = VZERO;
    }

#if HD_FAIR_LEVEL == 5
    // Each matrix entry is 0, +/-1, or +/-i, encoded with one component <p.
    // With Pwork <8p, each product is <8p^2 <pR and M8 returns <2p.
    for (int row = 0; row < 4; row++) {
        fp2_mul_8x1x1w(&prod, &matrix[row], &Pwork); // prod = mij * Pj for both packed points.
        for (int i = 0; i < FP51_LIMBS; i++) {
            pair.re.limb[i] = VPERMV(pair_swap, prod.re.limb[i]);
            pair.im.limb[i] = VPERMV(pair_swap, prod.im.limb[i]);
        }
        mp2_add_8x1x1w(&sum, &prod, &pair);         // sum adjacent pairs inside each point half.
        for (int i = 0; i < FP51_LIMBS; i++) {
            cross.re.limb[i] = VPERMV(half_swap, sum.re.limb[i]);
            cross.im.limb[i] = VPERMV(half_swap, sum.im.limb[i]);
        }
        mp2_add_8x1x1w(&row_sum, &sum, &cross); // row_sum <8p; the shared frame is narrowed after packing.
        for (int i = 0; i < FP51_LIMBS; i++) {
            out->c.re.limb[i] = VMBLEND(row_mask[row], out->c.re.limb[i], row_sum.re.limb[i]);
            out->c.im.limb[i] = VMBLEND(row_mask[row], out->c.im.limb[i], row_sum.im.limb[i]);
        }
    }
#else
    for (int row = 0; row < 4; row++) {
        fp2_mul_8x1x1w(&prod, &matrix[row], &P->c); // prod = mij * Pj for both packed points.
        for (int i = 0; i < FP51_LIMBS; i++) {
            pair.re.limb[i] = VPERMV(pair_swap, prod.re.limb[i]);
            pair.im.limb[i] = VPERMV(pair_swap, prod.im.limb[i]);
        }
        mp2_add_8x1x1w(&sum, &prod, &pair); // Pair sums <4p; the four-term row stays <8p.
        for (int i = 0; i < FP51_LIMBS; i++) {
            cross.re.limb[i] = VPERMV(half_swap, sum.re.limb[i]);
            cross.im.limb[i] = VPERMV(half_swap, sum.im.limb[i]);
        }
        mp2_add_8x1x1w(&row_sum, &sum, &cross); // row_sum <8p; Level I/III final square and 8x8 products return <2p.
        for (int i = 0; i < FP51_LIMBS; i++) {
            out->c.re.limb[i] = VMBLEND(row_mask[row], out->c.re.limb[i], row_sum.re.limb[i]);
            out->c.im.limb[i] = VMBLEND(row_mask[row], out->c.im.limb[i], row_sum.im.limb[i]);
        }
    }
#endif
}

static void
split_high(fp8_t *out, const theta_point_2x51_t *in)
{
    const __m512i high_dup = VSET(7, 7, 6, 6, 5, 5, 4, 4);

    for (int i = 0; i < FP51_LIMBS; i++) {
        const __m512i re = VPERMV(high_dup, in->c.re.limb[i]);
        const __m512i im = VPERMV(high_dup, in->c.im.limb[i]);
        out->limb[i] = VMBLEND(0xaa, re, im);
    }
}

static void
split_vector(ec_point_51t out_curve[2],
    ec_point_51t out_point1[6], ec_point_51t out_point2[6],
    const theta_point_2x51_t *A, const theta_point_2x51_t slots[3])
{
    fp8_t product_curve51;
    vfp2_t chain_out[3];
    const uint32_t splitting_selector = get_index_splitting_zero_mask_1x(&(*A));

    theta_point_2x51_t B0, B0_slot, product_slot;
    vfp2_t splitting_matrix[4];
    fp8_t B0_4x;

    split_select(splitting_matrix, splitting_selector);

    // B0 = M * current_null. Only the high half of current_null is live here.
    split_apply(&B0, &(*A), splitting_matrix);
#if HD_FAIR_LEVEL == 5
    // Four raw products sum to <8p. Narrow only the shared frame; each
    // evaluated point remains <8p until its multiplication by this <2p frame.
    split_high(&B0_4x, &B0);
    fp_condsub_8x1w(&B0_4x, &B0_4x, P51_X4);
    fp_condsub_8x1w(&B0_4x, &B0_4x, P51_X2);
    {
        const __m512i re_idx = VSET(6, 4, 2, 0, 6, 4, 2, 0);
        const __m512i im_idx = VSET(7, 5, 3, 1, 7, 5, 3, 1);

        for (int i = 0; i < FP51_LIMBS; i++) {
            B0_slot.c.re.limb[i] = VPERMV(re_idx, B0_4x.limb[i]);
            B0_slot.c.im.limb[i] = VPERMV(im_idx, B0_4x.limb[i]);
        }
    }
    theta_to_product_1x4x2x1w((&product_curve51), &B0_4x);
#else
    split_high(&B0_4x, &B0);
    theta_to_product_1x4x2x1w((&product_curve51), &B0_4x);
    {
        const __m512i high_to_both = VSET(7, 6, 5, 4, 7, 6, 5, 4);

        for (int i = 0; i < FP51_LIMBS; i++) {
            B0_slot.c.re.limb[i] = VPERMV(high_to_both, B0.c.re.limb[i]);
            B0_slot.c.im.limb[i] = VPERMV(high_to_both, B0.c.im.limb[i]);
        }
    }
#endif

    for (int slot = 0; slot < 3; slot++) {
        // P_product = M * P, then write two Montgomery product points in RADIX-51.
        split_apply(&product_slot, &slots[slot], splitting_matrix);
        theta_product_point_to_montgomery_2x(&chain_out[slot], &product_slot, &B0_slot);
    }
    const int point_ch[2][4] = { { 7, 6, 5, 4 }, { 3, 2, 1, 0 } };

    // product_curve channels 7..0 = A.im, A.re, C.im, C.re, A2.im, A2.re, C2.im, C2.re.
    get_channel_8x1w(out_curve[0].X.re, &product_curve51, 6);
    get_channel_8x1w(out_curve[0].X.im, &product_curve51, 7);
    get_channel_8x1w(out_curve[0].Z.re, &product_curve51, 4);
    get_channel_8x1w(out_curve[0].Z.im, &product_curve51, 5);
    get_channel_8x1w(out_curve[1].X.re, &product_curve51, 2);
    get_channel_8x1w(out_curve[1].X.im, &product_curve51, 3);
    get_channel_8x1w(out_curve[1].Z.re, &product_curve51, 0);
    get_channel_8x1w(out_curve[1].Z.im, &product_curve51, 1);

    for (int batch = 0; batch < 3; batch++) {
        for (int point = 0; point < 2; point++) {
            const int out = 2 * batch + point;
            // product_point lanes are X1, Z1, X2, Z2 for each packed theta point.
            get_channel_8x1w(out_point1[out].X.re, &chain_out[batch].re, point_ch[point][0]);
            get_channel_8x1w(out_point1[out].X.im, &chain_out[batch].im, point_ch[point][0]);
            get_channel_8x1w(out_point1[out].Z.re, &chain_out[batch].re, point_ch[point][1]);
            get_channel_8x1w(out_point1[out].Z.im, &chain_out[batch].im, point_ch[point][1]);
            get_channel_8x1w(out_point2[out].X.re, &chain_out[batch].re, point_ch[point][2]);
            get_channel_8x1w(out_point2[out].X.im, &chain_out[batch].im, point_ch[point][2]);
            get_channel_8x1w(out_point2[out].Z.re, &chain_out[batch].re, point_ch[point][3]);
            get_channel_8x1w(out_point2[out].Z.im, &chain_out[batch].im, point_ch[point][3]);
        }
    }
}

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
                if (!fp51_lt_p(raw)) fp51_subp(raw);
                if (!fp51_lt_p(raw)) return 0;
            }
        }
    }
    theta_product_structure_to_elliptic_product(&curve, &oracle.B);
    if (!product_curve51_check("split vector curve", curves, &curve)) return 0;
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
    chain_fixture_t input;
    unsigned char seed[48] = "poke-hd-fair-splitting-v1";
    fp2_t constants[5];
    {
        fp_set_small(&(&constants[4])->re, (0));
            fp_set_small(&(&constants[4])->im, (1));
    } fp2_neg(&constants[0], &constants[4]);
    fp2_set_one(&constants[3]); fp2_neg(&constants[1], &constants[3]); fp2_set_zero(&constants[2]);
    randombytes_init(seed, NULL, 256);
    if (!make_opt_chain_fixture(&input)) return 1;
    split_capture_seen = 0;
    split_capture_active = 1;
    int ok = chain_gluing_check(&input);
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
                {
        fp_set_small(&(&scale)->re, (17 + i));
            fp_set_small(&(&scale)->im, (31 + i));
    }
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

#endif

#if !HD_RADIX52
/* Included after the backend's correctness helpers. */
#ifndef HD_GLUING_FAIR_H
#define HD_GLUING_FAIR_H
#ifdef HD_FAIR_LEVEL

/* Reject the all-zero projective tuple. */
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
           theta_pair_equal("gluing", got, want);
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
        fp2_from51(&lanes[i], &lane);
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
    pack_2x(&frame, want);
    vfp2_t tensor, coord, term;

    // Replay the carried <8p tensor/matrix image before its square consumer.
    fp2_mul_8x1x1w(&tensor, &product[THETA_PRODUCT_LEFT], &product[THETA_PRODUCT_RIGHT]);
    for (int col = 0; col < THETA_MATRIX_COLUMNS; col++) {
        const __m512i idx = VSET(7-col, 7-col, 7-col, 7-col, 3-col, 3-col, 3-col, 3-col);
        for (int i = 0; i < FP51_LIMBS; i++) {
            coord.re.limb[i] = VPERMV(idx, tensor.re.limb[i]);
            coord.im.limb[i] = VPERMV(idx, tensor.im.limb[i]);
        }
        fp2_mul_8x1x1w(&term, &coord, &N[col]);
        if (col == 0) {
            packed.c = term;
        } else {
            mp2_add_8x1x1w(&packed.c, &packed.c, &term);
        }
    }
    if (!check_vfp2_lt8p("fair raw ProductToTheta", &packed.c) ||
        !check_gluing_consumer(&packed, &frame.c)) return 0;
    glue_unpack_2x(got, &packed);
    want[0] = phi->T1_8; want[1] = phi->T2_8;
    if (!gluing_fair_pair_projective(got, want)) return 0;
#if HD_FAIR_LEVEL == 5
    vfp2_t L;
    theta_point_2x51_t squared;
    gluing_codomain1x8x1x1w(&L, &squared, product, N);
    if (!check_vfp2_lt8p("fair raw squared theta", &squared.c) ||
        !fp8_belownp(&squared.c.re, 4) ||
        !fp8_belownp(&squared.c.im, 4) ||
        !check_vfp2_lt8p("fair raw codomain L", &L)) return 0;
    glue_unpack_2x(got, &squared);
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
        if (!gluing_fixture_make(&phi, P, K, A, yy, xx)) return 1;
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
        glue_unpack_2x(got, &vector_out);
        if (!gluing_fair_pair_projective(got, want) || !check_gluing_consumer(&vector_out, &in.yyxx)) return 1;
        gluing_scalar_eval(scalar_out, P, K, curves, yy, xx, &phi);
        if (!gluing_fair_pair_equal(got, scalar_out) ||
            !gluing_fair_pair_projective(scalar_out, want)) return 1;
        VectorizedBatchedGluingEvalBasis(&sqisign_out, &in.PX, &in.PY, &in.PZ, &in.QX, &in.QY, &in.QZ, &in.A, &in.yyxx, in.N);
        glue_unpack_2x(got, &sqisign_out);
        if (!gluing_fair_pair_projective(got, want) || !check_gluing_consumer(&sqisign_out, &in.yyxx)) return 1;

        jac_addcomponents_4x2x1w(&in.U, &in.V, &in.W, &in.PX, &in.PY, &in.PZ, &in.QX, &in.QY, &in.QZ, &in.A);
        gluing_eval_components_2x(&vector_out, &in.U, &in.V, &in.W, &in.yyxx, in.N);
        glue_unpack_2x(got, &vector_out);
        if (!gluing_fair_pair_projective(got, want) || !check_gluing_consumer(&vector_out, &in.yyxx)) return 1;
        gluing_eval_components_sqisign_2x(&sqisign_out, &in.U, &in.V, &in.W, &in.yyxx, in.N);
        glue_unpack_2x(got, &sqisign_out);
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
        pack_2x(&I, got);
        gluing_eval_point_special_case(&want[0], &special[0], &phi);
        gluing_eval_point_special_case(&want[1], &special[1], &phi);
        gluing_eval_special_2x(&vector_out, packed_special, &I, in.N);
        glue_unpack_2x(got, &vector_out);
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
        if (!check_vfp2_lt8p("codomain L", &L)) return 1;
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
        want[0] = want[1] = frame; pack_2x(&I, want);
        want[0] = want[1] = null; pack_2x(&vector_out, want);
        if (!gluing_fair_pair_nonzero(got) || !check_gluing_consumer(&vector_out, &I.c)) return 1;
        /* Restore the special-evaluation frame for the timed special entry. */
        want[0] = want[1] = phi.precomputation; pack_2x(&I, want);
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
#endif
#endif

#endif

#if !HD_RADIX52
#ifdef HD_FAIR_LEVEL
/* Prepared four- and two-torsion coordinates to the complete change matrix. */

#define K4X (*X4)
#define K4Z (*Z4)
#define K2X (*X2)
#define K2Z (*Z2)
static void
basis_vector(vfp2_t out[THETA_MATRIX_COLUMNS],
    const fp8_t *X4, const fp8_t *Z4, const fp8_t *X2, const fp8_t *Z2)
{
    fp2_vec_t x[4], z[4], u[4], w[4];
    fp2_vec_t a[8], b[8], den[8];
    fp8_t a4, b4, acc4;
    vfp2_t p0, p1, p0_pair, detv;
    vfp2_t q0_l, q0_r, q0, q1_l, q1_r, q1, diff, neg_q0, neg_q1, zv;
    vfp2_t term0, term1, term2, acc, pair;
    fp2_vec_t M00[4], M01[4], M10[4], M11[4];
    vfp2_t row1;
    const __m512i adj = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i first_row_terms = VSET(15, 7, 13, 5, 11, 3, 9, 1);

    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&x[0])->re, (&K4X), re_lane);
        get_channel_8x1w((&x[0])->im, (&K4X), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(1);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&x[1])->re, (&K4X), re_lane);
        get_channel_8x1w((&x[1])->im, (&K4X), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(2);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&x[2])->re, (&K4X), re_lane);
        get_channel_8x1w((&x[2])->im, (&K4X), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(3);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&x[3])->re, (&K4X), re_lane);
        get_channel_8x1w((&x[3])->im, (&K4X), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&z[0])->re, (&K4Z), re_lane);
        get_channel_8x1w((&z[0])->im, (&K4Z), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(1);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&z[1])->re, (&K4Z), re_lane);
        get_channel_8x1w((&z[1])->im, (&K4Z), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(2);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&z[2])->re, (&K4Z), re_lane);
        get_channel_8x1w((&z[2])->im, (&K4Z), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(3);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&z[3])->re, (&K4Z), re_lane);
        get_channel_8x1w((&z[3])->im, (&K4Z), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&u[0])->re, (&K2X), re_lane);
        get_channel_8x1w((&u[0])->im, (&K2X), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(1);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&u[1])->re, (&K2X), re_lane);
        get_channel_8x1w((&u[1])->im, (&K2X), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(2);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&u[2])->re, (&K2X), re_lane);
        get_channel_8x1w((&u[2])->im, (&K2X), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(3);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&u[3])->re, (&K2X), re_lane);
        get_channel_8x1w((&u[3])->im, (&K2X), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&w[0])->re, (&K2Z), re_lane);
        get_channel_8x1w((&w[0])->im, (&K2Z), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(1);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&w[1])->re, (&K2Z), re_lane);
        get_channel_8x1w((&w[1])->im, (&K2Z), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(2);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&w[2])->re, (&K2Z), re_lane);
        get_channel_8x1w((&w[2])->im, (&K2Z), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(3);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&w[3])->re, (&K2Z), re_lane);
        get_channel_8x1w((&w[3])->im, (&K2Z), im_lane);
    }

    // Component records:
    //   K_i = (x_i:z_i), [2]K_i = (u_i:w_i),
    //   den_i = z_i, det_i = x_i*w_i - u_i*z_i.
    // p0 = x*w | u*z, channels 7..0 = xw11 | xw12 | xw21 | xw22 | uz11 | uz12 | uz21 | uz22.
    a[0] = x[0]; a[1] = x[1]; a[2] = x[2]; a[3] = x[3];
    a[4] = u[0]; a[5] = u[1]; a[6] = u[2]; a[7] = u[3];
    b[0] = w[0]; b[1] = w[1]; b[2] = w[2]; b[3] = w[3];
    b[4] = z[0]; b[5] = z[1]; b[6] = z[2]; b[7] = z[3];
    {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&q0_l)->re.limb[i] = VSET((a)[0].re[i], (a)[1].re[i], (a)[2].re[i], (a)[3].re[i],
                                          (a)[4].re[i], (a)[5].re[i], (a)[6].re[i], (a)[7].re[i]);
            (&q0_l)->im.limb[i] = VSET((a)[0].im[i], (a)[1].im[i], (a)[2].im[i], (a)[3].im[i],
                                          (a)[4].im[i], (a)[5].im[i], (a)[6].im[i], (a)[7].im[i]);
        }
    }
    {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&q0_r)->re.limb[i] = VSET((b)[0].re[i], (b)[1].re[i], (b)[2].re[i], (b)[3].re[i],
                                          (b)[4].re[i], (b)[5].re[i], (b)[6].re[i], (b)[7].re[i]);
            (&q0_r)->im.limb[i] = VSET((b)[0].im[i], (b)[1].im[i], (b)[2].im[i], (b)[3].im[i],
                                          (b)[4].im[i], (b)[5].im[i], (b)[6].im[i], (b)[7].im[i]);
        }
    }
    fp2_mul_8x1x1w(&p0, &q0_l, &q0_r);

    // p1 = x*u | w*z, channels 7..0 = xu11 | xu12 | xu21 | xu22 | wz11 | wz12 | wz21 | wz22.
    a[0] = x[0]; a[1] = x[1]; a[2] = x[2]; a[3] = x[3];
    a[4] = w[0]; a[5] = w[1]; a[6] = w[2]; a[7] = w[3];
    b[0] = u[0]; b[1] = u[1]; b[2] = u[2]; b[3] = u[3];
    b[4] = z[0]; b[5] = z[1]; b[6] = z[2]; b[7] = z[3];
    {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&q0_l)->re.limb[i] = VSET((a)[0].re[i], (a)[1].re[i], (a)[2].re[i], (a)[3].re[i],
                                          (a)[4].re[i], (a)[5].re[i], (a)[6].re[i], (a)[7].re[i]);
            (&q0_l)->im.limb[i] = VSET((a)[0].im[i], (a)[1].im[i], (a)[2].im[i], (a)[3].im[i],
                                          (a)[4].im[i], (a)[5].im[i], (a)[6].im[i], (a)[7].im[i]);
        }
    }
    {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&q0_r)->re.limb[i] = VSET((b)[0].re[i], (b)[1].re[i], (b)[2].re[i], (b)[3].re[i],
                                          (b)[4].re[i], (b)[5].re[i], (b)[6].re[i], (b)[7].re[i]);
            (&q0_r)->im.limb[i] = VSET((b)[0].im[i], (b)[1].im[i], (b)[2].im[i], (b)[3].im[i],
                                          (b)[4].im[i], (b)[5].im[i], (b)[6].im[i], (b)[7].im[i]);
        }
    }
    fp2_mul_8x1x1w(&p1, &q0_l, &q0_r);

    // detv high half = x*w - u*z for the four component matrices.
    for (int i = 0; i < FP51_LIMBS; i++) {
        p0_pair.re.limb[i] = VPERMV(VSET(3, 2, 1, 0, 3, 2, 1, 0), p0.re.limb[i]);
        p0_pair.im.limb[i] = VPERMV(VSET(3, 2, 1, 0, 3, 2, 1, 0), p0.im.limb[i]);
    }
    mp2_subadd2p_8x1x1w(&detv, &p0, &p0_pair);

    den[0] = z[0]; den[1] = z[1]; den[2] = z[2]; den[3] = z[3];
    {
        const int physical_channel = 7 - (0);
        get_channel_8x1w((&den[4])->re, &(&detv)->re, physical_channel);
        get_channel_8x1w((&den[4])->im, &(&detv)->im, physical_channel);
    }
    {
        const int physical_channel = 7 - (1);
        get_channel_8x1w((&den[5])->re, &(&detv)->re, physical_channel);
        get_channel_8x1w((&den[5])->im, &(&detv)->im, physical_channel);
    }
    {
        const int physical_channel = 7 - (2);
        get_channel_8x1w((&den[6])->re, &(&detv)->re, physical_channel);
        get_channel_8x1w((&den[6])->im, &(&detv)->im, physical_channel);
    }
    {
        const int physical_channel = 7 - (3);
        get_channel_8x1w((&den[7])->re, &(&detv)->re, physical_channel);
        get_channel_8x1w((&den[7])->im, &(&detv)->im, physical_channel);
    }
    // Scalar island: invert z_i and det_i together, then return to packed rows.
    fp2_t inverse[8];
    for (int i = 0; i < 8; i++) {
        fp2_51to64(&inverse[i], &den[i]);
    }
    fp2_batched_inv(inverse, 8);
    for (int i = 0; i < 8; i++) {
        fp2_64to51(&den[i], &inverse[i]);
    }

    // q0 = (x*u)*det^-1 | (u*z)*det^-1.
    for (int i = 0; i < FP51_LIMBS; i++) {
        q0_l.re.limb[i] = VMBLEND(0x0F, p1.re.limb[i], p0.re.limb[i]);
        q0_l.im.limb[i] = VMBLEND(0x0F, p1.im.limb[i], p0.im.limb[i]);
    }
    a[0] = den[4]; a[1] = den[5]; a[2] = den[6]; a[3] = den[7];
    a[4] = den[4]; a[5] = den[5]; a[6] = den[6]; a[7] = den[7];
    {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&q0_r)->re.limb[i] = VSET((a)[0].re[i], (a)[1].re[i], (a)[2].re[i], (a)[3].re[i],
                                          (a)[4].re[i], (a)[5].re[i], (a)[6].re[i], (a)[7].re[i]);
            (&q0_r)->im.limb[i] = VSET((a)[0].im[i], (a)[1].im[i], (a)[2].im[i], (a)[3].im[i],
                                          (a)[4].im[i], (a)[5].im[i], (a)[6].im[i], (a)[7].im[i]);
        }
    }
    fp2_mul_8x1x1w(&q0, &q0_l, &q0_r);

    // q1 = x*z^-1 | (w*z)*det^-1.
    a[0] = x[0]; a[1] = x[1]; a[2] = x[2]; a[3] = x[3];
    {
        const int physical_channel = 7 - (4);
        get_channel_8x1w((&a[4])->re, &(&p1)->re, physical_channel);
        get_channel_8x1w((&a[4])->im, &(&p1)->im, physical_channel);
    }
    {
        const int physical_channel = 7 - (5);
        get_channel_8x1w((&a[5])->re, &(&p1)->re, physical_channel);
        get_channel_8x1w((&a[5])->im, &(&p1)->im, physical_channel);
    }
    {
        const int physical_channel = 7 - (6);
        get_channel_8x1w((&a[6])->re, &(&p1)->re, physical_channel);
        get_channel_8x1w((&a[6])->im, &(&p1)->im, physical_channel);
    }
    {
        const int physical_channel = 7 - (7);
        get_channel_8x1w((&a[7])->re, &(&p1)->re, physical_channel);
        get_channel_8x1w((&a[7])->im, &(&p1)->im, physical_channel);
    }
    b[0] = den[0]; b[1] = den[1]; b[2] = den[2]; b[3] = den[3];
    b[4] = den[4]; b[5] = den[5]; b[6] = den[6]; b[7] = den[7];
    {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&q1_l)->re.limb[i] = VSET((a)[0].re[i], (a)[1].re[i], (a)[2].re[i], (a)[3].re[i],
                                          (a)[4].re[i], (a)[5].re[i], (a)[6].re[i], (a)[7].re[i]);
            (&q1_l)->im.limb[i] = VSET((a)[0].im[i], (a)[1].im[i], (a)[2].im[i], (a)[3].im[i],
                                          (a)[4].im[i], (a)[5].im[i], (a)[6].im[i], (a)[7].im[i]);
        }
    }
    {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&q1_r)->re.limb[i] = VSET((b)[0].re[i], (b)[1].re[i], (b)[2].re[i], (b)[3].re[i],
                                          (b)[4].re[i], (b)[5].re[i], (b)[6].re[i], (b)[7].re[i]);
            (&q1_r)->im.limb[i] = VSET((b)[0].im[i], (b)[1].im[i], (b)[2].im[i], (b)[3].im[i],
                                          (b)[4].im[i], (b)[5].im[i], (b)[6].im[i], (b)[7].im[i]);
        }
    }
    fp2_mul_8x1x1w(&q1, &q1_l, &q1_r);

    memset(&zv, 0, sizeof(zv));
    mp2_subadd2p_8x1x1w(&diff, &q0, &q1);        // high half = M_i10.
    mp2_subadd2p_8x1x1w(&neg_q0, &zv, &q0);      // low half = M_i00.
    mp2_subadd2p_8x1x1w(&neg_q1, &zv, &q1);      // low half = M_i01.

    // Extract the four 2x2 component matrices M_i before building rows M[0..3].
    for (int i = 0; i < 4; i++) {
        {
            const int physical_channel = 7 - (i);
            get_channel_8x1w((&M10[i])->re, &(&diff)->re, physical_channel);
            get_channel_8x1w((&M10[i])->im, &(&diff)->im, physical_channel);
        }
        {
            const int physical_channel = 7 - (4 + i);
            get_channel_8x1w((&M11[i])->re, &(&q0)->re, physical_channel);
            get_channel_8x1w((&M11[i])->im, &(&q0)->im, physical_channel);
        }
        {
            const int physical_channel = 7 - (4 + i);
            get_channel_8x1w((&M00[i])->re, &(&neg_q0)->re, physical_channel);
            get_channel_8x1w((&M00[i])->im, &(&neg_q0)->im, physical_channel);
        }
        {
            const int physical_channel = 7 - (4 + i);
            get_channel_8x1w((&M01[i])->re, &(&neg_q1)->re, physical_channel);
            get_channel_8x1w((&M01[i])->im, &(&neg_q1)->im, physical_channel);
        }
    }

    // t001/t101/t002/t102 = first columns of M11*M21 and M12*M22,
    // used to form row 0 of the ProductToTheta change matrix.
    a[0] = M00[0]; a[1] = M01[0]; a[2] = M10[0]; a[3] = M11[0];
    a[4] = M00[1]; a[5] = M01[1]; a[6] = M10[1]; a[7] = M11[1];
    b[0] = M00[2]; b[1] = M10[2]; b[2] = M00[2]; b[3] = M10[2];
    b[4] = M00[3]; b[5] = M10[3]; b[6] = M00[3]; b[7] = M10[3];
    {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&term0)->re.limb[i] = VSET((a)[0].re[i], (a)[1].re[i], (a)[2].re[i], (a)[3].re[i],
                                          (a)[4].re[i], (a)[5].re[i], (a)[6].re[i], (a)[7].re[i]);
            (&term0)->im.limb[i] = VSET((a)[0].im[i], (a)[1].im[i], (a)[2].im[i], (a)[3].im[i],
                                          (a)[4].im[i], (a)[5].im[i], (a)[6].im[i], (a)[7].im[i]);
        }
    }
    {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&term1)->re.limb[i] = VSET((b)[0].re[i], (b)[1].re[i], (b)[2].re[i], (b)[3].re[i],
                                          (b)[4].re[i], (b)[5].re[i], (b)[6].re[i], (b)[7].re[i]);
            (&term1)->im.limb[i] = VSET((b)[0].im[i], (b)[1].im[i], (b)[2].im[i], (b)[3].im[i],
                                          (b)[4].im[i], (b)[5].im[i], (b)[6].im[i], (b)[7].im[i]);
        }
    }
    fp2_mul_8x1x1w(&term2, &term0, &term1);
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(adj, term2.re.limb[i]);
        pair.im.limb[i] = VPERMV(adj, term2.im.limb[i]);
    }
    mp2_add_8x1x1w(&term2, &term2, &pair);
    /* term2 lanes 7..0 = t001|t001|t101|t101|t002|t002|t102|t102, <4p.
     * Interleave re/im directly; logical products are t001*t002, t001*t102,
     * t101*t002, t101*t102. Each physical lane pair is (re,im), low to high. */
    {
        const __m512i left = VSET(15, 7, 15, 7, 13, 5, 13, 5);
        const __m512i right = VSET(11, 3, 9, 1, 11, 3, 9, 1);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a4.limb[i] = _mm512_permutex2var_epi64(term2.re.limb[i], left, term2.im.limb[i]);
            b4.limb[i] = _mm512_permutex2var_epi64(term2.re.limb[i], right, term2.im.limb[i]);
        }
    }
    fp2_mul_4x2x1w(&acc4, &a4, &b4); // 4p x 4p; natural output, carried.

    // Fold the remaining two 4-product groups into one M8. Keep the pair
    // sums raw until all row-0 terms have been accumulated.
    a[0] = M00[2]; a[1] = M00[0]; a[2] = M00[2]; a[3] = M00[0];
    a[4] = M10[2]; a[5] = M10[0]; a[6] = M10[2]; a[7] = M10[0];
    b[0] = M00[3]; b[1] = M00[1]; b[2] = M10[3]; b[3] = M10[1];
    b[4] = M00[3]; b[5] = M00[1]; b[6] = M10[3]; b[7] = M10[1];
    {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&term0)->re.limb[i] = VSET((a)[0].re[i], (a)[1].re[i], (a)[2].re[i], (a)[3].re[i],
                                          (a)[4].re[i], (a)[5].re[i], (a)[6].re[i], (a)[7].re[i]);
            (&term0)->im.limb[i] = VSET((a)[0].im[i], (a)[1].im[i], (a)[2].im[i], (a)[3].im[i],
                                          (a)[4].im[i], (a)[5].im[i], (a)[6].im[i], (a)[7].im[i]);
        }
    } {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&term1)->re.limb[i] = VSET((b)[0].re[i], (b)[1].re[i], (b)[2].re[i], (b)[3].re[i],
                                          (b)[4].re[i], (b)[5].re[i], (b)[6].re[i], (b)[7].re[i]);
            (&term1)->im.limb[i] = VSET((b)[0].im[i], (b)[1].im[i], (b)[2].im[i], (b)[3].im[i],
                                          (b)[4].im[i], (b)[5].im[i], (b)[6].im[i], (b)[7].im[i]);
        }
    }
    fp2_mul_8x1x1w(&term2, &term0, &term1);
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(adj, term2.re.limb[i]);
        pair.im.limb[i] = VPERMV(adj, term2.im.limb[i]);
    }
    mp2_add_8x1x1w(&term2, &term2, &pair);
    /* Row 0 = acc4 + raw paired sums + (1,0,0,0): re<7p, im<9p.
     * Add Montgomery one only in physical lane 6, then carry once.
     * The next row products require row 0 <3p: subtract 4p, then 2p. */
    {
        __m512i c = VZERO, t;
        for (int i = 0; i < FP51_LIMBS; i++) {
            t = _mm512_permutex2var_epi64(term2.re.limb[i], first_row_terms, term2.im.limb[i]);
            t = VADD(VADD(acc4.limb[i], t), VSET(0, ONE_51[i], 0, 0, 0, 0, 0, 0));
            t = VADD(t, c);
            acc4.limb[i] = VAND(t, FP51_VEC_MASK);  c = VSHR(t, FP51_RADIX);
        }
    }
    fp_condsub_8x1w(&acc4, &acc4, P51_X4);
    fp_condsub_8x1w(&acc4, &acc4, P51_X2); // Row 0 <3p.
    {
        const __m512i re = VSET(6, 4, 2, 0, 0, 0, 0, 0);
        const __m512i im = VSET(7, 5, 3, 1, 0, 0, 0, 0);
        for (int i = 0; i < FP51_LIMBS; i++) {
            acc.re.limb[i] = _mm512_maskz_permutexvar_epi64(0xF0, re, acc4.limb[i]);
            acc.im.limb[i] = _mm512_maskz_permutexvar_epi64(0xF0, im, acc4.limb[i]);
        }
    }
    // Store row 0 directly in N[col] = M0j|M1j|M2j|M3j, duplicated.
    for (int col = 0; col < THETA_MATRIX_COLUMNS; col++) {
        const __m512i index = VSET1(7 - col);
        for (int i = 0; i < FP51_LIMBS; i++) {
            out[col].re.limb[i] = VPERMV(index, acc.re.limb[i]);
            out[col].im.limb[i] = VPERMV(index, acc.im.limb[i]);
        }
    }

    // Row 1: translation action on row 0, <4p * <3p -> <2p products.
    {
        const __m512i index = VSET(7, 6, 7, 6, 5, 4, 5, 4);
        for (int i = 0; i < FP51_LIMBS; i++) {
            term0.re.limb[i] = VSET(M00[3].re[i], M01[3].re[i], M10[3].re[i], M11[3].re[i],
                                    M00[3].re[i], M01[3].re[i], M10[3].re[i], M11[3].re[i]);
            term1.re.limb[i] = VPERMV(index, acc.re.limb[i]);
            term0.im.limb[i] = VSET(M00[3].im[i], M01[3].im[i], M10[3].im[i], M11[3].im[i],
                                    M00[3].im[i], M01[3].im[i], M10[3].im[i], M11[3].im[i]);
            term1.im.limb[i] = VPERMV(index, acc.im.limb[i]);
        }
    }
    fp2_mul_8x1x1w(&term2, &term0, &term1);
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(adj, term2.re.limb[i]);
        pair.im.limb[i] = VPERMV(adj, term2.im.limb[i]);
    }
    mp2_add_8x1x1w(&term2, &term2, &pair);
    fp_condsub_8x1w(&term2.re, &term2.re, P51_X2);
    fp_condsub_8x1w(&term2.im, &term2.im, P51_X2);
    row1 = term2;
    // Store row 1 directly in N[col] = M0j|M1j|M2j|M3j, duplicated.
    for (int col = 0; col < THETA_MATRIX_COLUMNS; col++) {
        const __m512i index = VSET1(7 - 2 * col);
        for (int i = 0; i < FP51_LIMBS; i++) {
            out[col].re.limb[i] = VMBLEND(0x44, out[col].re.limb[i], VPERMV(index, term2.re.limb[i]));
            out[col].im.limb[i] = VMBLEND(0x44, out[col].im.limb[i], VPERMV(index, term2.im.limb[i]));
        }
    }

    // Row 2: translation action on row 0, <4p * <3p -> <2p products.
    {
        const __m512i index = VSET(7, 5, 6, 4, 7, 5, 6, 4);
        for (int i = 0; i < FP51_LIMBS; i++) {
            term0.re.limb[i] = VSET(M00[0].re[i], M01[0].re[i], M00[0].re[i], M01[0].re[i],
                                    M10[0].re[i], M11[0].re[i], M10[0].re[i], M11[0].re[i]);
            term1.re.limb[i] = VPERMV(index, acc.re.limb[i]);
            term0.im.limb[i] = VSET(M00[0].im[i], M01[0].im[i], M00[0].im[i], M01[0].im[i],
                                    M10[0].im[i], M11[0].im[i], M10[0].im[i], M11[0].im[i]);
            term1.im.limb[i] = VPERMV(index, acc.im.limb[i]);
        }
    }
    fp2_mul_8x1x1w(&term2, &term0, &term1);
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(adj, term2.re.limb[i]);
        pair.im.limb[i] = VPERMV(adj, term2.im.limb[i]);
    }
    mp2_add_8x1x1w(&term2, &term2, &pair);
    fp_condsub_8x1w(&term2.re, &term2.re, P51_X2);
    fp_condsub_8x1w(&term2.im, &term2.im, P51_X2);
    // Store row 2 directly in N[col] = M0j|M1j|M2j|M3j, duplicated.
    for (int col = 0; col < THETA_MATRIX_COLUMNS; col++) {
        const __m512i index = VSET1(7 - 2 * col);
        for (int i = 0; i < FP51_LIMBS; i++) {
            out[col].re.limb[i] = VMBLEND(0x22, out[col].re.limb[i], VPERMV(index, term2.re.limb[i]));
            out[col].im.limb[i] = VMBLEND(0x22, out[col].im.limb[i], VPERMV(index, term2.im.limb[i]));
        }
    }

    // Row 3: translation action on row 1.
    {
        const __m512i index = VSET(7, 3, 5, 1, 7, 3, 5, 1);
        for (int i = 0; i < FP51_LIMBS; i++) {
            term1.re.limb[i] = VPERMV(index, row1.re.limb[i]);
            term1.im.limb[i] = VPERMV(index, row1.im.limb[i]);
        }
    }
    fp2_mul_8x1x1w(&term2, &term0, &term1);
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(adj, term2.re.limb[i]);
        pair.im.limb[i] = VPERMV(adj, term2.im.limb[i]);
    }
    mp2_add_8x1x1w(&term2, &term2, &pair);
    fp_condsub_8x1w(&term2.re, &term2.re, P51_X2);
    fp_condsub_8x1w(&term2.im, &term2.im, P51_X2);
    // Store row 3 directly in N[col] = M0j|M1j|M2j|M3j, duplicated.
    for (int col = 0; col < THETA_MATRIX_COLUMNS; col++) {
        const __m512i index = VSET1(7 - 2 * col);
        for (int i = 0; i < FP51_LIMBS; i++) {
            out[col].re.limb[i] = VMBLEND(0x11, out[col].re.limb[i], VPERMV(index, term2.re.limb[i]));
            out[col].im.limb[i] = VMBLEND(0x11, out[col].im.limb[i], VPERMV(index, term2.im.limb[i]));
        }
    }
}

#undef K4X
#undef K4Z
#undef K2X
#undef K2Z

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
                {
        fp_set_small(&(&scale)->re, (17 + i));
            fp_set_small(&(&scale)->im, (29 + i));
    }
                fp2_mul(&P[i].x, &P[i].x, &scale); fp2_mul(&P[i].z, &P[i].z, &scale);
            }
            ec_dbl(&Q[i], (i & 1) ? &E.E2 : &E.E1, &P[i]);
            x4[i] = P[i].x; z4[i] = P[i].z; x2[i] = Q[i].x; z2[i] = Q[i].z;
        }
        oracle.domain = E;
        oracle.K1_4.P1 = P[0]; oracle.K1_4.P2 = P[1];
        oracle.K2_4.P1 = P[2]; oracle.K2_4.P2 = P[3];
        basis_scalar_fragment(&oracle);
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
                    for (int j = 1; j < bound && !fp51_lt_p(raw); j++) fp51_subp(raw);
                    if (!fp51_lt_p(raw)) return 1;
                }
                fp2_from51(&value, &v);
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

#endif

#ifdef HD_FAIR_LEVEL
#include <rng.h>
#endif

static int
parse_positive(const char *text, int *out)
{
    char *end = NULL;
    errno = 0;
    long value = strtol(text, &end, 10);

    if (errno || *text == '\0' || *end != '\0' || value <= 0 || value > 1000000L) {
        return 0;
    }

    *out = (int)value;
    return 1;
}

static void
usage(const char *program)
{
    fprintf(stderr,
            "usage: %s --case {theta-chain-core|theta-chain-same-input} [reps [chain-reps]]\n",
            program);
#ifdef HD_FAIR_LEVEL
    fprintf(stderr, "       %s --case {fair-gluing|fair-generic|splitting-isogeny|changeofbasis} [reps=16 [samples=31 [warmup=8]]]\n", program);
#endif
}

int
hd_bench(int argc, char **argv)
{
#ifdef HD_FAIR_LEVEL
    /* This executable alone links the deterministic test CTR-DRBG. */
    unsigned char bench_seed[48] = "poke-hd-bench-v1";
    randombytes_init(bench_seed, NULL, 256);
#endif
    if (argc >= 3 && !strcmp(argv[1], "--case") &&
        (!strcmp(argv[2], "schedule") || !strcmp(argv[2], "schedule-add"))) {
#ifdef HD_FAIR_LEVEL
        extern int hd_schedule(int, char **);
        char *args[] = { "schedule", !strcmp(argv[2], "schedule") ? "--bench" : "--bench-addcomponents",
                         argc > 3 ? argv[3] : "3", NULL };
        return argc > 4 ? 2 : hd_schedule(3, args);
#else
        return 2;
#endif
    }
    int reps = 400;
    int chain_reps = 10;

    if (argc < 3 || strcmp(argv[1], "--case") != 0) {
        usage(argv[0]);
        return 2;
    }
#ifdef HD_FAIR_LEVEL
    if (!strcmp(argv[2], "fair-gluing") || !strcmp(argv[2], "fair-generic") ||
        !strcmp(argv[2], "splitting-isogeny") || !strcmp(argv[2], "changeofbasis")) {
        int fair_reps = 16, samples = 31, warmup = 8;
        if (argc > 6 || (argc > 3 && !parse_positive(argv[3], &fair_reps)) ||
            (argc > 4 && !parse_positive(argv[4], &samples)) ||
            (argc > 5 && strcmp(argv[5], "0") && !parse_positive(argv[5], &warmup))) {
            usage(argv[0]);
            return 2;
        }
        if (argc > 5 && !strcmp(argv[5], "0")) warmup = 0;
        if (!strcmp(argv[2], "splitting-isogeny")) return hd_splitting_fair(fair_reps, samples, warmup);
        if (!strcmp(argv[2], "changeofbasis")) return hd_basis_fair(fair_reps, samples, warmup);
        return !strcmp(argv[2], "fair-gluing")
            ? hd_gluing_fair(fair_reps, samples, warmup)
            : hd_generic_fair(fair_reps, samples, warmup);
    }
#endif
    if (argc > 3 && !parse_positive(argv[3], &reps)) {
        usage(argv[0]);
        return 2;
    }
    if (argc > 4 && !parse_positive(argv[4], &chain_reps)) {
        usage(argv[0]);
        return 2;
    }
    if (argc > 5) {
        usage(argv[0]);
        return 2;
    }

    if (strcmp(argv[2], "theta-chain-core") == 0) {
        return chain_bench(HD_BENCH_THETA_CHAIN_CORE, chain_reps);
    }
    if (strcmp(argv[2], "theta-chain-same-input") == 0) {
        return chain_bench(HD_BENCH_THETA_CHAIN_SAME_INPUT, chain_reps);
    }

    usage(argv[0]);
    return 2;
}

int
main(int argc, char **argv)
{
    if (argc > 1 && strcmp(argv[1], "--all")) return hd_bench(argc, argv);
    if (argc > 5) return 2;
    const char *cases[] = { "theta-chain-core", "theta-chain-same-input",
#ifdef HD_FAIR_LEVEL
        "fair-gluing", "fair-generic", "splitting-isogeny", "changeofbasis",
#endif
    };
    int failed = 0;
    for (unsigned i = 0; i < sizeof(cases)/sizeof(cases[0]); i++) {
        char *args[] = { argv[0], "--case", (char *)cases[i],
                         argc > 2 ? argv[2] : "1", argc > 3 ? argv[3] : "2",
                         argc > 4 ? argv[4] : "1", NULL };
        failed |= hd_bench(i < 2 ? 5 : 6, args);
    }
#ifdef HD_FAIR_LEVEL
    char *schedule_args[] = { argv[0], "--bench-all", argc > 2 ? argv[2] : "1", NULL };
    failed |= hd_schedule(3, schedule_args);
#endif
    return !!failed;
}
