/* Included after the fixture helpers: every input is captured from a valid chain. */
#include "hd-fair.h"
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
        for (int j = 0; j < 7 && !fp51_lt_p_local(lane); ++j) fp51_sub_p_once_local(lane);
        if (!fp51_lt_p_local(lane)) return 0;
    }
    return 1;
}
static int fair_generic_raw2(const vfp2_t *x)
{
    return fair_generic_raw(&x->re) && fair_generic_raw(&x->im);
}
static int fair_generic_lt2(const vfp2_t *x)
{
    return fair_generic_raw2(x) && fp8_is_lt2p_local(&x->re) && fp8_is_lt2p_local(&x->im);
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
        if (!compare_theta_point_projective("fair generic", &got[i], &want[i], (int)i)) return 0;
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
    if (!fair_generic_raw(&NN) || !fair_generic_raw(&DD) || !fp8_is_lt2p_local(&NN) || !fp8_is_lt2p_local(&DD)) return 0;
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
    hd_chain_fixture_t fixture;
    if (reps <= 0 || samples <= 0 || warmup < 0) return 1;
    /* Exact entropy input: the ASCII identifier followed by zero bytes to 48.
     * Reset only the benchmark RNG; correctness targets retain system entropy. */
    unsigned char seed[48] = "poke-hd-fair-generic-v1";
    randombytes_init(seed, NULL, 256);
    if (!make_opt_chain_fixture(&fixture)) return 1;
    fair_generic_reps = reps; fair_generic_samples = samples; fair_generic_warmup = warmup;
    memset(fair_generic_counts_seen, 0, sizeof fair_generic_counts_seen);
    fair_generic_active = 1;
    int ok = check_theta_chain_gluing_handoff(&fixture);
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
    hd_chain_fixture_t fixture;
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
