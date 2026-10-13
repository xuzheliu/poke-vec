#include <bench.h>
#include <curve.h>
#include <ec_params.h>
#include <inttypes.h>
#include <mp.h>
#include <poke.h>
#include <rng.h>

#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*
 * Capture the native RADIX-51 pairing-DLOG arguments from deterministic
 * KeyGen and Decrypt calls.  Timed replay starts at the production DLOG API
 * boundary and ends after four full-order coordinates are available.  The
 * complete Tate rows include small-subgroup recovery; core and stage rows are
 * diagnostics only.
 */

#if POWER_OF_2 == 128
#define TATE_BENCH_VARIANT "poke_lvl1"
#elif POWER_OF_2 == 192
#define TATE_BENCH_VARIANT "poke_lvl3"
#else
#error "The Tate DLOG experiment supports only POKE level I and level III"
#endif

enum {
    DEFAULT_SAMPLES = 101,
    MAX_SAMPLES = 1001,
    WARMUP_ROUNDS = 3,
    CANDIDATE_WEIL = 0,
    CANDIDATE_TATE_8X,
    CANDIDATE_TATE_4X2X,
    CANDIDATE_COUNT,
    TATE_STAGE_COUNT = 8
};

typedef struct dlog_fixture_t
{
    ec_basis_51t source;
    ec_basis_51t target;
    ec_point_51t curve;
    unsigned calls;
    bool captured;
} dlog_fixture_t;

typedef struct cycle_summary_t
{
    uint64_t minimum;
    uint64_t median;
    uint64_t maximum;
} cycle_summary_t;

static dlog_fixture_t fixture_5;
static dlog_fixture_t fixture_35;
static bool use_tate_in_protocol;
static bool wrapper_failed;
static volatile uint64_t benchmark_checksum;

void __real_ec_dlog_weil_5_pairing_parallel_51(digit_t *scalarP1,
                                                digit_t *scalarQ1,
                                                digit_t *scalarP2,
                                                digit_t *scalarQ2,
                                                ec_basis_51t *PQ,
                                                ec_basis_51t *basis,
                                                ec_point_51t *curve);
void __real_ec_dlog_weil_35_pairing_parallel_51(digit_t *scalarP1,
                                                 digit_t *scalarQ1,
                                                 digit_t *scalarP2,
                                                 digit_t *scalarQ2,
                                                 ec_basis_51t *PQ,
                                                 ec_basis_51t *basis,
                                                 ec_point_51t *curve);

void
__wrap_ec_dlog_weil_5_pairing_parallel_51(digit_t *scalarP1,
                                           digit_t *scalarQ1,
                                           digit_t *scalarP2,
                                           digit_t *scalarQ2,
                                           ec_basis_51t *PQ,
                                           ec_basis_51t *basis,
                                           ec_point_51t *curve)
{
    fixture_5.calls++;
    if (!fixture_5.captured) {
        fixture_5.source = *PQ;
        fixture_5.target = *basis;
        fixture_5.curve = *curve;
        fixture_5.captured = true;
    }

    if (use_tate_in_protocol) {
        if (!ec_dlog_tate_5_51(scalarP1,
                               scalarQ1,
                               scalarP2,
                               scalarQ2,
                               PQ,
                               basis,
                               curve,
                               TATE_LADDER_4X2X,
                               NULL)) {
            wrapper_failed = true;
        }
        return;
    }

    __real_ec_dlog_weil_5_pairing_parallel_51(scalarP1,
                                               scalarQ1,
                                               scalarP2,
                                               scalarQ2,
                                               PQ,
                                               basis,
                                               curve);
}

void
__wrap_ec_dlog_weil_35_pairing_parallel_51(digit_t *scalarP1,
                                            digit_t *scalarQ1,
                                            digit_t *scalarP2,
                                            digit_t *scalarQ2,
                                            ec_basis_51t *PQ,
                                            ec_basis_51t *basis,
                                            ec_point_51t *curve)
{
    fixture_35.calls++;
    if (!fixture_35.captured) {
        fixture_35.source = *PQ;
        fixture_35.target = *basis;
        fixture_35.curve = *curve;
        fixture_35.captured = true;
    }

    if (use_tate_in_protocol) {
        if (!ec_dlog_tate_35_51(scalarP1,
                                scalarQ1,
                                scalarP2,
                                scalarQ2,
                                PQ,
                                basis,
                                curve,
                                TATE_LADDER_4X2X,
                                NULL)) {
            wrapper_failed = true;
        }
        return;
    }

    __real_ec_dlog_weil_35_pairing_parallel_51(scalarP1,
                                                scalarQ1,
                                                scalarP2,
                                                scalarQ2,
                                                PQ,
                                                basis,
                                                curve);
}

static int
compare_cycles(const void *left, const void *right)
{
    const uint64_t a = *(const uint64_t *)left;
    const uint64_t b = *(const uint64_t *)right;

    return (a > b) - (a < b);
}

static cycle_summary_t
summarize_cycles(uint64_t *samples, int sample_count)
{
    cycle_summary_t summary;

    qsort(samples, (size_t)sample_count, sizeof(samples[0]), compare_cycles);
    summary.minimum = samples[0];
    summary.median = samples[sample_count / 2];
    summary.maximum = samples[sample_count - 1];
    return summary;
}

static void
subtract_mod_order(digit_t result[NWORDS_ORDER],
                   const digit_t left[NWORDS_ORDER],
                   const digit_t right[NWORDS_ORDER],
                   const digit_t order[NWORDS_ORDER])
{
    digit_t extended[NWORDS_ORDER];
    int comparison = 0;

    for (int word = NWORDS_ORDER - 1; word >= 0; word--) {
        if (left[word] != right[word]) {
            comparison = left[word] > right[word] ? 1 : -1;
            break;
        }
    }
    if (comparison >= 0) {
        mp_sub(result, left, right, NWORDS_ORDER);
        return;
    }
    mp_add(extended, left, order, NWORDS_ORDER);
    mp_sub(result, extended, right, NWORDS_ORDER);
}

static bool
coordinates_match(const dlog_fixture_t *fixture,
                  const digit_t scalarP1[NWORDS_ORDER],
                  const digit_t scalarQ1[NWORDS_ORDER],
                  const digit_t scalarP2[NWORDS_ORDER],
                  const digit_t scalarQ2[NWORDS_ORDER],
                  const digit_t order[NWORDS_ORDER])
{
    digit_t difference_p[NWORDS_ORDER];
    digit_t difference_q[NWORDS_ORDER];
    ec_basis_t source;
    ec_basis_t target;
    ec_point_t curve_point;
    ec_point_t reconstructed;
    ec_curve_t curve = { 0 };

    ec51to64(&source.P, &fixture->source.P);
    ec51to64(&source.Q, &fixture->source.Q);
    ec51to64(&source.PmQ, &fixture->source.PmQ);
    ec51to64(&target.P, &fixture->target.P);
    ec51to64(&target.Q, &fixture->target.Q);
    ec51to64(&target.PmQ, &fixture->target.PmQ);
    ec51to64(&curve_point, &fixture->curve);
    curve.A = curve_point.x;
    curve.C = curve_point.z;

    ec_biscalar_mul(&reconstructed, &curve, scalarP1, scalarQ1, &source);
    if (!ec_is_equal(&reconstructed, &target.P)) {
        return false;
    }
    ec_biscalar_mul(&reconstructed, &curve, scalarP2, scalarQ2, &source);
    if (!ec_is_equal(&reconstructed, &target.Q)) {
        return false;
    }

    subtract_mod_order(difference_p, scalarP1, scalarP2, order);
    subtract_mod_order(difference_q, scalarQ1, scalarQ2, order);
    ec_biscalar_mul(&reconstructed,
                    &curve,
                    difference_p,
                    difference_q,
                    &source);
    return ec_is_equal(&reconstructed, &target.PmQ);
}

static bool
run_protocol(bool use_tate)
{
    unsigned char rng_seed[48];
    unsigned char message[32];
    unsigned char encryption_seed[32];
    unsigned char decrypted[32] = { 0 };
    poke_sk_t secret_key = { 0 };
    poke_pk_t public_key = { 0 };
    poke_ct_t ciphertext = { 0 };
    size_t decrypted_len = 0;

    for (size_t i = 0; i < sizeof(rng_seed); i++) {
        rng_seed[i] = (unsigned char)(0x41u + 13u * i);
    }
    for (size_t i = 0; i < sizeof(message); i++) {
        message[i] = (unsigned char)(0x23u + 7u * i);
        encryption_seed[i] = (unsigned char)(0x91u - 3u * i);
    }

    use_tate_in_protocol = use_tate;
    wrapper_failed = false;
    randombytes_init(rng_seed, NULL, 256);
    if (!keygen(&secret_key, &public_key)) {
        return false;
    }
    if (!encrypt(&ciphertext,
                 &public_key,
                 message,
                 sizeof(message),
                 encryption_seed,
                 sizeof(encryption_seed))) {
        return false;
    }
    if (!decrypt(decrypted,
                 &decrypted_len,
                 &ciphertext,
                 &secret_key)) {
        return false;
    }
    return !wrapper_failed &&
           decrypted_len == sizeof(message) &&
           memcmp(message, decrypted, sizeof(message)) == 0;
}

static bool
validate_fixture(const dlog_fixture_t *fixture,
                 const digit_t order[NWORDS_ORDER],
                 bool five_only)
{
    const tate_ladder_layout_t layouts[2] = {
        TATE_LADDER_8X,
        TATE_LADDER_4X2X
    };
    digit_t scalarP1[NWORDS_ORDER] = { 0 };
    digit_t scalarQ1[NWORDS_ORDER] = { 0 };
    digit_t scalarP2[NWORDS_ORDER] = { 0 };
    digit_t scalarQ2[NWORDS_ORDER] = { 0 };
    ec_basis_51t source = fixture->source;
    ec_basis_51t target = fixture->target;
    ec_point_51t curve = fixture->curve;

    if (five_only) {
        __real_ec_dlog_weil_5_pairing_parallel_51(scalarP1,
                                                   scalarQ1,
                                                   scalarP2,
                                                   scalarQ2,
                                                   &source,
                                                   &target,
                                                   &curve);
    } else {
        __real_ec_dlog_weil_35_pairing_parallel_51(scalarP1,
                                                    scalarQ1,
                                                    scalarP2,
                                                    scalarQ2,
                                                    &source,
                                                    &target,
                                                    &curve);
    }
    if (!coordinates_match(fixture,
                           scalarP1,
                           scalarQ1,
                           scalarP2,
                           scalarQ2,
                           order)) {
        return false;
    }

    for (size_t layout = 0; layout < 2; layout++) {
        bool ok;

        memset(scalarP1, 0, sizeof(scalarP1));
        memset(scalarQ1, 0, sizeof(scalarQ1));
        memset(scalarP2, 0, sizeof(scalarP2));
        memset(scalarQ2, 0, sizeof(scalarQ2));
        source = fixture->source;
        target = fixture->target;
        curve = fixture->curve;

        if (five_only) {
            ok = ec_dlog_tate_5_51(scalarP1,
                                    scalarQ1,
                                    scalarP2,
                                    scalarQ2,
                                    &source,
                                    &target,
                                    &curve,
                                    layouts[layout],
                                    NULL);
        } else {
            ok = ec_dlog_tate_35_51(scalarP1,
                                     scalarQ1,
                                     scalarP2,
                                     scalarQ2,
                                     &source,
                                     &target,
                                     &curve,
                                     layouts[layout],
                                     NULL);
        }
        if (!ok ||
            !coordinates_match(fixture,
                               scalarP1,
                               scalarQ1,
                               scalarP2,
                               scalarQ2,
                               order)) {
            return false;
        }
    }
    return true;
}

static bool
benchmark_fixture(const char *order_name,
                  const dlog_fixture_t *fixture,
                  bool five_only,
                  int sample_count)
{
    static const char *stage_name[TATE_STAGE_COUNT] = {
        "prepare",
        "ladder",
        "final-exponent",
        "field-dlog",
        "recovery",
        "recovery-anchor",
        "recovery-steps",
        "recovery-solve"
    };
    static const tate_ladder_layout_t layout_value[2] = {
        TATE_LADDER_8X,
        TATE_LADDER_4X2X
    };
    static const char *layout_name[2] = { "8x", "4x+2x" };
    uint64_t complete[CANDIDATE_COUNT][MAX_SAMPLES];
    uint64_t stages[2][TATE_STAGE_COUNT][MAX_SAMPLES];
    uint64_t core[2][MAX_SAMPLES];
    cycle_summary_t complete_summary[CANDIDATE_COUNT];

    for (int warmup = 0; warmup < WARMUP_ROUNDS; warmup++) {
        for (int candidate = 0; candidate < CANDIDATE_COUNT; candidate++) {
            digit_t scalarP1[NWORDS_ORDER] = { 0 };
            digit_t scalarQ1[NWORDS_ORDER] = { 0 };
            digit_t scalarP2[NWORDS_ORDER] = { 0 };
            digit_t scalarQ2[NWORDS_ORDER] = { 0 };
            ec_basis_51t source = fixture->source;
            ec_basis_51t target = fixture->target;
            ec_point_51t curve = fixture->curve;
            bool ok = true;

            if (candidate == CANDIDATE_WEIL) {
                if (five_only) {
                    __real_ec_dlog_weil_5_pairing_parallel_51(scalarP1,
                                                               scalarQ1,
                                                               scalarP2,
                                                               scalarQ2,
                                                               &source,
                                                               &target,
                                                               &curve);
                } else {
                    __real_ec_dlog_weil_35_pairing_parallel_51(scalarP1,
                                                                scalarQ1,
                                                                scalarP2,
                                                                scalarQ2,
                                                                &source,
                                                                &target,
                                                                &curve);
                }
            } else if (five_only) {
                ok = ec_dlog_tate_5_51(scalarP1,
                                        scalarQ1,
                                        scalarP2,
                                        scalarQ2,
                                        &source,
                                        &target,
                                        &curve,
                                        layout_value[candidate - 1],
                                        NULL);
            } else {
                ok = ec_dlog_tate_35_51(scalarP1,
                                         scalarQ1,
                                         scalarP2,
                                         scalarQ2,
                                         &source,
                                         &target,
                                         &curve,
                                         layout_value[candidate - 1],
                                         NULL);
            }
            if (!ok) {
                return false;
            }
            benchmark_checksum += scalarP1[0] ^ scalarQ1[0] ^
                                  scalarP2[0] ^ scalarQ2[0];
        }
    }

    // Copies are prepared before cpucycles(); forward/reverse order alternates
    // to reduce candidate-order bias without timing unrelated protocol work.
    for (int sample = 0; sample < sample_count; sample++) {
        const int forward[CANDIDATE_COUNT] = {
            CANDIDATE_WEIL,
            CANDIDATE_TATE_8X,
            CANDIDATE_TATE_4X2X
        };
        const int reverse[CANDIDATE_COUNT] = {
            CANDIDATE_TATE_4X2X,
            CANDIDATE_TATE_8X,
            CANDIDATE_WEIL
        };
        const int *candidate_order = (sample & 1) == 0 ? forward : reverse;

        for (int position = 0; position < CANDIDATE_COUNT; position++) {
            const int candidate = candidate_order[position];
            digit_t scalarP1[NWORDS_ORDER] = { 0 };
            digit_t scalarQ1[NWORDS_ORDER] = { 0 };
            digit_t scalarP2[NWORDS_ORDER] = { 0 };
            digit_t scalarQ2[NWORDS_ORDER] = { 0 };
            ec_basis_51t source = fixture->source;
            ec_basis_51t target = fixture->target;
            ec_point_51t curve = fixture->curve;
            uint64_t start = (uint64_t)cpucycles();
            bool ok = true;

            if (candidate == CANDIDATE_WEIL) {
                if (five_only) {
                    __real_ec_dlog_weil_5_pairing_parallel_51(scalarP1,
                                                               scalarQ1,
                                                               scalarP2,
                                                               scalarQ2,
                                                               &source,
                                                               &target,
                                                               &curve);
                } else {
                    __real_ec_dlog_weil_35_pairing_parallel_51(scalarP1,
                                                                scalarQ1,
                                                                scalarP2,
                                                                scalarQ2,
                                                                &source,
                                                                &target,
                                                                &curve);
                }
            } else if (five_only) {
                ok = ec_dlog_tate_5_51(scalarP1,
                                        scalarQ1,
                                        scalarP2,
                                        scalarQ2,
                                        &source,
                                        &target,
                                        &curve,
                                        layout_value[candidate - 1],
                                        NULL);
            } else {
                ok = ec_dlog_tate_35_51(scalarP1,
                                         scalarQ1,
                                         scalarP2,
                                         scalarQ2,
                                         &source,
                                         &target,
                                         &curve,
                                         layout_value[candidate - 1],
                                         NULL);
            }
            complete[candidate][sample] = (uint64_t)cpucycles() - start;
            if (!ok) {
                return false;
            }
            benchmark_checksum += scalarP1[0] ^ scalarQ1[0] ^
                                  scalarP2[0] ^ scalarQ2[0];
        }
    }

    // Stage profiling is a separate replay so its timers cannot perturb the
    // complete-call comparison above.
    for (int layout = 0; layout < 2; layout++) {
        for (int sample = 0; sample < sample_count; sample++) {
            digit_t scalarP1[NWORDS_ORDER] = { 0 };
            digit_t scalarQ1[NWORDS_ORDER] = { 0 };
            digit_t scalarP2[NWORDS_ORDER] = { 0 };
            digit_t scalarQ2[NWORDS_ORDER] = { 0 };
            ec_basis_51t source = fixture->source;
            ec_basis_51t target = fixture->target;
            ec_point_51t curve = fixture->curve;
            tate_dlog_profile_t profile;
            bool ok;

            if (five_only) {
                ok = ec_dlog_tate_5_51(scalarP1,
                                        scalarQ1,
                                        scalarP2,
                                        scalarQ2,
                                        &source,
                                        &target,
                                        &curve,
                                        layout_value[layout],
                                        &profile);
            } else {
                ok = ec_dlog_tate_35_51(scalarP1,
                                         scalarQ1,
                                         scalarP2,
                                         scalarQ2,
                                         &source,
                                         &target,
                                         &curve,
                                         layout_value[layout],
                                         &profile);
            }
            if (!ok) {
                return false;
            }
            stages[layout][0][sample] = profile.prepare;
            stages[layout][1][sample] = profile.ladder;
            stages[layout][2][sample] = profile.final_exponent;
            stages[layout][3][sample] = profile.field_dlog;
            stages[layout][4][sample] = profile.recovery;
            stages[layout][5][sample] = profile.recovery_anchor;
            stages[layout][6][sample] = profile.recovery_steps;
            stages[layout][7][sample] = profile.recovery_solve;
            core[layout][sample] = profile.prepare +
                                   profile.ladder +
                                   profile.final_exponent +
                                   profile.field_dlog;
            benchmark_checksum += scalarP1[0] ^ scalarQ1[0] ^
                                  scalarP2[0] ^ scalarQ2[0];
        }
    }

    for (int candidate = 0; candidate < CANDIDATE_COUNT; candidate++) {
        complete_summary[candidate] = summarize_cycles(complete[candidate],
                                                        sample_count);
    }
    printf("TATE_DLOG_RESULT variant=%s order=%s candidate=weil schedule=10-jobs "
           "samples=%d median=%" PRIu64 " min=%" PRIu64 " max=%" PRIu64
           " delta=0 ratio=1.000000\n",
           TATE_BENCH_VARIANT,
           order_name,
           sample_count,
           complete_summary[CANDIDATE_WEIL].median,
           complete_summary[CANDIDATE_WEIL].minimum,
           complete_summary[CANDIDATE_WEIL].maximum);

    for (int layout = 0; layout < 2; layout++) {
        const int candidate = layout + 1;
        const int64_t delta =
            (int64_t)complete_summary[candidate].median -
            (int64_t)complete_summary[CANDIDATE_WEIL].median;
        const double ratio =
            (double)complete_summary[candidate].median /
            (double)complete_summary[CANDIDATE_WEIL].median;
        cycle_summary_t core_summary = summarize_cycles(core[layout],
                                                         sample_count);

        printf("TATE_DLOG_RESULT variant=%s order=%s candidate=tate "
               "schedule=%s samples=%d median=%" PRIu64 " min=%" PRIu64
               " max=%" PRIu64 " delta=%" PRId64 " ratio=%.6f\n",
               TATE_BENCH_VARIANT,
               order_name,
               layout_name[layout],
               sample_count,
               complete_summary[candidate].median,
               complete_summary[candidate].minimum,
               complete_summary[candidate].maximum,
               delta,
               ratio);
        printf("TATE_DLOG_CORE variant=%s order=%s schedule=%s diagnostic=1 "
               "samples=%d median=%" PRIu64 " min=%" PRIu64 " max=%" PRIu64
               "\n",
               TATE_BENCH_VARIANT,
               order_name,
               layout_name[layout],
               sample_count,
               core_summary.median,
               core_summary.minimum,
               core_summary.maximum);

        for (int stage = 0; stage < TATE_STAGE_COUNT; stage++) {
            cycle_summary_t stage_summary =
                summarize_cycles(stages[layout][stage], sample_count);

            printf("TATE_DLOG_STAGE variant=%s order=%s schedule=%s stage=%s "
                   "samples=%d median=%" PRIu64 " min=%" PRIu64
                   " max=%" PRIu64 "\n",
                   TATE_BENCH_VARIANT,
                   order_name,
                   layout_name[layout],
                   stage_name[stage],
                   sample_count,
                   stage_summary.median,
                   stage_summary.minimum,
                   stage_summary.maximum);
        }
    }
    return true;
}

int
main(int argc, char **argv)
{
    int sample_count = DEFAULT_SAMPLES;

    if (argc > 1) {
        sample_count = atoi(argv[1]);
    }
    if (sample_count < 3 || sample_count > MAX_SAMPLES ||
        (sample_count & 1) == 0) {
        printf("sample count must be an odd integer in [3, %d]\n", MAX_SAMPLES);
        return 1;
    }

    use_tate_in_protocol = false;
    if (!run_protocol(false)) {
        printf("TATE_DLOG_STATUS variant=%s status=FAIL gate=production-protocol\n",
               TATE_BENCH_VARIANT);
        return 1;
    }
    if (!fixture_35.captured || !fixture_5.captured) {
        printf("TATE_DLOG_STATUS variant=%s status=FAIL gate=fixture-capture "
               "captured35=%u captured5=%u\n",
               TATE_BENCH_VARIANT,
               fixture_35.captured,
               fixture_5.captured);
        return 1;
    }
    if (!validate_fixture(&fixture_35, THREE_FIVE_pF, false) ||
        !validate_fixture(&fixture_5, FIVEpF, true)) {
        printf("TATE_DLOG_STATUS variant=%s status=FAIL gate=coordinate-replay\n",
               TATE_BENCH_VARIANT);
        return 1;
    }

    if (!run_protocol(true)) {
        printf("TATE_DLOG_STATUS variant=%s status=FAIL gate=tate-protocol\n",
               TATE_BENCH_VARIANT);
        return 1;
    }
    printf("TATE_DLOG_FIXTURE variant=%s order=35 source=keygen calls=%u status=PASS\n",
           TATE_BENCH_VARIANT,
           fixture_35.calls);
    printf("TATE_DLOG_FIXTURE variant=%s order=5 source=decrypt calls=%u status=PASS\n",
           TATE_BENCH_VARIANT,
           fixture_5.calls);
    printf("TATE_DLOG_PROTOCOL variant=%s replacement=tate-4x+2x status=PASS\n",
           TATE_BENCH_VARIANT);

    use_tate_in_protocol = false;
    if (!benchmark_fixture("35",
                           &fixture_35,
                           false,
                           sample_count) ||
        !benchmark_fixture("5",
                           &fixture_5,
                           true,
                           sample_count)) {
        printf("TATE_DLOG_STATUS variant=%s status=FAIL gate=benchmark-replay\n",
               TATE_BENCH_VARIANT);
        return 1;
    }

    printf("TATE_DLOG_STATUS variant=%s status=PASS checksum=%" PRIu64 "\n",
           TATE_BENCH_VARIANT,
           benchmark_checksum);
    return 0;
}
