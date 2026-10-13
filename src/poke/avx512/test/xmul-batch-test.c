#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <x86intrin.h>
#include <gmp.h>
#include <poke.h>
#include <curve.h>
#include <curve_extras.h>

typedef struct {
    ec_point_51t P[8];
    digit_t k[8][NWORDS_ORDER];
    fp2_vec_t A24[8], C24[8];
    unsigned bits;
} keygen_job_t;

typedef struct {
    ec_point_t P[3];
    digit_t k[NWORDS_ORDER];
    fp2_vec_t A;
    unsigned bits;
} decrypt_job_t;

typedef struct {
    keygen_job_t keygen;
    decrypt_job_t decrypt;
} fixture_t;

static fixture_t fixtures[3];
static int phase, candidate, capture = -1;
static unsigned keygen_calls, decrypt_calls, decrypt_calls4, failures;
static const poke_ct_t *ciphertext;
static const digit_t *degree;

void __real_xMUL_8x1x1x1w(ec_point_51t Q[8], const ec_point_51t P[8],
    const digit_t k[8][NWORDS_ORDER], unsigned bits,
    const fp2_vec_t A[8], const fp2_vec_t C[8]);
void __real_xMUL_2x4x1x1w(ec_point_51t *, ec_point_51t *,
    const ec_point_51t *, const ec_point_51t *, const digit_t *, const digit_t *,
    unsigned, const fp2_vec_t *, const fp2_vec_t *);
void __real_xMUL_4x2x1x1w(ec_point_51t *, ec_point_51t *, ec_point_51t *, ec_point_51t *,
    const digit_t *const[4], unsigned, const fp2_vec_t *const[4], const fp2_vec_t *const[4]);

static void
keygen_8x(ec_point_51t out[8], const keygen_job_t *job)
{
    __real_xMUL_8x1x1x1w(out, job->P, job->k, job->bits, job->A24, job->C24);
}

static void
keygen_4x(ec_point_51t out[8], const keygen_job_t *job)
{
    memcpy(out, job->P, 8 * sizeof(*out));
    for (int base = 0; base < 8; base += 4) {
        xMUL_4x2x1x1w(&out[base], &out[base+1], &out[base+2], &out[base+3],
            (const digit_t *const[]){job->k[base], job->k[base+1], job->k[base+2], job->k[base+3]},
            job->bits,
            (const fp2_vec_t *const[]){&job->A24[base], &job->A24[base+1], &job->A24[base+2], &job->A24[base+3]},
            (const fp2_vec_t *const[]){&job->C24[base], &job->C24[base+1], &job->C24[base+2], &job->C24[base+3]});
    }
}

static void
decrypt_curve(fp2_vec_t *A24, fp2_vec_t *C24, const fp2_vec_t *A)
{
    fp8_t a, one, two, four;
    for (int i = 0; i < FP51_LIMBS; i++) {
        a.limb[i] = VSET(A->im[i],A->re[i],A->im[i],A->re[i],
                         A->im[i],A->re[i],A->im[i],A->re[i]);
        one.limb[i] = VSET(0,ONE_51[i],0,ONE_51[i],0,ONE_51[i],0,ONE_51[i]);
    }
    /* ONE<p, A<2p: two<2p, four<4p and A+two<4p.
     * Two boundary contractions give carried A24=A+2, C24=4, both <2p. */
    mp_add8x1w(&two, &one, &one);
    mp_add8x1w(&four, &two, &two);
    fp_condsub_8x1w(&four, &four, P51_X2);
    mp_add8x1w(&a, &a, &two);
    fp_condsub_8x1w(&a, &a, P51_X2);
    get_channel_8x1w(A24->re, &a, 0); get_channel_8x1w(A24->im, &a, 1);
    get_channel_8x1w(C24->re, &four, 0); get_channel_8x1w(C24->im, &four, 1);
}

static void
decrypt_2x(ec_point_51t out[3], const decrypt_job_t *job)
{
    ec_point_51t P[3], tail[2];
    ec64to51(&P[0], &job->P[0]);
    ec64to51(&P[1], &job->P[1]);
    __real_xMUL_2x4x1x1w(&out[0], &out[1], &P[0], &P[1],
        job->k, job->k, job->bits, &job->A, &job->A);
    ec64to51(&P[2], &job->P[2]);
    __real_xMUL_2x4x1x1w(&tail[0], &tail[1], &P[2], &P[2],
        job->k, job->k, job->bits, &job->A, &job->A);
    out[2] = tail[0];
}

static void
decrypt_4x(ec_point_51t out[3], const decrypt_job_t *job)
{
    ec_point_51t P[4];
    fp2_vec_t A24, C24;
    for (int i = 0; i < 3; i++) ec64to51(&P[i], &job->P[i]);
    P[3] = P[2];
    decrypt_curve(&A24, &C24, &job->A);
    xMUL_4x2x1x1w(&P[0], &P[1], &P[2], &P[3],
        (const digit_t *const[]){job->k, job->k, job->k, job->k}, job->bits,
        (const fp2_vec_t *const[]){&A24, &A24, &A24, &A24},
        (const fp2_vec_t *const[]){&C24, &C24, &C24, &C24});
    memcpy(out, P, 3 * sizeof(*out));
}

void
__wrap_xMUL_8x1x1x1w(ec_point_51t Q[8], const ec_point_51t P[8],
    const digit_t k[8][NWORDS_ORDER], unsigned bits,
    const fp2_vec_t A[8], const fp2_vec_t C[8])
{
    keygen_job_t job = {0};
    memcpy(job.P, P, sizeof(job.P)); memcpy(job.k, k, sizeof(job.k));
    memcpy(job.A24, A, sizeof(job.A24)); memcpy(job.C24, C, sizeof(job.C24));
    job.bits = bits;
    if (phase == 1) {
        keygen_calls++;
        if (capture >= 0) fixtures[capture].keygen = job;
    }
    if (phase == 1 && candidate) keygen_4x(Q, &job);
    else __real_xMUL_8x1x1x1w(Q, P, k, bits, A, C);
}

void
__wrap_xMUL_2x4x1x1w(ec_point_51t *Q0, ec_point_51t *Q1,
    const ec_point_51t *P0, const ec_point_51t *P1,
    const digit_t *k0, const digit_t *k1, unsigned bits,
    const fp2_vec_t *A0, const fp2_vec_t *A1)
{
    if (phase == 2) decrypt_calls++;
    __real_xMUL_2x4x1x1w(Q0, Q1, P0, P1, k0, k1, bits, A0, A1);
}

static int
range_ok(const uint64_t x[FP51_LIMBS])
{
    for (int i = 0; i < FP51_LIMBS; i++) if (x[i] >> 51) return 0;
    for (int i = FP51_LIMBS - 1; i >= 0; i--)
        if (x[i] != P51_X2[i]) return x[i] < P51_X2[i];
    return 0;
}

static int
field_range(const fp2_vec_t *x)
{
    return range_ok(x->re) && range_ok(x->im);
}

static int
point_range(const ec_point_51t *P)
{
    return field_range(&P->X) && field_range(&P->Z);
}

static int
point_equal(const ec_point_51t *got, const ec_point_t *want)
{
    ec_point_t P;
    ec51to64(&P, got);
    int z = fp2_is_zero(&P.x) && fp2_is_zero(&P.z);
    int w = fp2_is_zero(&want->x) && fp2_is_zero(&want->z);
    return (z || w) ? z == w : ec_is_equal(&P, want);
}

void
__wrap_xMUL_4x2x1x1w(ec_point_51t *P0, ec_point_51t *P1,
    ec_point_51t *P2, ec_point_51t *P3, const digit_t *const k[4], unsigned bits,
    const fp2_vec_t *const A[4], const fp2_vec_t *const C[4])
{
    ec_point_51t *P[4] = {P0, P1, P2, P3};
    ec_point_t want[4];
    if (phase == 2) {
        decrypt_calls4++;
        decrypt_job_t job = {0};
        ec_curve_t curve = ciphertext->EB;
        fp2_t inverse = curve.C;
        fp2_inv(&inverse);
        fp2_mul(&curve.A, &curve.A, &inverse);
        fp2_set_one(&curve.C); AC_to_A24(&curve.A24, &curve);
        job.P[0] = ciphertext->PQ2_B.P; job.P[1] = ciphertext->PQ2_B.Q;
        job.P[2] = ciphertext->PQ2_B.PmQ;
        memcpy(job.k, degree, sizeof(job.k));
        fp2_64to51(&job.A, &curve.A); job.bits = POWER_OF_2 - 4;
        if (capture >= 0) fixtures[capture].decrypt = job;
        failures += bits != job.bits;
        for (int i = 0; i < 4; i++) {
            int lane = i < 3 ? i : 2;
            ec_point_t a24;
            fp2_51to64(&a24.x, A[i]); fp2_51to64(&a24.z, C[i]);
            failures += !point_range(P[i]) || !field_range(A[i]) || !field_range(C[i]) ||
                !point_equal(P[i], &job.P[lane]) || !ec_is_equal(&a24, &curve.A24) ||
                memcmp(k[i], degree, sizeof(job.k)) != 0;
            for (int j = 0; j < i; j++) failures += P[i] == P[j];
            xMULv2(&want[i], &job.P[lane], degree, job.bits, &curve.A24);
        }
    }
    __real_xMUL_4x2x1x1w(P0, P1, P2, P3, k, bits, A, C);
    if (phase == 2) {
        for (int i = 0; i < 4; i++)
            failures += !point_range(P[i]) || !point_equal(P[i], &want[i]);
    }
}

static int
check_fixture(const fixture_t *fixture)
{
    ec_point_51t old[8], next[8];
    const keygen_job_t *job = &fixture->keygen;
    keygen_8x(old, job); keygen_4x(next, job);
    for (int i = 0; i < 8; i++) {
        ec_point_t P, A24, want;
        if (!point_range(&job->P[i]) || !field_range(&job->A24[i]) ||
            !field_range(&job->C24[i])) return 1;
        ec51to64(&P, &job->P[i]);
        fp2_51to64(&A24.x, &job->A24[i]); fp2_51to64(&A24.z, &job->C24[i]);
        unsigned bits = job->bits > 64*NWORDS_ORDER ? 64*NWORDS_ORDER : job->bits;
        xMULv2(&want, &P, job->k[i], bits, &A24);
        if (!point_range(&old[i]) || !point_range(&next[i]) ||
            !point_equal(&old[i], &want) || !point_equal(&next[i], &want)) {
            printf("keygen batch oracle/range FAIL lane=%d bits=%u\n", i, job->bits);
            return 1;
        }
    }
    const decrypt_job_t *dec = &fixture->decrypt;
    ec_curve_t curve = {0};
    fp2_vec_t A24, C24;
    decrypt_curve(&A24, &C24, &dec->A);
    if (!field_range(&dec->A) || !field_range(&A24) || !field_range(&C24)) return 1;
    fp2_51to64(&curve.A, &dec->A); fp2_set_one(&curve.C);
    AC_to_A24(&curve.A24, &curve);
    decrypt_2x(old, dec); decrypt_4x(next, dec);
    for (int i = 0; i < 3; i++) {
        ec_point_51t input;
        ec64to51(&input, &dec->P[i]);
        if (!point_range(&input)) return 1;
        ec_point_t want;
        unsigned bits = dec->bits > 64*NWORDS_ORDER ? 64*NWORDS_ORDER : dec->bits;
        xMULv2(&want, &dec->P[i], dec->k, bits, &curve.A24);
        if (!point_range(&old[i]) || !point_range(&next[i]) ||
            !point_equal(&old[i], &want) || !point_equal(&next[i], &want)) {
            printf("decrypt batch oracle/range FAIL lane=%d bits=%u\n", i, dec->bits);
            return 1;
        }
    }
    return 0;
}

static void
load(mpz_t r, const uint64_t x[FP51_LIMBS])
{
    mpz_set_ui(r, 0);
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        mpz_mul_2exp(r, r, 51); mpz_add_ui(r, r, x[i]);
    }
}

static void
store(uint64_t x[FP51_LIMBS], const mpz_t a)
{
    mpz_t t;
    mpz_init_set(t, a);
    for (int i = 0; i < FP51_LIMBS; i++) {
        x[i] = mpz_get_ui(t) & FP51_MASK; mpz_fdiv_q_2exp(t, t, 51);
    }
    mpz_clear(t);
}

static int
check_curve(void)
{
    mpz_t p, one, edge[6], expected, got;
    mpz_inits(p, one, expected, got, NULL); load(p, P51); load(one, ONE_51);
    for (int i = 0; i < 6; i++) mpz_init(edge[i]);
    mpz_set_ui(edge[0], 0); mpz_set_ui(edge[1], 1);
    mpz_sub_ui(edge[2], p, 1); mpz_set(edge[3], p); mpz_add_ui(edge[4], p, 1);
    mpz_mul_ui(edge[5], p, 2); mpz_sub_ui(edge[5], edge[5], 1);
    int failed = 0;
    for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) {
        fp2_vec_t A, A24, C24;
        store(A.re, edge[i]); store(A.im, edge[j]);
        decrypt_curve(&A24, &C24, &A);
        failed |= !field_range(&A24) || !field_range(&C24);
        mpz_mul_ui(expected, one, 2); mpz_add(expected, expected, edge[i]);
        mpz_mod(expected, expected, p); load(got, A24.re); mpz_mod(got, got, p);
        failed |= mpz_cmp(got, expected) != 0;
        mpz_mod(expected, edge[j], p); load(got, A24.im); mpz_mod(got, got, p);
        failed |= mpz_cmp(got, expected) != 0;
        mpz_mul_ui(expected, one, 4); mpz_mod(expected, expected, p);
        load(got, C24.re); mpz_mod(got, got, p);
        failed |= mpz_cmp(got, expected) != 0;
        load(got, C24.im); failed |= mpz_sgn(got) != 0;
    }
    for (int i = 0; i < 6; i++) mpz_clear(edge[i]);
    mpz_clears(p, one, expected, got, NULL);
    if (failed) puts("decrypt A24 preparation GMP/range FAIL");
    return failed;
}

static void
make_lazy(fp2_vec_t *a)
{
    fp2_vec_normalize(a);
    uint64_t *x[2] = {a->re, a->im};
    for (int j = 0; j < 2; j++) {
        uint64_t carry = 0;
        for (int i = 0; i < FP51_LIMBS; i++) {
            uint64_t t = x[j][i] + P51[i] + carry;
            x[j][i] = t & FP51_MASK; carry = t >> 51;
        }
    }
}

static int
check_all(void)
{
    if (check_curve()) return 1;
    const unsigned widths[] = {0, 1, 63, 64, 65, POWER_OF_2,
                              THREE_FIVE_bitlen, 64*NWORDS_ORDER, 64*NWORDS_ORDER+1};
    for (int f = 0; f < 3; f++) {
        if (check_fixture(&fixtures[f])) return 1;
        for (int test = 0; test < 18; test++) {
            fixture_t job = fixtures[f];
            job.keygen.bits = job.decrypt.bits = widths[test % 9];
            for (int i = 0; i < NWORDS_ORDER; i++) {
                job.decrypt.k[i] = UINT64_MAX;
                for (int lane = 0; lane < 8; lane++)
                    job.keygen.k[lane][i] = UINT64_C(0x917ab135dca209e8) ^
                        (UINT64_C(0x102030405060708) * (lane + 1)) ^ (uint64_t)i;
            }
            for (int lane = 0; lane < 8; lane++) {
                ec_point_t P;
                fp2_t scale, a, c;
                ec51to64(&P, &job.keygen.P[lane]);
                fp2_set_small(&scale, 2 + lane); fp_set_small(&scale.im, 1 + lane);
                fp2_mul(&P.x, &P.x, &scale); fp2_mul(&P.z, &P.z, &scale);
                ec64to51(&job.keygen.P[lane], &P);
                fp2_51to64(&a, &job.keygen.A24[lane]); fp2_51to64(&c, &job.keygen.C24[lane]);
                fp2_mul(&a, &a, &scale); fp2_mul(&c, &c, &scale);
                fp2_64to51(&job.keygen.A24[lane], &a); fp2_64to51(&job.keygen.C24[lane], &c);
                if (test >= 9) {
                    make_lazy(&job.keygen.P[lane].X); make_lazy(&job.keygen.P[lane].Z);
                    make_lazy(&job.keygen.A24[lane]); make_lazy(&job.keygen.C24[lane]);
                }
            }
            for (int i = 0; i < 3; i++) {
                fp2_t scale;
                fp2_set_small(&scale, i+2); fp_set_small(&scale.im, i+1);
                fp2_mul(&job.decrypt.P[i].x, &job.decrypt.P[i].x, &scale);
                fp2_mul(&job.decrypt.P[i].z, &job.decrypt.P[i].z, &scale);
            }
            if (test >= 9) make_lazy(&job.decrypt.A);
            if (check_fixture(&job)) return 1;
        }
    }
    puts("batch oracle/range PASS: 57 fixture cases, 627 outputs, 36 GMP curve boundaries");
    return 0;
}

static int
protocol_round(int alternative, int index)
{
    poke_sk_t sk = {0}; poke_pk_t pk = {0}; poke_ct_t ct = {0};
    unsigned char msg[32] = {1,2,3}, out[32] = {0};
    size_t len = 0;
    candidate = alternative; capture = index;
    keygen_calls = decrypt_calls = decrypt_calls4 = failures = 0;
    phase = 1;
    if (!keygen(&sk, &pk) || keygen_calls != 1) return 1;
    phase = 0;
    if (!encrypt(&ct, &pk, msg, sizeof(msg), NULL, 0)) return 1;
    phase = 2; ciphertext = &ct; degree = sk.deg;
    int ok = decrypt(out, &len, &ct, &sk);
    if (decrypt_calls != 2 || decrypt_calls4 != 1 || failures) {
        printf("production Decrypt: expected one four-way and two later two-way calls, got %u/%u; oracle/range failures=%u\n",
            decrypt_calls4, decrypt_calls, failures);
        return 1;
    }
    if (!ok ||
        len != sizeof(msg) || memcmp(out, msg, len)) return 1;
    phase = 0;
    return 0;
}

static uint64_t
ticks(void)
{
    unsigned aux;
    _mm_lfence(); uint64_t t = __rdtscp(&aux); _mm_lfence();
    return t;
}

static void
bench(unsigned pairs, unsigned warmup)
{
    const char *value = getenv("POKE_BENCH_PHASE");
    unsigned order_phase = value ? (unsigned)strtoul(value, NULL, 10) & 1u : 0;
    for (int f = 0; f < 3; f++) for (int family_index = 0; family_index < 2; family_index++) {
        int family = family_index ^ order_phase;
        for (int n = -(int)warmup; n < (int)pairs; n++) {
            uint64_t elapsed[2];
            for (int order = 0; order < 2; order++) {
                int path = (n & 1) ^ order ^ order_phase;
                ec_point_51t out[8];
                uint64_t begin = ticks();
                if (family == 0) {
                    ec_point_t result[8];
                    if (path) keygen_4x(out, &fixtures[f].keygen);
                    else keygen_8x(out, &fixtures[f].keygen);
                    for (int i = 0; i < 8; i++) ec51to64(&result[i], &out[i]);
                    __asm__ volatile("" : : "m"(result) : "memory");
                } else {
                    if (path) decrypt_4x(out, &fixtures[f].decrypt);
                    else decrypt_2x(out, &fixtures[f].decrypt);
                    __asm__ volatile("" : : "m"(*(ec_point_51t (*)[3])out) : "memory");
                }
                elapsed[path] = ticks() - begin;
            }
            if (n >= 0) printf("sample family=%s fixture=%d pair=%d first=%d old=%" PRIu64 " new=%" PRIu64 "\n",
                family == 0 ? "keygen8" : "decrypt3", f, n, (n&1)^order_phase, elapsed[0], elapsed[1]);
        }
    }
}

int
main(int argc, char **argv)
{
    if (argc >= 3 && (!strcmp(argv[1], "--bench") || !strcmp(argv[1], "--check"))) {
        FILE *in = fopen(argv[2], "rb");
        if (!in || fread(fixtures, sizeof(fixtures), 1, in) != 1) return 2;
        fclose(in);
        if (!strcmp(argv[1], "--check")) return check_all();
        printf("batch metadata power2=%u keygen_bits=%u decrypt_bits=%u effective_outputs=8,3\n",
            POWER_OF_2, fixtures[0].keygen.bits, fixtures[0].decrypt.bits);
        bench(argc > 3 ? (unsigned)strtoul(argv[3], NULL, 10) : 31,
              argc > 4 ? (unsigned)strtoul(argv[4], NULL, 10) : 8);
        return 0;
    }
    for (int i = 0; i < 3; i++) if (protocol_round(0, i)) return 1;
    if (check_all()) return 1;
    for (int i = 0; i < 3; i++) if (protocol_round(1, -1)) return 1;
    puts("production Decrypt four-way PASS: 6 roundtrips; alternate KeyGen grouping also checked");
    if (argc == 3 && !strcmp(argv[1], "--capture")) {
        FILE *out = fopen(argv[2], "wb");
        if (!out || fwrite(fixtures, sizeof(fixtures), 1, out) != 1) return 2;
        fclose(out);
    }
    return 0;
}
