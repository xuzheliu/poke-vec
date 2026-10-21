#include "poke.h"
#include "poke-bench.h"
#include <bench.h>
#include <rng.h>
#include <inttypes.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <ec.h>
#include <klpt.h>
#include <quaternion.h>

typedef enum {
    OP_NONE,
    OP_KEYGEN,
    OP_ENCRYPT,
    OP_DECRYPT,
    OP_COUNT
} operation_t;

typedef struct {
    uint64_t represent_integer;
    uint64_t basis_5;
    uint64_t basis_35;
    unsigned represent_integer_calls;
    unsigned basis_5_calls;
    unsigned basis_35_calls;
} excluded_cycles_t;

typedef struct {
    uint64_t full;
    uint64_t adjusted;
    uint64_t represent_integer;
    uint64_t torsion_basis;
} sample_t;

static operation_t active_operation;
static excluded_cycles_t active_excluded;

int __real_represent_integer(quat_alg_elem_t *gamma,
                             ibz_t *norm,
                             const quat_alg_t *algebra);
void __real_ec_curve_to_basis_5(ec_basis_t *basis,
                                const ec_curve_t *curve);
void __real_ec_curve_to_basis_35(ec_basis_t *basis,
                                 const ec_curve_t *curve);

int
__wrap_represent_integer(quat_alg_elem_t *gamma,
                         ibz_t *norm,
                         const quat_alg_t *algebra)
{
    uint64_t start = (uint64_t)cpucycles();
    int ok = __real_represent_integer(gamma, norm, algebra);
    uint64_t elapsed = (uint64_t)cpucycles() - start;

    if (active_operation != OP_NONE) {
        active_excluded.represent_integer += elapsed;
        active_excluded.represent_integer_calls++;
    }
    return ok;
}

void
__wrap_ec_curve_to_basis_5(ec_basis_t *basis, const ec_curve_t *curve)
{
    uint64_t start = (uint64_t)cpucycles();

    __real_ec_curve_to_basis_5(basis, curve);
    if (active_operation != OP_NONE) {
        active_excluded.basis_5 += (uint64_t)cpucycles() - start;
        active_excluded.basis_5_calls++;
    }
}

void
__wrap_ec_curve_to_basis_35(ec_basis_t *basis, const ec_curve_t *curve)
{
    uint64_t start = (uint64_t)cpucycles();

    __real_ec_curve_to_basis_35(basis, curve);
    if (active_operation != OP_NONE) {
        active_excluded.basis_35 += (uint64_t)cpucycles() - start;
        active_excluded.basis_35_calls++;
    }
}

static int
benefit_calls(operation_t operation,
                     const excluded_cycles_t *excluded,
                     int sample_index)
{
    unsigned expected_represent = operation == OP_KEYGEN;
    unsigned expected_basis_35 = operation == OP_KEYGEN;
    unsigned expected_basis_5 = operation == OP_DECRYPT;

    if (excluded->represent_integer_calls != expected_represent ||
        excluded->basis_35_calls != expected_basis_35 ||
        excluded->basis_5_calls != expected_basis_5) {
        printf("unexpected exclusion calls operation=%d sample=%d "
               "represent=%u basis35=%u basis5=%u\n",
               operation,
               sample_index,
               excluded->represent_integer_calls,
               excluded->basis_35_calls,
               excluded->basis_5_calls);
        return 0;
    }
    return 1;
}

static int
benefit_sample(sample_t *sample,
             uint64_t full,
             const excluded_cycles_t *excluded,
             operation_t operation,
             int sample_index)
{
    uint64_t removed = excluded->represent_integer +
                       excluded->basis_5 +
                       excluded->basis_35;

    if (!benefit_calls(operation, excluded, sample_index)) {
        return 0;
    }
    if (removed > full) {
        printf("exclusion underflow operation=%d sample=%d "
               "full=%" PRIu64 " removed=%" PRIu64 "\n",
               operation, sample_index, full, removed);
        return 0;
    }

    sample->full = full;
    sample->adjusted = full - removed;
    sample->represent_integer = excluded->represent_integer;
    sample->torsion_basis = excluded->basis_5 + excluded->basis_35;
    return 1;
}

static void
benefit_metric(const char *operation,
             const char *metric,
             const sample_t *samples,
             int count,
             size_t member_offset)
{
    uint64_t values[count];
    char name[80];

    for (int i = 0; i < count; i++) {
        const unsigned char *sample = (const unsigned char *)&samples[i];
        values[i] = *(const uint64_t *)(sample + member_offset);
    }
    snprintf(name, sizeof(name), "%s.%s", operation, metric);
    bench_samples_ex(name, values, count, 1, 0);
    double median = bench_median(values, count);

    printf("poke_vector_benefit impl=%s level=%s operation=%s metric=%s "
           "samples=%d median=%.1f min=%" PRIu64 " max=%" PRIu64 "\n",
           POKE_BENCH_IMPL,
           POKE_BENCH_LEVEL,
           operation,
           metric,
           count,
           median,
           values[0],
           values[count - 1]);
}

static void
benefit_report(const char *name, const sample_t *samples, int count)
{
    benefit_metric(name, "full", samples, count, offsetof(sample_t, full));
    benefit_metric(name,
                 "without_common_heavy",
                 samples,
                 count,
                 offsetof(sample_t, adjusted));
    benefit_metric(name,
                 "represent_integer",
                 samples,
                 count,
                 offsetof(sample_t, represent_integer));
    benefit_metric(name,
                 "torsion_basis",
                 samples,
                 count,
                 offsetof(sample_t, torsion_basis));
}

int
main(int argc, char **argv)
{
    int loops = PK_BENCH_LOOPS;

    if (argc > 1) {
        char *end = NULL;
        long parsed = strtol(argv[1], &end, 10);

        if (end == argv[1] || *end != '\0' || parsed <= 0 || parsed > 10000) {
            printf("invalid sample count: %s\n", argv[1]);
            return 1;
        }
        loops = (int)parsed;
    }

    sample_t *keygen_samples = calloc((size_t)loops, sizeof(*keygen_samples));
    sample_t *encrypt_samples = calloc((size_t)loops, sizeof(*encrypt_samples));
    sample_t *decrypt_samples = calloc((size_t)loops, sizeof(*decrypt_samples));
    poke_sk_t sk = { 0 };
    poke_pk_t pk = { 0 };
    poke_ct_t ct = { 0 };
    unsigned char message[32] = { 0 };
    unsigned char decrypted[32] = { 0 };
    size_t decrypted_len = 0;
    int ok = 0;

    if (keygen_samples == NULL || encrypt_samples == NULL ||
        decrypt_samples == NULL) {
        printf("sample allocation failed\n");
        goto cleanup;
    }

    for (int i = 0; i < loops; i++) {
        uint64_t start, full;
        excluded_cycles_t excluded;

        randombytes(message, sizeof(message));
        memset(&active_excluded, 0, sizeof(active_excluded));
        active_operation = OP_KEYGEN;
        start = (uint64_t)cpucycles();
        if (!keygen(&sk, &pk)) {
            printf("keygen failed at sample %d\n", i);
            active_operation = OP_NONE;
            goto cleanup;
        }
        full = (uint64_t)cpucycles() - start;
        excluded = active_excluded;
        active_operation = OP_NONE;
        if (!benefit_sample(&keygen_samples[i],
                          full,
                          &excluded,
                          OP_KEYGEN,
                          i)) {
            goto cleanup;
        }

        memset(&ct, 0, sizeof(ct));
        memset(&active_excluded, 0, sizeof(active_excluded));
        active_operation = OP_ENCRYPT;
        start = (uint64_t)cpucycles();
        if (!encrypt(&ct, &pk, message, sizeof(message), NULL, 0)) {
            printf("encrypt failed at sample %d\n", i);
            active_operation = OP_NONE;
            goto cleanup;
        }
        full = (uint64_t)cpucycles() - start;
        excluded = active_excluded;
        active_operation = OP_NONE;
        if (!benefit_sample(&encrypt_samples[i],
                          full,
                          &excluded,
                          OP_ENCRYPT,
                          i)) {
            goto cleanup;
        }

        memset(&active_excluded, 0, sizeof(active_excluded));
        active_operation = OP_DECRYPT;
        start = (uint64_t)cpucycles();
        if (!decrypt(decrypted, &decrypted_len, &ct, &sk)) {
            printf("decrypt failed at sample %d\n", i);
            active_operation = OP_NONE;
            goto cleanup;
        }
        full = (uint64_t)cpucycles() - start;
        excluded = active_excluded;
        active_operation = OP_NONE;
        if (!benefit_sample(&decrypt_samples[i],
                          full,
                          &excluded,
                          OP_DECRYPT,
                          i)) {
            goto cleanup;
        }

        if (decrypted_len != sizeof(message) ||
            memcmp(message, decrypted, sizeof(message)) != 0) {
            printf("round-trip mismatch at sample %d\n", i);
            goto cleanup;
        }
    }

    printf("benchmark case=vecbenefit impl=%s level=%s samples=%d warmup=0 "
           "statistic=median unit=%s\n",
           POKE_BENCH_IMPL, POKE_BENCH_LEVEL, loops, BENCH_UNITS);
    benefit_report("keygen", keygen_samples, loops);
    benefit_report("encrypt", encrypt_samples, loops);
    benefit_report("decrypt", decrypt_samples, loops);
    ok = 1;

cleanup:
    free(decrypt_samples);
    free(encrypt_samples);
    free(keygen_samples);
    return !ok;
}

