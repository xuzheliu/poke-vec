#include <curve_extras.h>
#include <ec.h>
#include <poke.h>
#include <poke_component_profile.h>

#include <stdio.h>
#include <string.h>

/* Check the work performed by the compiled matched baseline, including build
 * definitions. Bounds below follow the public sampling moduli, not samples. */
static int operation, failures;
static unsigned calls[2];
static const unsigned lengths[3][2][16] = {
    {
        { THREEpF_bitlen, THREEpF_bitlen, THREEpF_bitlen,
          POWER_OF_2, POWER_OF_2, POWER_OF_2,
          THREE_FIVE_bitlen, THREE_FIVE_bitlen, THREE_FIVE_bitlen, POWER_OF_2 - 2 },
        { THREEpF_bitlen - (POWER_OF_2 == 128 ? 1 : 2),
          THREEpF_bitlen - (POWER_OF_2 == 128 ? 1 : 2),
          POWER_OF_2 - 4, POWER_OF_2 - 4, POWER_OF_2 - 4,
          (POWER_OF_2 == 128 ? 126 : POWER_OF_2 == 192 ? 189 : 256),
          (POWER_OF_2 == 128 ? 126 : POWER_OF_2 == 192 ? 189 : 256),
          (POWER_OF_2 == 128 ? 126 : POWER_OF_2 == 192 ? 189 : 256),
          THREE_FIVE_bitlen, THREE_FIVE_bitlen, THREE_FIVE_bitlen,
          POWER_OF_2 - 2, POWER_OF_2 - 2,
          THREE_FIVE_bitlen, THREE_FIVE_bitlen, THREE_FIVE_bitlen }
    },
    {
        { POWER_OF_2 - 2, FIVEpF_bitlen, FIVEpF_bitlen, FIVEpF_bitlen,
          POWER_OF_2 - 2, FIVEpF_bitlen, FIVEpF_bitlen },
        { POWER_OF_2 - 2, POWER_OF_2 - 2, POWER_OF_2 - 2, POWER_OF_2 - 2 }
    },
    {
        { POWER_OF_2, FIVEpF_bitlen, FIVEpF_bitlen, FIVEpF_bitlen },
        { POWER_OF_2 - 4, POWER_OF_2 - 4, POWER_OF_2 - 4,
          POWER_OF_2, POWER_OF_2, FIVEpF_bitlen, FIVEpF_bitlen }
    }
};
static const unsigned counts[3][2] = { { 10, 16 }, { 7, 4 }, { 4, 7 } };

static void
check_length(int kind, unsigned bits, const digit_t *k, const digit_t *l)
{
    unsigned call = calls[kind]++;
    if (call >= counts[operation][kind] || bits != lengths[operation][kind][call]) {
        fprintf(stderr, "operation=%d kind=%d call=%u bits=%u expected=%u\n",
                operation, kind, call, bits,
                call < counts[operation][kind] ? lengths[operation][kind][call] : 0);
        failures++;
    }
    for (unsigned bit = kind ? NWORDS_ORDER * RADIX : bits; bit < NWORDS_ORDER * RADIX; bit++) {
        if (((k[bit / RADIX] | l[bit / RADIX]) >> (bit % RADIX)) & 1) {
            fprintf(stderr, "scalar exceeds public loop bound\n");
            failures++;
            break;
        }
    }
}

int __real_ec_biscalar_mul_bounded(ec_point_t *, const ec_curve_t *,
    const digit_t *, const digit_t *, const ec_basis_t *, int);
int __wrap_ec_biscalar_mul_bounded(ec_point_t *r, const ec_curve_t *e,
    const digit_t *k, const digit_t *l, const ec_basis_t *b, int bits)
{
    check_length(0, bits, k, l);
    return __real_ec_biscalar_mul_bounded(r, e, k, l, b, bits);
}

int __real_xDBLMUL_bounded(ec_point_t *, const ec_point_t *, const digit_t *,
    const ec_point_t *, const digit_t *, const ec_point_t *, const ec_curve_t *, int);
int __wrap_xDBLMUL_bounded(ec_point_t *r, const ec_point_t *p, const digit_t *k,
    const ec_point_t *q, const digit_t *l, const ec_point_t *d, const ec_curve_t *e, int bits)
{
    check_length(0, bits, k, l);
    return __real_xDBLMUL_bounded(r, p, k, q, l, d, e, bits);
}

void __real_xMULv2(ec_point_t *, const ec_point_t *, const digit_t *, int, const ec_point_t *);
void __wrap_xMULv2(ec_point_t *r, const ec_point_t *p, const digit_t *k, int bits,
                   const ec_point_t *a24)
{
    /* Basis generation also calls xMULv2 with cofactor lengths. */
    if (bits == POWER_OF_2 || bits == POWER_OF_2 - 2 || bits == POWER_OF_2 - 4 ||
        bits == POWER_OF_2 - 3 || bits == THREEpF_bitlen || bits == THREEpF_bitlen - 1 ||
        bits == THREEpF_bitlen - 2 || bits == THREE_FIVE_bitlen || bits == FIVEpF_bitlen)
        check_length(1, bits, k, k);
    __real_xMULv2(r, p, k, bits, a24);
}

void __real_ec_curve_normalize_A24(ec_curve_t *);
void __wrap_ec_curve_normalize_A24(ec_curve_t *e)
{
#if POKE_COMPONENT_PROFILE
    uint64_t start;
    if (!poke_component_profile_try_stage(&start)) {
        fprintf(stderr, "curve preparation charged to a component\n");
        failures++;
    } else {
        poke_component_profile_end_stage(POKE_COMPONENT_STAGE_INTEGER_INVERSION, start);
    }
#endif
    __real_ec_curve_normalize_A24(e);
}

int main(void)
{
    poke_sk_t sk = { 0 };
    poke_pk_t pk = { 0 };
    poke_ct_t ct = { 0 };
    unsigned char message[32] = { 0 }, output[32] = { 0 };
    size_t size = 0;
    for (operation = 0; operation < 3; operation++) {
        int ok;
        memset(calls, 0, sizeof(calls));
#if POKE_COMPONENT_PROFILE
        poke_component_profile_begin((poke_component_profile_op_t)operation);
#endif
        if (operation == 0) ok = keygen(&sk, &pk);
        else if (operation == 1) ok = encrypt(&ct, &pk, message, sizeof(message), NULL, 0);
        else ok = decrypt(output, &size, &ct, &sk);
        if (!ok) return 1;
#if POKE_COMPONENT_PROFILE
        if (!poke_component_profile_end((poke_component_profile_op_t)operation)) return 1;
#endif
        for (int kind = 0; kind < 2; kind++) {
            if (calls[kind] != counts[operation][kind]) failures++;
        }
    }
    if (size != sizeof(message) || memcmp(output, message, size)) failures++;
    printf("matched scalar bounds and preparation: %s\n", failures ? "FAIL" : "PASS");
    return failures != 0;
}
