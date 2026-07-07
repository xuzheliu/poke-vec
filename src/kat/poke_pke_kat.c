#include <poke.h>
#include <rng.h>

#include <stdint.h>
#include <stdio.h>
#include <string.h>

#define KAT_SEED_BYTES 48
#define KAT_MSG_BYTES 32
#define KAT_FP2_BYTES (NWORDS_FIELD * RADIX * 2 / 8)
#define KAT_DIGIT_BYTES (RADIX / 8)
#define KAT_SK_BYTES (4 * NWORDS_ORDER * KAT_DIGIT_BYTES)
#define KAT_POINT_BYTES (2 * KAT_FP2_BYTES)
#define KAT_BASIS_BYTES (2 * KAT_POINT_BYTES)
#define KAT_CURVE_BYTES (2 * KAT_FP2_BYTES)
#define KAT_PK_BYTES (KAT_CURVE_BYTES + (3 * KAT_BASIS_BYTES))
#define KAT_CT_GEOM_BYTES ((2 * KAT_CURVE_BYTES) + (3 * KAT_BASIS_BYTES))

#ifdef POKE_KAT_GEN
#ifndef KAT_CASES
#define KAT_CASES 4
#endif
#else
#if POKE_KAT_LVL == 1
#include "vectors/poke_lvl1_pke_kat.h"
#elif POKE_KAT_LVL == 3
#include "vectors/poke_lvl3_pke_kat.h"
#elif POKE_KAT_LVL == 5
#include "vectors/poke_lvl5_pke_kat.h"
#else
#error "Unsupported POKE_KAT_LVL"
#endif
#endif

typedef struct {
    uint8_t rng_seed[KAT_SEED_BYTES];
    uint8_t msg[KAT_MSG_BYTES];
    uint8_t enc_seed[KAT_MSG_BYTES];
    uint8_t sk[KAT_SK_BYTES];
    uint8_t pk[KAT_PK_BYTES];
    uint8_t ct[KAT_MSG_BYTES];
    uint8_t ct_geom[KAT_CT_GEOM_BYTES];
} kat_case_t;

static void
kat_fill_bytes(uint8_t *out, size_t len, uint8_t tag)
{
    for (size_t i = 0; i < len; ++i) {
        out[i] = (uint8_t)(tag + (uint8_t)(29u * i) + (uint8_t)(i >> 1));
    }
}

static void
kat_put_digit(uint8_t **out, digit_t x)
{
    uint64_t v = (uint64_t)x;

    for (size_t i = 0; i < KAT_DIGIT_BYTES; ++i) {
        (*out)[i] = (uint8_t)(v >> (8 * i));
    }
    *out += KAT_DIGIT_BYTES;
}

static void
kat_put_words(uint8_t **out, const digit_t *x)
{
    for (size_t i = 0; i < NWORDS_ORDER; ++i) {
        kat_put_digit(out, x[i]);
    }
}

static void
kat_put_fp2(uint8_t **out, const fp2_t *x)
{
    fp2_encode(*out, x);
    *out += KAT_FP2_BYTES;
}

static void
kat_put_point(uint8_t **out, const ec_point_t *p)
{
    kat_put_fp2(out, &p->x);
    kat_put_fp2(out, &p->z);
}

static void
kat_put_basis(uint8_t **out, const ec_basis_t *b)
{
    kat_put_point(out, &b->P);
    kat_put_point(out, &b->Q);
}

static void
kat_put_curve(uint8_t **out, const ec_curve_t *e)
{
    kat_put_fp2(out, &e->A);
    kat_put_fp2(out, &e->C);
}

static void
kat_put_ctgeom(uint8_t out[KAT_CT_GEOM_BYTES], const poke_ct_t *ct)
{
    uint8_t *p = out;

    kat_put_curve(&p, &ct->EB);
    kat_put_curve(&p, &ct->EAB);
    kat_put_basis(&p, &ct->PQ2_B);
    kat_put_basis(&p, &ct->PQxy_B);
    kat_put_basis(&p, &ct->PQ2_AB);
}

static void
kat_put_sk(uint8_t out[KAT_SK_BYTES], const poke_sk_t *sk)
{
    uint8_t *p = out;

    kat_put_words(&p, sk->deg);
    kat_put_words(&p, sk->alpha);
    kat_put_words(&p, sk->beta);
    kat_put_words(&p, sk->delta);
}

static void
kat_put_pk(uint8_t out[KAT_PK_BYTES], const poke_pk_t *pk)
{
    uint8_t *p = out;

    kat_put_curve(&p, &pk->EA);
    kat_put_basis(&p, &pk->PQ2);
    kat_put_basis(&p, &pk->PQ3);
    kat_put_basis(&p, &pk->PQxy);
}

static void
kat_get_fp2(fp2_t *x, const uint8_t **in)
{
    fp2_decode(x, *in);
    *in += KAT_FP2_BYTES;
}

static void
kat_get_point(ec_point_t *p, const uint8_t **in)
{
    kat_get_fp2(&p->x, in);
    kat_get_fp2(&p->z, in);
}

static void
kat_get_basis(ec_basis_t *b, const uint8_t **in)
{
    kat_get_point(&b->P, in);
    kat_get_point(&b->Q, in);
}

static void
kat_get_curve(ec_curve_t *e, const uint8_t **in)
{
    memset(e, 0, sizeof(*e));
    kat_get_fp2(&e->A, in);
    kat_get_fp2(&e->C, in);
}

static void
kat_get_pk(poke_pk_t *pk, const uint8_t in[KAT_PK_BYTES])
{
    const uint8_t *p = in;

    memset(pk, 0, sizeof(*pk));
    kat_get_curve(&pk->EA, &p);
    kat_get_basis(&pk->PQ2, &p);
    kat_get_basis(&pk->PQ3, &p);
    kat_get_basis(&pk->PQxy, &p);
}

static void
kat_get_ctgeom(poke_ct_t *ct, const uint8_t in[KAT_CT_GEOM_BYTES])
{
    const uint8_t *p = in;

    memset(ct, 0, sizeof(*ct));
    kat_get_curve(&ct->EB, &p);
    kat_get_curve(&ct->EAB, &p);
    kat_get_basis(&ct->PQ2_B, &p);
    kat_get_basis(&ct->PQxy_B, &p);
    kat_get_basis(&ct->PQ2_AB, &p);
}

static int
kat_ok_point(const ec_point_t *got, const ec_point_t *want)
{
    fp2_t lhs;
    fp2_t rhs;

    fp2_mul(&lhs, &got->x, &want->z);
    fp2_mul(&rhs, &want->x, &got->z);
    fp2_sub(&lhs, &lhs, &rhs);
    return fp2_is_zero(&lhs);
}

static int
kat_ok_curve(const ec_curve_t *got, const ec_curve_t *want)
{
    fp2_t lhs;
    fp2_t rhs;

    fp2_mul(&lhs, &got->A, &want->C);
    fp2_mul(&rhs, &want->A, &got->C);
    fp2_sub(&lhs, &lhs, &rhs);
    return fp2_is_zero(&lhs);
}

static int
kat_eq_curve(const char *name, const ec_curve_t *got, const ec_curve_t *want)
{
    if (kat_ok_curve(got, want)) {
        return 1;
    }
    printf("%s mismatch\n", name);
    return 0;
}

static int
kat_eq_basis(const char *name, const ec_basis_t *got, const ec_basis_t *want)
{
    int ok = 1;

    if (!kat_ok_point(&got->P, &want->P)) {
        printf("%s.P mismatch\n", name);
        ok = 0;
    }
    if (!kat_ok_point(&got->Q, &want->Q)) {
        printf("%s.Q mismatch\n", name);
        ok = 0;
    }
    return ok;
}

static int
kat_eq_pk(const poke_pk_t *got, const poke_pk_t *want)
{
    int ok = 1;

    ok &= kat_eq_curve("pk.EA", &got->EA, &want->EA);
    ok &= kat_eq_basis("pk.PQ2", &got->PQ2, &want->PQ2);
    ok &= kat_eq_basis("pk.PQ3", &got->PQ3, &want->PQ3);
    ok &= kat_eq_basis("pk.PQxy", &got->PQxy, &want->PQxy);
    return ok;
}

static int
kat_eq_ctgeom(const poke_ct_t *got, const poke_ct_t *want)
{
    int ok = 1;

    ok &= kat_eq_curve("ct.EB", &got->EB, &want->EB);
    ok &= kat_eq_curve("ct.EAB", &got->EAB, &want->EAB);
    ok &= kat_eq_basis("ct.PQ2_B", &got->PQ2_B, &want->PQ2_B);
    ok &= kat_eq_basis("ct.PQxy_B", &got->PQxy_B, &want->PQxy_B);
    ok &= kat_eq_basis("ct.PQ2_AB", &got->PQ2_AB, &want->PQ2_AB);
    return ok;
}

static int
kat_make_case(kat_case_t *kat,
              poke_pk_t *pk_out,
              poke_ct_t *ct_out,
              const uint8_t rng_seed[KAT_SEED_BYTES],
              const uint8_t msg[KAT_MSG_BYTES],
              const uint8_t enc_seed[KAT_MSG_BYTES])
{
    poke_sk_t sk = { 0 };
    poke_pk_t pk = { 0 };
    poke_ct_t ct = { 0 };
    uint8_t dec[KAT_MSG_BYTES] = { 0 };
    size_t dec_len = 0;

    memcpy(kat->rng_seed, rng_seed, KAT_SEED_BYTES);
    memcpy(kat->msg, msg, KAT_MSG_BYTES);
    memcpy(kat->enc_seed, enc_seed, KAT_MSG_BYTES);

    randombytes_init(kat->rng_seed, NULL, 256);
    if (!keygen(&sk, &pk)) {
        printf("keygen failed\n");
        return 0;
    }
    kat_put_sk(kat->sk, &sk);
    kat_put_pk(kat->pk, &pk);
    if (pk_out != NULL) {
        *pk_out = pk;
    }

    if (!encrypt(&ct, &pk, kat->msg, KAT_MSG_BYTES, kat->enc_seed, KAT_MSG_BYTES)) {
        printf("encrypt failed\n");
        return 0;
    }
    memcpy(kat->ct, ct.ct, KAT_MSG_BYTES);
    kat_put_ctgeom(kat->ct_geom, &ct);
    if (ct_out != NULL) {
        *ct_out = ct;
    }

    if (!decrypt(dec, &dec_len, &ct, &sk)) {
        printf("decrypt failed\n");
        return 0;
    }
    if (dec_len != KAT_MSG_BYTES || memcmp(dec, kat->msg, KAT_MSG_BYTES) != 0) {
        printf("decrypt mismatch\n");
        return 0;
    }
    return 1;
}

#ifdef POKE_KAT_GEN
static void
kat_print_row(const uint8_t *buf, size_t len)
{
    printf("    {\n");
    for (size_t i = 0; i < len; ++i) {
        if ((i % 12) == 0) {
            printf("        ");
        }
        printf("0x%02x", buf[i]);
        if (i + 1 != len) {
            printf(",");
        }
        if ((i % 12) == 11 || i + 1 == len) {
            printf("\n");
        } else {
            printf(" ");
        }
    }
    printf("    }");
}

static void
kat_print_mat(const char *name, const uint8_t *buf, size_t rows, size_t cols, size_t stride)
{
    printf("static const uint8_t %s[%zu][%zu] = {\n", name, rows, cols);
    for (size_t i = 0; i < rows; ++i) {
        kat_print_row(buf + i * stride, cols);
        printf("%s\n", (i + 1 == rows) ? "" : ",");
    }
    printf("};\n\n");
}

int
main(void)
{
    kat_case_t kat[KAT_CASES] = { 0 };
    uint8_t rng_seed[KAT_CASES][KAT_SEED_BYTES];
    uint8_t msg[KAT_CASES][KAT_MSG_BYTES];
    uint8_t enc_seed[KAT_CASES][KAT_MSG_BYTES];

    for (size_t i = 0; i < KAT_CASES; ++i) {
        uint8_t tag = (uint8_t)(POKE_KAT_LVL + 17u * i);

        kat_fill_bytes(rng_seed[i], sizeof(rng_seed[i]), (uint8_t)(0x40 + tag));
        kat_fill_bytes(msg[i], sizeof(msg[i]), (uint8_t)(0x80 + tag));
        kat_fill_bytes(enc_seed[i], sizeof(enc_seed[i]), (uint8_t)(0xc0 + tag));
        if (!kat_make_case(&kat[i], NULL, NULL, rng_seed[i], msg[i], enc_seed[i])) {
            printf("case %zu failed\n", i);
            return 1;
        }
    }

    printf("#ifndef POKE_LVL%d_PKE_KAT_H\n", POKE_KAT_LVL);
    printf("#define POKE_LVL%d_PKE_KAT_H\n\n", POKE_KAT_LVL);
    printf("#include <stdint.h>\n\n");
    printf("#define KAT_CASES %d\n\n", KAT_CASES);
    kat_print_mat("kat_rng_seed", &kat[0].rng_seed[0], KAT_CASES, KAT_SEED_BYTES, sizeof(kat[0]));
    kat_print_mat("kat_msg", &kat[0].msg[0], KAT_CASES, KAT_MSG_BYTES, sizeof(kat[0]));
    kat_print_mat("kat_enc_seed", &kat[0].enc_seed[0], KAT_CASES, KAT_MSG_BYTES, sizeof(kat[0]));
    kat_print_mat("kat_sk", &kat[0].sk[0], KAT_CASES, KAT_SK_BYTES, sizeof(kat[0]));
    kat_print_mat("kat_pk", &kat[0].pk[0], KAT_CASES, KAT_PK_BYTES, sizeof(kat[0]));
    kat_print_mat("kat_ct", &kat[0].ct[0], KAT_CASES, KAT_MSG_BYTES, sizeof(kat[0]));
    kat_print_mat("kat_ct_geom", &kat[0].ct_geom[0], KAT_CASES, KAT_CT_GEOM_BYTES, sizeof(kat[0]));
    printf("#endif\n");
    return 0;
}
#else
static int
kat_eq_bytes(const char *name, const uint8_t *got, const uint8_t *want, size_t len)
{
    if (memcmp(got, want, len) == 0) {
        return 1;
    }
    printf("%s mismatch\n", name);
    return 0;
}

static int
kat_eq_size(const char *name, size_t got, size_t want)
{
    if (got == want) {
        return 1;
    }
    printf("%s size mismatch: got %zu want %zu\n", name, got, want);
    return 0;
}

int
main(void)
{
    kat_case_t kat = { 0 };
    int ok = 1;

    ok &= kat_eq_size("rng_seed", sizeof(kat_rng_seed), KAT_CASES * KAT_SEED_BYTES);
    ok &= kat_eq_size("msg", sizeof(kat_msg), KAT_CASES * KAT_MSG_BYTES);
    ok &= kat_eq_size("enc_seed", sizeof(kat_enc_seed), KAT_CASES * KAT_MSG_BYTES);
    ok &= kat_eq_size("sk", sizeof(kat_sk), KAT_CASES * KAT_SK_BYTES);
    ok &= kat_eq_size("pk", sizeof(kat_pk), KAT_CASES * KAT_PK_BYTES);
    ok &= kat_eq_size("ct", sizeof(kat_ct), KAT_CASES * KAT_MSG_BYTES);
    ok &= kat_eq_size("ct_geom", sizeof(kat_ct_geom), KAT_CASES * KAT_CT_GEOM_BYTES);
    if (!ok) {
        return 1;
    }

    for (size_t i = 0; i < KAT_CASES; ++i) {
        poke_pk_t got_pk = { 0 };
        poke_pk_t want_pk = { 0 };
        poke_ct_t got_ct = { 0 };
        poke_ct_t want_ct = { 0 };
        int case_ok = 1;

        if (!kat_make_case(&kat, &got_pk, &got_ct, kat_rng_seed[i], kat_msg[i], kat_enc_seed[i])) {
            printf("case %zu failed\n", i);
            return 1;
        }
        kat_get_pk(&want_pk, kat_pk[i]);
        kat_get_ctgeom(&want_ct, kat_ct_geom[i]);

        case_ok &= kat_eq_bytes("sk", kat.sk, kat_sk[i], KAT_SK_BYTES);
        case_ok &= kat_eq_pk(&got_pk, &want_pk);
        case_ok &= kat_eq_bytes("ct", kat.ct, kat_ct[i], KAT_MSG_BYTES);
        case_ok &= kat_eq_ctgeom(&got_ct, &want_ct);
        if (!case_ok) {
            printf("case %zu mismatch\n", i);
        }
        ok &= case_ok;
    }
    return ok ? 0 : 1;
}
#endif
