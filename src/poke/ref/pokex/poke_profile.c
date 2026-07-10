#include <hd.h>
#include <endomorphism_action.h>
#include <torsion_constants.h>
#include <klpt.h>
#include <quaternion.h>
#include <intbig.h>
#include <ec.h>
#include <rng.h>
#include <id2iso.h>
#include <biextension.h>
#include <fips202.h>
#include <poke_ref_profile.h>

static int
poke_profile_represent_integer(quat_alg_elem_t *gamma,
                               ibz_t *norm,
                               const quat_alg_t *algebra)
{
    int ok;
    uint64_t start = (uint64_t)cpucycles();

    ok = represent_integer(gamma, norm, algebra);
    poke_ref_profile_add(POKE_REF_PROFILE_STAGE_INTEGER_REPRESENTATION,
                         (uint64_t)cpucycles() - start);
    return ok;
}

static int
poke_profile_theta_chain(theta_chain_t *out,
                         int n,
                         theta_couple_curve_t *curves,
                         const theta_couple_point_t *T1,
                         const theta_couple_point_t *T2,
                         const theta_couple_point_t *T1m2,
                         int *strategy,
                         int eight_above)
{
    int ok;
    uint64_t start = (uint64_t)cpucycles();

    ok = theta_chain_comput_strategy(out,
                                     n,
                                     curves,
                                     T1,
                                     T2,
                                     T1m2,
                                     strategy,
                                     eight_above);
    poke_ref_profile_add(POKE_REF_PROFILE_STAGE_TWO_TWO_ISOGENY_CHAIN,
                         (uint64_t)cpucycles() - start);
    return ok;
}

#define POKE_PROFILE_TIME(stage, call) POKE_REF_PROFILE_TIME((stage), call)

#define represent_integer poke_profile_represent_integer
#define theta_chain_comput_strategy poke_profile_theta_chain
#define theta_chain_eval_special_case(...) \
    POKE_PROFILE_TIME(POKE_REF_PROFILE_STAGE_TWO_TWO_ISOGENY_CHAIN, \
                      theta_chain_eval_special_case(__VA_ARGS__))
#define ec_eval_three(...) \
    POKE_PROFILE_TIME(POKE_REF_PROFILE_STAGE_THREE_ISOGENY_CHAIN, \
                      ec_eval_three(__VA_ARGS__))
#define ec_curve_to_basis_5(...) \
    POKE_PROFILE_TIME(POKE_REF_PROFILE_STAGE_TORSION_BASIS, \
                      ec_curve_to_basis_5(__VA_ARGS__))
#define ec_curve_to_basis_35(...) \
    POKE_PROFILE_TIME(POKE_REF_PROFILE_STAGE_TORSION_BASIS, \
                      ec_curve_to_basis_35(__VA_ARGS__))
#define ec_dlog_weil_5(...) \
    POKE_PROFILE_TIME(POKE_REF_PROFILE_STAGE_WEIL_DLOG, \
                      ec_dlog_weil_5(__VA_ARGS__))
#define ec_dlog_weil_35(...) \
    POKE_PROFILE_TIME(POKE_REF_PROFILE_STAGE_WEIL_DLOG, \
                      ec_dlog_weil_35(__VA_ARGS__))
#define endomorphism_application_three_basis(...) \
    POKE_PROFILE_TIME(POKE_REF_PROFILE_STAGE_DOUBLE_SCALAR, \
                      endomorphism_application_three_basis(__VA_ARGS__))
#define endomorphism_application_even_basis(...) \
    POKE_PROFILE_TIME(POKE_REF_PROFILE_STAGE_DOUBLE_SCALAR, \
                      endomorphism_application_even_basis(__VA_ARGS__))
#define ec_biscalar_mul_bounded(...) \
    POKE_PROFILE_TIME(POKE_REF_PROFILE_STAGE_DOUBLE_SCALAR, \
                      ec_biscalar_mul_bounded(__VA_ARGS__))
#define ec_mul_ibz(...) \
    POKE_PROFILE_TIME(POKE_REF_PROFILE_STAGE_SCALAR, ec_mul_ibz(__VA_ARGS__))
#define ec_mul(...) \
    POKE_PROFILE_TIME(POKE_REF_PROFILE_STAGE_SCALAR, ec_mul(__VA_ARGS__))
#define xMUL(...) \
    POKE_PROFILE_TIME(POKE_REF_PROFILE_STAGE_SCALAR, xMUL(__VA_ARGS__))
#define lift_basis(...) \
    POKE_PROFILE_TIME(POKE_REF_PROFILE_STAGE_LIFT_BASIS, lift_basis(__VA_ARGS__))
#define ec_normalize_point(...) \
    POKE_PROFILE_TIME(POKE_REF_PROFILE_STAGE_POINT_NORMALIZATION, \
                      ec_normalize_point(__VA_ARGS__))
#define ibz_invmod(...) \
    POKE_PROFILE_TIME(POKE_REF_PROFILE_STAGE_INTEGER_INVERSION, \
                      ibz_invmod(__VA_ARGS__))
#define SHAKE256(...) \
    POKE_PROFILE_TIME(POKE_REF_PROFILE_STAGE_HASH_XOF, SHAKE256(__VA_ARGS__))

#define keygen poke_profile_keygen_impl
#define encrypt poke_profile_encrypt_impl
#define decrypt poke_profile_decrypt_impl

#include "poke.c"

#undef decrypt
#undef encrypt
#undef keygen
#undef SHAKE256
#undef ibz_invmod
#undef ec_normalize_point
#undef lift_basis
#undef xMUL
#undef ec_mul
#undef ec_mul_ibz
#undef ec_biscalar_mul_bounded
#undef endomorphism_application_even_basis
#undef endomorphism_application_three_basis
#undef ec_dlog_weil_35
#undef ec_dlog_weil_5
#undef ec_curve_to_basis_35
#undef ec_curve_to_basis_5
#undef ec_eval_three
#undef theta_chain_eval_special_case
#undef theta_chain_comput_strategy
#undef represent_integer
#undef POKE_PROFILE_TIME

int
keygen(poke_sk_t *sk, poke_pk_t *pk)
{
    int ok;

    poke_ref_profile_begin(POKE_REF_PROFILE_OP_KEYGEN);
    ok = poke_profile_keygen_impl(sk, pk);
    if (ok) {
        poke_ref_profile_end(POKE_REF_PROFILE_OP_KEYGEN);
    } else {
        poke_ref_profile_cancel();
    }
    return ok;
}

int
encrypt(poke_ct_t *ct,
        const poke_pk_t *pk,
        const unsigned char *message,
        const size_t message_len,
        const unsigned char *seed,
        const size_t seed_len)
{
    int ok;

    poke_ref_profile_begin(POKE_REF_PROFILE_OP_ENCRYPT);
    ok = poke_profile_encrypt_impl(ct, pk, message, message_len, seed, seed_len);
    if (ok) {
        poke_ref_profile_end(POKE_REF_PROFILE_OP_ENCRYPT);
    } else {
        poke_ref_profile_cancel();
    }
    return ok;
}

int
decrypt(unsigned char *message,
        size_t *message_len,
        const poke_ct_t *ct,
        const poke_sk_t *sk)
{
    int ok;

    poke_ref_profile_begin(POKE_REF_PROFILE_OP_DECRYPT);
    ok = poke_profile_decrypt_impl(message, message_len, ct, sk);
    if (ok) {
        poke_ref_profile_end(POKE_REF_PROFILE_OP_DECRYPT);
    } else {
        poke_ref_profile_cancel();
    }
    return ok;
}
