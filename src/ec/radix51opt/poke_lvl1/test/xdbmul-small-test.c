#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <mp.h>
#include <rng.h>
#include <ec.h>
#include <curve_extras.h>
#include <torsion_constants.h>
#include <ec_params.h>
#include <endomorphism_action.h>

#include <curve.h>

enum {
    XDBLMUL_SMALL_BITS = POWER_OF_2,
    XDBLMUL_PROTOCOL_BITS = THREE_FIVE_bitlen
};

static void
fp2_64to52_local(fp2_52t *dst, const fp2_t *src)
{
    mp_64to52(&dst->re, &src->re);
    mp_64to52(&dst->im, &src->im);
}

static void
copy_ec_point_local(ec_point_t *dst, const ec_point_t *src)
{
    fp2_copy(&dst->x, &src->x);
    fp2_copy(&dst->z, &src->z);
}

static void
expected_kbits1_local(ec_point_t *dst,
                      const ec_point_t *P,
                      const digit_t *k,
                      const ec_point_t *Q,
                      const digit_t *l,
                      const ec_point_t *PmQ)
{
    const digit_t bitk = k[0] & 1u;
    const digit_t bitl = l[0] & 1u;

    if (bitk == 0 && bitl == 0) {
        ec_point_init(dst);
    } else if (bitk == 1 && bitl == 0) {
        copy_ec_point_local(dst, P);
    } else if (bitk == 0 && bitl == 1) {
        copy_ec_point_local(dst, Q);
    } else {
        copy_ec_point_local(dst, PmQ);
    }
}

static void
mask_scalar_to_bits(digit_t scalar[NWORDS_ORDER], unsigned bits)
{
    const unsigned used_words = (bits + 63u) / 64u;
    const unsigned top_bits = bits - 64u * (used_words - 1u);
    const digit_t top_mask = (top_bits == 64u) ? ~(digit_t)0 : (((digit_t)1 << top_bits) - 1u);

    scalar[used_words - 1u] &= top_mask;
    for (unsigned i = used_words; i < NWORDS_ORDER; i++) {
        scalar[i] = 0;
    }
}

static void
set_small_scalar(digit_t scalar[NWORDS_ORDER], digit_t value)
{
    memset(scalar, 0, sizeof(digit_t) * NWORDS_ORDER);
    scalar[0] = value;
}

static void
prepare_inputs(ec_point_t P[2],
               ec_point_t Q[2],
               ec_point_t PmQ[2],
               ec_point_52t P52[2],
               ec_point_52t Q52[2],
               ec_point_52t PmQ52[2],
               fp2_52t A24plus[2],
               fp2_52t C24[2],
               ec_curve_t curve[2])
{
    ec_point_t A24;

    for (int lane = 0; lane < 2; lane++) {
        curve[lane] = CURVE_E0;
        AC_to_A24(&A24, &curve[lane]);
        fp2_64to52_local(&A24plus[lane], &A24.x);
        fp2_64to52_local(&C24[lane], &A24.z);
    }

    copy_ec_point_local(&P[0], &BASIS_EVEN.P);
    copy_ec_point_local(&Q[0], &BASIS_EVEN.Q);
    copy_ec_point_local(&PmQ[0], &BASIS_EVEN.PmQ);
    copy_ec_point_local(&P[1], &BASIS_C.P);
    copy_ec_point_local(&Q[1], &BASIS_C.Q);
    copy_ec_point_local(&PmQ[1], &BASIS_C.PmQ);

    for (int lane = 0; lane < 2; lane++) {
        ec64to52(&P52[lane], &P[lane]);
        ec64to52(&Q52[lane], &Q[lane]);
        ec64to52(&PmQ52[lane], &PmQ[lane]);
    }
}

static int
run_1x_case(const char *name,
            const digit_t k[NWORDS_ORDER],
            const digit_t l[NWORDS_ORDER],
            unsigned kbits)
{
    ec_curve_t curve[2];
    ec_point_t P[2], Q[2], PmQ[2], scalar_R, vector_R64;
    ec_point_52t P52[2], Q52[2], PmQ52[2], vector_R52;
    fp2_52t A24plus[2], C24[2];

    prepare_inputs(P, Q, PmQ, P52, Q52, PmQ52, A24plus, C24, curve);
    if (kbits == 1) {
        expected_kbits1_local(&scalar_R, &P[0], k, &Q[0], l, &PmQ[0]);
    } else if (!xDBLMUL_bounded(&scalar_R, &P[0], k, &Q[0], l, &PmQ[0], &curve[0], (int)kbits)) {
        printf("1x %s: scalar oracle rejected input\n", name);
        return 0;
    }
    if (!xDBLMUL_1x_4x2x1w(&vector_R52, &P52[0], k, &Q52[0], l, &PmQ52[0],
                           kbits, &A24plus[0], &C24[0])) {
        printf("1x %s: vector rejected input\n", name);
        return 0;
    }

    ec52to64(&vector_R64, &vector_R52);
    if (!ec_is_equal(&scalar_R, &vector_R64)) {
        printf("1x %s: mismatch\n", name);
        return 0;
    }

    return 1;
}

static int
run_1x4_case(const char *name,
             const digit_t k[NWORDS_ORDER],
             const digit_t l[NWORDS_ORDER],
             unsigned kbits)
{
    ec_curve_t curve[2];
    ec_point_t P[2], Q[2], PmQ[2], scalar_R, vector_R64;
    ec_point_52t P52[2], Q52[2], PmQ52[2], vector_R52;
    fp2_52t A24plus[2], C24[2];
    xdbmul_1x4x2x1w_package_t pack;

    prepare_inputs(P, Q, PmQ, P52, Q52, PmQ52, A24plus, C24, curve);
    if (kbits == 1) {
        expected_kbits1_local(&scalar_R, &P[0], k, &Q[0], l, &PmQ[0]);
    } else if (!xDBLMUL_bounded(&scalar_R, &P[0], k, &Q[0], l, &PmQ[0], &curve[0], (int)kbits)) {
        printf("1x4 %s: scalar oracle rejected input\n", name);
        return 0;
    }
    if (!xDBLMUL_1x4x2x1w_prepare(&pack, &P52[0], k, &Q52[0], l,
                                  &PmQ52[0], kbits, &A24plus[0], &C24[0])) {
        printf("1x4 %s: prepare rejected input\n", name);
        return 0;
    }
    if (!xDBLMUL_1x4x2x1w(&vector_R52, &pack)) {
        printf("1x4 %s: vector rejected input\n", name);
        return 0;
    }

    ec52to64(&vector_R64, &vector_R52);
    if (!ec_is_equal(&scalar_R, &vector_R64)) {
        printf("1x4 %s: mismatch\n", name);
        return 0;
    }

    return 1;
}

static int
run_2x_case(const char *name,
            const digit_t k[2][NWORDS_ORDER],
            const digit_t l[2][NWORDS_ORDER],
            const unsigned kbits[2])
{
    ec_curve_t curve[2];
    ec_point_t P[2], Q[2], PmQ[2], scalar_R[2], vector_R64[2];
    ec_point_52t P52[2], Q52[2], PmQ52[2], vector_R52[2];
    fp2_52t A24plus[2], C24[2];

    prepare_inputs(P, Q, PmQ, P52, Q52, PmQ52, A24plus, C24, curve);
    for (int lane = 0; lane < 2; lane++) {
        if (kbits[lane] == 1) {
            expected_kbits1_local(&scalar_R[lane], &P[lane], k[lane], &Q[lane],
                                  l[lane], &PmQ[lane]);
        } else if (!xDBLMUL_bounded(&scalar_R[lane], &P[lane], k[lane], &Q[lane], l[lane],
                                    &PmQ[lane], &curve[lane], (int)kbits[lane])) {
            printf("2x %s lane %d: scalar oracle rejected input\n", name, lane);
            return 0;
        }
    }
    if (!xDBLMUL_2x_4x2x1w(vector_R52, P52, k, Q52, l, PmQ52, kbits, A24plus, C24)) {
        printf("2x %s: vector rejected input\n", name);
        return 0;
    }

    for (int lane = 0; lane < 2; lane++) {
        ec52to64(&vector_R64[lane], &vector_R52[lane]);
        if (!ec_is_equal(&scalar_R[lane], &vector_R64[lane])) {
            printf("2x %s lane %d: mismatch\n", name, lane);
            return 0;
        }
    }

    return 1;
}

static int
run_2x4_case(const char *name,
             const digit_t k[2][NWORDS_ORDER],
             const digit_t l[2][NWORDS_ORDER],
             const unsigned kbits[2])
{
    ec_curve_t curve[2];
    ec_point_t P[2], Q[2], PmQ[2], scalar_R[2], vector_R64[2];
    ec_point_52t P52[2], Q52[2], PmQ52[2], vector_R52[2];
    ec_point_52t P_norm[2], Q_norm[2], PpQ_norm[2], PmQ_norm[2];
    fp2_52t A24plus[2], C24[2], A_affine[2];

    prepare_inputs(P, Q, PmQ, P52, Q52, PmQ52, A24plus, C24, curve);
    for (int lane = 0; lane < 2; lane++) {
        if (kbits[lane] == 1) {
            expected_kbits1_local(&scalar_R[lane], &P[lane], k[lane], &Q[lane],
                                  l[lane], &PmQ[lane]);
        } else if (!xDBLMUL_bounded(&scalar_R[lane], &P[lane], k[lane], &Q[lane], l[lane],
                                    &PmQ[lane], &curve[lane], (int)kbits[lane])) {
            printf("2x4 %s lane %d: scalar oracle rejected input\n", name, lane);
            return 0;
        }
    }
    if (!xDBLMUL_2x4x1x1w_prepare(P_norm, Q_norm, PpQ_norm, PmQ_norm, A_affine,
                                      P52, Q52, PmQ52, A24plus, C24)) {
        printf("2x4 %s: prepare rejected input\n", name);
        return 0;
    }
    if (!xDBLMUL_2x4x1x1w(vector_R52, P_norm, k, Q_norm, l, PpQ_norm,
                          PmQ_norm, kbits, A_affine)) {
        printf("2x4 %s: vector rejected input\n", name);
        return 0;
    }

    for (int lane = 0; lane < 2; lane++) {
        ec52to64(&vector_R64[lane], &vector_R52[lane]);
        if (!ec_is_equal(&scalar_R[lane], &vector_R64[lane])) {
            printf("2x4 %s lane %d: mismatch\n", name, lane);
            return 0;
        }
    }

    return 1;
}

static int
test_kats(void)
{
    digit_t k[2][NWORDS_ORDER], l[2][NWORDS_ORDER];
    unsigned kbits[2] = { XDBLMUL_SMALL_BITS, XDBLMUL_SMALL_BITS };

    set_small_scalar(k[0], 2);
    set_small_scalar(l[0], 4);
    set_small_scalar(k[1], 7);
    set_small_scalar(l[1], 5);

    if (!run_1x_case("both-even", k[0], l[0], XDBLMUL_SMALL_BITS)) {
        return 0;
    }
    if (!run_1x_case("both-odd", k[1], l[1], XDBLMUL_SMALL_BITS)) {
        return 0;
    }
    if (!run_1x4_case("both-even", k[0], l[0], XDBLMUL_SMALL_BITS)) {
        return 0;
    }
    if (!run_1x4_case("both-odd", k[1], l[1], XDBLMUL_SMALL_BITS)) {
        return 0;
    }
    if (!run_2x_case("parity-mix", k, l, kbits)) {
        return 0;
    }
    if (!run_2x4_case("parity-mix", k, l, kbits)) {
        return 0;
    }

    kbits[0] = 1;
    kbits[1] = 1;
    set_small_scalar(k[0], 0);
    set_small_scalar(l[0], 1);
    set_small_scalar(k[1], 1);
    set_small_scalar(l[1], 1);

    if (!run_1x_case("kbits1", k[0], l[0], 1)) {
        return 0;
    }
    if (!run_1x4_case("kbits1", k[0], l[0], 1)) {
        return 0;
    }
    if (!run_2x_case("kbits1", k, l, kbits)) {
        return 0;
    }
    return run_2x4_case("kbits1", k, l, kbits);
}

static int
test_random(unsigned loops)
{
    digit_t k[2][NWORDS_ORDER], l[2][NWORDS_ORDER];
    unsigned kbits[2] = { XDBLMUL_SMALL_BITS, XDBLMUL_SMALL_BITS };

    for (unsigned round = 0; round < loops; round++) {
        for (int lane = 0; lane < 2; lane++) {
            randombytes((unsigned char *)k[lane], sizeof(k[lane]));
            randombytes((unsigned char *)l[lane], sizeof(l[lane]));
            mask_scalar_to_bits(k[lane], XDBLMUL_SMALL_BITS);
            mask_scalar_to_bits(l[lane], XDBLMUL_SMALL_BITS);
            k[lane][0] |= 2;
            l[lane][0] |= 2;
        }

        if (!run_1x_case("random", k[0], l[0], XDBLMUL_SMALL_BITS)) {
            printf("1x random round %u failed\n", round);
            return 0;
        }
        if (!run_1x4_case("random", k[0], l[0], XDBLMUL_SMALL_BITS)) {
            printf("1x4 random round %u failed\n", round);
            return 0;
        }
        if (!run_2x_case("random", k, l, kbits)) {
            printf("2x random round %u failed\n", round);
            return 0;
        }
        if (!run_2x4_case("random", k, l, kbits)) {
            printf("2x4 random round %u failed\n", round);
            return 0;
        }
    }

    return 1;
}

static int
test_protocol_width(unsigned loops)
{
    digit_t k[2][NWORDS_ORDER], l[2][NWORDS_ORDER];
    unsigned kbits[2] = { XDBLMUL_PROTOCOL_BITS, XDBLMUL_PROTOCOL_BITS };

    for (unsigned round = 0; round < loops; round++) {
        for (int lane = 0; lane < 2; lane++) {
            randombytes((unsigned char *)k[lane], sizeof(k[lane]));
            randombytes((unsigned char *)l[lane], sizeof(l[lane]));
            mask_scalar_to_bits(k[lane], XDBLMUL_PROTOCOL_BITS);
            mask_scalar_to_bits(l[lane], XDBLMUL_PROTOCOL_BITS);
            k[lane][0] |= 2;
            l[lane][0] |= 2;
        }

        if (!run_1x4_case("three-five-width", k[0], l[0], XDBLMUL_PROTOCOL_BITS)) {
            printf("1x4 protocol-width round %u failed\n", round);
            return 0;
        }
        if (!run_2x4_case("three-five-width", k, l, kbits)) {
            printf("2x4 protocol-width round %u failed\n", round);
            return 0;
        }
    }

    return 1;
}

int
main(int argc, char **argv)
{
    unsigned loops = 20;
    unsigned protocol_loops;

    if (argc > 1) {
        loops = (unsigned)atoi(argv[1]);
    }
    protocol_loops = (loops < 3) ? loops : 3;

    if (!test_kats()) {
        return 1;
    }
    if (!test_random(loops)) {
        return 1;
    }
    if (!test_protocol_width(protocol_loops)) {
        return 1;
    }

    printf("xDBLMUL_1x_4x2x1w / xDBLMUL_1x4x2x1w / xDBLMUL_2x_4x2x1w / xDBLMUL_2x4x1x1w correctness: PASS (%u random rounds, %u protocol-width rounds)\n",
           loops, protocol_loops);
    return 0;
}
