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
    XDBLMUL4_LANES = 4,
    XDBLMUL4_BITS = POWER_OF_2
};

static void
fp2_64to51_local(fp2_51t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}

static void
copy_ec_point_local(ec_point_t *dst, const ec_point_t *src)
{
    fp2_copy(&dst->x, &src->x);
    fp2_copy(&dst->z, &src->z);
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

static int
prepare_vectors(ec_point_t P[XDBLMUL4_LANES],
                ec_point_t Q[XDBLMUL4_LANES],
                ec_point_t PmQ[XDBLMUL4_LANES],
                ec_point_51t P51[XDBLMUL4_LANES],
                ec_point_51t Q51[XDBLMUL4_LANES],
                ec_point_51t PmQ51[XDBLMUL4_LANES],
                fp2_51t A24plus[XDBLMUL4_LANES],
                fp2_51t C24[XDBLMUL4_LANES],
                ec_curve_t curve[XDBLMUL4_LANES])
{
    ec_point_t A24;

    for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
        curve[lane] = CURVE_E0;
        AC_to_A24(&A24, &curve[lane]);
        fp2_64to51_local(&A24plus[lane], &A24.x);
        fp2_64to51_local(&C24[lane], &A24.z);
    }

    copy_ec_point_local(&P[0], &BASIS_EVEN.P);
    copy_ec_point_local(&Q[0], &BASIS_EVEN.Q);
    copy_ec_point_local(&PmQ[0], &BASIS_EVEN.PmQ);
    copy_ec_point_local(&P[1], &BASIS_EVEN.Q);
    copy_ec_point_local(&Q[1], &BASIS_EVEN.P);
    copy_ec_point_local(&PmQ[1], &BASIS_EVEN.PmQ);
    copy_ec_point_local(&P[2], &BASIS_C.P);
    copy_ec_point_local(&Q[2], &BASIS_C.Q);
    copy_ec_point_local(&PmQ[2], &BASIS_C.PmQ);
    copy_ec_point_local(&P[3], &BASIS_C.Q);
    copy_ec_point_local(&Q[3], &BASIS_C.P);
    copy_ec_point_local(&PmQ[3], &BASIS_C.PmQ);

    for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
        ec64to51(&P51[lane], &P[lane]);
        ec64to51(&Q51[lane], &Q[lane]);
        ec64to51(&PmQ51[lane], &PmQ[lane]);
    }

    return 1;
}

static int
run_case(const char *name,
         digit_t k[XDBLMUL4_LANES][NWORDS_ORDER],
         digit_t l[XDBLMUL4_LANES][NWORDS_ORDER],
         unsigned kbits)
{
    ec_curve_t curve[XDBLMUL4_LANES];
    ec_point_t P[XDBLMUL4_LANES], Q[XDBLMUL4_LANES], PmQ[XDBLMUL4_LANES];
    ec_point_t scalar_R[XDBLMUL4_LANES], vector_R64[XDBLMUL4_LANES];
    ec_point_51t P51[XDBLMUL4_LANES], Q51[XDBLMUL4_LANES], PmQ51[XDBLMUL4_LANES];
    ec_point_51t vector_R51[XDBLMUL4_LANES];
    fp2_51t A24plus[XDBLMUL4_LANES], C24[XDBLMUL4_LANES];

    prepare_vectors(P, Q, PmQ, P51, Q51, PmQ51, A24plus, C24, curve);

    for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
        if (!xDBLMUL_bounded(&scalar_R[lane], &P[lane], k[lane], &Q[lane], l[lane],
                             &PmQ[lane], &curve[lane], (int)kbits)) {
            printf("case %s lane %d: scalar oracle rejected input\n", name, lane);
            return 0;
        }
    }

    if (!xDBLMUL_4x_4x2x1w(vector_R51, P51, k, Q51, l, PmQ51, kbits, A24plus, C24)) {
        printf("case %s: vector xDBLMUL_4x rejected input\n", name);
        return 0;
    }

    for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
        ec51to64(&vector_R64[lane], &vector_R51[lane]);
        if (!ec_is_equal(&scalar_R[lane], &vector_R64[lane])) {
            printf("case %s lane %d: mismatch\n", name, lane);
            return 0;
        }
    }

    return 1;
}

static int
test_parity_kats(void)
{
    digit_t k[XDBLMUL4_LANES][NWORDS_ORDER];
    digit_t l[XDBLMUL4_LANES][NWORDS_ORDER];

    set_small_scalar(k[0], 2);
    set_small_scalar(l[0], 4);
    set_small_scalar(k[1], 2);
    set_small_scalar(l[1], 5);
    set_small_scalar(k[2], 7);
    set_small_scalar(l[2], 4);
    set_small_scalar(k[3], 7);
    set_small_scalar(l[3], 5);

    return run_case("parity-kats", k, l, XDBLMUL4_BITS);
}

static int
test_random(unsigned loops)
{
    digit_t k[XDBLMUL4_LANES][NWORDS_ORDER];
    digit_t l[XDBLMUL4_LANES][NWORDS_ORDER];

    for (unsigned round = 0; round < loops; round++) {
        for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
            randombytes((unsigned char *)k[lane], sizeof(k[lane]));
            randombytes((unsigned char *)l[lane], sizeof(l[lane]));
            mask_scalar_to_bits(k[lane], XDBLMUL4_BITS);
            mask_scalar_to_bits(l[lane], XDBLMUL4_BITS);
            k[lane][0] |= 2;
            l[lane][0] |= 2;
        }

        if (!run_case("random", k, l, XDBLMUL4_BITS)) {
            printf("random round %u failed\n", round);
            return 0;
        }
    }

    return 1;
}

int
main(int argc, char **argv)
{
    unsigned loops = 20;

    if (argc > 1) {
        loops = (unsigned)atoi(argv[1]);
    }

    if (!test_parity_kats()) {
        return 1;
    }

    if (!test_random(loops)) {
        return 1;
    }

    printf("xDBLMUL_4x_4x2x1w correctness: PASS (%u random rounds)\n", loops);
    return 0;
}
