#include "curve.h"
#include "fp431_vec_impl.h"

#include <gmp.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#define LAZY_FACTOR_MAX_EXPECTED 407297UL

static int
mpz_to_fp52(fp52_t out, const mpz_t in)
{
    mpz_t tmp;

    if (mpz_sgn(in) < 0) {
        return 0;
    }

    mpz_init_set(tmp, in);
    for (int i = 0; i < FP52_LIMBS; i++) {
        out[i] = mpz_get_ui(tmp) & FP52_MASK;
        mpz_fdiv_q_2exp(tmp, tmp, FP52_RADIX);
    }

    int ok = (mpz_sgn(tmp) == 0);
    mpz_clear(tmp);
    return ok;
}

static int
fp52_to_mpz_checked(mpz_t out, const fp52_t in)
{
    mpz_set_ui(out, 0);
    for (int i = FP52_LIMBS - 1; i >= 0; i--) {
        if (in[i] > FP52_MASK) {
            return 0;
        }
        mpz_mul_2exp(out, out, FP52_RADIX);
        mpz_add_ui(out, out, in[i]);
    }
    return 1;
}

static void
set_p(mpz_t p)
{
    mpz_set_ui(p, 0);
    for (int i = FP52_LIMBS - 1; i >= 0; i--) {
        mpz_mul_2exp(p, p, FP52_RADIX);
        mpz_add_ui(p, p, P52[i]);
    }
}

static void
set_factor_p_minus_delta(mpz_t out, const mpz_t p, unsigned long factor, const char *delta_hex)
{
    mpz_t delta;

    mpz_init(delta);
    mpz_mul_ui(out, p, factor);
    mpz_set_str(delta, delta_hex, 0);
    mpz_sub(out, out, delta);
    mpz_clear(delta);
}

static int
run_lazy_mul_case(const mpz_t a,
                  const mpz_t b,
                  const mpz_t p,
                  const mpz_t two_p,
                  const mpz_t inv_r,
                  const char *label,
                  int expect_lazy_ok,
                  int require_noncanonical)
{
    fp52_t a52, b52, lane52;
    fp52_t a_lanes[8], b_lanes[8];
    fp8_52 va, vb, vr;
    mpz_t expected, got, got_mod;
    int failures = 0;
    int saw_noncanonical = 0;

    if (!mpz_to_fp52(a52, a) || !mpz_to_fp52(b52, b)) {
        printf("[FAIL] %s input does not fit in 9x52-bit representation\n", label);
        return 1;
    }

    for (int lane = 0; lane < 8; lane++) {
        memcpy(a_lanes[lane], a52, sizeof(fp52_t));
        memcpy(b_lanes[lane], b52, sizeof(fp52_t));
    }

    fp8_pack_8elements(&va, a_lanes);
    fp8_pack_8elements(&vb, b_lanes);
    fp8_montgomery_mul(&vr, &va, &vb);

    mpz_inits(expected, got, got_mod, NULL);
    mpz_mul(expected, a, b);
    mpz_mul(expected, expected, inv_r);
    mpz_mod(expected, expected, p);

    for (int lane = 0; lane < 8; lane++) {
        get_channel_8x1w(lane52, &vr, lane);
        if (!fp52_to_mpz_checked(got, lane52)) {
            printf("[FAIL] %s lane %d has a limb above 52 bits\n", label, lane);
            failures++;
            continue;
        }

        mpz_mod(got_mod, got, p);
        int mod_ok = (mpz_cmp(got_mod, expected) == 0);
        int range_ok = (mpz_cmp(got, two_p) < 0);

        if (mpz_cmp(got, p) >= 0) {
            saw_noncanonical = 1;
        }

        if (expect_lazy_ok) {
            if (!mod_ok || !range_ok) {
                gmp_printf("[FAIL] %s lane %d expected lazy <2p and correct mod p, got %Zd\n",
                           label, lane, got);
                failures++;
            }
        } else if (mod_ok && range_ok) {
            gmp_printf("[FAIL] %s lane %d unexpectedly still satisfies lazy <2p, got %Zd\n",
                       label, lane, got);
            failures++;
        }
    }

    if (expect_lazy_ok && require_noncanonical && !saw_noncanonical) {
        printf("[FAIL] %s never produced a non-canonical lazy result in [p,2p)\n", label);
        failures++;
    }

    mpz_clears(expected, got, got_mod, NULL);
    return failures;
}

int
main(void)
{
    mpz_t p, two_p, r, r_minus_one, quotient, max_factor, inv_r;
    mpz_t a, b;
    int failures = 0;

    mpz_inits(p, two_p, r, r_minus_one, quotient, max_factor, inv_r, a, b, NULL);
    set_p(p);
    mpz_mul_2exp(two_p, p, 1);
    mpz_ui_pow_ui(r, 2, FP52_RADIX * FP52_LIMBS);
    mpz_sub_ui(r_minus_one, r, 1);
    mpz_fdiv_q(quotient, r_minus_one, p);
    mpz_sqrt(max_factor, quotient);

    if (mpz_cmp_ui(max_factor, LAZY_FACTOR_MAX_EXPECTED) != 0) {
        gmp_printf("[FAIL] expected lazy max factor %lu, computed %Zd\n",
                   LAZY_FACTOR_MAX_EXPECTED, max_factor);
        failures++;
    }

    if (mpz_invert(inv_r, r, p) == 0) {
        printf("[FAIL] R is not invertible modulo p\n");
        failures++;
        goto out;
    }

    mpz_set_ui(a, 0);
    mpz_set_ui(b, 0);
    failures += run_lazy_mul_case(a, b, p, two_p, inv_r, "0 * 0", 1, 0);

    set_factor_p_minus_delta(a, p, 1, "0x1");
    set_factor_p_minus_delta(b, p, 1, "0x1");
    failures += run_lazy_mul_case(a, b, p, two_p, inv_r, "(p-1)^2", 1, 0);

    set_factor_p_minus_delta(a, p, 65536, "0x12345");
    set_factor_p_minus_delta(b, p, 65536, "0x6789a");
    failures += run_lazy_mul_case(a, b, p, two_p, inv_r, "65536p window", 1, 0);

    set_factor_p_minus_delta(a, p, LAZY_FACTOR_MAX_EXPECTED, "0x1");
    set_factor_p_minus_delta(b, p, LAZY_FACTOR_MAX_EXPECTED, "0x1");
    failures += run_lazy_mul_case(a,
                                  b,
                                  p,
                                  two_p,
                                  inv_r,
                                  "max-factor boundary",
                                  1,
                                  1);

    set_factor_p_minus_delta(a, p, 1000000, "0x1");
    set_factor_p_minus_delta(b, p, 1000000, "0x1");
    failures += run_lazy_mul_case(a,
                                  b,
                                  p,
                                  two_p,
                                  inv_r,
                                  "1000000p outside witness",
                                  0,
                                  0);

out:
    if (failures != 0) {
        printf("fp8_mont_lazy_range failures: %d\n", failures);
    } else {
        gmp_printf("fp8_mont_lazy_range: max input factor %Zd keeps lazy output <2p\n",
                   max_factor);
    }

    mpz_clears(p, two_p, r, r_minus_one, quotient, max_factor, inv_r, a, b, NULL);
    return failures == 0 ? 0 : 1;
}
