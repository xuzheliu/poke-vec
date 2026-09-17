#include <fp.h>
#include <stdio.h>
#include <gmp.h>
#include <string.h>

#ifdef POKE_TEST_EXP_CHAIN
#include "fp_exp_chain.h"
void poke_fp_exp3div4(fp_t *out, const fp_t *a);
#endif

/* Linker wrappers count actual C-level field calls, without changing the
 * production implementation. Wrong chains fail the independent GMP oracle;
 * reverting to full-width binary powering fails the arithmetic budget. */
static unsigned long squares, multiplications;
void __real_fp_sqr(fp_t *out, const fp_t *a);
void __real_fp_mul(fp_t *out, const fp_t *a, const fp_t *b);

void
__wrap_fp_sqr(fp_t *out, const fp_t *a)
{
    squares++;
    __real_fp_sqr(out, a);
}

void
__wrap_fp_mul(fp_t *out, const fp_t *a, const fp_t *b)
{
    multiplications++;
    __real_fp_mul(out, a, b);
}

static void
put(fp_t *out, const mpz_t a)
{
    size_t count;
    memset(out, 0, sizeof(*out));
    mpz_export(*out, &count, -1, sizeof(digit_t), 0, 0, a);
}

static int
same(const char *operation, const fp_t *out, const mpz_t want, const mpz_t p, unsigned int i)
{
    mpz_t got;
    mpz_init(got);
    mpz_import(got, NWORDS_FIELD, -1, sizeof(digit_t), 0, 0, *out);
    int ok = mpz_cmp(got, want) == 0 && mpz_cmp(got, p) < 0;
    if (!ok)
        gmp_fprintf(stderr, "%s case %u: got %Zx, want %Zx\n", operation, i, got, want);
    mpz_clear(got);
    return ok;
}

int
main(void)
{
    mpz_t p, a, r, exponent, want, temp;
    gmp_randstate_t rng;
    fp_t x, saved, result;
    mpz_inits(p, a, r, exponent, want, temp, NULL);
    if (mpz_set_str(p, TEST_PRIME, 0))
        return 1;
    mpz_set_ui(r, 1);
    mpz_mul_2exp(r, r, 64 * NWORDS_FIELD);
    mpz_sub_ui(exponent, p, 3);
    mpz_fdiv_q_2exp(exponent, exponent, 2);
    gmp_randinit_mt(rng);
    gmp_randseed_ui(rng, 0x45585043);

    for (unsigned int i = 0; i < 256; i++) {
        mpz_urandomm(a, rng, p);
        if (i < 4) {
            if (i < 2) mpz_set_ui(a, i);
            else mpz_sub_ui(a, p, i - 1);
        } else if (i < 68) {
            mpz_set_ui(a, 1);
            mpz_mul_2exp(a, a, (i - 4) * 64 % mpz_sizeinbase(p, 2));
            mpz_sub_ui(a, a, 1);
            mpz_mod(a, a, p);
        }
        mpz_mul(temp, a, r);
        mpz_mod(temp, temp, p);
        put(&x, temp);
        memcpy(saved, x, sizeof(x));

#ifdef POKE_TEST_EXP_CHAIN
        mpz_powm(want, a, exponent, p);
        mpz_mul(want, want, r);
        mpz_mod(want, want, p);
        squares = multiplications = 0;
        poke_fp_exp3div4(&result, &x);
        if (!same("fixed exponent", &result, want, p, i) || memcmp(x, saved, sizeof(x)))
            return 1;
        if (squares != POKE_EXP_SQUARES || multiplications != POKE_EXP_MULTIPLIES) {
            fprintf(stderr, "fixed exponent count: %lu S + %lu M\n", squares, multiplications);
            return 1;
        }
        poke_fp_exp3div4(&saved, &saved);
        if (!same("fixed exponent alias", &saved, want, p, i))
            return 1;
#endif

        memcpy(saved, x, sizeof(x));
        squares = multiplications = 0;
        fp_inv(&saved);
        if (!mpz_invert(want, a, p)) mpz_set_ui(want, 0);
        mpz_mul(want, want, r);
        mpz_mod(want, want, p);
        if (!same("inverse", &saved, want, p, i))
            return 1;
        if (squares > mpz_sizeinbase(p, 2) + 2 || multiplications > mpz_sizeinbase(p, 2) / 3) {
            fprintf(stderr, "inverse arithmetic budget exceeded: %lu S + %lu M\n", squares, multiplications);
            return 1;
        }
#ifdef POKE_TEST_EXP_CHAIN
        if (squares != POKE_EXP_SQUARES + 2 || multiplications != POKE_EXP_MULTIPLIES + 1)
            return 1;
#endif

        uint32_t quadratic = fp_is_square(&x);
        if (quadratic != (mpz_legendre(a, p) == 1 ? UINT32_MAX : 0)) {
            fprintf(stderr, "quadratic character case %u\n", i);
            return 1;
        }
        fp_sqr(&saved, &x);
        fp_sqrt(&saved);
        fp_sqr(&result, &saved);
        mpz_mul(want, a, a);
        mpz_mul(want, want, r);
        mpz_mod(want, want, p);
        if (!same("square root squared", &result, want, p, i))
            return 1;
        fp_frommont(&result, &saved);
        if (result[0] & 1) {
            fprintf(stderr, "square root sign case %u\n", i);
            return 1;
        }
    }
    puts("GMP exponent oracle: 256 cases, aliases, inverse, quadratic character, square root and budgets passed");
    gmp_randclear(rng);
    mpz_clears(p, a, r, exponent, want, temp, NULL);
    return 0;
}
