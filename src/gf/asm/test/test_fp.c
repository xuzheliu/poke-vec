#include <fp2.h>
#include <gmp.h>
#include <stdio.h>
#include <string.h>

/* Independent integer oracle: catches lost carries, wrong Montgomery scale,
 * noncanonical output and writes that destroy an aliased input. */
static mpz_t prime, rinv, want, got;
static unsigned int case_id;
extern int test_abi(void (*fn)(void), void *out, const void *a, const void *b);

static void
put(fp_t *out, const mpz_t x)
{
    size_t count;
    memset(out, 0, sizeof(*out));
    mpz_export(*out, &count, -1, sizeof(digit_t), 0, 0, x);
}

static int
check(const char *name, const fp_t *out, const mpz_t expected)
{
    mpz_import(got, NWORDS_FIELD, -1, sizeof(digit_t), 0, 0, *out);
    if (mpz_cmp(got, expected) == 0 && mpz_cmp(got, prime) < 0)
        return 1;
    gmp_fprintf(stderr, "%s case %u: got %Zx, expected %Zx\n",
                name, case_id, got, expected);
    return 0;
}

#define CHECK(name, value, expected) \
    do { if (!check(name, value, expected)) return 1; } while (0)

int
main(void)
{
    mpz_t a, b, c, d, real, imag, r, temp;
    fp_t x, y, out, saved;
    fp2_t u, v, product, square, alias;
    gmp_randstate_t rng;
    mpz_inits(prime, rinv, want, got, a, b, c, d, real, imag, r, temp, NULL);
    if (mpz_set_str(prime, TEST_PRIME, 0) != 0)
        return 1;
    mpz_set_ui(r, 1);
    mpz_mul_2exp(r, r, 64 * NWORDS_FIELD);
    if (!mpz_invert(rinv, r, prime))
        return 1;
    gmp_randinit_mt(rng);
    gmp_randseed_ui(rng, 0x504f4b45);

    for (case_id = 0; case_id < 2048; case_id++) {
        mpz_urandomm(a, rng, prime);
        mpz_urandomm(b, rng, prime);
        mpz_urandomm(c, rng, prime);
        mpz_urandomm(d, rng, prime);
        if (case_id < 16) {
            unsigned int i = case_id / 4, j = case_id % 4;
            if (i < 2) mpz_set_ui(a, i);
            else mpz_sub_ui(a, prime, i - 1);
            if (j < 2) mpz_set_ui(b, j);
            else mpz_sub_ui(b, prime, j - 1);
            mpz_set(c, b);
            mpz_set(d, a);
        } else if (case_id < 16 + 64 * NWORDS_FIELD) {
            /* Carry and borrow boundaries at every bit, including limb edges. */
            mpz_set_ui(a, 1);
            mpz_mul_2exp(a, a, case_id - 16);
            mpz_sub_ui(a, a, 1);
            mpz_mod(a, a, prime);
            mpz_sub_ui(b, prime, 1);
            mpz_set(c, a);
            mpz_set(d, b);
        }
        put(&x, a);
        put(&y, b);

        mpz_add(want, a, b); mpz_mod(want, want, prime);
        fp_add(&out, &x, &y); CHECK("add", &out, want);
        memcpy(saved, x, sizeof(x));
        fp_add(&saved, &saved, &y); CHECK("add alias", &saved, want);
        mpz_sub(want, a, b); mpz_mod(want, want, prime);
        fp_sub(&out, &x, &y); CHECK("sub", &out, want);
        memcpy(saved, y, sizeof(y));
        fp_sub(&saved, &x, &saved); CHECK("sub alias", &saved, want);
        mpz_neg(want, a); mpz_mod(want, want, prime);
        fp_neg(&out, &x); CHECK("neg", &out, want);
        memcpy(saved, x, sizeof(x));
        fp_neg(&saved, &saved); CHECK("neg alias", &saved, want);
        mpz_set(want, a);
        if (mpz_odd_p(want)) mpz_add(want, want, prime);
        mpz_fdiv_q_2exp(want, want, 1);
        fp_half(&out, &x); CHECK("half", &out, want);
        memcpy(saved, x, sizeof(x));
        fp_half(&saved, &saved); CHECK("half alias", &saved, want);

        mpz_mul(want, a, b); mpz_mul(want, want, rinv); mpz_mod(want, want, prime);
        fp_mul(&out, &x, &y); CHECK("mul", &out, want);
        memcpy(saved, x, sizeof(x));
        fp_mul(&saved, &saved, &y); CHECK("mul alias a", &saved, want);
        memcpy(saved, y, sizeof(y));
        fp_mul(&saved, &x, &saved); CHECK("mul alias b", &saved, want);
        mpz_mul(want, a, a); mpz_mul(want, want, rinv); mpz_mod(want, want, prime);
        fp_sqr(&out, &x); CHECK("sqr", &out, want);
        memcpy(saved, x, sizeof(x));
        fp_sqr(&saved, &saved); CHECK("sqr alias", &saved, want);

        memcpy(u.re, x, sizeof(x)); memcpy(u.im, y, sizeof(y));
        put(&v.re, c); put(&v.im, d);
        mpz_mul(real, a, c); mpz_submul(real, b, d);
        mpz_mul(real, real, rinv); mpz_mod(real, real, prime);
        mpz_mul(imag, a, d); mpz_addmul(imag, b, c);
        mpz_mul(imag, imag, rinv); mpz_mod(imag, imag, prime);
        fp2_mul(&product, &u, &v);
        CHECK("fp2 mul re", &product.re, real); CHECK("fp2 mul im", &product.im, imag);
        alias = u; fp2_mul(&alias, &alias, &v);
        CHECK("fp2 alias a re", &alias.re, real); CHECK("fp2 alias a im", &alias.im, imag);
        alias = v; fp2_mul(&alias, &u, &alias);
        CHECK("fp2 alias b re", &alias.re, real); CHECK("fp2 alias b im", &alias.im, imag);

        mpz_mul(real, a, a); mpz_submul(real, b, b);
        mpz_mul(real, real, rinv); mpz_mod(real, real, prime);
        mpz_mul(imag, a, b); mpz_mul_2exp(imag, imag, 1);
        mpz_mul(imag, imag, rinv); mpz_mod(imag, imag, prime);
        fp2_sqr(&square, &u);
        CHECK("fp2 sqr re", &square.re, real); CHECK("fp2 sqr im", &square.im, imag);
        alias = u; fp2_sqr(&alias, &alias);
        CHECK("fp2 sqr alias re", &alias.re, real); CHECK("fp2 sqr alias im", &alias.im, imag);
        alias = u; fp2_mul(&alias, &alias, &alias);
        CHECK("fp2 all aliases re", &alias.re, real); CHECK("fp2 all aliases im", &alias.im, imag);

        /* Conversion also receives full-width words from the existing decoder. */
        mpz_urandomb(temp, rng, 64 * NWORDS_FIELD);
        if (case_id == 0) mpz_sub_ui(temp, r, 1);
        if (case_id == 1) mpz_set(temp, prime);
        put(&saved, temp);
        mpz_mul(want, temp, rinv); mpz_mod(want, want, prime);
        fp_frommont(&out, &saved); CHECK("frommont full width", &out, want);
        fp_frommont(&saved, &saved); CHECK("frommont full width alias", &saved, want);
        put(&saved, temp);
        mpz_mul(want, temp, r); mpz_mod(want, want, prime);
        fp_tomont(&saved, &saved); CHECK("tomont", &saved, want);
        mpz_mod(want, temp, prime);
        fp_frommont(&saved, &saved); CHECK("frommont", &saved, want);

        /* Include random inputs after the initial limb-boundary fixtures. */
        if (case_id < 32 || case_id % 64 == 0) {
            fp_tomont(&saved, &x);
            fp_inv(&saved);
            if (!mpz_invert(want, a, prime)) mpz_set_ui(want, 0);
            mpz_mul(want, want, r); mpz_mod(want, want, prime);
            CHECK("inv", &saved, want);
            fp_tomont(&saved, &x);
            fp_sqr(&saved, &saved); fp_sqrt(&saved); fp_sqr(&saved, &saved);
            mpz_mul(want, a, a); mpz_mul(want, want, r); mpz_mod(want, want, prime);
            CHECK("sqrt square", &saved, want);
            fp_tomont(&saved, &x);
            /* The public predicate reports nonzero quadratic residues. */
            if ((fp_is_square(&saved) != 0) != (mpz_legendre(a, prime) == 1)) {
                fprintf(stderr, "square predicate mismatch in case %u\n", case_id);
                return 1;
            }
        }
    }
    fp_mont_setone(&out); mpz_mod(want, r, prime); CHECK("one", &out, want);
    CHECK("ONE constant", (const fp_t *)&ONE, want);
    void (*functions[])(void) = {
        (void (*)(void))fp_add, (void (*)(void))fp_sub,
        (void (*)(void))fp_neg, (void (*)(void))fp_half,
        (void (*)(void))fp_mul, (void (*)(void))fp_sqr,
        (void (*)(void))fp_tomont, (void (*)(void))fp_frommont,
        (void (*)(void))fp_mont_setone,
        (void (*)(void))fp2_mul, (void (*)(void))fp2_sqr
    };
    for (unsigned int i = 0; i < sizeof(functions) / sizeof(functions[0]); i++) {
        digit_t guarded[2*NWORDS_FIELD + 2];
        size_t words = i < 9 ? NWORDS_FIELD : 2*NWORDS_FIELD;
        memset(guarded, 0xa5, sizeof(guarded));
        if (!test_abi(functions[i], guarded + 1, &u, &v)) {
            fprintf(stderr, "callee-saved register corruption in function %u\n", i);
            return 1;
        }
        if (guarded[0] != UINT64_C(0xa5a5a5a5a5a5a5a5) ||
            guarded[words + 1] != UINT64_C(0xa5a5a5a5a5a5a5a5)) {
            fprintf(stderr, "output boundary overwritten in function %u\n", i);
            return 1;
        }
    }
    printf("GMP field oracle: %u cases, canonical outputs and aliases passed\n", case_id);
    gmp_randclear(rng);
    mpz_clears(prime, rinv, want, got, a, b, c, d, real, imag, r, temp, NULL);
    return 0;
}
