#define main poke_encrypt_fixture_embedded_main
#include "poke-encrypt-fixture.c"
#undef main

#define main poke_encrypt_comparison_embedded_main
#include "poke-encrypt-comparison.c"
#undef main

int
main(void)
{
    const poke_encrypt_fixture_t *fixture = poke_encrypt_fixture_get();
    digit_t one_scalar[NWORDS_ORDER] = {1};

    ec_point_t plus_from_xadd = {0};
    ec_point_t plus_from_xdblmul = {0};

    int ea_c_is_one = fp2_is_one(&fixture->pk.EA.C);
    int p_on_curve = ec_is_on_curve(&fixture->pk.EA, &fixture->pk.PQ3.P);
    int q_on_curve = ec_is_on_curve(&fixture->pk.EA, &fixture->pk.PQ3.Q);
    int pmq_on_curve = ec_is_on_curve(&fixture->pk.EA, &fixture->pk.PQ3.PmQ);
    int p_nonzero = !ec_is_zero(&fixture->pk.PQ3.P);
    int q_nonzero = !ec_is_zero(&fixture->pk.PQ3.Q);
    int pmq_nonzero = !ec_is_zero(&fixture->pk.PQ3.PmQ);
    int p_ne_q = !ec_is_equal(&fixture->pk.PQ3.P, &fixture->pk.PQ3.Q);

    xADD(&plus_from_xadd,
         &fixture->pk.PQ3.P,
         &fixture->pk.PQ3.Q,
         &fixture->pk.PQ3.PmQ);
    xDBLMUL(&plus_from_xdblmul,
            &fixture->pk.PQ3.P,
            one_scalar,
            &fixture->pk.PQ3.Q,
            one_scalar,
            &fixture->pk.PQ3.PmQ,
            &fixture->pk.EA);

    int plus_xadd_on_curve = ec_is_on_curve(&fixture->pk.EA, &plus_from_xadd);
    int plus_xdblmul_on_curve = ec_is_on_curve(&fixture->pk.EA, &plus_from_xdblmul);
    int plus_methods_agree = poke_encrypt_projective_point_equal(&plus_from_xadd, &plus_from_xdblmul);

    int ea_domain_valid = ea_c_is_one && p_on_curve && q_on_curve && pmq_on_curve;
    int ea_diff_triple_valid = ea_domain_valid
        && p_nonzero
        && q_nonzero
        && pmq_nonzero
        && p_ne_q
        && plus_xadd_on_curve
        && plus_xdblmul_on_curve
        && plus_methods_agree;

    printf("EA_DOMAIN_STATUS=%s\n", ea_domain_valid ? "VALID" : "INVALID");
    printf("EA_DIFF_TRIPLE_STATUS=%s\n", ea_diff_triple_valid ? "VALID" : "INCONSISTENT");
    printf("EA_C_IS_ONE=%s\n", ea_c_is_one ? "YES" : "NO");
    printf("EA_P_ON_CURVE=%s\n", p_on_curve ? "YES" : "NO");
    printf("EA_Q_ON_CURVE=%s\n", q_on_curve ? "YES" : "NO");
    printf("EA_PMQ_ON_CURVE=%s\n", pmq_on_curve ? "YES" : "NO");
    printf("EA_P_NONZERO=%s\n", p_nonzero ? "YES" : "NO");
    printf("EA_Q_NONZERO=%s\n", q_nonzero ? "YES" : "NO");
    printf("EA_PMQ_NONZERO=%s\n", pmq_nonzero ? "YES" : "NO");
    printf("EA_P_NE_Q=%s\n", p_ne_q ? "YES" : "NO");
    printf("EA_PLUS_XADD_ON_CURVE=%s\n", plus_xadd_on_curve ? "YES" : "NO");
    printf("EA_PLUS_XDBLMUL_ON_CURVE=%s\n", plus_xdblmul_on_curve ? "YES" : "NO");
    printf("EA_PLUS_METHODS_AGREE=%s\n", plus_methods_agree ? "YES" : "NO");

    return (ea_domain_valid && ea_diff_triple_valid) ? 0 : 1;
}
