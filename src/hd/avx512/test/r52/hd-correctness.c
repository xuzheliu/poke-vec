#include "hd-test.h"

static unsigned chain_cases = CHAIN_FULL_FIXTURE_CASES;

static int
check_xz(void)
{
    ec_point_t zero = {0}, finite = {0}, multiple, infinity = {0};
    fp2_set_one(&finite.x); fp2_set_one(&finite.z);
    fp2_set_one(&infinity.x);
    fp2_add(&multiple.x, &finite.x, &finite.x);
    fp2_add(&multiple.z, &finite.z, &finite.z);
    if (xz_equal(&zero, &finite) || xz_equal(&finite, &zero) ||
        xz_equal(&zero, &infinity) || xz_equal(&zero, &zero) ||
        xz_equal(&infinity, &finite) || !xz_equal(&finite, &multiple) ||
        !xz_equal(&infinity, &infinity)) {
        fprintf(stderr, "invalid XZ comparison\n");
        return 0;
    }
    return 1;
}

static int
check_fp8_51_lt2p(const char *label, const fp8_t *a)
{
    if (!fp8_is_lt2p(a)) {
        printf("%s is not reduced below 2p\n", label);
        return 0;
    }
    return 1;
}

static void
unpack_montgomery_2x(theta_couple_point_t P[2], const vfp2_t *in)
{
    const int ch[2][4] = { { 7, 6, 5, 4 }, { 3, 2, 1, 0 } };
    fp2_vec_t p[2][4];

    for (int point = 0; point < 2; point++) {
        for (int coord = 0; coord < 4; coord++) {
            get_channel_8x1w(p[point][coord].re, &in->re, ch[point][coord]);
            get_channel_8x1w(p[point][coord].im, &in->im, ch[point][coord]);
        }
        fp2_from51(&P[point].P1.x, &p[point][0]);
        fp2_from51(&P[point].P1.z, &p[point][1]);
        fp2_from51(&P[point].P2.x, &p[point][2]);
        fp2_from51(&P[point].P2.z, &p[point][3]);
    }
}

static int
compare_theta(const char *name, const theta_point_t *got, const theta_point_t *want, int n)
{
    for (int i = 0; i < n; i++) {
        for (int c = 0; c < 4; c++) {
            if (!fp2_is_equal(theta_coord_const(&got[i], c), theta_coord_const(&want[i], c))) {
                printf("%s mismatch point=%d coord=%d\n", name, i, c);
                return 0;
            }
        }
    }
    return 1;
}

static int
generic_policy_check(void)
{
    theta_point_t P[HP_EVAL_POINTS], I[HP_EVAL_POINTS], ref[HP_EVAL_POINTS], got[HP_EVAL_POINTS];
    theta_point_t I_pair[2];
    theta_point_2x51_t slots[HP_EVAL_POINTS / 2], I2;
    theta_isogeny_t phi;

    memset(&phi, 0, sizeof(phi));
    phi.bool1 = 0;
#if HD_RADIX52
    phi.bool2 = 1;
    for (int p = 0; p < HP_EVAL_POINTS; p++) {
        for (int c = 0; c < 4; c++) {
            {
        fp_set_small(&(theta_coord(&P[p], c))->re, ((digit_t)(101 + 19 * p + 3 * c)));
            fp_set_small(&(theta_coord(&P[p], c))->im, ((digit_t)(113 + 23 * p + 5 * c)));
    }
            {
        fp_set_small(&(theta_coord(&I[p], c))->re, ((digit_t)(211 + 7 * c)));
            fp_set_small(&(theta_coord(&I[p], c))->im, ((digit_t)(227 + 11 * c)));
    }
        }
        phi.precomputation = I[p];
        theta_isogeny_eval(&ref[p], &phi, &P[p]);
    }
    I_pair[0] = I[0];
    I_pair[1] = I[0];
    pack_2x(&I2, I_pair);

    for (int point_count = 1; point_count <= HP_EVAL_POINTS; point_count++) {
        const int slot_count = (point_count + 1) / 2;

        for (int slot = 0; slot < slot_count; slot++) {
            pack_2x(&slots[slot], &P[2 * slot]);
        }
        generic_eval_hp(slots, (size_t)point_count, &I2);
        for (int slot = 0; slot < slot_count; slot++) {
            unpack_2x(&got[2 * slot], &slots[slot]);
        }
        for (int point = 0; point < point_count; point++) {
            for (int coord = 0; coord < 4; coord++) {
                if (!fp2_is_equal(theta_coord_const(&got[point], coord),
                                  theta_coord_const(&ref[point], coord))) {
                    printf("generic_eval_hp mismatch point_count=%d point=%d coord=%d\n",
                           point_count,
                           point,
                           coord);
                    return 0;
                }
            }
        }
    }
#else
#if POKE_TEST_LEVEL == 5
    // Exercise both codomain conventions and both accepted I ranges and the protocol I<2p entry.
#else
    // Include multiple 8x batches, every tail, and the terminal no-H frame.
#endif
    for (int final_h = 0; final_h <= 1; final_h++) {
        phi.bool2 = final_h;
        for (int p = 0; p < HP_EVAL_POINTS; p++) {
            for (int c = 0; c < 4; c++) {
                {
        fp_set_small(&(theta_coord(&P[p], c))->re, ((digit_t)(101 + 19 * p + 3 * c)));
            fp_set_small(&(theta_coord(&P[p], c))->im, ((digit_t)(113 + 23 * p + 5 * c)));
    }
                {
        fp_set_small(&(theta_coord(&I[p], c))->re, ((digit_t)(211 + 7 * c)));
            fp_set_small(&(theta_coord(&I[p], c))->im, ((digit_t)(227 + 11 * c)));
    }
            }
            phi.precomputation = I[p];
            theta_isogeny_eval(&ref[p], &phi, &P[p]);
        }
        I_pair[0] = I[0];
        I_pair[1] = I[0];
#if POKE_TEST_LEVEL == 5
        for (int lifted = 0; lifted <= 2; lifted++) {
            pack_2x(&I2, I_pair);
            if (lifted == 1) {
                fp8_t four_p;
                uint64_t carry = 0;
                for (int limb = 0; limb < FP51_LIMBS; limb++) {
                    uint64_t word = 4 * P51[limb] + carry;
                    four_p.limb[limb] = VSET1(word & FP51_MASK);
                    carry = word >> 51;
                }
                // Same field elements, represented in [4p, 6p), before batch preparation.
                mp_add8x1w(&I2.c.re, &I2.c.re, &four_p);
                mp_add8x1w(&I2.c.im, &I2.c.im, &four_p);
            }

            for (int point_count = 1; point_count <= HP_EVAL_POINTS; point_count++) {
                const int slot_count = (point_count + 1) / 2;

                for (int slot = 0; slot < slot_count; slot++) {
                    pack_2x(&slots[slot], &P[2 * slot]);
                }
                if (lifted == 2) {
                    if (final_h) {
                        generic_eval_hp_2p(slots, (size_t)point_count, &I2);
                    } else {
                        generic_eval_hp_no_h_2p(slots, (size_t)point_count, &I2);
                    }
                } else if (final_h) {
                    generic_eval_hp(slots, (size_t)point_count, &I2);
                } else {
                    generic_eval_hp_no_h(slots, (size_t)point_count, &I2);
                }
                for (int slot = 0; slot < slot_count; slot++) {
                    unpack_2x(&got[2 * slot], &slots[slot]);
                }
                for (int point = 0; point < point_count; point++) {
                    for (int coord = 0; coord < 4; coord++) {
                        if (!fp2_is_equal(theta_coord_const(&got[point], coord),
                                          theta_coord_const(&ref[point], coord))) {
                            printf("generic_eval_hp mismatch point_count=%d point=%d coord=%d\n",
                                   point_count,
                                   point,
                                   coord);
                            return 0;
                        }
#else
        pack_2x(&I2, I_pair);

        for (int point_count = 1; point_count <= HP_EVAL_POINTS; point_count++) {
            const int slot_count = (point_count + 1) / 2;

            for (int slot = 0; slot < slot_count; slot++) {
                pack_2x(&slots[slot], &P[2 * slot]);
            }
            if (final_h) generic_eval_hp(slots, (size_t)point_count, &I2);
            else generic_eval_hp_no_h(slots, (size_t)point_count, &I2);
            for (int slot = 0; slot < slot_count; slot++) {
                unpack_2x(&got[2 * slot], &slots[slot]);
            }
            for (int point = 0; point < point_count; point++) {
                for (int coord = 0; coord < 4; coord++) {
                    if (!fp2_is_equal(theta_coord_const(&got[point], coord),
                                      theta_coord_const(&ref[point], coord))) {
                        printf("generic_eval_hp mismatch point_count=%d point=%d coord=%d\n",
                               point_count,
                               point,
                               coord);
                        return 0;
#endif
                    }
                }
            }
        }
    }
#endif
    return 1;
}

static int
theta_product_check(const theta_point_t *A)
{
    fp8_t A4, out4, p4;
    theta_point_t got, want;

    theta_to_product_scalar(&want, A);
    for (int i = 0; i < FP51_LIMBS; i++) {
        p4.limb[i] = VSET1(P51[i]);
    }
#if HD_RADIX52
    for (int lift = 0; lift < 8; lift++) {
        pack_1x4(&A4, A);
        for (int j = 0; j < lift; j++) {
            mp_add8x1w(&A4, &A4, &p4);
        }
        for (int alias = 0; alias < 2; alias++) {
            if (alias) {
                out4 = A4;
                theta_to_product_1x4x2x1w(&out4, &out4);
            } else {
                theta_to_product_1x4x2x1w(&out4, &A4);
            }
            if (!fp8_is_lt2p(&out4)) {
                printf("theta_to_product output >=2p lift=%d alias=%d\n", lift, alias);
                return 0;
            }
            for (int i = 0; i < FP51_LIMBS; i++) {
                uint64_t words[8];
                memcpy(words, &out4.limb[i], sizeof(words));
                for (int lane = 0; lane < 8; lane++) {
                    if ((words[lane] & ~FP51_MASK) != 0) {
                        printf("theta_to_product uncarried output limb=%d lane=%d\n", i, lane);
                        return 0;
                    }
                }
            }
            unpack_1x4(&got, &out4);
            for (int c = 0; c < 4; c++) {
                if (!fp2_is_equal(theta_coord_const(&got, c), theta_coord_const(&want, c))) {
                    printf("theta_to_product mismatch coord=%d lift=%d alias=%d\n", c, lift, alias);
                    return 0;
                }
            }
        }
    }
#else
#if POKE_TEST_LEVEL == 5
    for (int lift = 0; lift < 4; lift++) {
#else
    for (int lift = 0; lift < 8; lift++) {
#endif
        pack_1x4(&A4, A);
        for (int j = 0; j < lift; j++) {
            mp_add8x1w(&A4, &A4, &p4);
        }
        for (int alias = 0; alias < 2; alias++) {
            if (alias) {
                out4 = A4;
                theta_to_product_1x4x2x1w(&out4, &out4);
            } else {
                theta_to_product_1x4x2x1w(&out4, &A4);
            }
            if (!fp8_is_lt2p(&out4)) {
                printf("theta_to_product output >=2p lift=%d alias=%d\n", lift, alias);
                return 0;
            }
            for (int i = 0; i < FP51_LIMBS; i++) {
                uint64_t words[8];
                memcpy(words, &out4.limb[i], sizeof(words));
                for (int lane = 0; lane < 8; lane++) {
                    if ((words[lane] & ~FP51_MASK) != 0) {
                        printf("theta_to_product uncarried output limb=%d lane=%d\n", i, lane);
                        return 0;
                    }
                }
            }
            unpack_1x4(&got, &out4);
            for (int c = 0; c < 4; c++) {
                if (!fp2_is_equal(theta_coord_const(&got, c), theta_coord_const(&want, c))) {
                    printf("theta_to_product mismatch coord=%d lift=%d alias=%d\n", c, lift, alias);
                    return 0;
                }
            }
        }
    }
#endif
    return 1;
}

#if HD_RADIX52
static int
chain_writeback_check51(const theta_point_t P[EVAL_POINTS],
                                       const theta_point_t *A)
{
    theta_point_2x51_t slots[3], A2[3];
    vfp2_t got_mont[HD_OPT_CHAIN_FIXED_SLOTS];
    theta_couple_point_t got_points[EVAL_POINTS], want_points[EVAL_POINTS];
    ec_point_51t got_curve51[2], got_point1_51[EVAL_POINTS], got_point2_51[EVAL_POINTS];
    theta_point_t product_curve_want;
    theta_structure_t A_structure;
    fp8_t A4, product_curve51;
    theta_point_t A_pair[2];

    memset(&A_structure, 0, sizeof(A_structure));
    A_structure.null_point = *A;
    A_pair[0] = *A;
    A_pair[1] = *A;
    for (int batch = 0; batch < 3; batch++) {
        pack_2x(&slots[batch], &P[2 * batch]);
        pack_2x(&A2[batch], A_pair);
        theta_product_point_to_montgomery_2x(&got_mont[batch], &slots[batch], &A2[batch]);
    }
    pack_1x4(&A4, A);
    theta_to_product_1x4x2x1w(&product_curve51, &A4);

    theta_chain_writeback_ec_point_51(got_curve51,
                                      got_point1_51,
                                      got_point2_51,
                                      &product_curve51,
                                      got_mont);

    theta_to_product_scalar(&product_curve_want, A);
    if (!compare_product_curve51("theta_chain_writeback_ec_point_52", got_curve51, &product_curve_want)) {
        return 0;
    }

    for (int point = 0; point < 6; point++) {
        montgomery51_to_couple(&got_points[point], &got_point1_51[point], &got_point2_51[point]);
        theta_point_to_montgomery_point(&want_points[point], &P[point], &A_structure);
    }
    return compare_montgomery_products("theta_chain_writeback_ec_point_52", got_points, want_points, 6);
}
#else
static int
chain_writeback_check51(const theta_point_t P[EVAL_POINTS],
                                       const theta_point_t *A)
{
    theta_point_2x51_t slots[3], A2[3];
    vfp2_t got_mont[HD_OPT_CHAIN_FIXED_SLOTS];
    theta_couple_point_t got_points[EVAL_POINTS], want_points[EVAL_POINTS];
    ec_point_51t got_curve51[2], got_point1_51[EVAL_POINTS], got_point2_51[EVAL_POINTS];
    theta_point_t product_curve_want;
    theta_structure_t A_structure;
    fp8_t A4, product_curve51;
    theta_point_t A_pair[2];

    memset(&A_structure, 0, sizeof(A_structure));
    A_structure.null_point = *A;
    A_pair[0] = *A;
    A_pair[1] = *A;
    for (int batch = 0; batch < 3; batch++) {
        pack_2x(&slots[batch], &P[2 * batch]);
        pack_2x(&A2[batch], A_pair);
        theta_product_point_to_montgomery_2x(&got_mont[batch], &slots[batch], &A2[batch]);
#if POKE_TEST_LEVEL == 5
        /* Matrix rows stay <8p; only the shared frame is contracted to <2p. */
        fp8_t prime;
        for (int limb = 0; limb < FP51_LIMBS; limb++) {
            prime.limb[limb] = VSET1(P51[limb]);
        }
        theta_point_2x51_t wide = slots[batch], frame = A2[batch];
        fp_condsub_8x1w(&wide.c.re, &wide.c.re, P51);
        fp_condsub_8x1w(&wide.c.im, &wide.c.im, P51);
        fp_condsub_8x1w(&frame.c.re, &frame.c.re, P51);
        fp_condsub_8x1w(&frame.c.im, &frame.c.im, P51);
        mp_add8x1w(&frame.c.re, &frame.c.re, &prime);
        mp_add8x1w(&frame.c.im, &frame.c.im, &prime);
        for (int lift = 0; lift < 8; lift++) {
            if (lift) {
                mp_add8x1w(&wide.c.re, &wide.c.re, &prime);
                mp_add8x1w(&wide.c.im, &wide.c.im, &prime);
            }
            for (int alias = 0; alias < 3; alias++) {
                theta_point_2x51_t point_copy = wide, frame_copy = frame;
                vfp2_t result;
                if (alias == 1) {
                    theta_product_point_to_montgomery_2x(&point_copy.c, &point_copy, &frame_copy);
                    result = point_copy.c;
                } else if (alias == 2) {
                    theta_product_point_to_montgomery_2x(&frame_copy.c, &point_copy, &frame_copy);
                    result = frame_copy.c;
                } else {
                    theta_product_point_to_montgomery_2x(&result, &point_copy, &frame_copy);
                }
                if (!fp8_is_lt2p(&result.re) || !fp8_is_lt2p(&result.im)) {
                    printf("matrix writeback output >=2p lift=%d alias=%d\n", lift, alias);
                    return 0;
                }
                for (int limb = 0; limb < FP51_LIMBS; limb++) {
                    uint64_t re[8], im[8];
                    memcpy(re, &result.re.limb[limb], sizeof(re));
                    memcpy(im, &result.im.limb[limb], sizeof(im));
                    for (int lane = 0; lane < 8; lane++) {
                        if (((re[lane] | im[lane]) & ~FP51_MASK) != 0) {
                            printf("matrix writeback uncarried lift=%d alias=%d\n", lift, alias);
                            return 0;
                        }
                    }
                }
                theta_couple_point_t got_pair[EVAL_POINTS], want_pair[EVAL_POINTS];
                unpack_montgomery_2x(got_pair, &result);
                for (int point = 0; point < 2; point++) {
                    theta_point_to_montgomery_point(&want_pair[point], &P[2 * batch + point], &A_structure);
                }
                if (!compare_montgomery_products("matrix writeback 8x2", got_pair, want_pair, 2)) {
                    return 0;
                }
            }
        }
#endif
    }
    pack_1x4(&A4, A);
    theta_to_product_1x4x2x1w(&product_curve51, &A4);

    chain_writeback_ec_point_51(got_curve51,
                                      got_point1_51,
                                      got_point2_51,
                                      &product_curve51,
                                      got_mont);

    theta_to_product_scalar(&product_curve_want, A);
    if (!compare_product_curve51("chain_writeback_ec_point_51", got_curve51, &product_curve_want)) {
        return 0;
    }

    for (int point = 0; point < 6; point++) {
        montgomery51_to_couple(&got_points[point], &got_point1_51[point], &got_point2_51[point]);
        theta_point_to_montgomery_point(&want_points[point], &P[point], &A_structure);
    }
    return compare_montgomery_products("chain_writeback_ec_point_51", got_points, want_points, 6);
}
#endif

static int
chain_strategy_check(const chain_fixture_t *fixture,
                                        const int *strategy,
                                        const char *label)
{
    theta_chain_t ref_chain;
    theta_couple_point_t got[CHAIN_EVAL_POINTS], want[CHAIN_EVAL_POINTS];
    vfp2_t got_mont[HD_OPT_CHAIN_FIXED_SLOTS];
    ec_point_51t got_curve51[2], got_point1_51[CHAIN_EVAL_POINTS], got_point2_51[CHAIN_EVAL_POINTS];
    fp8_t product_curve51;
    int ok;

    if (!run_ref_chain(&ref_chain, fixture)) {
        printf("reference theta_chain_comput_strategy failed\n");
        return 0;
    }
    eval_ref_chain(want, &ref_chain, fixture);

    ok = theta_chain_compute1x(got_mont,
                               &product_curve51,
                               &fixture->kernel_X,
                               &fixture->kernel_Z,
                               &fixture->A24,
                               &fixture->C24,
                               &fixture->A_lift,
                               &fixture->xP,
                               &fixture->yP,
                               fixture->eval51,
                               POWER_OF_2 - 2,
                               strategy);
    if (!ok) {
        printf("%s returned failure\n", label);
        {
        free((&ref_chain)->steps);
            (&ref_chain)->steps = NULL;
    }
        return 0;
    }

#if HD_RADIX52
    theta_chain_writeback_ec_point_51(got_curve51,
                                      got_point1_51,
                                      got_point2_51,
                                      &product_curve51,
                                      got_mont);
#else
    chain_writeback_ec_point_51(got_curve51,
                                      got_point1_51,
                                      got_point2_51,
                                      &product_curve51,
                                      got_mont);
#endif
    if (!product_curve51_check(label,
                                          got_curve51,
                                          &ref_chain.codomain)) {
        {
        free((&ref_chain)->steps);
            (&ref_chain)->steps = NULL;
    }
        return 0;
    }

    for (int point = 0; point < CHAIN_EVAL_POINTS; point++) {
        montgomery51_to_couple(&got[point], &got_point1_51[point], &got_point2_51[point]);
    }
    ok = compare_montgomery_products(label,
                                     got,
                                     want,
                                     CHAIN_EVAL_POINTS);
    {
        free((&ref_chain)->steps);
            (&ref_chain)->steps = NULL;
    }
    return ok;
}

static int
chain_fixture_check(const chain_fixture_t *fixture)
{
    return chain_strategy_check(fixture,
                                                  strategies[2],
                                                  "theta_chain_compute1x strategies[2] full fixture") &&
           chain_strategy_check(fixture,
                                                  stragey22,
                                                  "theta_chain_compute1x stragey22 full fixture");
}

#if ((!HD_RADIX52) && (defined(HD_DEBUG_CONTRACT_TEST)) && (!defined(NDEBUG)))
static int
chain_debug_check(const chain_fixture_t *fixture)
{
    const char *stage[] = { "", "gluing-order", "generic-isotropic", "early-splitting" };
    int ok = 1;

    for (int fault = 1; fault <= 3; fault++) {
        int pipefd[2], status;
        if (pipe(pipefd) != 0) {
            return 0;
        }
        fflush(NULL);
        pid_t child = fork();
        if (child == 0) {
            const struct rlimit no_core = { 0, 0 };
            setrlimit(RLIMIT_CORE, &no_core);
            close(pipefd[0]);
            dup2(pipefd[1], STDERR_FILENO);
            close(pipefd[1]);
            fp8_t xP = fixture->xP, yP = fixture->yP, product_curve;
            vfp2_t out[HD_OPT_CHAIN_FIXED_SLOTS];
            if (fault == 1) {
                /* DBLW consumes the affine seeds. (0,0) has order two,
                 * so its doubled top point cannot have exact order eight. */
                memset(&xP, 0, sizeof(xP));
                memset(&yP, 0, sizeof(yP));
            }
            debug_fault = fault;
            theta_chain_compute1x(out, &product_curve, &fixture->kernel_X, &fixture->kernel_Z,
                                  &fixture->A24, &fixture->C24, &fixture->A_lift,
                                  &xP, &yP, fixture->eval51,
                                  POWER_OF_2 - 2, strategies[2]);
            _exit(0);
        }
        close(pipefd[1]);
        if (child < 0) {
            close(pipefd[0]);
            return 0;
        }
        char diagnostic[4096];
        size_t used = 0;
        ssize_t n;
        while (used + 1 < sizeof(diagnostic) &&
               (n = read(pipefd[0], diagnostic + used, sizeof(diagnostic) - used - 1)) > 0) {
            used += (size_t)n;
        }
        diagnostic[used] = '\0';
        close(pipefd[0]);
        if (waitpid(child, &status, 0) != child || !WIFSIGNALED(status) ||
            WTERMSIG(status) != SIGABRT || strstr(diagnostic, stage[fault]) == NULL) {
            printf("debug contract %s: expected assertion at the failing stage; got %s\n",
                   stage[fault], diagnostic);
            ok = 0;
        } else {
            printf("debug contract %s: PASS (caught at the failing stage)\n", stage[fault]);
        }
    }
    return ok;
}
#endif

static int
chain_affine_check(const chain_fixture_t *fixture)
{
    fp8_t kernel_X, kernel_Z, A24, C24, A_lift, xP, yP;
    fp2_vec_t A51[2], C51[2];
    ec_point_51t t1m2_51[2];
    fp2_vec_t A_aff[2];

    fp2_to51(&A51[0], &fixture->E12.E1.A);
    fp2_to51(&A51[1], &fixture->E12.E2.A);
    fp2_to51(&C51[0], &fixture->E12.E1.C);
    fp2_to51(&C51[1], &fixture->E12.E2.C);
    point_64to51(&t1m2_51[0], &fixture->T1m2.P1);
    point_64to51(&t1m2_51[1], &fixture->T1m2.P2);
#if HD_RADIX52
    if (!theta_chain_prepare_affine_A_51(A_aff, A51, C51)) {
        printf("affine-A prepare failed\n");
        return 0;
    }
#else
    if (!chain_prepare_affine_A(A_aff, A51, C51)) {
        printf("affine-A prepare failed\n");
        return 0;
    }
#endif

    memset(&kernel_X, 0, sizeof(kernel_X));
    memset(&kernel_Z, 0, sizeof(kernel_Z));
    memset(&A24, 0, sizeof(A24));
    memset(&C24, 0, sizeof(C24));
    memset(&A_lift, 0, sizeof(A_lift));
    memset(&xP, 0, sizeof(xP));
    memset(&yP, 0, sizeof(yP));
#if HD_RADIX52
    if (!theta_chain_prepare_compute1x_inputs_51_with_precomputed_affine_A(
            &kernel_X,
            &kernel_Z,
            &A24,
            &C24,
            &A_lift,
            &xP,
            &yP,
            A51,
            C51,
            A_aff,
            fixture->kernel,
            t1m2_51)) {
        printf("precomputed affine-A 52-bit prepare failed\n");
        return 0;
    }
#else
    if (!theta_chain_prepare(&kernel_X,
                             &kernel_Z,
                             &A24,
                             &C24,
                             &A_lift,
                             &xP,
                             &yP,
                             0,
                             A_aff,
                             A51,
                             C51,
                             fixture->kernel,
                             t1m2_51)) {
        printf("precomputed affine-A 52-bit prepare failed\n");
        return 0;
    }
#endif
    if (memcmp(&kernel_X, &fixture->kernel_X, sizeof(kernel_X)) != 0 ||
        memcmp(&kernel_Z, &fixture->kernel_Z, sizeof(kernel_Z)) != 0 ||
        memcmp(&A24, &fixture->A24, sizeof(A24)) != 0 ||
        memcmp(&C24, &fixture->C24, sizeof(C24)) != 0 ||
        memcmp(&A_lift, &fixture->A_lift, sizeof(A_lift)) != 0 ||
        memcmp(&xP, &fixture->xP, sizeof(xP)) != 0 ||
        memcmp(&yP, &fixture->yP, sizeof(yP)) != 0) {
        printf("precomputed affine-A 52-bit prepare mismatch\n");
        return 0;
    }

    return 1;
}

static void
fp2_mul_small(fp2_t *out, const fp2_t *in, int n)
{
    fp2_set_zero(out);
    for (int i = 0; i < n; i++) {
        fp2_add(out, out, in);
    }
}

static void
splitting_scalar_candidates(fp2_t want[10], const theta_point_t *A)
{
    fp2_t a2, b2, c2, d2;
    fp2_t ab, ac, ad, bc, bd, cd;
    fp2_t p0, p1, p2, p3;

    fp2_sqr(&a2, &A->x);
    fp2_sqr(&b2, &A->y);
    fp2_sqr(&c2, &A->z);
    fp2_sqr(&d2, &A->t);

    fp2_add(&p0, &a2, &b2);
    fp2_sub(&p1, &a2, &b2);
    fp2_add(&p2, &c2, &d2);
    fp2_sub(&p3, &c2, &d2);

    fp2_add(&want[0], &p0, &p2);
    fp2_add(&want[1], &p1, &p3);
    fp2_sub(&want[2], &p0, &p2);
    fp2_sub(&want[3], &p1, &p3);

    fp2_mul(&ab, &A->x, &A->y);
    fp2_mul(&ac, &A->x, &A->z);
    fp2_mul(&ad, &A->x, &A->t);
    fp2_mul(&bc, &A->y, &A->z);
    fp2_mul(&bd, &A->y, &A->t);
    fp2_mul(&cd, &A->z, &A->t);

    fp2_add(&p0, &ab, &cd);
    fp2_sub(&p1, &ab, &cd);
    fp2_mul_small(&want[4], &p0, 4);
    fp2_mul_small(&want[5], &p1, 4);

    fp2_add(&p0, &ac, &bd);
    fp2_sub(&p1, &ac, &bd);
    fp2_mul_small(&want[6], &p0, 4);
    fp2_mul_small(&want[7], &p1, 4);

    fp2_add(&p0, &ad, &bc);
    fp2_sub(&p1, &ad, &bc);
    fp2_mul_small(&want[8], &p0, 4);
    fp2_mul_small(&want[9], &p1, 4);
}

static int
splitting_scalar_first_index(int *out_i, int *out_j, const theta_point_t *A)
{
    static const int candidate_to_want[10] = { 0, 4, 6, 8, 1, 7, 2, 5, 3, 9 };
    static const int even_i[10] = { 0, 0, 0, 0, 1, 1, 2, 2, 3, 3 };
    static const int even_j[10] = { 0, 1, 2, 3, 0, 2, 0, 1, 0, 3 };
    fp2_t want[10];

    splitting_scalar_candidates(want, A);
    for (int idx = 0; idx < 10; idx++) {
        if (fp2_is_zero(&want[candidate_to_want[idx]])) {
            *out_i = even_i[idx];
            *out_j = even_j[idx];
            return 1;
        }
    }
    return 0;
}

static int
split_zero_check(const theta_point_2x51_t *A51, const theta_point_t *A, int expected)
{
    vfp2_t candidates[2];
    fp2_t want[10], got;
    fp2_vec_t lane;
#if !HD_RADIX52 && POKE_TEST_LEVEL == 1
    /* Mask order differs from the packed arithmetic candidate order. */
    static const int order[10] = {0, 4, 6, 8, 1, 7, 2, 5, 3, 9};
    const uint32_t mask = get_index_splitting_zero_mask_1x(A51);
    int zeros = 0;
#else
    (void)expected;
#endif

    get_index_splitting_candidates_1x(&candidates[0], &candidates[1], A51);
    splitting_scalar_candidates(want, A);
    for (int i = 0; i < 10; i++) {
        get_channel_8x1w(lane.re, &candidates[i / 8].re, 7 - i % 8);
        get_channel_8x1w(lane.im, &candidates[i / 8].im, 7 - i % 8);
        fp2_from51(&got, &lane);
        if (!fp2_is_equal(&got, &want[i])) {
            printf("splitting candidate mismatch index=%d\n", i);
            return 0;
        }
#if !HD_RADIX52 && POKE_TEST_LEVEL == 1
        if (((mask >> i) & 1u) != (unsigned)(fp2_is_zero(&want[order[i]]) != 0)) {
            fprintf(stderr, "splitting zero mask mismatch index=%d\n", i);
            return 0;
        }
        zeros += fp2_is_zero(&got) != 0;
#endif
    }
#if !HD_RADIX52 && POKE_TEST_LEVEL == 1
    if (zeros != expected || (int)__builtin_popcount(mask) != expected) {
        printf("splitting zero count mismatch count=%d mask=0x%03x want=%d\n", zeros, mask, expected);
        return 0;
    }
#endif
    return 1;
}

#if !HD_RADIX52 && !defined(NDEBUG)
static int
split_detect(void)
{
    /* Lanes 7,6,3,2,1,0 are live; lanes 5,4 are excluded. */
    static const int lanes[8] = {7, 6, 3, 2, 1, 0, 5, 4};
    theta_point_2x51_t HS;
    for (int test = -1; test < 8; test++) {
        for (int i = 0; i < FP51_LIMBS; i++) {
            HS.c.re.limb[i] = VSET1(ONE_51[i]);
            HS.c.im.limb[i] = VSET1(ONE_51[i]);
            if (test >= 0) {
                const __mmask8 mask = (__mmask8)(1u << lanes[test]);
                HS.c.re.limb[i] = VMBLEND(mask, HS.c.re.limb[i], VZERO);
                HS.c.im.limb[i] = VMBLEND(mask, HS.c.im.limb[i], VZERO);
            }
        }
        if (!!splittingdection(&HS) != (test >= 0 && test < 6)) {
            printf("splitting detection mismatch case=%d\n", test);
            return 0;
        }
    }
    for (int multiple = 1; multiple < (POKE_TEST_LEVEL == 5 ? 4 : 8); multiple++) {
        uint64_t carry = 0;
        for (int i = 0; i < FP51_LIMBS; i++) {
            const unsigned __int128 t = (unsigned __int128)P51[i] * (unsigned)multiple + carry;
            const __m512i zero = VSET1((uint64_t)t & FP51_MASK);
            carry = (uint64_t)(t >> FP51_RADIX);
            HS.c.re.limb[i] = VMBLEND(0x80, VSET1(ONE_51[i]), zero);
            HS.c.im.limb[i] = VMBLEND(0x80, VSET1(ONE_51[i]), zero);
        }
        if (!splittingdection(&HS)) {
            printf("splitting detection missed %d*p\n", multiple);
            return 0;
        }
    }
    return 1;
}
#endif

#if !HD_RADIX52
static int
split_matrix_check(void)
{
    static const int8_t M[10][16] = {
        {  1,  2,  1,  2,   1, -2, -1,  2,   1,  2, -1, -2,  -1,  2, -1,  2 },
        {  1,  0,  0,  0,   0,  0,  0,  1,   0,  0,  1,  0,   0, -1,  0,  0 },
        {  1,  0,  0,  0,   0,  1,  0,  0,   0,  0,  0,  1,   0,  0, -1,  0 },
        {  1,  0,  0,  0,   0,  1,  0,  0,   0,  0,  1,  0,   0,  0,  0, -1 },
        {  1,  1,  1,  1,   1, -1, -1,  1,   1,  1, -1, -1,  -1,  1, -1,  1 },
        {  1,  0,  0,  0,   0,  1,  0,  0,   0,  0,  0,  1,   0,  0,  1,  0 },
        {  1,  1,  1,  1,   1, -1,  1, -1,   1, -1, -1,  1,  -1, -1,  1,  1 },
        {  1,  1,  1,  1,   1, -1,  1, -1,   1, -1, -1,  1,   1,  1, -1, -1 },
        {  1,  1,  1,  1,   1, -1,  1, -1,   1,  1, -1, -1,  -1,  1,  1, -1 },
        {  1,  0,  0,  0,   0,  1,  0,  0,   0,  0,  1,  0,   0,  0,  0,  1 }
    };
    vfp2_t matrix[4];

    for (int candidate = -1; candidate < 10; candidate++) {
        theta_chain_select_splitting_matrix_2x51(matrix, candidate < 0 ? 0 : 1u << candidate);
        for (int row = 0; row < 4; row++) {
            for (int col = 0; col < 4; col++) {
                fp2_vec_t got[2], expected, positive;
                const int coeff = candidate < 0 ? 0 : M[candidate][4 * row + col];

                get_channel_8x1w(got[0].re, &matrix[row].re, 7 - col);
                get_channel_8x1w(got[0].im, &matrix[row].im, 7 - col);
                get_channel_8x1w(got[1].re, &matrix[row].re, 3 - col);
                get_channel_8x1w(got[1].im, &matrix[row].im, 3 - col);
                positive = (fp2_vec_t){0};
                if (coeff == 1 || coeff == -1) {
                    memcpy(positive.re, ONE_51, sizeof(positive.re));
                } else if (coeff == 2 || coeff == -2) {
                    memcpy(positive.im, ONE_51, sizeof(positive.im));
                }
                if (coeff < 0) {
                    fp2_t a;
                    fp2_51to64(&a, &positive);
                    fp2_neg(&a, &a);
                    fp2_64to51(&expected, &a);
                } else {
                    expected = positive;
                }
                if (!fp2_vec_equal(&got[0], &expected) ||
                    !fp2_vec_equal(&got[1], &expected)) {
                    printf("splitting matrix selection mismatch candidate=%d row=%d col=%d\n",
#if POKE_TEST_LEVEL == 1
                           candidate,
                           row,
                           col);
#else
                           candidate, row, col);
#endif
                    return 0;
                }
            }
        }
    }
    return 1;
}
#else
static int
split_index_check(const theta_point_2x51_t *A51, const theta_point_t *A)
{
    int want_i = -1, want_j = -1;
    const int want_found = splitting_scalar_first_index(&want_i, &want_j, A);
    theta_point_2x51_t lifted = *A51;
    fp8_t prime;

    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        prime.limb[limb] = VSET1(P51[limb]);
    }
    for (int lift = 0; lift < 2; lift++) {
        int got_i = -1, got_j = -1;
        if (lift) {
            fp_condsubp_8x1w(&lifted.c.re, &lifted.c.re);
            fp_condsubp_8x1w(&lifted.c.im, &lifted.c.im);
            mp_add8x1w(&lifted.c.re, &lifted.c.re, &prime);
            mp_add8x1w(&lifted.c.im, &lifted.c.im, &prime);
        }
        const int got_found = get_index_splitting_1x(&got_i, &got_j, &lifted);
        if (got_found != want_found ||
            (got_found && (got_i != want_i || got_j != want_j))) {
            printf("get_index_splitting_1x mismatch lift=%d found=%d/%d index=(%d,%d)/(%d,%d)\n",
                   lift, got_found, want_found, got_i, got_j, want_i, want_j);
            return 0;
        }
    }
    return 1;
}
#endif

#if !HD_RADIX52
static int
split_index_check(const theta_point_2x51_t *A51, const theta_point_t *A)
{
    int want_i = -1, want_j = -1;
    const int want_found = splitting_scalar_first_index(&want_i, &want_j, A);
    theta_point_2x51_t lifted = *A51;
    fp8_t prime;

    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        prime.limb[limb] = VSET1(P51[limb]);
    }
    for (int lift = 0; lift < 2; lift++) {
        int got_i = -1, got_j = -1;
        if (lift) {
            fp_condsub_8x1w(&lifted.c.re, &lifted.c.re, P51);
            fp_condsub_8x1w(&lifted.c.im, &lifted.c.im, P51);
            mp_add8x1w(&lifted.c.re, &lifted.c.re, &prime);
            mp_add8x1w(&lifted.c.im, &lifted.c.im, &prime);
        }
        const int got_found = get_index_splitting_1x(&got_i, &got_j, &lifted);
        if (got_found != want_found ||
            (got_found && (got_i != want_i || got_j != want_j))) {
            printf("get_index_splitting_1x mismatch lift=%d found=%d/%d index=(%d,%d)/(%d,%d)\n",
                   lift, got_found, want_found, got_i, got_j, want_i, want_j);
            return 0;
        }
    }
    return 1;
}
#endif

int
hd_generic_correctness(void)
{
    if (!check_xz()) return 1;
    theta_point_t P[EVAL_POINTS], I[EVAL_POINTS], ref[EVAL_POINTS], got[EVAL_POINTS];
    theta_couple_point_t mont_ref[EVAL_POINTS], mont_got[EVAL_POINTS];
    theta_point_t dbl_ref[4];
    theta_structure_t A[4];
    chain_fixture_t chain_fixture;
    theta_point_2x51_t P2[4], I2[4], O2[4], O2_4wrap[4], O2_8wrap[4];
    vfp2_t M2[4];
    vfp2_t A2_dual[2], A2_null[2];
    vfp2_t P4[2][THETA_POINT_4X_WORDS], I4[2][THETA_POINT_4X_WORDS], O4[2][THETA_POINT_4X_WORDS];
    vfp2_t P8[THETA_COORDS], I8[THETA_COORDS], O8[THETA_COORDS];
    theta_point_2x51_t N1;
    theta_point_2x51_t T8, D8, C8;
    fp8_t N4, null4_3m1s, dual4_3m1s;
    theta_point_t want_null, want_dual, got_null, got_dual;
    theta_point_t T[2], D, codomain_ref[2], codomain_got[2];
    theta_isogeny_t phi;


    make_inputs(P, I);
    make_dbl_structures(A);
    scalar_eval(ref, P, I);
    scalar_theta_mont(mont_ref, P, I);
    scalar_dbl(dbl_ref, A, P);
    T[0] = P[0];
    T[1] = P[1];
    {
        (&D)->x = (&A[0])->YZT0;
            (&D)->y = (&A[0])->XZT0;
            (&D)->z = (&A[0])->XYT0;
            (&D)->t = (&A[0])->XYZ0;
    }
    pack_2x(&T8, T);
    pack_1x8(&D8, &D);

#if !HD_RADIX52
    if (!split_matrix_check()) return 1;
#ifndef NDEBUG
    if (!split_detect()) return 1;
#endif
#endif
    pack_1x8(&N1, &A[0].null_point);
#if !HD_RADIX52 && POKE_TEST_LEVEL != 1
    if (get_index_splitting_zero_mask_1x(&N1) != 0) {
        printf("ordinary theta null has a zero candidate mask\n");
        return 1;
    }
#ifndef NDEBUG
    theta_point_2x51_t zero = {0};
    if (get_index_splitting_is_unique_1x(&zero) || get_index_splitting_is_unique_1x(&N1)) {
        printf("splitting uniqueness accepted zero/multiple candidates\n");
        return 1;
    }
#endif
#endif
    if (!split_zero_check(&N1, &A[0].null_point, 0) ||
        !split_index_check(&N1, &A[0].null_point)) return 1;

    theta_point_t split_case;
    theta_point_2x51_t split_case51;
    for (int sign = -1; sign <= 1; sign += 2) {
        make_splitting_case(&split_case, 1, 2, 3, 6 * sign);
        pack_1x8(&split_case51, &split_case);
#if !HD_RADIX52 && POKE_TEST_LEVEL == 1
        if (!split_zero_check(&split_case51, &split_case, 1)) return 1;
#else
#if !HD_RADIX52
        if (__builtin_popcount(get_index_splitting_zero_mask_1x(&split_case51)) != 1) {
            printf("splitting case has a non-unique zero mask sign=%d\n", sign);
            return 1;
        }
#ifndef NDEBUG
        if (!get_index_splitting_is_unique_1x(&split_case51)) return 1;
#endif
#endif
#endif
        if (!split_index_check(&split_case51, &split_case)) return 1;
    }

    pack_1x4(&N4, &A[0].null_point);

    /* Zero and its p/2p/3p representatives exercise the closed 8p negation endpoint. */
    {
        theta_point_t zero = {0};
        if (!theta_product_check(&zero)) {
            return 1;
        }
    }
    if (!theta_product_check(&A[0].null_point)) {
        return 1;
    }
    if (!theta_product_check(&split_case)) {
        return 1;
    }
    if (!chain_writeback_check51(P, &split_case)) {
        return 1;
    }
    for (int fixture_id = 0; fixture_id < chain_cases; fixture_id++) {
        if (!make_opt_chain_fixture(&chain_fixture)) {
            printf("theta_chain full fixture setup failed case=%d\n", fixture_id);
            return 1;
        }
#if HD_RADIX52
        if (!chain_gluing_check(&chain_fixture)) {
            printf("theta_chain gluing handoff failed case=%d\n", fixture_id);
            return 1;
        }
#else
#if POKE_TEST_LEVEL == 1 || POKE_TEST_LEVEL == 3
        if (!chain_gluing_check(&chain_fixture)) {
            printf("theta_chain gluing handoff failed case=%d\n", fixture_id);
            return 1;
        }
#endif
#if defined(HD_DEBUG_CONTRACT_TEST) && !defined(NDEBUG)
        if (fixture_id == 0 && !chain_debug_check(&chain_fixture)) {
            return 1;
        }
#endif
#if POKE_TEST_LEVEL == 5
        if (!chain_gluing_check(&chain_fixture)) {
            printf("theta_chain gluing handoff failed case=%d\n", fixture_id);
            return 1;
        }
#endif
#endif
        if (!chain_fixture_check(&chain_fixture)) {
            printf("theta_chain full fixture failed case=%d\n", fixture_id);
            return 1;
        }
        if (!chain_affine_check(&chain_fixture)) {
            printf("theta_chain precomputed affine prepare failed case=%d\n", fixture_id);
            return 1;
        }
    }

    for (int batch = 0; batch < 4; batch++) {
        pack_2x(&P2[batch], &P[2 * batch]);
        pack_2x(&I2[batch], &I[2 * batch]);
        theta_product_point_to_montgomery_2x(&M2[batch], &P2[batch], &I2[batch]);
        unpack_montgomery_2x(&mont_got[2 * batch], &M2[batch]);
    }
    if (!compare_montgomery_products("theta_product_point_to_montgomery_2x", mont_got, mont_ref, EVAL_POINTS)) {
        return 1;
    }

    theta_precomp_1x4x2x1w_3m1s(&null4_3m1s, &dual4_3m1s, &N4);
    if (!check_fp8_51_lt2p("theta_precomp_1x4x2x1w_3m1s null", &null4_3m1s) ||
        !check_fp8_51_lt2p("theta_precomp_1x4x2x1w_3m1s dual", &dual4_3m1s)) {
        return 1;
    }
    unpack_1x4(&got_null, &null4_3m1s);
    unpack_1x4(&got_dual, &dual4_3m1s);
    make_unscaled_precomp(&want_null, &want_dual, &A[0]);
    if (!compare_precomp("theta_precomp_1x4x2x1w_3m1s", &got_null, &got_dual, &want_null, &want_dual)) {
        return 1;
    }
    const int direct_frames[3][2] = { { 0, 0 }, { 0, 1 }, { 1, 0 } };
    for (int i = 0; i < 3; i++) {
        theta_structure_t A_direct = A[0];
        A_direct.precomputation = 0;
        theta_isogeny_comput(&phi, &A_direct, &T[0], &T[1], direct_frames[i][0], direct_frames[i][1]);
        codomain_ref[0] = phi.codomain.null_point;
        codomain_ref[1] = phi.precomputation;
#if HD_RADIX52
        theta_codomain_8torsion_1x4x2x1w_3m4(&C8, &T8, NULL, direct_frames[i][0], direct_frames[i][1]);
        unpack_2x(codomain_got, &C8);
        if (!compare_theta("theta_codomain_8torsion_1x4x2x1w_3m4_direct", codomain_got, codomain_ref, 2)) {
#else
        generic_codomain_8torsion1x4x2x1w(&C8, &T8, NULL, direct_frames[i][0], direct_frames[i][1], 0, 0);
        unpack_2x(codomain_got, &C8);
        if (!compare_theta("generic_codomain_8torsion1x4x2x1w_direct", codomain_got, codomain_ref, 2)) {
#endif
            return 1;
        }
    }
    for (int bool2 = 0; bool2 <= 1; bool2++) {
        theta_isogeny_comput(&phi, &A[0], &T[0], &T[1], 0, bool2);
        codomain_ref[0] = phi.codomain.null_point;
        codomain_ref[1] = phi.precomputation;
#if HD_RADIX52
        theta_codomain_8torsion_1x4x2x1w_3m4(&C8, &T8, &D8.c, 0, bool2);
        unpack_2x(codomain_got, &C8);
        if (!compare_theta("theta_codomain_8torsion_1x4x2x1w_3m4_cached", codomain_got, codomain_ref, 2)) {
#else
        generic_codomain_8torsion1x4x2x1w(&C8, &T8, &D8.c, 0, bool2, 0, 0);
        unpack_2x(codomain_got, &C8);
        if (!compare_theta("generic_codomain_8torsion1x4x2x1w_cached", codomain_got, codomain_ref, 2)) {
#endif
            return 1;
        }

        // Both input and cache may share the output storage.
        C8 = T8;
#if HD_RADIX52
        theta_codomain_8torsion_1x4x2x1w_3m4(&C8, &C8, &D8.c, 0, bool2);
#else
        generic_codomain_8torsion1x4x2x1w(&C8, &C8, &D8.c, 0, bool2, 0, 0);
#endif
        unpack_2x(codomain_got, &C8);
        if (!compare_theta("codomain_cached_alias_T", codomain_got, codomain_ref, 2)) {
            return 1;
        }
        C8 = D8;
#if HD_RADIX52
        theta_codomain_8torsion_1x4x2x1w_3m4(&C8, &T8, &C8.c, 0, bool2);
#else
        generic_codomain_8torsion1x4x2x1w(&C8, &T8, &C8.c, 0, bool2, 0, 0);
#endif
        unpack_2x(codomain_got, &C8);
        if (!compare_theta("codomain_cached_alias_D", codomain_got, codomain_ref, 2)) {
            return 1;
        }
        if (!bool2 &&
            (!check_fp8_51_lt2p("codomain_cached re", &C8.c.re) ||
             !check_fp8_51_lt2p("codomain_cached im", &C8.c.im))) {
            return 1;
        }
        // Equivalent cache representatives in [p,2p), with carried limbs.
        fp8_t pvec;
        C8 = D8;
#if HD_RADIX52
        fp_condsubp_8x1w(&C8.c.re, &C8.c.re);
        fp_condsubp_8x1w(&C8.c.im, &C8.c.im);
#else
        fp_condsub_8x1w(&C8.c.re, &C8.c.re, P51);
        fp_condsub_8x1w(&C8.c.im, &C8.c.im, P51);
#endif
        for (int limb = 0; limb < FP51_LIMBS; limb++) {
            pvec.limb[limb] = VSET1(P51[limb]);
        }
        mp_add8x1w(&C8.c.re, &C8.c.re, &pvec);
        mp_add8x1w(&C8.c.im, &C8.c.im, &pvec);
#if HD_RADIX52
        theta_codomain_8torsion_1x4x2x1w_3m4(&C8, &T8, &C8.c, 0, bool2);
#else
        generic_codomain_8torsion1x4x2x1w(&C8, &T8, &C8.c, 0, bool2, 0, 0);
#endif
        unpack_2x(codomain_got, &C8);
        if (!compare_theta("codomain_cached_lazy_D", codomain_got, codomain_ref, 2)) {
            return 1;
        }
        if (!bool2 &&
            (!check_fp8_51_lt2p("codomain_cached_lazy re", &C8.c.re) ||
             !check_fp8_51_lt2p("codomain_cached_lazy im", &C8.c.im))) {
            return 1;
        }
        // Only cache lanes 7..4 are meaningful; change the unused half.
        C8 = D8;
        for (int limb = 0; limb < FP51_LIMBS; limb++) {
            C8.c.re.limb[limb] = VMBLEND(0x0f, C8.c.re.limb[limb], T8.c.re.limb[limb]);
            C8.c.im.limb[limb] = VMBLEND(0x0f, C8.c.im.limb[limb], T8.c.im.limb[limb]);
        }
#if HD_RADIX52
        theta_codomain_8torsion_1x4x2x1w_3m4(&C8, &T8, &C8.c, 0, bool2);
#else
        generic_codomain_8torsion1x4x2x1w(&C8, &T8, &C8.c, 0, bool2, 0, 0);
#endif
        unpack_2x(codomain_got, &C8);
        if (!compare_theta("codomain_cached_unused_lanes", codomain_got, codomain_ref, 2)) {
            return 1;
        }
    }

    for (int batch = 0; batch < 4; batch++) {
        pack_2x(&P2[batch], &P[2 * batch]);
        pack_2x(&I2[batch], &I[2 * batch]);
        generic_eval_2x(&O2[batch], &P2[batch], &I2[batch]);
        unpack_2x(&got[2 * batch], &O2[batch]);
    }
    if (!compare_theta("2x", got, ref, EVAL_POINTS)) {
        return 1;
    }

    for (int batch = 0; batch < 2; batch++) {
        generic_eval4_slots(&O2_4wrap[2 * batch], &P2[2 * batch], &I2[2 * batch]);
        unpack_2x(&got[4 * batch], &O2_4wrap[2 * batch]);
        unpack_2x(&got[4 * batch + 2], &O2_4wrap[2 * batch + 1]);
    }
    if (!compare_theta("4x_from_2x_slots", got, ref, EVAL_POINTS)) {
        return 1;
    }

    generic_eval8_slots(O2_8wrap, P2, I2);
    for (int batch = 0; batch < 4; batch++) {
        unpack_2x(&got[2 * batch], &O2_8wrap[batch]);
    }
    if (!compare_theta("8x_from_2x_slots", got, ref, EVAL_POINTS)) {
        return 1;
    }
    if (!generic_policy_check()) {
        return 1;
    }

    pack_dbl_precomp_2x(&A2_dual[0], &A2_null[0], &A[0]);
    pack_dbl_precomp_2x(&A2_dual[1], &A2_null[1], &A[2]);
    theta_dbl_2x(&O2[0], &P2[0], &A2_dual[0], &A2_null[0]);
    theta_dbl_2x(&O2[1], &P2[1], &A2_dual[1], &A2_null[1]);
    unpack_2x(&got[0], &O2[0]);
    unpack_2x(&got[2], &O2[1]);
    if (!compare_theta("theta_dbl_2x", got, dbl_ref, 4)) {
        return 1;
    }

    for (int batch = 0; batch < 2; batch++) {
        pack_4x(P4[batch], &P[4 * batch]);
        pack_4x(I4[batch], &I[4 * batch]);
        generic_eval_4x(O4[batch], P4[batch], I4[batch]);
        unpack_4x(&got[4 * batch], O4[batch]);
    }
    if (!compare_theta("4x", got, ref, EVAL_POINTS)) {
        return 1;
    }

    pack_8x(P8, P);
    pack_8x(I8, I);
    generic_eval_8x(O8, P8, I8);
    unpack_8x(got, O8);
    if (!compare_theta("8x", got, ref, EVAL_POINTS)) {
        return 1;
    }

#if HD_RADIX52
    return 0;
}
#else
    if (!dblw_doublings || ladder_doublings) {
        fprintf(stderr, "gluing dispatch: packed xDBLADD=%u, DBLW=%u\n",
                ladder_doublings, dblw_doublings);
        return 1;
    }
    return 0;
}
#endif

#if !HD_RADIX52
static void
test_changeofbasis_4x(vfp2_t out[THETA_MATRIX_4X_ROWS][THETA_MATRIX_COLUMNS],
                    const fp8_t *X, const fp8_t *Z,
                    const fp8_t *A24, const fp8_t *C24)
{
    vfp2_t N[THETA_MATRIX_COLUMNS];
    const __m512i xy = VSET(7, 6, 7, 6, 7, 6, 7, 6);
    const __m512i zt = VSET(5, 4, 5, 4, 5, 4, 5, 4);

    changeofbasis_1x8x1x1w(N, X, Z, A24, C24);
    for (int col = 0; col < THETA_MATRIX_COLUMNS; col++) {
        for (int i = 0; i < FP51_LIMBS; i++) {
            out[THETA_MATRIX_XY][col].re.limb[i] = VPERMV(xy, N[col].re.limb[i]);
            out[THETA_MATRIX_XY][col].im.limb[i] = VPERMV(xy, N[col].im.limb[i]);
            out[THETA_MATRIX_ZT][col].re.limb[i] = VPERMV(zt, N[col].re.limb[i]);
            out[THETA_MATRIX_ZT][col].im.limb[i] = VPERMV(zt, N[col].im.limb[i]);
        }
    }
}
#endif

#if !HD_RADIX52
static int
check_change_matrix_range(const vfp2_t N[THETA_MATRIX_4X_ROWS][THETA_MATRIX_COLUMNS])
{
    fp_vec_t a;

    for (int group = 0; group < THETA_MATRIX_4X_ROWS; group++) {
        for (int col = 0; col < THETA_MATRIX_COLUMNS; col++) {
            const fp8_t *parts[2] = { &N[group][col].re, &N[group][col].im };
            for (int part = 0; part < 2; part++) {
                for (int ch = 0; ch < 8; ch++) {
                    const int bound = group == THETA_MATRIX_XY && (ch & 1) ? 3 : 2;
                    get_channel_8x1w(a, parts[part], ch);
                    for (int i = 0; i < FP51_LIMBS; i++) {
                        if (a[i] > FP51_MASK) {
                            printf("changeofbasis limb overflow group=%d col=%d part=%d ch=%d\n",
                                   group, col, part, ch);
                            return 0;
                        }
                    }
                    for (int i = 0; i < bound - 1 && !fp51_lt_p(a); i++) {
                        fp51_subp(a);
                    }
                    if (!fp51_lt_p(a)) {
                        printf("changeofbasis range group=%d col=%d part=%d ch=%d bound=%dp\n",
                               group, col, part, ch, bound);
                        return 0;
                    }
                }
            }
        }
    }
    return 1;
}
#endif

static void
glue_unpack_change_matrix_4x(theta_gluing_t *phi,
                        const vfp2_t in[THETA_MATRIX_4X_ROWS][THETA_MATRIX_COLUMNS])
{
    fp2_vec_t x;

    memset(phi, 0, sizeof(*phi));
    for (int col = 0; col < 4; col++) {
        get_channel_8x1w(x.re, &in[THETA_MATRIX_XY][col].re, 7);
        get_channel_8x1w(x.im, &in[THETA_MATRIX_XY][col].im, 7);
        glue_fp2_from51(gluing_matrix_coord(phi, 0, col), &x);

        get_channel_8x1w(x.re, &in[THETA_MATRIX_XY][col].re, 6);
        get_channel_8x1w(x.im, &in[THETA_MATRIX_XY][col].im, 6);
        glue_fp2_from51(gluing_matrix_coord(phi, 1, col), &x);

        get_channel_8x1w(x.re, &in[THETA_MATRIX_ZT][col].re, 7);
        get_channel_8x1w(x.im, &in[THETA_MATRIX_ZT][col].im, 7);
        glue_fp2_from51(gluing_matrix_coord(phi, 2, col), &x);

        get_channel_8x1w(x.re, &in[THETA_MATRIX_ZT][col].re, 6);
        get_channel_8x1w(x.im, &in[THETA_MATRIX_ZT][col].im, 6);
        glue_fp2_from51(gluing_matrix_coord(phi, 3, col), &x);
    }
}

#if ((!HD_RADIX52) && (POKE_TEST_LEVEL == 1))
static void
gluing_schedule_eval(theta_point_t out[2],
                                   const add_components_t comp[4],
                                   const fp2_t yy[2],
                                   const fp2_t xx[2],
                                   const theta_gluing_t *phi)
{
    fp2_t cross1, cross2, U_in[4], V_in[4];
    theta_point_t NU, NV, D, T;

    for (int point = 0; point < 2; point++) {
        const add_components_t *c1 = &comp[2 * point];
        const add_components_t *c2 = &comp[2 * point + 1];

        fp2_mul(&U_in[0], &c1->u, &c2->u);
        fp2_mul(&cross1, &c1->v, &c2->v);
        fp2_add(&U_in[0], &U_in[0], &cross1);
        fp2_mul(&U_in[1], &c1->u, &c2->w);
        fp2_mul(&U_in[2], &c1->w, &c2->u);
        fp2_mul(&U_in[3], &c1->w, &c2->w);

        fp2_add(&cross1, &c1->u, &c1->v);
        fp2_add(&cross2, &c2->u, &c2->v);
        fp2_mul(&V_in[0], &cross1, &cross2);
        fp2_sub(&V_in[0], &V_in[0], &U_in[0]);
        fp2_mul(&V_in[1], &c1->v, &c2->w);
        fp2_mul(&V_in[2], &c1->w, &c2->v);
        fp2_set_zero(&V_in[3]);

        apply_change_matrix(&NU, phi, U_in);
        apply_change_matrix(&NV, phi, V_in);
        fp2_sqr(&D.x, &NU.x);
        fp2_sqr(&D.y, &NU.y);
        fp2_sqr(&D.z, &NU.z);
        fp2_sqr(&D.t, &NU.t);
        fp2_sqr(&T.x, &NV.x);
        fp2_sqr(&T.y, &NV.y);
        fp2_sqr(&T.z, &NV.z);
        fp2_sqr(&T.t, &NV.t);
        fp2_sub(&D.x, &D.x, &T.x);
        fp2_sub(&D.y, &D.y, &T.y);
        fp2_sub(&D.z, &D.z, &T.z);
        fp2_sub(&D.t, &D.t, &T.t);

        hadamard(&T, &D);
        fp2_mul(&T.x, &T.x, &yy[point]);
        fp2_mul(&T.y, &T.y, &yy[point]);
        fp2_mul(&T.z, &T.z, &xx[point]);
        fp2_mul(&T.t, &T.t, &xx[point]);
        hadamard(&out[point], &T);
    }
}
#endif

static int
compare_codomain_lanes(const vfp2_t *got, const fp2_t want[8])
{
    fp2_vec_t got51;
    fp2_t got64;

    for (int lane = 0; lane < 8; lane++) {
        const int ch = 7 - lane;

        get_channel_8x1w(got51.re, &got->re, ch);
        get_channel_8x1w(got51.im, &got->im, ch);
        glue_fp2_from51(&got64, &got51);
        if (!fp2_is_equal(&got64, &want[lane])) {
            printf("gluing_codomain1x8x1x1w mismatch lane=%d\n", lane);
            return 0;
        }
    }
    return 1;
}

static int
gluing_components_check(void)
{
    theta_gluing_t phi;
    vfp2_t packed_N[THETA_MATRIX_COLUMNS];
    theta_point_2x51_t packed_out;
    theta_point_t got[2], want[2];
    ec_curve_t curve;
    jac_point_t P[4], Q[4];
    add_components_t comp[4];
    fp2_t A[4], yy[2], xx[2];
    fp8_t PX, PY, PZ, QX, QY, QZ, Av, U, V, W;
    vfp2_t yyxx;

    for (int round = 0; round < 6; round++) {
        make_matrix(&phi, round + 3);
        make_jac_add_fixture(&curve, P, Q);
        {
        fp_set_small(&(&yy[0])->re, ((digit_t)(307 + round)));
            fp_set_small(&(&yy[0])->im, ((digit_t)(311 + round)));
    }
        {
        fp_set_small(&(&xx[0])->re, ((digit_t)(313 + round)));
            fp_set_small(&(&xx[0])->im, ((digit_t)(317 + round)));
    }
        {
        fp_set_small(&(&yy[1])->re, ((digit_t)(331 + round)));
            fp_set_small(&(&yy[1])->im, ((digit_t)(337 + round)));
    }
        {
        fp_set_small(&(&xx[1])->re, ((digit_t)(347 + round)));
            fp_set_small(&(&xx[1])->im, ((digit_t)(349 + round)));
    }

        for (int lane = 0; lane < 4; lane++) {
            jac_to_xz_add_components(&comp[lane], &P[lane], &Q[lane], &curve);
            fp2_copy(&A[lane], &curve.A);
        }

        ref_gluing_eval_components(want, comp, yy, xx, &phi);
        pack_jac_4x2x1w(&PX, &PY, &PZ, P);
        pack_jac_4x2x1w(&QX, &QY, &QZ, Q);
        pack_fp2_4x2x1w(&Av, A);
        jac_addcomponents_4x2x1w(&U, &V, &W, &PX, &PY, &PZ, &QX, &QY, &QZ, &Av);
        if (round == 0) {
            fp2_t u[4], v[4], w[4];
            unpack_fp2_4x2x1w(u, &U);
            unpack_fp2_4x2x1w(v, &V);
            unpack_fp2_4x2x1w(w, &W);
            for (int lane = 0; lane < 4; lane++) {
                if (!fp2_is_equal(&u[lane], &comp[lane].u) ||
                    !fp2_is_equal(&v[lane], &comp[lane].v) ||
                    !fp2_is_equal(&w[lane], &comp[lane].w)) {
                    fprintf(stderr, "ADDComponents scalar mismatch lane=%d\n", lane);
                    return 0;
                }
            }
        }
        pack_change_matrix_2x(packed_N, &phi);
        pack_yyxx_2x(&yyxx, yy, xx);
        gluing_eval_components_2x(&packed_out, &U, &V, &W, &yyxx, packed_N);
        if (!check_gluing_consumer(&packed_out, &yyxx)) {
            return 0;
        }
        glue_unpack_2x(got, &packed_out);

        if (!compare_theta_pair(got, want)) {
            printf("gluing_eval_components_2x round=%d\n", round);
            return 0;
        }
    }
    return 1;
}

#if ((!HD_RADIX52) && (POKE_TEST_LEVEL == 1))
static int
gluing_schedule_check(void)
{
    theta_gluing_t phi;
    vfp2_t packed_N[THETA_MATRIX_COLUMNS];
    theta_point_2x51_t packed_out, packed_full, packed_poke;
    theta_point_t got[2], full[2], poke[2], want[2];
    ec_curve_t curve;
    jac_point_t P[4], Q[4];
    add_components_t comp[4];
    fp2_t A[4], yy[2], xx[2];
    fp8_t PX, PY, PZ, QX, QY, QZ, Av, U, V, W;
    vfp2_t yyxx;

    for (int round = 0; round < 6; round++) {
        make_matrix(&phi, round + 9);
        make_jac_add_fixture(&curve, P, Q);
        {
        fp_set_small(&(&yy[0])->re, ((digit_t)(401 + round)));
            fp_set_small(&(&yy[0])->im, ((digit_t)(409 + round)));
    }
        {
        fp_set_small(&(&xx[0])->re, ((digit_t)(419 + round)));
            fp_set_small(&(&xx[0])->im, ((digit_t)(421 + round)));
    }
        {
        fp_set_small(&(&yy[1])->re, ((digit_t)(431 + round)));
            fp_set_small(&(&yy[1])->im, ((digit_t)(433 + round)));
    }
        {
        fp_set_small(&(&xx[1])->re, ((digit_t)(439 + round)));
            fp_set_small(&(&xx[1])->im, ((digit_t)(443 + round)));
    }

        for (int lane = 0; lane < 4; lane++) {
            jac_to_xz_add_components(&comp[lane], &P[lane], &Q[lane], &curve);
            fp2_copy(&A[lane], &curve.A);
        }

        gluing_schedule_eval(want, comp, yy, xx, &phi);
        pack_jac_4x2x1w(&PX, &PY, &PZ, P);
        pack_jac_4x2x1w(&QX, &QY, &QZ, Q);
        pack_fp2_4x2x1w(&Av, A);
        jac_addcomponents_4x2x1w(&U, &V, &W, &PX, &PY, &PZ, &QX, &QY, &QZ, &Av);
        pack_change_matrix_2x(packed_N, &phi);
        pack_yyxx_2x(&yyxx, yy, xx);

        gluing_eval_components_sqisign_2x(&packed_out, &U, &V, &W, &yyxx, packed_N);
        glue_unpack_2x(got, &packed_out);
        if (!compare_theta_pair(got, want)) {
            printf("gluing_eval_components_sqisign_2x round=%d\n", round);
            return 0;
        }
        gluing_eval_components_2x(&packed_poke, &U, &V, &W, &yyxx, packed_N);
        glue_unpack_2x(poke, &packed_poke);
        if (!compare_theta_pair(got, poke)) {
            printf("SQIsign U/V vs POKE U+V/U-V components round=%d\n", round);
            return 0;
        }

        VectorizedBatchedGluingEvalBasis(&packed_full,
                               &PX, &PY, &PZ,
                               &QX, &QY, &QZ,
                               &Av, &yyxx, packed_N);
        glue_unpack_2x(full, &packed_full);
        if (!compare_theta_pair(full, want)) {
            printf("VectorizedBatchedGluingEvalBasis round=%d\n", round);
            return 0;
        }
        if (!compare_theta_pair(full, poke)) {
            printf("SQIsign U/V full vs POKE U+V/U-V components round=%d\n", round);
            return 0;
        }
    }
    return 1;
}
#endif

static int
check_gluing_legacy(void)
{
    theta_gluing_t phi;
    vfp2_t packed_N[THETA_MATRIX_COLUMNS];
#if HD_RADIX52
    theta_point_2x51_t packed_out;
    theta_point_t got[2], want[2];
#else
#if POKE_TEST_LEVEL == 1
    theta_point_2x51_t packed_out, packed_sqisign;
    theta_point_t got[2], sqisign[2], want[2];
#else
    theta_point_2x51_t packed_out;
    theta_point_t got[2], want[2];
#endif
#endif
    jac_point_t P[4], K[4];
    add_components_t comp[4];
    fp2_t A[4], yy[2], xx[2];
    fp8_t PX, PY, PZ, QX, QY, QZ, Av, U, V, W;
    vfp2_t yyxx;

    /* Detect a fixture that leaves its curve domain uninitialized. */
    memset(&phi.domain, 0xa5, sizeof(phi.domain));
    if (!gluing_fixture_make(&phi, P, K, A, yy, xx)) {
        return 0;
    }

    if (!fp2_is_zero(&phi.domain.E1.A) || !fp2_is_zero(&phi.domain.E2.A)) {
        puts("real gluing fixture domain mismatch: expected A = 0 on both curves");
        return 0;
    }

    legacy_components_from_jac(comp, A, &phi, P, K);
    legacy_eval_from_jac(want, &phi, P);
    ref_gluing_eval_components(got, comp, yy, xx, &phi);
    if (!theta_pair_equal("gluing", got, want)) {
        printf("scalar components vs legacy gluing_eval_point real fixture zero_idx=%d\n", phi.zero_idx);
        return 0;
    }

    pack_jac_4x2x1w(&PX, &PY, &PZ, P);
    pack_jac_4x2x1w(&QX, &QY, &QZ, K);
    pack_fp2_4x2x1w(&Av, A);
    jac_addcomponents_4x2x1w(&U, &V, &W, &PX, &PY, &PZ, &QX, &QY, &QZ, &Av);
    pack_change_matrix_2x(packed_N, &phi);
    pack_yyxx_2x(&yyxx, yy, xx);
    gluing_eval_components_2x(&packed_out, &U, &V, &W, &yyxx, packed_N);
    glue_unpack_2x(got, &packed_out);

    if (!theta_pair_equal("gluing", got, want)) {
        printf("gluing_eval_components_2x vs legacy gluing_eval_point real fixture zero_idx=%d\n", phi.zero_idx);
        return 0;
    }

#if HD_RADIX52
#else
#if POKE_TEST_LEVEL == 1
    gluing_eval_components_sqisign_2x(&packed_sqisign, &U, &V, &W, &yyxx, packed_N);
    glue_unpack_2x(sqisign, &packed_sqisign);
    if (!compare_theta_pair(sqisign, got)) {
        printf("SQIsign U/V vs POKE U+V/U-V components real fixture zero_idx=%d\n", phi.zero_idx);
        return 0;
    }
    if (!theta_pair_equal("gluing", sqisign, want)) {
        printf("gluing_eval_components_sqisign_2x vs legacy gluing_eval_point real fixture zero_idx=%d\n", phi.zero_idx);
        return 0;
    }

#endif
#endif
    gluing_eval_2x(&packed_out, &PX, &PY, &PZ, &QX, &QY, &QZ, &Av, &yyxx, packed_N);
    theta_point_t wrapped[2];
    glue_unpack_2x(wrapped, &packed_out);
    if (!compare_theta_pair(wrapped, got)) {
        printf("gluing_eval_2x wrapper mismatch against split vector path real fixture zero_idx=%d\n", phi.zero_idx);
        return 0;
    }
    if (!theta_pair_equal("gluing", wrapped, want)) {
        printf("gluing_eval_2x wrapper vs legacy gluing_eval_point real fixture zero_idx=%d\n", phi.zero_idx);
#if HD_RADIX52
#else
#if POKE_TEST_LEVEL == 1
        return 0;
    }

    VectorizedBatchedGluingEvalBasis(&packed_sqisign, &PX, &PY, &PZ, &QX, &QY, &QZ, &Av, &yyxx, packed_N);
    theta_point_t sqisign_wrapped[2];
    glue_unpack_2x(sqisign_wrapped, &packed_sqisign);
    if (!compare_theta_pair(sqisign_wrapped, sqisign)) {
        printf("VectorizedBatchedGluingEvalBasis wrapper mismatch against split vector path real fixture zero_idx=%d\n", phi.zero_idx);
        return 0;
    }
    if (!compare_theta_pair(sqisign_wrapped, wrapped)) {
        printf("SQIsign U/V vs POKE U+V/U-V full real fixture zero_idx=%d\n", phi.zero_idx);
        return 0;
    }
    if (!theta_pair_equal("gluing", sqisign_wrapped, want)) {
        printf("VectorizedBatchedGluingEvalBasis wrapper vs legacy gluing_eval_point real fixture zero_idx=%d\n", phi.zero_idx);
#endif
#endif
        return 0;
    }
    return 1;
}

#if !HD_RADIX52
static int
check_gluing_schedule(void)
{
    gluing_compare_inputs_t in;
    theta_point_t got[2], want[2];
    theta_point_2x51_t out;

    for (int round = 0; round < 6; round++) {
        if (!make_gluing_compare_inputs(&in, want, round)) {
            return 0;
        }
        VectorizedBatchedGluingEvalBasis(&out,
            &in.PX, &in.PY, &in.PZ, &in.QX, &in.QY, &in.QZ,
            &in.A, &in.yyxx, in.N);
        glue_unpack_2x(got, &out);
        if (!compare_theta_pair(got, want)) {
            printf("VectorizedBatchedGluingEvalBasis scalar oracle round=%d\n", round);
            return 0;
        }
        gluing_eval_components_sqisign_2x(&out, &in.U, &in.V, &in.W,
                                         &in.yyxx, in.N);
        glue_unpack_2x(got, &out);
        if (!compare_theta_pair(got, want)) {
            printf("VectorizedBatchedGluingEvalBasis components round=%d\n", round);
            return 0;
        }
    }
    return 1;
}
#endif

int
hd_gluing_correctness(void)
{
    theta_gluing_t phi;
    theta_couple_point_t T[4];
    theta_point_t want[4];
#if HD_RADIX52
    theta_point_t got[4];
    theta_point_2x51_t packed_out2;
#endif
    theta_couple_point_t special_T[2];
    theta_point_t special_want[2], special_got[2], special_I[2];
    vfp2_t packed_T[2][THETA_PRODUCT_2X_WORDS];
    vfp2_t packed_special_T[THETA_PRODUCT_2X_WORDS];
    vfp2_t packed_N2[THETA_MATRIX_COLUMNS];
    theta_point_2x51_t packed_I2;
    theta_point_2x51_t packed_special_out2;
    vfp2_t packed_codomain_l;
    fp2_t want_codomain_l[8];

#if !HD_RADIX52
    if (!check_gluing_schedule()) return 1;
#endif
    if (!gluing_components_check()) {
        return 1;
    }
#if !HD_RADIX52 && POKE_TEST_LEVEL == 1
    if (!gluing_schedule_check()) {
        return 1;
    }
#endif
    if (!check_gluing_legacy()) {
        return 1;
    }

    for (int round = 0; round < 6; round++) {
        make_matrix(&phi, round);
        make_precomputation(&phi, round);
        make_product_points(T, round);
        phi.K1_4 = T[0];
        phi.K2_4 = T[1];
        fp2_set_one(&phi.domain.E1.C);
        fp2_set_one(&phi.domain.E2.C);
        {
        fp_set_small(&(&phi.domain.E1.A)->re, ((digit_t)(101 + round)));
            fp_set_small(&(&phi.domain.E1.A)->im, ((digit_t)(103 + round)));
    }
        {
        fp_set_small(&(&phi.domain.E2.A)->re, ((digit_t)(107 + round)));
            fp_set_small(&(&phi.domain.E2.A)->im, ((digit_t)(109 + round)));
    }

        for (int point = 0; point < 4; point++) {
            base_change(&want[point], &phi, &T[point]);
        }

        pack_product_point_2x(packed_T[0], &T[0]);
        pack_product_point_2x(packed_T[1], &T[2]);
        pack_change_matrix_2x(packed_N2, &phi);
#if HD_RADIX52
        gluing_product_to_theta_2x(&packed_out2, packed_T[0], packed_N2);
        glue_unpack_2x(&got[0], &packed_out2);
        gluing_product_to_theta_2x(&packed_out2, packed_T[1], packed_N2);
        glue_unpack_2x(&got[2], &packed_out2);

        if (!compare_theta_pair(&got[0], &want[0]) || !compare_theta_pair(&got[2], &want[2])) {
            printf("2x round=%d\n", round);
            return 1;
        }
#endif

        for (int pair = 0; pair < 2; pair++) {
            ref_gluing_codomain_lanes(want_codomain_l, &want[2 * pair]);
#if !HD_RADIX52 && POKE_TEST_LEVEL == 5
            gluing_codomain1x8x1x1w(&packed_codomain_l, NULL, packed_T[pair], packed_N2);
#else
            gluing_codomain1x8x1x1w(&packed_codomain_l, packed_T[pair], packed_N2);
#endif
            if (!compare_codomain_lanes(&packed_codomain_l, want_codomain_l)) {
                printf("gluing_codomain1x8x1x1w round=%d pair=%d\n", round, pair);
                return 1;
            }
        }

        make_special_product_points(special_T, round);
        gluing_eval_point_special_case(&special_want[0], &special_T[0], &phi);
        gluing_eval_point_special_case(&special_want[1], &special_T[1], &phi);
        special_I[0] = phi.precomputation;
        special_I[1] = phi.precomputation;
        pack_product_point_2x(packed_special_T, special_T);
        pack_2x(&packed_I2, special_I);
        gluing_eval_special_2x(&packed_special_out2, packed_special_T, &packed_I2, packed_N2);
        if (!check_gluing_consumer(&packed_special_out2, &packed_I2.c)) {
            return 1;
        }
        glue_unpack_2x(special_got, &packed_special_out2);
        if (!compare_theta_pair(special_got, special_want)) {
            printf("gluing_eval_special_2x round=%d zero_idx=%d\n", round, phi.zero_idx);
            return 1;
        }

        theta_couple_point_t K1_8 = T[0];
        theta_couple_point_t K2_8 = T[1];
        theta_gluing_t ref_phi = phi;
        double_couple_point(&ref_phi.K1_4, &ref_phi.domain, &K1_8);
        double_couple_point(&ref_phi.K2_4, &ref_phi.domain, &K2_8);
        basis_scalar_fragment(&ref_phi);
        for (int point = 0; point < 4; point++) {
            base_change(&want[point], &ref_phi, &T[point]);
        }
        theta_gluing_t got_phi;
        fp8_t K8X, K8Z, A24v, C24v;
        vfp2_t packed_N4_from_xonly[THETA_MATRIX_4X_ROWS][THETA_MATRIX_COLUMNS];
        basis_pack_inputs(&K8X, &K8Z, &A24v, &C24v, &ref_phi.domain, &K1_8, &K2_8);
#if HD_RADIX52
        changeofbasis_1x8x1x1w(packed_N4_from_xonly, &K8X, &K8Z, &A24v, &C24v);
#else
        test_changeofbasis_4x(packed_N4_from_xonly, &K8X, &K8Z, &A24v, &C24v);
        if (!check_change_matrix_range(packed_N4_from_xonly)) return 1;
#endif
        glue_unpack_change_matrix_4x(&got_phi, packed_N4_from_xonly);
        if (!compare_change_matrix(&got_phi, &ref_phi)) {
            printf("changeofbasis_packed_1x8x1x1w matrix round=%d\n", round);
            return 1;
        }

    }
    printf("hd gluing codomain, evaluation and matrix match scalar oracles\n");
    return 0;
}

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static void
fp51_addp(fp_vec_t a)
{
    __uint128_t carry = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        carry += (__uint128_t)a[i] + P51[i];
        a[i] = (uint64_t)carry & FP51_MASK;
        carry >>= FP51_RADIX;
    }
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static void
fp51_lift(fp_vec_t a, unsigned count)
{
    for (unsigned i = 0; i < count; i++) {
        fp51_addp(a);
    }
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static void
fp51_reduce(fp_vec_t out, const fp_vec_t in)
{
    memcpy(out, in, sizeof(fp_vec_t));
    for (int i = 0; i < 32 && !fp51_lt_p(out); i++) {
        fp51_subp(out);
    }
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static int
fp51_equal_mod_p(const fp_vec_t a, const fp_vec_t b)
{
    fp_vec_t ar, br;

    fp51_reduce(ar, a);
    fp51_reduce(br, b);
    return memcmp(ar, br, sizeof(fp_vec_t)) == 0;
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static int
fp51_lt_np(const fp_vec_t a, int n)
{
    fp_vec_t t;

    memcpy(t, a, sizeof(fp_vec_t));
    for (int i = 0; i < n - 1 && !fp51_lt_p(t); i++) {
        fp51_subp(t);
    }
    return fp51_lt_p(t);
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static void
fp8_near_p(fp8_t *out, uint64_t seed)
{
    fp_vec_t lane[8];

    for (int ch = 0; ch < 8; ch++) {
        {
        memcpy((lane[ch]), P51, sizeof(fp_vec_t));
            (lane[ch])[0] -= (seed + (uint64_t)(17 * ch + 1));
    }
    }
    fp_pack8(out, lane);
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static void
fp8_add_p_times(fp8_t *out, const fp8_t *in, unsigned count)
{
    fp_vec_t lane[8];

    fp_unpack8(lane, in);
    for (int ch = 0; ch < 8; ch++) {
        fp51_lift(lane[ch], count);
    }
    fp_pack8(out, lane);
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static void
vfp2_add_p_times(vfp2_t *out, const vfp2_t *in, unsigned count)
{
    fp8_add_p_times(&out->re, &in->re, count);
    fp8_add_p_times(&out->im, &in->im, count);
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static int
fp8_limbs_normalized(const fp8_t *a)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        if (_mm512_cmp_epu64_mask(a->limb[i], _mm512_set1_epi64(FP51_MASK), _MM_CMPINT_GT)) {
            return 0;
        }
    }
    return 1;
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static int
fp8_lt_np(const fp8_t *a, int n)
{
    fp_vec_t lane[8];

    if (!fp8_limbs_normalized(a)) {
        return 0;
    }
    fp_unpack8(lane, a);
    for (int ch = 0; ch < 8; ch++) {
        if (!fp51_lt_np(lane[ch], n)) {
            return 0;
        }
    }
    return 1;
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static int
vfp2_lt_np(const vfp2_t *a, int n)
{
    return fp8_lt_np(&a->re, n) && fp8_lt_np(&a->im, n);
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static int
fp8_equal_mod_p(const char *label, const fp8_t *got, const fp8_t *want)
{
    fp_vec_t g[8], w[8];

    fp_unpack8(g, got);
    fp_unpack8(w, want);
    for (int ch = 0; ch < 8; ch++) {
        if (!fp51_equal_mod_p(g[ch], w[ch])) {
            printf("%s mismatch channel=%d\n", label, ch);
            return 0;
        }
    }
    return 1;
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static int
vfp2_equal_mod_p(const char *label, const vfp2_t *got, const vfp2_t *want)
{
    return fp8_equal_mod_p(label, &got->re, &want->re) &&
           fp8_equal_mod_p(label, &got->im, &want->im);
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static void
vfp2_reduce_lt8p_to_lt4p(vfp2_t *r)
{
    fp_condsub_8x1w(&r->re, &r->re, P51_X4);
    fp_condsub_8x1w(&r->im, &r->im, P51_X4);
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static void
vfp2_reduce_lt8p_to_lt2p(vfp2_t *r)
{
    vfp2_reduce_lt8p_to_lt4p(r);
    fp_condsub_8x1w(&r->re, &r->re, P51_X2);
    fp_condsub_8x1w(&r->im, &r->im, P51_X2);
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static uint64_t
next_u64(uint64_t *state)
{
    uint64_t x = *state;

    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    return x;
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static void
random_fp51_lt_p(fp_vec_t out, uint64_t *state)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        out[i] = next_u64(state) & FP51_MASK;
    }
    for (int i = 0; i < 32 && !fp51_lt_p(out); i++) {
        fp51_subp(out);
    }
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static void
random_fp8_lt_p(fp8_t *out, uint64_t *state)
{
    fp_vec_t lane[8];

    for (int ch = 0; ch < 8; ch++) {
        random_fp51_lt_p(lane[ch], state);
    }
    fp_pack8(out, lane);
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static void
random_vfp2_lt_p(vfp2_t *out, uint64_t *state)
{
    random_fp8_lt_p(&out->re, state);
    random_fp8_lt_p(&out->im, state);
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static void
product_coord_2x(vfp2_t *out, const vfp2_t *product, int coord)
{
    __m512i idx;

    switch (coord) {
    case 0:
        idx = VSET(7, 7, 7, 7, 3, 3, 3, 3);
        break;
    case 1:
        idx = VSET(6, 6, 6, 6, 2, 2, 2, 2);
        break;
    case 2:
        idx = VSET(5, 5, 5, 5, 1, 1, 1, 1);
        break;
    default:
        idx = VSET(4, 4, 4, 4, 0, 0, 0, 0);
        break;
    }

    for (int i = 0; i < FP51_LIMBS; i++) {
        out->re.limb[i] = VPERMV(idx, product->re.limb[i]);
        out->im.limb[i] = VPERMV(idx, product->im.limb[i]);
    }
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static void
product_to_theta_2x_lazy_shape(theta_point_2x51_t *out,
                               const vfp2_t P[THETA_PRODUCT_2X_WORDS],
                               const vfp2_t N[THETA_MATRIX_COLUMNS])
{
    vfp2_t product, coord, acc, term;

    fp2_mul_8x1x1w(&product, &P[THETA_PRODUCT_LEFT], &P[THETA_PRODUCT_RIGHT]);
    product_coord_2x(&coord, &product, 0);
    fp2_mul_8x1x1w(&acc, &coord, &N[0]);
    product_coord_2x(&coord, &product, 1);
    fp2_mul_8x1x1w(&term, &coord, &N[1]);
    mp2_add_8x1x1w(&acc, &acc, &term);
    product_coord_2x(&coord, &product, 2);
    fp2_mul_8x1x1w(&term, &coord, &N[2]);
    mp2_add_8x1x1w(&acc, &acc, &term);
    product_coord_2x(&coord, &product, 3);
    fp2_mul_8x1x1w(&term, &coord, &N[3]);
    mp2_add_8x1x1w(&out->c, &acc, &term);
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static int
check_theta_square(void)
{
    uint64_t state = 0x4d595df4d0f33173ULL;

    for (int round = 0; round < 96; round++) {
        vfp2_t P[THETA_PRODUCT_2X_WORDS];
        vfp2_t N[THETA_MATRIX_COLUMNS];
        theta_point_2x51_t lazy, strict;
        vfp2_t reduced, sq_reduced, sq_strict, sq_lazy;

        random_vfp2_lt_p(&P[THETA_PRODUCT_LEFT], &state);
        random_vfp2_lt_p(&P[THETA_PRODUCT_RIGHT], &state);
        for (int i = 0; i < THETA_MATRIX_COLUMNS; i++) {
            random_vfp2_lt_p(&N[i], &state);
        }

        product_to_theta_2x_lazy_shape(&lazy, P, N);
        if (!vfp2_lt_np(&lazy.c, 8)) {
            printf("ProductToTheta2x lazy shape exceeded 8p round=%d\n", round);
            return 0;
        }

        strict = lazy;
        vfp2_reduce_lt8p_to_lt2p(&strict.c);
        reduced = lazy.c;
        vfp2_reduce_lt8p_to_lt4p(&reduced);
        if (!vfp2_lt_np(&reduced, 4)) {
            printf("ProductToTheta2x lazy reduction did not reach 4p round=%d\n", round);
            return 0;
        }

        fp2_sqr_8x1x1w(&sq_reduced, &reduced);
        fp2_sqr_8x1x1w(&sq_strict, &strict.c);
        fp2_sqr_8x1x1w(&sq_lazy, &lazy.c);
        if (!vfp2_equal_mod_p("ProductToTheta2x direct lazy sqr", &sq_lazy, &sq_strict) ||
            !fp8_lt_np(&sq_lazy.re, 7) || !fp8_lt_np(&sq_lazy.im, 6)) {
            printf("ProductToTheta S8 natural range or value mismatch\n");
            return 0;
        }
        if (!vfp2_equal_mod_p("ProductToTheta2x reduced lazy sqr", &sq_reduced, &sq_strict)) {
            printf("ProductToTheta2x lazy square mismatch round=%d\n", round);
            return 0;
        }
        if (!vfp2_lt_np(&sq_strict, 8)) {
            printf("ProductToTheta2x strict square output exceeded 8p round=%d\n", round);
            return 0;
        }
        if (!vfp2_lt_np(&sq_reduced, 8)) {
            printf("ProductToTheta2x reduced lazy square output exceeded 8p round=%d\n", round);
            return 0;
        }
    }
    return 1;
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static void
fp51_to_mpz(mpz_t out, const fp_vec_t in)
{
    mpz_set_ui(out, 0);
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        mpz_mul_2exp(out, out, FP51_RADIX);
        mpz_add_ui(out, out, in[i]);
    }
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static int
check_matrix_mul(void)
{
    uint64_t state = 0x768e291baf3465cdULL;
    mpz_t p, rinv, ar, ai, br, bi, want, tmp, got, bound;
    int ok = 1;

    mpz_inits(p, rinv, ar, ai, br, bi, want, tmp, got, bound, NULL);
    fp51_to_mpz(p, P51);
    mpz_set_ui(rinv, 1);
    mpz_mul_2exp(rinv, rinv, FP51_RADIX * FP51_LIMBS);
    mpz_invert(rinv, rinv, p);
    for (int round = 0; round < 1024 && ok; round++) {
        vfp2_t a, b, product, alias, matrix[4];
        fp_vec_t a_re[8], a_im[8], b_re[8], b_im[8], re[8], im[8];

        random_vfp2_lt_p(&a, &state);
        vfp2_add_p_times(&a, &a, 7);
        theta_chain_select_splitting_matrix_2x51(matrix, 1u << (round % 10));
        b = matrix[(round / 10) % 4];
        fp2_mul_8x1x1w(&product, &a, &b);
        if (!fp8_lt_np(&product.re, 2) ||
            !fp8_lt_np(&product.im, 2)) {
            ok = 0;
            break;
        }
        alias = a;
        fp2_mul_8x1x1w(&alias, &alias, &b);
        if (memcmp(&alias, &product, sizeof(product)) != 0) {
            ok = 0;
            break;
        }
        alias = b;
        fp2_mul_8x1x1w(&alias, &a, &alias);
        if (memcmp(&alias, &product, sizeof(product)) != 0) {
            ok = 0;
            break;
        }
        fp_unpack8(a_re, &a.re);
        fp_unpack8(a_im, &a.im);
        fp_unpack8(b_re, &b.re);
        fp_unpack8(b_im, &b.im);
        fp_unpack8(re, &product.re);
        fp_unpack8(im, &product.im);
        for (int lane = 0; lane < 8 && ok; lane++) {
            fp51_to_mpz(ar, a_re[lane]);
            fp51_to_mpz(ai, a_im[lane]);
            fp51_to_mpz(br, b_re[lane]);
            fp51_to_mpz(bi, b_im[lane]);
            for (int part = 0; part < 2; part++) {
                mpz_mul(want, ar, part == 0 ? br : bi);
                mpz_mul(tmp, ai, part == 0 ? bi : br);
                if (part == 0) {
                    mpz_sub(want, want, tmp);
                } else {
                    mpz_add(want, want, tmp);
                }
                mpz_mul(want, want, rinv);
                mpz_mod(want, want, p);
                fp51_to_mpz(got, part == 0 ? re[lane] : im[lane]);
                mpz_mul_ui(bound, p, 2);
                if (mpz_cmp(got, bound) >= 0) {
                    ok = 0;
                    break;
                }
                mpz_mod(got, got, p);
                if (mpz_cmp(got, want) != 0) {
                    ok = 0;
                    break;
                }
            }
        }
    }
    mpz_clears(p, rinv, ar, ai, br, bi, want, tmp, got, bound, NULL);
    printf("splitting matrix multiplication: 8192 inputs and aliases, GMP oracle %s\n", ok ? "PASS" : "FAIL");
    return ok;
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static int
consumer_chain_check(void)
{
    uint64_t state = 0x6894ced57a82b013ULL;
    unsigned wide_square = 0, wide_seed = 0;

    for (unsigned round = 0; round < 1024; round++) {
        vfp2_t a, b, wide, bounded, got, expected;
        fp8_t a4, b4, wide4, bounded4, got4, expected4;

        random_vfp2_lt_p(&a, &state);
        random_vfp2_lt_p(&b, &state);
        vfp2_add_p_times(&a, &a, 7);
        vfp2_add_p_times(&b, &b, 1);
        fp2_sqr_8x1x1w(&wide, &a);
        wide_square |= !vfp2_lt_np(&wide, 2);
        bounded = wide;
        vfp2_reduce_lt8p_to_lt2p(&bounded);
        fp2_mul_8x1x1w(&expected, &bounded, &b);
        fp2_mul_8x1x1w(&got, &wide, &b);
        if (!vfp2_lt_np(&got, 2) ||
            !vfp2_equal_mod_p("S8 -> M2", &got, &expected)) return 0;
        fp2_mul_8x1x1w(&wide, &wide, &b);
        if (memcmp(&wide, &got, sizeof(got)) != 0) return 0;

        fp8_near_p(&a4, 5 + round);
        fp8_near_p(&b4, 7 + round);
        fp8_add_p_times(&a4, &a4, 3);
        fp8_add_p_times(&b4, &b4, 3);
        fp2_mul_4x2x1w(&wide4, &a4, &b4);
        wide_seed |= !fp8_lt_np(&wide4, 2);
        fp_condsub_8x1w(&bounded4, &wide4, P51_X2);
        fp2_mul_4x2x1w(&expected4, &bounded4, &b4);
        fp2_mul_4x2x1w(&got4, &wide4, &b4);
        if (!fp8_lt_np(&got4, 2) ||
            !fp8_equal_mod_p("M4x4 -> M4", &got4, &expected4)) return 0;

        fp2_sqr4p_4x2x1w(&wide4, &a4);
        fp_condsub_8x1w(&bounded4, &wide4, P51_X2);
        fp8_add_p_times(&b4, &b4, 2);
        fp2_mul_4x2x1w(&expected4, &bounded4, &b4);
        fp2_mul_4x2x1w(&got4, &wide4, &b4);
        if (!fp8_lt_np(&got4, 2) ||
            !fp8_equal_mod_p("S4 -> M6", &got4, &expected4)) return 0;

        fp2_sqr2p_4x2x1w(&expected4, &bounded4);
        fp2_sqr4p_4x2x1w(&got4, &wide4);
        if (!fp8_lt_np(&got4, 2) ||
            !fp8_equal_mod_p("S4 -> S4", &got4, &expected4)) return 0;
    }
    if (!wide_square || !wide_seed) {
        printf("natural consumers did not exercise an intermediate above 2p\n");
        return 0;
    }
    printf("natural HD consumers: S8->M2, M4x4->M4, S4->M6/S4 PASS\n");
    return 1;
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static int
check_lifted_hd_inputs(void)
{
    uint64_t state = 0x387926ac154bd0efULL;

    for (int round = 0; round < 64; round++) {
        theta_point_2x51_t P, wide, I, lifted_I, expected, got, hp[9], hp_ref[9];
        vfp2_t p8[4], wide8[4], i8[4], expected8[4], got8[4];
        vfp2_t dual, null;
        random_vfp2_lt_p(&P.c, &state);
        random_vfp2_lt_p(&I.c, &state);
        random_vfp2_lt_p(&dual, &state);
        random_vfp2_lt_p(&null, &state);
        vfp2_add_p_times(&wide.c, &P.c, round & 7);
        vfp2_add_p_times(&lifted_I.c, &I.c, 4);
        for (int no_h = 0; no_h < 2; no_h++) {
            if (no_h) {
                generic_eval_2x_no_h(&expected, &P, &I);
                got = wide;
                generic_eval_2x_no_h(&got, &got, &lifted_I);
            } else {
                generic_eval_2x(&expected, &P, &I);
                got = wide;
                generic_eval_2x(&got, &got, &lifted_I);
            }
            if (!vfp2_equal_mod_p("lifted generic 2x", &got.c, &expected.c)) return 0;
            for (int count = 1; count <= 17; count++) {
                for (int slot = 0; slot < (count + 1) / 2; slot++) {
                    hp[slot] = wide;
                    hp_ref[slot] = P;
                }
                if (no_h) {
                    generic_eval_hp_no_h(hp_ref, count, &I);
                    generic_eval_hp_no_h(hp, count, &lifted_I);
                } else {
                    generic_eval_hp(hp_ref, count, &I);
                    generic_eval_hp(hp, count, &lifted_I);
                }
                for (int slot = 0; slot < (count + 1) / 2; slot++) {
                    if (!vfp2_equal_mod_p("lifted generic hp", &hp[slot].c, &hp_ref[slot].c)) return 0;
                }
            }
        }
        theta_dbl_2x(&expected, &P, &dual, &null);
        got = wide;
        theta_dbl_2x(&got, &got, &dual, &null);
        if (!vfp2_equal_mod_p("lifted theta dbl", &got.c, &expected.c)) return 0;
        for (int coord = 0; coord < 4; coord++) {
            random_vfp2_lt_p(&p8[coord], &state);
            vfp2_add_p_times(&wide8[coord], &p8[coord], (round + coord) & 7);
            i8[coord] = I.c;
        }
        generic_eval_8x(expected8, p8, i8);
        generic_eval_8x(got8, wide8, i8);
        for (int coord = 0; coord < 4; coord++) {
            if (!vfp2_equal_mod_p("lifted generic 8x", &got8[coord], &expected8[coord])) return 0;
        }
        generic_eval_4x(expected8, p8, i8);
        generic_eval_4x(got8, wide8, i8);
        for (int coord = 0; coord < 2; coord++) {
            if (!vfp2_equal_mod_p("lifted generic 4x", &got8[coord], &expected8[coord])) return 0;
        }
        generic_eval_4x_no_h(expected8, p8, i8);
        generic_eval_4x_no_h(got8, wide8, i8);
        for (int coord = 0; coord < 2; coord++) {
            if (!vfp2_equal_mod_p("lifted generic 4x no_h", &got8[coord], &expected8[coord])) return 0;
        }
    }
    printf("lifted HD inputs: 64 batches, 2x/4x/8x/dbl and hp sizes 1..17 PASS\n");
    return 1;
}
#endif

#if ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
int
hd_boundary_correctness(void)
{
    if (!check_matrix_mul() ||
        !consumer_chain_check() || !check_lifted_hd_inputs()) {
        return 1;
    }
    if (!check_theta_square()) {
        return 1;
    }

    printf("hd-boundary: r51p863 splitting matrix and lazy producer contracts passed\n");
    return 0;
}
#endif

#if !HD_RADIX52
static void
get_lane(mpz_t z, const fp8_t *a, int lane)
{
    mpz_set_ui(z, 0);
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        uint64_t v[8];
        _mm512_storeu_si512(v, a->limb[i]);
        mpz_mul_2exp(z, z, FP51_RADIX);
        mpz_add_ui(z, z, v[lane]);
    }
}
#endif

#if !HD_RADIX52
static int
check_hadamard(const fp8_t *r, const fp8_t *a, int stride, const mpz_t p)
{
    mpz_t x[4], want, got, bound;
    for (int j = 0; j < 4; j++) mpz_init(x[j]);
    mpz_inits(want, got, bound, NULL);
    mpz_mul_ui(bound, p, 8);
    int ok = 1;
    for (int i = 0; i < FP51_LIMBS; i++) {
        uint64_t v[8];
        _mm512_storeu_si512(v, r->limb[i]);
        for (int j = 0; j < 8; j++) ok &= v[j] <= FP51_MASK;
    }
    for (int group = 0; group < 2; group++) {
        const int top = stride == 1 ? 7 - 4 * group : 7 - group;
        for (int j = 0; j < 4; j++) get_lane(x[j], a, top - stride * j);
        for (int j = 0; j < 4; j++) {
            mpz_set(want, x[0]);
            for (int k = 1; k < 4; k++) {
                if (__builtin_parity((unsigned)(j & k))) mpz_sub(want, want, x[k]);
                else mpz_add(want, want, x[k]);
            }
            if (j) { mpz_addmul_ui(want, p, 4); }
            get_lane(got, r, top - stride * j);
            ok &= mpz_cmp(got, want) == 0 && mpz_sgn(got) >= 0 && mpz_cmp(got, bound) < 0;
        }
    }
    for (int j = 0; j < 4; j++) mpz_clear(x[j]);
    mpz_clears(want, got, bound, NULL);
    return ok;
}
#endif

#if !HD_RADIX52
int
hd_hadamard_correctness(void)
{
    mpz_t p, z;
    mpz_inits(p, z, NULL);
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        mpz_mul_2exp(p, p, FP51_RADIX); mpz_add_ui(p, p, P51[i]);
    }
    uint64_t state = 0x826137ab;
    for (int round = 0; round < 256; round++) {
        vfp2_t a, r, alias, saved;
        for (int part = 0; part < 2; part++) {
            fp8_t *v = part ? &a.im : &a.re;
            uint64_t limbs[FP51_LIMBS][8];
            for (int lane = 0; lane < 8; lane++) {
                if (round < 8) {
                    int choice = (round + lane + part) % 5;
                    mpz_set_ui(z, 0);
                    if (choice) mpz_set(z, p);
                    if (choice == 1) mpz_sub_ui(z, z, 1);
                    if (choice == 3) mpz_add_ui(z, z, 1);
                    if (choice == 4) { mpz_mul_ui(z, z, 2); mpz_sub_ui(z, z, 1); }
                    for (int i = 0; i < FP51_LIMBS; i++) {
                        limbs[i][lane] = mpz_get_ui(z) & FP51_MASK;
                        mpz_fdiv_q_2exp(z, z, FP51_RADIX);
                    }
                } else for (int i = 0; i < FP51_LIMBS; i++) {
                    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
                    limbs[i][lane] = i == FP51_LIMBS - 1 ? state % (2 * P51[i]) : state & FP51_MASK;
                }
            }
            for (int i = 0; i < FP51_LIMBS; i++) v->limb[i] = _mm512_loadu_si512(limbs[i]);
        }
        saved = a; alias = a;
        theta_hadamard_2x(&r, &a); theta_hadamard_2x(&alias, &alias);
        int ok = !memcmp(&a, &saved, sizeof a) && !memcmp(&r, &alias, sizeof r);
        ok &= check_hadamard(&r.re, &a.re, 1, p) && check_hadamard(&r.im, &a.im, 1, p);
        theta_hadamard_4x2x1w(&r.re, &a.re);
        alias.re = a.re; theta_hadamard_4x2x1w(&alias.re, &alias.re);
        ok &= !memcmp(&r.re, &alias.re, sizeof r.re) && check_hadamard(&r.re, &a.re, 2, p);
        if (!ok) { fprintf(stderr, "Hadamard raw range/layout/alias round=%d\n", round); mpz_clears(p, z, NULL); return 1; }
    }
    mpz_clears(p, z, NULL);
    puts("Hadamard: 256 boundary/random cases, raw H+4p, carried limbs, component/point isolation, aliases");
    return 0;
}
#endif

#if !HD_RADIX52
void
__wrap_xDBLADD_4x2x1x1w(vfp2_t *P, vfp2_t *Q, const vfp2_t *D, const vfp2_t *A)
{
    ladder_doublings++;
    __real_xDBLADD_4x2x1x1w(P, Q, D, A);
}
#endif

#if !HD_RADIX52
void
__wrap_gluing_dblw_iter(vfp2_t *out_xy, vfp2_t *out_tz,
                       const vfp2_t *xy, const vfp2_t *tz,
                       const vfp2_t *A, const fp8_t *inv3,
                       const vfp2_t *one, unsigned n)
{
    dblw_doublings += n;
    __real_gluing_dblw_iter(out_xy, out_tz, xy, tz, A, inv3, one, n);
}
#endif

#if !HD_RADIX52
int
hd_schedule(int argc, char **argv)
{
    schedule_fixture_t fixtures[3];
    if (!schedule_check(fixtures)) return 1;
    printf("SQIsign-on-ARM schedule correctness PASS backend=%s\n", BACKEND_NAME);
    return 0;
}
#endif

#ifdef HD_HAS_SCHEDULE
int hd_schedule(int, char **);
#endif
#ifdef HD_HAS_DBLW
int hd_hadamard_correctness(void);
#endif

int
main(int argc, char **argv)
{
    const char *selected = NULL, *count_text = NULL;
    int failed = 0, found = 0;
    if (argc > 1) {
        if (argc == 3 && !strcmp(argv[1], "--all")) {
            count_text = argv[2];
        } else {
            if ((argc != 3 && argc != 4) || strcmp(argv[1], "--case")) return 2;
            selected = argv[2];
            if (argc == 4) {
                if (strcmp(selected, "generic") && strcmp(selected, "dispatch")) return 2;
                count_text = argv[3];
            }
        }
    }
    if (count_text) {
        char *end;
        errno = 0;
        unsigned long count = strtoul(count_text, &end, 10);
        if (errno || *end || !count || count > CHAIN_FULL_FIXTURE_CASES) return 2;
        chain_cases = (unsigned)count;
    }
    if (selected && !strcmp(selected, "dispatch")) selected = "generic";
    const struct { const char *name; int (*run)(void); } cases[] = {
        { "generic", hd_generic_correctness },
        { "gluing", hd_gluing_correctness },
#ifdef HD_HAS_LVL5_CONTRACTS
        { "boundary", hd_boundary_correctness },
#endif
#ifdef HD_HAS_DBLW
        { "hadamard", hd_hadamard_correctness },
#endif
    };
    for (unsigned i = 0; i < sizeof(cases)/sizeof(cases[0]); i++) {
        if (selected && strcmp(selected, cases[i].name)) continue;
        int status = cases[i].run();
        printf("HD %s: %s\n", cases[i].name, status ? "FAIL" : "PASS");
        failed |= status; found = 1;
    }
#ifdef HD_HAS_SCHEDULE
    if (!selected || !strcmp(selected, "schedule")) {
        char *args[] = { "schedule", NULL };
        failed |= hd_schedule(1, args); found = 1;
    }
#endif
    return found ? !!failed : 2;
}
