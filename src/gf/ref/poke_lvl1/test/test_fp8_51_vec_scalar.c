#include "test_radix51_common.h"

#include <stdlib.h>
#include "../../../test/biased-sub-test.h"

static int
run_case(const fp_t *a64, const fp_t *b64, const char *label)
{
    fp_t expected, expected_sqr, got;
    fp_vec_t a51, b51, lanes[8], out[8];
    fp8_t va, vb, vr;

    fp_add(&expected, a64, b64);
    r51_from64(&a51, a64);
    r51_from64(&b51, b64);
    for (int i = 0; i < 8; i++) {
        r51_copy(lanes[i], a51);
    }
    test_fp8_pack_8elements(&va, lanes);
    for (int i = 0; i < 8; i++) {
        r51_copy(lanes[i], b51);
    }
    test_fp8_pack_8elements(&vb, lanes);

    mp8_add(&vr, &va, &vb);
    fp8_cond_sub_const(&vr, &vr, P51_X2);
    fp8_cond_sub_const(&vr, &vr, P51);
    test_fp8_unpack_8elements(out, &vr);
    r51_to64(&got, &out[0]);
    if (!r51_fp_equal(&got, &expected)) {
        printf("[FAIL] %s add\n", label);
        return 0;
    }

    fp_sub(&expected, a64, b64);
    fp8_sub_add2p(&vr, &va, &vb);
    fp8_cond_sub_const(&vr, &vr, P51_X2);
    fp8_cond_sub_const(&vr, &vr, P51);
    test_fp8_unpack_8elements(out, &vr);
    r51_to64(&got, &out[0]);
    if (!r51_fp_equal(&got, &expected)) {
        printf("[FAIL] %s sub\n", label);
        return 0;
    }

    fp_mul(&expected, a64, b64);
    fp8_montgomery_mul(&vr, &va, &vb);
    test_fp8_unpack_8elements(out, &vr);
    r51_to64(&got, &out[0]);
    if (!r51_fp_equal(&got, &expected)) {
        printf("[FAIL] %s mul\n", label);
        return 0;
    }

    fp_sqr(&expected_sqr, a64);
    fp8_montgomery_mul(&vr, &va, &va);
    test_fp8_unpack_8elements(out, &vr);
    r51_to64(&got, &out[0]);
    if (!r51_fp_equal(&got, &expected_sqr)) {
        printf("[FAIL] %s sqr\n", label);
        return 0;
    }

    return 1;
}

int
main(int argc, char **argv)
{
    size_t loops = 32;
    size_t mismatches = !test_biased_sub_carries();
    fp_t a, b;

    if (argc > 1) {
        loops = (size_t)strtoul(argv[1], NULL, 10);
        if (loops == 0) {
            loops = 32;
        }
    }

    fp_set_zero(&a);
    fp_set_zero(&b);
    mismatches += !run_case(&a, &b, "zero");

    fp_set_one(&a);
    fp_set_one(&b);
    mismatches += !run_case(&a, &b, "one");

    fp_sub(&a, (fp_t *)&ZERO, (fp_t *)&ONE);
    fp_sub(&b, (fp_t *)&ZERO, (fp_t *)&ONE);
    mismatches += !run_case(&a, &b, "p-1");

    for (size_t i = 0; i < loops; i++) {
        char label[80];
        r51_set_fp(&a, 0x9e3779b97f4a7c15ULL * (i + 1));
        r51_set_fp(&b, 0xbf58476d1ce4e5b9ULL * (i + 3));
        snprintf(label, sizeof(label), "deterministic-%zu", i);
        mismatches += !run_case(&a, &b, label);
    }

    if (mismatches != 0) {
        printf("fp8_vec_scalar mismatch count: %zu\n", mismatches);
        return 1;
    }
    printf("fp8_vec_scalar: all checks passed (%zu deterministic vectors)\n", loops);
    return 0;
}
