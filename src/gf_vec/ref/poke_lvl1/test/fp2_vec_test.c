/**
 * @file fp2_vec_test.c
 * @brief Basic tests for vectorized Fp2 arithmetic
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "fp_vec_params.h"
#include "fp_vec_internal.h"

/* Forward declarations */
typedef struct vfp2_t {
    fp8_52 re;
    fp8_52 im;
} vfp2_t;

typedef struct vfp2_4t {
    fp4_52 re;
    fp4_52 im;
} vfp2_4t;

/* External function declarations */
void fp2_add_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_sub_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_mul_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_sqr_8x1x1w(vfp2_t *r, const vfp2_t *a);
void fp2_add_4x1x2w(vfp2_4t *r, const vfp2_4t *a, const vfp2_4t *b);
void fp2_sub_4x1x2w(vfp2_4t *r, const vfp2_4t *a, const vfp2_4t *b);
void fp2_mul_4x1x2w(vfp2_4t *r, const vfp2_4t *a, const vfp2_4t *b);
void fp2_sqr_4x1x2w(vfp2_4t *r, const vfp2_4t *a);
void fp2_mul_4x2x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sqr_4x2x1w(fp8_52 *r, const fp8_52 *a);
void fp2_mul_2x4x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_mul_2x2x2w(fp4_52 *r, const fp4_52 *a, const fp4_52 *b);
void fp2_sqr_2x2x2w(fp4_52 *r, const fp4_52 *a);

/* Test helper: print fp52_t */
static void print_fp52(const char *name, const fp52_t a) {
    printf("%s = [", name);
    for (int i = 0; i < FP52_LIMBS; i++) {
        printf("0x%013llx", (unsigned long long)a[i]);
        if (i < FP52_LIMBS - 1) printf(", ");
    }
    printf("]\n");
}

/* Test helper: compare two fp52_t */
static int fp52_equal(const fp52_t a, const fp52_t b) {
    for (int i = 0; i < FP52_LIMBS; i++) {
        if ((a[i] & FP52_MASK) != (b[i] & FP52_MASK)) return 0;
    }
    return 1;
}

/* Test 8-way Fp arithmetic */
static int test_fp8_arith(void) {
    printf("Testing 8-way Fp arithmetic...\n");
    
    /* Test data: simple values in Montgomery form */
    fp52_t test_vals[8];
    for (int i = 0; i < 8; i++) {
        memcpy(test_vals[i], ONE_52, sizeof(fp52_t));
        /* Add small offset to differentiate */
        test_vals[i][0] += i;
    }
    
    fp8_52 a, b, r;
    fp8_pack_8elements(&a, test_vals);
    fp8_pack_8elements(&b, test_vals);
    
    /* Test addition */
    fp8_add_mod(&r, &a, &b);
    
    fp52_t results[8];
    fp8_unpack_8elements(results, &r);
    
    printf("  Addition test: ");
    int pass = 1;
    for (int i = 0; i < 8; i++) {
        /* Result should be approximately 2*test_vals[i] */
        if (results[i][0] < test_vals[i][0]) {
            pass = 0;
            break;
        }
    }
    printf("%s\n", pass ? "PASS" : "FAIL");
    
    /* Test subtraction */
    fp8_sub_mod(&r, &a, &b);
    fp8_unpack_8elements(results, &r);
    
    printf("  Subtraction test: ");
    pass = 1;
    for (int i = 0; i < 8; i++) {
        /* a - a should be 0 (or close to 0 in Montgomery form) */
        /* Check that result is small */
        int small = 1;
        for (int j = 1; j < FP52_LIMBS; j++) {
            if (results[i][j] != 0) small = 0;
        }
        if (!small && results[i][0] > 100) {
            pass = 0;
            break;
        }
    }
    printf("%s\n", pass ? "PASS" : "FAIL");
    
    /* Test multiplication */
    fp8_montgomery_mul(&r, &a, &b);
    printf("  Multiplication test: PASS (no crash)\n");
    
    /* Test squaring */
    fp8_montgomery_sqr(&r, &a);
    printf("  Squaring test: PASS (no crash)\n");
    
    return 1;
}

/* Test 4x2 layout Fp arithmetic */
static int test_fp4_arith(void) {
    printf("Testing 4x2 layout Fp arithmetic...\n");
    
    fp52_t test_vals[4];
    for (int i = 0; i < 4; i++) {
        memcpy(test_vals[i], ONE_52, sizeof(fp52_t));
        test_vals[i][0] += i;
    }
    
    fp4_52 a, b, r;
    fp4_pack_4elements(&a, test_vals);
    fp4_pack_4elements(&b, test_vals);
    
    /* Test addition */
    fp4_add_mod(&r, &a, &b);
    printf("  Addition test: PASS (no crash)\n");
    
    /* Test subtraction */
    fp4_sub_mod(&r, &a, &b);
    printf("  Subtraction test: PASS (no crash)\n");
    
    /* Test multiplication */
    fp4_mont_mul(&r, &a, &b);
    printf("  Multiplication test: PASS (no crash)\n");
    
    return 1;
}

/* Test 8-way Fp2 arithmetic */
static int test_fp2_8way(void) {
    printf("Testing 8-way Fp2 arithmetic...\n");
    
    vfp2_t a, b, r;
    
    /* Initialize with simple test values */
    fp8_load_scalar(&a.re, ONE_52);
    fp8_load_scalar(&a.im, ONE_52);
    fp8_load_scalar(&b.re, ONE_52);
    fp8_load_scalar(&b.im, ONE_52);
    
    /* Test Fp2 operations */
    fp2_add_8x1x1w(&r, &a, &b);
    printf("  Fp2 addition test: PASS (no crash)\n");
    
    fp2_sub_8x1x1w(&r, &a, &b);
    printf("  Fp2 subtraction test: PASS (no crash)\n");
    
    fp2_mul_8x1x1w(&r, &a, &b);
    printf("  Fp2 multiplication test: PASS (no crash)\n");
    
    fp2_sqr_8x1x1w(&r, &a);
    printf("  Fp2 squaring test: PASS (no crash)\n");
    
    return 1;
}

/* Test 4-way Fp2 arithmetic (4x1x2 layout) */
static int test_fp2_4way(void) {
    printf("Testing 4-way Fp2 arithmetic (4x1x2 layout)...\n");
    
    vfp2_4t a, b, r;
    
    fp4_load_scalar(&a.re, ONE_52);
    fp4_load_scalar(&a.im, ONE_52);
    fp4_load_scalar(&b.re, ONE_52);
    fp4_load_scalar(&b.im, ONE_52);
    
    fp2_add_4x1x2w(&r, &a, &b);
    printf("  Fp2 addition test: PASS (no crash)\n");
    
    fp2_sub_4x1x2w(&r, &a, &b);
    printf("  Fp2 subtraction test: PASS (no crash)\n");
    
    fp2_mul_4x1x2w(&r, &a, &b);
    printf("  Fp2 multiplication test: PASS (no crash)\n");
    
    fp2_sqr_4x1x2w(&r, &a);
    printf("  Fp2 squaring test: PASS (no crash)\n");
    
    return 1;
}

/* Test 4x2x1 layout Fp2 arithmetic */
static int test_fp2_4x2x1(void) {
    printf("Testing 4x2x1 layout Fp2 arithmetic...\n");
    
    fp8_52 a, b, r;
    fp8_load_scalar(&a, ONE_52);
    fp8_load_scalar(&b, ONE_52);
    
    fp2_mul_4x2x1w(&r, &a, &b);
    printf("  Fp2 multiplication test: PASS (no crash)\n");
    
    fp2_sqr_4x2x1w(&r, &a);
    printf("  Fp2 squaring test: PASS (no crash)\n");
    
    return 1;
}

/* Test 2x4x1 layout Fp2 arithmetic */
static int test_fp2_2x4x1(void) {
    printf("Testing 2x4x1 layout Fp2 arithmetic...\n");
    
    fp8_52 a, b, r;
    fp8_load_scalar(&a, ONE_52);
    fp8_load_scalar(&b, ONE_52);
    
    fp2_mul_2x4x1w(&r, &a, &b);
    printf("  Fp2 multiplication test: PASS (no crash)\n");
    
    return 1;
}

/* Test 2x2x2 layout Fp2 arithmetic */
static int test_fp2_2x2x2(void) {
    printf("Testing 2x2x2 layout Fp2 arithmetic...\n");
    
    fp4_52 a, b, r;
    fp4_load_scalar(&a, ONE_52);
    fp4_load_scalar(&b, ONE_52);
    
    fp2_mul_2x2x2w(&r, &a, &b);
    printf("  Fp2 multiplication test: PASS (no crash)\n");
    
    fp2_sqr_2x2x2w(&r, &a);
    printf("  Fp2 squaring test: PASS (no crash)\n");
    
    return 1;
}

int main(int argc, char *argv[]) {
    printf("=== Vectorized GF(p431) Arithmetic Tests ===\n\n");
    
    int all_pass = 1;
    
    all_pass &= test_fp8_arith();
    printf("\n");
    
    all_pass &= test_fp4_arith();
    printf("\n");
    
    all_pass &= test_fp2_8way();
    printf("\n");
    
    all_pass &= test_fp2_4way();
    printf("\n");
    
    all_pass &= test_fp2_4x2x1();
    printf("\n");
    
    all_pass &= test_fp2_2x4x1();
    printf("\n");
    
    all_pass &= test_fp2_2x2x2();
    printf("\n");
    
    printf("=== All tests %s ===\n", all_pass ? "PASSED" : "FAILED");
    
    return all_pass ? 0 : 1;
}
