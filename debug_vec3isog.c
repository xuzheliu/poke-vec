// Minimal test to debug vec_3isog all-zero issue
// Compile: clang -I. -Isrc/gf/ref/include -Isrc/ec/ref/include -Isrc/precomp/ref/poke_lvl1/include -Isrc/common/generic/include -Isrc/intbig/ref/generic/include -Isrc/gf_vec/ref/include -Isrc/gf/ref/poke_lvl1 -Isrc/gf_vec/ref/poke_lvl1 -o debug_vec3isog debug_vec3isog.c build-debug/src/gf_vec/ref/poke_lvl1/libpoke_gf_vec_poke_lvl1.a build-debug/src/ec/ref/poke_lvl1/libpoke_ec_poke_lvl1.a build-debug/src/precomp/ref/poke_lvl1/libpoke_precomp_poke_lvl1.a build-debug/src/common/generic/libpoke_common_sys.a build-debug/src/intbig/ref/generic/libpoke_intbig_generic.a -lgmp -mavx512f -mavx512ifma -O0 -g

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "curve.h"
#include "ec.h"
#include "fp2.h"

// Helper to check if fp52_t is all zero
int fp52_is_zero(fp52_t a) {
    for (int i = 0; i < 9; i++) {
        if (a[i] != 0) return 0;
    }
    return 1;
}

// Helper to check if ec_point_52t is all zero
int point52_is_zero(ec_point_52t *P) {
    return fp52_is_zero(P->X.re) && fp52_is_zero(P->X.im) && 
           fp52_is_zero(P->Z.re) && fp52_is_zero(P->Z.im);
}

// Print fp52_t
void print_fp52(const char *name, fp52_t a) {
    printf("%s = [", name);
    for (int i = 0; i < 9; i++) {
        printf("0x%013llx%s", (unsigned long long)a[i], i < 8 ? ", " : "");
    }
    printf("]\n");
}

// Print ec_point_52t
void print_point52(const char *name, ec_point_52t *P) {
    printf("%s:\n", name);
    print_fp52("  X.re", P->X.re);
    print_fp52("  X.im", P->X.im);
    print_fp52("  Z.re", P->Z.re);
    print_fp52("  Z.im", P->Z.im);
}

// Simplified vec_3isog with checkpoints
void vec_3isog_debug(ec_point_52t *R, ec_point_52t *A24, ec_point_52t *pts, uint8_t e) {
    printf("\n=== vec_3isog_debug called with e=%d ===\n", e);
    
    printf("\n--- Input check ---\n");
    printf("R is %s\n", point52_is_zero(R) ? "ZERO" : "non-zero");
    printf("A24 is %s\n", point52_is_zero(A24) ? "ZERO" : "non-zero");
    if (!point52_is_zero(R)) {
        print_point52("Input R", R);
    }
    
    fp4_52 vR, C24_A24plus, coeff1_0;
    int i;
    ec_point_52t R_tmp;
    vfp2_t coeff[2];
    vpoint_proj_t P;
    fp52_t cf00, cf01, cf10, cf11;
    
    // Initialize C24_A24plus
    printf("\n--- Initializing C24_A24plus ---\n");
    for (i = 0; i < 5; i++) {
        C24_A24plus.zmm[i] = _SET(
            (i+5<9 ? A24->Z.im[i+5] : 0), A24->Z.im[i],
            (i+5<9 ? A24->Z.re[i+5] : 0), A24->Z.re[i],
            (i+5<9 ? A24->X.im[i+5] : 0), A24->X.im[i],
            (i+5<9 ? A24->X.re[i+5] : 0), A24->X.re[i]
        );
    }
    printf("C24_A24plus initialized\n");
    
    // Initialize P
    printf("\n--- Initializing P (8-way vector) ---\n");
    for (i = 0; i < FP52_LIMBS; i++) {
        P.X.re.limb[i] = _SET(pts[0].X.re[i], pts[1].X.re[i], pts[2].X.re[i], pts[3].X.re[i],
                              pts[4].X.re[i], pts[5].X.re[i], R->X.re[i], 0);
        P.X.im.limb[i] = _SET(pts[0].X.im[i], pts[1].X.im[i], pts[2].X.im[i], pts[3].X.im[i],
                              pts[4].X.im[i], pts[5].X.im[i], R->X.im[i], 0);
        P.Z.re.limb[i] = _SET(pts[0].Z.re[i], pts[1].Z.re[i], pts[2].Z.re[i], pts[3].Z.re[i],
                              pts[4].Z.re[i], pts[5].Z.re[i], R->Z.re[i], 0);
        P.Z.im.limb[i] = _SET(pts[0].Z.im[i], pts[1].Z.im[i], pts[2].Z.im[i], pts[3].Z.im[i],
                              pts[4].Z.im[i], pts[5].Z.im[i], R->Z.im[i], 0);
    }
    printf("P initialized\n");
    
    // Main loop - only do first iteration for debugging
    printf("\n=== Starting main loop (will run only first iteration for debug) ===\n");
    for (int row = 0; row < 1; row++) {  // Only first iteration
        printf("\n--- Iteration row=%d ---\n", row);
        
        // Update vR
        printf("Updating vR from R...\n");
        for (i = 0; i < 5; i++) {
            vR.zmm[i] = _SET(
                (i+5<9 ? R->X.im[i+5] : 0), R->X.im[i],
                (i+5<9 ? R->X.re[i+5] : 0), R->X.re[i],
                (i+5<9 ? R->Z.im[i+5] : 0), R->Z.im[i],
                (i+5<9 ? R->Z.re[i+5] : 0), R->Z.re[i]
            );
        }
        printf("vR updated\n");
        
        // xTPLe
        printf("Calling xTPLe(e-row-1=%d)...\n", e-row-1);
        xTPLe(&vR, &R_tmp, &C24_A24plus, e-row-1);
        printf("xTPLe done. R_tmp is %s\n", point52_is_zero(&R_tmp) ? "ZERO" : "non-zero");
        if (!point52_is_zero(&R_tmp)) {
            print_point52("R_tmp after xTPLe", &R_tmp);
        }
        
        // get_3_isog
        printf("\nCalling get_3_isog_1x2x2x2w...\n");
        get_3_isog_1x2x2x2w(&vR, &C24_A24plus, &coeff1_0);
        printf("get_3_isog_1x2x2x2w done\n");
        
        // Extract coefficients
        printf("\nExtracting coefficients...\n");
        get_channel_4x2w(cf00, &coeff1_0, 0);
        get_channel_4x2w(cf01, &coeff1_0, 2);
        get_channel_4x2w(cf10, &coeff1_0, 4);
        get_channel_4x2w(cf11, &coeff1_0, 6);
        printf("cf00 is %s\n", fp52_is_zero(cf00) ? "ZERO" : "non-zero");
        printf("cf01 is %s\n", fp52_is_zero(cf01) ? "ZERO" : "non-zero");
        printf("cf10 is %s\n", fp52_is_zero(cf10) ? "ZERO" : "non-zero");
        printf("cf11 is %s\n", fp52_is_zero(cf11) ? "ZERO" : "non-zero");
        
        // Broadcast coefficients
        for (i = 0; i < FP52_LIMBS; i++) {
            coeff[0].re.limb[i] = VSET1(cf00[i]);
            coeff[0].im.limb[i] = VSET1(cf01[i]);
            coeff[1].re.limb[i] = VSET1(cf10[i]);
            coeff[1].im.limb[i] = VSET1(cf11[i]);
        }
        printf("Coefficients broadcasted\n");
        
        // eval_3_isog
        printf("\nCalling eval_3_isog_8x1x1w...\n");
        eval_3_isog_8x1x1x1w(&P, coeff);
        printf("eval_3_isog_8x1x1w done\n");
        
        // Extract R from lane 1
        printf("\nExtracting new R from lane 1...\n");
        get_channel_8x1w(R->X.re, &P.X.re, 1);
        get_channel_8x1w(R->X.im, &P.X.im, 1);
        get_channel_8x1w(R->Z.re, &P.Z.re, 1);
        get_channel_8x1w(R->Z.im, &P.Z.im, 1);
        printf("New R is %s\n", point52_is_zero(R) ? "ZERO" : "non-zero");
        if (!point52_is_zero(R)) {
            print_point52("New R", R);
        }
    }
    
    printf("\n=== vec_3isog_debug finished ===\n");
}

int main() {
    printf("Debug vec_3isog - Checking for all-zero output\n");
    printf("FP52_LIMBS = %d\n", FP52_LIMBS);
    
    // Create test inputs (non-zero)
    ec_point_52t R, A24, pts[6];
    
    // Initialize with simple non-zero values
    memset(&R, 0, sizeof(R));
    memset(&A24, 0, sizeof(A24));
    memset(pts, 0, sizeof(pts));
    
    // Set R to a simple non-zero point (affine point with Z=1)
    R.X.re[0] = 0x123456789ABCDEF;
    R.X.im[0] = 0x0;
    R.Z.re[0] = 0x1;  // Z=1 for affine
    R.Z.im[0] = 0x0;
    
    // Set A24 (A+2C:4C format)
    A24.X.re[0] = 0x2;  // A+2C
    A24.Z.re[0] = 0x4;  // 4C
    
    // Set pts to simple values
    for (int i = 0; i < 6; i++) {
        pts[i].X.re[0] = 0x100 + i;
        pts[i].Z.re[0] = 0x1;
    }
    
    printf("\n=== Test Inputs ===\n");
    print_point52("R (kernel)", &R);
    print_point52("A24 (curve)", &A24);
    
    // Call debug version
    vec_3isog_debug(&R, &A24, pts, 3);  // e=3 for quick test
    
    printf("\n=== Final Results ===\n");
    print_point52("R (after)", &R);
    for (int i = 0; i < 6; i++) {
        char name[32];
        sprintf(name, "pts[%d]", i);
        printf("pts[%d] is %s\n", i, point52_is_zero(&pts[i]) ? "ZERO" : "non-zero");
    }
    
    return 0;
}