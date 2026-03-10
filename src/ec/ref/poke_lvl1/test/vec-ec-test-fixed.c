
    // Call scalar version
    ec_curve_t EB_scalar;
    ec_eval_three(&EB_scalar, &isog, scalar_pts, 6);
    
    // === Prepare vector version input ===
    // Convert kernel point to 52-bit representation
    ec_point_52t K_vec;
    ec64to52(&K_vec, &isog.ker_plus);
    
    // Compute A24 from curve and convert to 52-bit
    ec_point_t A24_64;
    AC_to_A24(&A24_64, &isog.curve);
    ec_point_52t A24_vec;
    ec64to52(&A24_vec, &A24_64);
    
    // Convert points to 52-bit representation
    ec_point_52t vec_pts[6];
    for (int i = 0; i < 6; i++) {
        ec64to52(&vec_pts[i], &scalar_pts_copy[i]);
    }
    
    // Call vector version
    printf("  [DEBUG] Before vec_3isog: K_vec check...\n");
    int k_zero = 1;
    for (int i = 0; i < FP52_LIMBS; i++) {
        if (K_vec.X.re[i] != 0 || K_vec.X.im[i] != 0 || K_vec.Z.re[i] != 0 || K_vec.Z.im[i] != 0) {
            k_zero = 0; break;
        }
    }
    printf("  [DEBUG] K_vec is %s\n", k_zero ? "ALL ZERO" : "non-zero");
    
    vec_3isog(&K_vec, &A24_vec, vec_pts, POWER_OF_3);
    
    printf("  [DEBUG] After vec_3isog: checking vec_pts[0]...\n");
    int pt_zero = 1;
    for (int i = 0; i < FP52_LIMBS; i++) {
        if (vec_pts[0].X.re[i] != 0 || vec_pts[0].X.im[i] != 0) {
            pt_zero = 0; break;
        }
    }
    printf("  [DEBUG] vec_pts[0].X is %s\n", pt_zero ? "ALL ZERO" : "non-zero");
    
    // Convert results back to 64-bit
    ec_point_t vec_result[6];
    for (int i = 0; i < 6; i++) {
        ec52to64(&vec_result[i], &vec_pts[i]);
    }
    
    // === Compare results ===
    int pass = 1;
    for (int i = 0; i < 6; i++) {
        if (!cmp_point(&scalar_pts[i], &vec_result[i])) {
            printf("FAIL (point %d mismatch)\n", i);
            print_point("  scalar", &scalar_pts[i]);
            print_point("  vector", &vec_result[i]);
            pass = 0;
            break;
        }
    }
    
    if (pass) {
        printf("PASS\n");
    }
    return pass;
}
