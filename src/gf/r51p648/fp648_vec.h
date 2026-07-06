#ifndef FP648_VEC_H
#define FP648_VEC_H

#include "fp648_vec_params.h"
#include "fp648_r51_vec.h"
#include "fp2_r51_vec.h"

#define mp8_add mp8_51_add
#define mp8_add_const mp8_51_add_const
#define mp8_sub_noborrow mp8_51_sub_noborrow

#define fp8_load_scalar fp8_51_load
#define fp8_pack_8elements fp8_51_pack
#define fp8_unpack_8elements fp8_51_unpack
#define fp8_mul_product fp8_51_product
#define fp8_product_normalize_mod_pR fp8_51_prod_norm
#define fp8_montgomery_mul fp8_51_mul
#define fp8_sqr_product fp8_51_sqr_product
#define fp8_rdc fp8_51_rdc
#define fp8_rdc_signed fp8_51_rdc_signed
#define fp8_rdcsgn fp8_51_rdcsgn
#define fp8_montgomery_sqr fp8_51_sqr
#define fp8_add_raw_carry fp8_51_add_raw
#define fp8_sub_add2p fp8_51_sub_add2p
#define fp8_sub_add4p fp8_51_sub_add4p
#define fp8_sub_add8p fp8_51_sub_add8p
#define fp8_cond_sub_p fp8_51_cond_subp
#define fp8_cond_sub_2p fp8_51_cond_sub2p
#define fp8_cond_sub_4p fp8_51_cond_sub4p
#define fp8_add_mod fp8_51_add
#define fp8_sub_mod fp8_51_sub

#define fp4_pack_4elements fp4_51_pack
#define fp4_unpack_4elements fp4_51_unpack
#define fp4_mul_product fp4_51_product
#define fp4_sqr_product fp4_51_sqr_product
#define fp4_rdc fp4_51_rdc
#define fp4_rdcsgn fp4_51_rdcsgn
#define fp4_mont_mul fp4_51_mul
#define fp4_montgomery_sqr fp4_51_sqr
#define fp4_load_scalar fp4_51_load
#define fp4_cond_sub_p fp4_51_cond_subp
#define fp4_add_raw fp4_51_add_raw
#define fp4_sub_raw fp4_51_sub_raw
#define fp4_add_mod fp4_51_add
#define fp4_sub_mod fp4_51_sub
#define fp4_cond_addp fp4_51_cond_addp

#define fp2_add_8x1x1w fp2_51_add8x1x1
#define fp2_sub_8x1x1w fp2_51_sub8x1x1
#define fp2_mul_8x1x1w fp2_51_mul8x1x1
#define fp2_mul_8x1x1w_2rdc fp2_51_mul8x1x1_2rdc
#define fp2_sqr_8x1x1w fp2_51_sqr8x1x1
#define fp2_add_8x1x1w_raw fp2_51_add8x1x1_raw
#define fp2_sub_8x1x1w_add2p fp2_51_sub8x1x1_add2p
#define fp2_sub_8x1x1w_add4p fp2_51_sub8x1x1_add4p

#define fp2_add_4x2x1w fp2_51_add4x2x1
#define fp2_sub_4x2x1w fp2_51_sub4x2x1
#define fp2_mul_4x2x1w fp2_51_mul4x2x1
#define fp2_mul_4x2x1w_1rdc fp2_51_mul4x2x1_1rdc
#define fp2_sqr_4x2x1w fp2_51_sqr4x2x1
#define fp2_add_4x2x1w_raw fp2_51_add4x2x1_raw
#define fp2_sub_4x2x1w_add2p fp2_51_sub4x2x1_add2p
#define fp2_sub_4x2x1w_add4p fp2_51_sub4x2x1_add4p

#define fp2_add_2x4x1w fp2_51_add2x4x1
#define fp2_sub_2x4x1w fp2_51_sub2x4x1
#define fp2_mul_2x4x1w fp2_51_mul2x4x1
#define fp2_sqr_2x4x1w fp2_51_sqr2x4x1
#define fp2_add_2x4x1w_raw fp2_51_add2x4x1_raw
#define fp2_sub_2x4x1w_add2p fp2_51_sub2x4x1_add2p
#define fp2_sub_2x4x1w_add4p fp2_51_sub2x4x1_add4p

#define fp2_mul_2x2x2w fp2_51_mul2x2x2
#define fp2_sqr_2x2x2w fp2_51_sqr2x2x2

#endif
