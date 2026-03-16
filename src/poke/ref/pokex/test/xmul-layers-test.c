#include "poke.h"

#include "curve.h"
#include "curve_extras.h"
#include "endomorphism_action.h"
#include "fp2.h"
#include "torsion_constants.h"

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void
fp2_64to52_local(fp2_52t *out, const fp2_t *in)
{
    mp_64to52(&out->re, &in->re);
    mp_64to52(&out->im, &in->im);
}

static void
fp2_52to64_local(fp2_t *out, const fp2_52t *in)
{
    mp_52to64(&out->re, &in->re);
    mp_52to64(&out->im, &in->im);
}

static int
fp2_52_all_zero(const fp2_52t *a)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        if (a->re[i] != 0 || a->im[i] != 0) {
            return 0;
        }
    }
    return 1;
}

static int
point52_all_zero(const ec_point_52t *p)
{
    return fp2_52_all_zero(&p->X) && fp2_52_all_zero(&p->Z);
}

static void
pack_vfp2_4(vfp2_4t *v,
            const fp2_52t *a0,
            const fp2_52t *a1,
            const fp2_52t *a2,
            const fp2_52t *a3)
{
    fp52_t re[4], im[4];

    memcpy(re[0], a0->re, sizeof(fp52_t));
    memcpy(im[0], a0->im, sizeof(fp52_t));
    memcpy(re[1], a1->re, sizeof(fp52_t));
    memcpy(im[1], a1->im, sizeof(fp52_t));
    memcpy(re[2], a2->re, sizeof(fp52_t));
    memcpy(im[2], a2->im, sizeof(fp52_t));
    memcpy(re[3], a3->re, sizeof(fp52_t));
    memcpy(im[3], a3->im, sizeof(fp52_t));

    fp4_pack_4elements(&v->re, re);
    fp4_pack_4elements(&v->im, im);
}

static void
unpack_vfp2_4(fp2_52t *a0,
              fp2_52t *a1,
              fp2_52t *a2,
              fp2_52t *a3,
              const vfp2_4t *v)
{
    fp52_t re[4], im[4];

    fp4_unpack_4elements(re, &v->re);
    fp4_unpack_4elements(im, &v->im);

    memcpy(a0->re, re[0], sizeof(fp52_t));
    memcpy(a0->im, im[0], sizeof(fp52_t));
    memcpy(a1->re, re[1], sizeof(fp52_t));
    memcpy(a1->im, im[1], sizeof(fp52_t));
    memcpy(a2->re, re[2], sizeof(fp52_t));
    memcpy(a2->im, im[2], sizeof(fp52_t));
    memcpy(a3->re, re[3], sizeof(fp52_t));
    memcpy(a3->im, im[3], sizeof(fp52_t));
}

static void
pack_vpoint4(vpoint_proj_4t *r,
             const ec_point_52t *p0,
             const ec_point_52t *p1,
             const ec_point_52t *p2,
             const ec_point_52t *p3)
{
    pack_vfp2_4(&r->X, &p0->X, &p1->X, &p2->X, &p3->X);
    pack_vfp2_4(&r->Z, &p0->Z, &p1->Z, &p2->Z, &p3->Z);
}

static void
unpack_vpoint4(ec_point_52t *p0,
               ec_point_52t *p1,
               ec_point_52t *p2,
               ec_point_52t *p3,
               const vpoint_proj_4t *r)
{
    unpack_vfp2_4(&p0->X, &p1->X, &p2->X, &p3->X, &r->X);
    unpack_vfp2_4(&p0->Z, &p1->Z, &p2->Z, &p3->Z, &r->Z);
}

static void
broadcast_vfp2_4(vfp2_4t *v, const fp2_52t *a)
{
    fp4_load_scalar(&v->re, (const uint64_t *)a->re);
    fp4_load_scalar(&v->im, (const uint64_t *)a->im);
}

static void
copy_ec_point_local(ec_point_t *dst, const ec_point_t *src)
{
    fp2_copy(&dst->x, &src->x);
    fp2_copy(&dst->z, &src->z);
}

static void
ec_ladder3pt_bits_local(ec_point_t *r,
                        const digit_t *m,
                        size_t mbitlen,
                        const ec_point_t *p,
                        const ec_point_t *q,
                        const ec_point_t *pq,
                        const ec_curve_t *curve)
{
    ec_point_t x0, x1, x2;

    copy_ec_point_local(&x0, q);
    copy_ec_point_local(&x1, p);
    copy_ec_point_local(&x2, pq);

    for (size_t i = 0; i < mbitlen; i++) {
        int bit = (m[i >> 6] >> (i & 63)) & 1;
        digit_t mask = 0 - (digit_t)(bit == 0);

        swap_points(&x1, &x2, mask);
        xDBLADD(&x0, &x1, &x0, &x1, &x2, &curve->A24);
        swap_points(&x1, &x2, mask);
    }

    copy_ec_point_local(r, &x1);
}

static void
set_random_small_fp(fp_t *x)
{
    fp_set_small(x, (digit_t)(rand() & 0xFFFF));
}

static void
set_random_small_fp2(fp2_t *x)
{
    set_random_small_fp(&x->re);
    set_random_small_fp(&x->im);
}

static int
fp52_equal_local(const fp52_t a, const fp52_t b)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        if (a[i] != b[i]) {
            return 0;
        }
    }
    return 1;
}

static int
fp2_52_equal_local(const fp2_52t *a, const fp2_52t *b)
{
    return fp52_equal_local(a->re, b->re) && fp52_equal_local(a->im, b->im);
}

static int
cmp_point_projective_local(const ec_point_t *a, const ec_point_t *b)
{
    int a_zero = fp2_is_zero(&a->x) && fp2_is_zero(&a->z);
    int b_zero = fp2_is_zero(&b->x) && fp2_is_zero(&b->z);
    fp2_t lhs;
    fp2_t rhs;

    if (a_zero || b_zero) {
        return a_zero && b_zero;
    }

    fp2_mul(&lhs, &a->x, &b->z);
    fp2_mul(&rhs, &b->x, &a->z);
    fp2_sub(&lhs, &lhs, &rhs);
    return fp2_is_zero(&lhs);
}

static int
point64_all_zero(const ec_point_t *p)
{
    return fp2_is_zero(&p->x) && fp2_is_zero(&p->z);
}

static void
clear_scalar_bits(digit_t out[7])
{
    memset(out, 0, 7 * sizeof(digit_t));
}

static void
copy_scalar_words(digit_t dst[7], const digit_t src[7])
{
    memcpy(dst, src, 7 * sizeof(digit_t));
}

static void
pack_fp4_4(fp4_52 *v,
           const fp52_t a0,
           const fp52_t a1,
           const fp52_t a2,
           const fp52_t a3)
{
    fp52_t lanes[4];

    memcpy(lanes[0], a0, sizeof(fp52_t));
    memcpy(lanes[1], a1, sizeof(fp52_t));
    memcpy(lanes[2], a2, sizeof(fp52_t));
    memcpy(lanes[3], a3, sizeof(fp52_t));

    fp4_pack_4elements(v, lanes);
}

static void
unpack_fp4_4(fp52_t a0,
             fp52_t a1,
             fp52_t a2,
             fp52_t a3,
             const fp4_52 *v)
{
    fp52_t lanes[4];

    fp4_unpack_4elements(lanes, v);
    memcpy(a0, lanes[0], sizeof(fp52_t));
    memcpy(a1, lanes[1], sizeof(fp52_t));
    memcpy(a2, lanes[2], sizeof(fp52_t));
    memcpy(a3, lanes[3], sizeof(fp52_t));
}

static int
run_layer1_fp4(int rounds)
{
    int pass_add = 1;
    int pass_sub = 1;
    int pass_mul = 1;

    for (int t = 0; t < rounds; t++) {
        fp_t a, b;
        fp_t s_add, s_sub, s_mul;
        fp52_t a52, b52;
        fp52_t got_add52[4], got_sub52[4], got_mul52[4];
        fp52_t exp_add52, exp_sub52, exp_mul52;
        fp4_52 va, vb, vr;

        set_random_small_fp(&a);
        set_random_small_fp(&b);

        fp_add(&s_add, &a, &b);
        fp_sub(&s_sub, &a, &b);
        fp_mul(&s_mul, &a, &b);

        mp_64to52(&a52, &a);
        mp_64to52(&b52, &b);
        mp_64to52(&exp_add52, &s_add);
        mp_64to52(&exp_sub52, &s_sub);
        mp_64to52(&exp_mul52, &s_mul);

        pack_fp4_4(&va, a52, a52, a52, a52);
        pack_fp4_4(&vb, b52, b52, b52, b52);

        fp4_add_mod(&vr, &va, &vb);
        unpack_fp4_4(got_add52[0], got_add52[1], got_add52[2], got_add52[3], &vr);

        fp4_sub_mod(&vr, &va, &vb);
        unpack_fp4_4(got_sub52[0], got_sub52[1], got_sub52[2], got_sub52[3], &vr);

        fp4_mont_mul(&vr, &va, &vb);
        unpack_fp4_4(got_mul52[0], got_mul52[1], got_mul52[2], got_mul52[3], &vr);

        if (pass_add && !fp52_equal_local(exp_add52, got_add52[0])) {
            pass_add = 0;
            printf("[Layer1-FP] fp4_add_mod mismatch at round %d\n", t);
        }
        if (pass_sub && !fp52_equal_local(exp_sub52, got_sub52[0])) {
            pass_sub = 0;
            printf("[Layer1-FP] fp4_sub_mod mismatch at round %d\n", t);
        }
        if (pass_mul && !fp52_equal_local(exp_mul52, got_mul52[0])) {
            pass_mul = 0;
            printf("[Layer1-FP] fp4_mont_mul mismatch at round %d\n", t);
        }
    }

    printf("[Layer1-FP] fp4_add_mod: %s\n", pass_add ? "PASS" : "FAIL");
    printf("[Layer1-FP] fp4_sub_mod: %s\n", pass_sub ? "PASS" : "FAIL");
    printf("[Layer1-FP] fp4_mont_mul: %s\n", pass_mul ? "PASS" : "FAIL");

    return pass_add && pass_sub && pass_mul;
}

static int
run_layer1_fp2(int rounds)
{
    int pass_add = 1;
    int pass_sub = 1;
    int pass_mul = 1;
    int pass_sqr = 1;

    for (int t = 0; t < rounds; t++) {
        fp2_t a, b;
        fp2_t s_add, s_sub, s_mul, s_sqr;
        fp2_52t a52, b52;
        fp2_52t add52[4], sub52[4], mul52[4], sqr52[4];
        fp2_52t exp_add52, exp_sub52, exp_mul52, exp_sqr52;
        vfp2_4t va, vb, vr;

        set_random_small_fp2(&a);
        set_random_small_fp2(&b);

        fp2_add(&s_add, &a, &b);
        fp2_sub(&s_sub, &a, &b);
        fp2_mul(&s_mul, &a, &b);
        fp2_sqr(&s_sqr, &a);

        fp2_64to52_local(&a52, &a);
        fp2_64to52_local(&b52, &b);
        fp2_64to52_local(&exp_add52, &s_add);
        fp2_64to52_local(&exp_sub52, &s_sub);
        fp2_64to52_local(&exp_mul52, &s_mul);
        fp2_64to52_local(&exp_sqr52, &s_sqr);

        pack_vfp2_4(&va, &a52, &a52, &a52, &a52);
        pack_vfp2_4(&vb, &b52, &b52, &b52, &b52);

        fp2_add_4x1x2w(&vr, &va, &vb);
        unpack_vfp2_4(&add52[0], &add52[1], &add52[2], &add52[3], &vr);

        fp2_sub_4x1x2w(&vr, &va, &vb);
        unpack_vfp2_4(&sub52[0], &sub52[1], &sub52[2], &sub52[3], &vr);

        fp2_mul_4x1x2w(&vr, &va, &vb);
        unpack_vfp2_4(&mul52[0], &mul52[1], &mul52[2], &mul52[3], &vr);

        fp2_sqr_4x1x2w(&vr, &va);
        unpack_vfp2_4(&sqr52[0], &sqr52[1], &sqr52[2], &sqr52[3], &vr);

        if (pass_add && !fp2_52_equal_local(&exp_add52, &add52[0])) {
            pass_add = 0;
            printf("[Layer1-FP2] fp2_add_4x1x2w mismatch at round %d\n", t);
        }
        if (pass_sub && !fp2_52_equal_local(&exp_sub52, &sub52[0])) {
            pass_sub = 0;
            printf("[Layer1-FP2] fp2_sub_4x1x2w mismatch at round %d\n", t);
        }
        if (pass_mul && !fp2_52_equal_local(&exp_mul52, &mul52[0])) {
            pass_mul = 0;
            printf("[Layer1-FP2] fp2_mul_4x1x2w mismatch at round %d\n", t);
        }
        if (pass_sqr && !fp2_52_equal_local(&exp_sqr52, &sqr52[0])) {
            pass_sqr = 0;
            printf("[Layer1-FP2] fp2_sqr_4x1x2w mismatch at round %d\n", t);
        }
    }

    printf("[Layer1-FP2] fp2_add_4x1x2w: %s\n", pass_add ? "PASS" : "FAIL");
    printf("[Layer1-FP2] fp2_sub_4x1x2w: %s\n", pass_sub ? "PASS" : "FAIL");
    printf("[Layer1-FP2] fp2_mul_4x1x2w: %s\n", pass_mul ? "PASS" : "FAIL");
    printf("[Layer1-FP2] fp2_sqr_4x1x2w: %s\n", pass_sqr ? "PASS" : "FAIL");

    return pass_add && pass_sub && pass_mul && pass_sqr;
}

static int
run_layer2_xdbladd_from_keygen(int rounds)
{
    int pass = 1;

    for (int r = 0; r < rounds; r++) {
        poke_sk_t sk;
        poke_pk_t pk;

        ec_point_t scalar_p[4], scalar_q[4], scalar_pq[4];
        ec_point_t scalar_r[4], scalar_s[4];
        ec_point_52t p52[4], q52[4], pq52[4], out_p52[4], out_q52[4];
        ec_point_t vec_r[4], vec_s[4];
        vpoint_proj_4t vp, vq;
        vfp2_4t vxpq, vzpq, va24, vc24;
        fp2_52t a24_52, c24_52;

        memset(&sk, 0, sizeof(sk));
        memset(&pk, 0, sizeof(pk));

        if (!keygen(&sk, &pk)) {
            printf("[Layer2] keygen failed at round %d\n", r);
            return 0;
        }

        scalar_p[0] = pk.PQ2.P;
        scalar_q[0] = pk.PQ2.Q;
        scalar_pq[0] = pk.PQ2.PmQ;
        scalar_p[1] = pk.PQxy.P;
        scalar_q[1] = pk.PQxy.Q;
        scalar_pq[1] = pk.PQxy.PmQ;
        scalar_p[2] = pk.PQ3.P;
        scalar_q[2] = pk.PQ3.Q;
        scalar_pq[2] = pk.PQ3.PmQ;
        scalar_p[3] = pk.PQ2.P;
        scalar_q[3] = pk.PQ2.Q;
        scalar_pq[3] = pk.PQ2.PmQ;

        for (int i = 0; i < 4; i++) {
            xDBLADD(&scalar_r[i], &scalar_s[i], &scalar_p[i], &scalar_q[i], &scalar_pq[i], &pk.EA.A24);
        }

        for (int i = 0; i < 4; i++) {
            ec64to52(&p52[i], &scalar_p[i]);
            ec64to52(&q52[i], &scalar_q[i]);
            ec64to52(&pq52[i], &scalar_pq[i]);

            {
                ec_point_t rt_p, rt_q, rt_pq;
                ec52to64(&rt_p, &p52[i]);
                ec52to64(&rt_q, &q52[i]);
                ec52to64(&rt_pq, &pq52[i]);
                if (!ec_is_equal(&rt_p, &scalar_p[i]) || !ec_is_equal(&rt_q, &scalar_q[i])
                    || !ec_is_equal(&rt_pq, &scalar_pq[i])) {
                    printf("[Layer2] 64<->52 roundtrip mismatch for keygen points at round=%d slot=%d\n", r, i);
                    pass = 0;
                    break;
                }
            }
        }

        if (!pass) {
            break;
        }

        pack_vpoint4(&vp, &p52[0], &p52[1], &p52[2], &p52[3]);
        pack_vpoint4(&vq, &q52[0], &q52[1], &q52[2], &q52[3]);
        pack_vfp2_4(&vxpq, &pq52[0].X, &pq52[1].X, &pq52[2].X, &pq52[3].X);
        pack_vfp2_4(&vzpq, &pq52[0].Z, &pq52[1].Z, &pq52[2].Z, &pq52[3].Z);

        fp2_64to52_local(&a24_52, &pk.EA.A24.x);
        fp2_64to52_local(&c24_52, &pk.EA.A24.z);
        broadcast_vfp2_4(&va24, &a24_52);
        broadcast_vfp2_4(&vc24, &c24_52);

        xDBLADD_4x1x1x2w(&vp, &vq, &vxpq, &vzpq, &va24, &vc24);
        unpack_vpoint4(&out_p52[0], &out_p52[1], &out_p52[2], &out_p52[3], &vp);
        unpack_vpoint4(&out_q52[0], &out_q52[1], &out_q52[2], &out_q52[3], &vq);

        for (int i = 0; i < 4; i++) {
            ec52to64(&vec_r[i], &out_p52[i]);
            ec52to64(&vec_s[i], &out_q52[i]);

            if (!ec_is_equal(&scalar_r[i], &vec_r[i]) || !ec_is_equal(&scalar_s[i], &vec_s[i])) {
                printf("[Layer2] xDBLADD mismatch at round=%d slot=%d\n", r, i);
                pass = 0;
                break;
            }
        }

        if (!pass) {
            break;
        }
    }

    printf("[Layer2] xDBLADD(keygen points) test: %s (rounds=%d)\n", pass ? "PASS" : "FAIL", rounds);
    return pass;
}

static void
set_test_scalars(digit_t w1[7], digit_t w2[7])
{
    memset(w1, 0, 7 * sizeof(digit_t));
    memset(w2, 0, 7 * sizeof(digit_t));

    w1[0] = 0x0123456789ABCDEFULL;
    w1[1] = 0x1ULL;
    w2[0] = 0x00FEDCBA98765432ULL;
    w2[1] = 0x2ULL;
}

static int
run_layer3_xmul_4way(int rounds)
{
    int pass = 1;

    for (int r = 0; r < rounds; r++) {
        poke_sk_t sk;
        poke_pk_t pk;
        digit_t w1[7], w2[7];
        const unsigned kbits = 129;

        ec_point_t scalar_p[4], scalar_out[4], vec_out[4];
        ec_point_52t p52[4];
        fp2_52t a24_52, c24_52;

        memset(&sk, 0, sizeof(sk));
        memset(&pk, 0, sizeof(pk));

        if (!keygen(&sk, &pk)) {
            printf("[Layer3] keygen failed at round %d\n", r);
            return 0;
        }

        set_test_scalars(w1, w2);

        scalar_p[0] = pk.PQ2.P;
        scalar_p[1] = pk.PQ2.Q;
        scalar_p[2] = pk.PQxy.P;
        scalar_p[3] = pk.PQxy.Q;

        xMULv2(&scalar_out[0], &scalar_p[0], w1, (int)kbits, &pk.EA.A24);
        xMULv2(&scalar_out[1], &scalar_p[1], w2, (int)kbits, &pk.EA.A24);
        xMULv2(&scalar_out[2], &scalar_p[2], w1, (int)kbits, &pk.EA.A24);
        xMULv2(&scalar_out[3], &scalar_p[3], w2, (int)kbits, &pk.EA.A24);

        for (int i = 0; i < 4; i++) {
            ec64to52(&p52[i], &scalar_p[i]);

            {
                ec_point_t rt_p;
                ec52to64(&rt_p, &p52[i]);
                if (!ec_is_equal(&rt_p, &scalar_p[i])) {
                    printf("[Layer3] 64<->52 roundtrip mismatch for keygen point at round=%d slot=%d\n", r, i);
                    pass = 0;
                    break;
                }
            }
        }

        if (!pass) {
            break;
        }

        fp2_64to52_local(&a24_52, &pk.EA.A24.x);
        fp2_64to52_local(&c24_52, &pk.EA.A24.z);

        xMUL_4x1x1x2w(&p52[0],
                      &p52[1],
                      &p52[2],
                      &p52[3],
                      w1,
                      w2,
                      kbits,
                      &a24_52,
                      &a24_52,
                      &c24_52,
                      &c24_52);

        for (int i = 0; i < 4; i++) {
            ec52to64(&vec_out[i], &p52[i]);

            if (!ec_is_equal(&scalar_out[i], &vec_out[i])) {
                printf("[Layer3] xMUL_4way mismatch at round=%d slot=%d\n", r, i);
                pass = 0;
                break;
            }
        }

        if (!pass) {
            break;
        }
    }

    printf("[Layer3] xMUL_4way(keygen points) test: %s (rounds=%d)\n", pass ? "PASS" : "FAIL", rounds);
    return pass;
}

typedef struct layer4_snapshot_t {
    int init_a24_all_zero;
    int init_c24_all_zero;
    int k1_all_zero;
    int k2_all_zero;
    int k1_scalar_all_zero;
    int k2_scalar_all_zero;
    int k1_scalar_mismatch;
    int k2_scalar_mismatch;
    int eb_a24_all_zero;
    int eb_c24_all_zero;
    int eab_a24_all_zero;
    int eab_c24_all_zero;
    int eb_inputs_all_zero_count;
    int eab_inputs_all_zero_count;
    int inputs_all_zero_count;
    int outputs_all_zero_count;
    int a24_all_zero;
    int c24_all_zero;
} layer4_snapshot_t;

typedef struct xmul_boundary_t {
    ec_point_52t slot_points[4];
    fp2_52t eb_a24_x;
    fp2_52t eb_a24_z;
    fp2_52t eab_a24_x;
    fp2_52t eab_a24_z;
    digit_t w1[7];
    digit_t w2[7];
    unsigned kbits;
} xmul_boundary_t;

typedef enum xmul_case_class_t {
    XMUL_CASE_PASS = 0,
    XMUL_CASE_INPUT_BUG,
    XMUL_CASE_INTERNAL_BUG
} xmul_case_class_t;

static const char *
xmul_case_class_name(xmul_case_class_t c)
{
    if (c == XMUL_CASE_PASS) {
        return "PASS";
    }
    if (c == XMUL_CASE_INPUT_BUG) {
        return "INPUT_BUG";
    }
    return "INTERNAL_BUG";
}

static int
local_ibz_random_unit(ibz_t *q, const ibz_t *modulus)
{
    ibz_t gcd;
    ibz_init(&gcd);

    while (1) {
        ibz_rand_interval(q, &ibz_const_zero, modulus);
        ibz_gcd(&gcd, q, modulus);
        if (ibz_is_one(&gcd)) {
            break;
        }
    }

    ibz_finalize(&gcd);
    return 1;
}

static void
run_encrypt_prefix_case(const poke_pk_t *pk,
                        int use_curve_e0,
                        const digit_t beta_scalar[NWORDS_ORDER],
                        const digit_t omega_scalar[NWORDS_ORDER],
                        const digit_t omega_inv_scalar[NWORDS_ORDER],
                        layer4_snapshot_t *snap,
                        xmul_boundary_t *captured_boundary)
{
    ec_basis_52t e0_two, e0_xy, e0_three, ea_two, ea_xy, ea_three;
    ec_curve_t e0_64;
    ec_curve_t scalar_e0, scalar_ea;
    ec_curve_52t e0, ea;
    ec_point_52t k1, k2;
    ec_point_t scalar_k1, scalar_k2, vec_k1, vec_k2;
    digit_t beta_copy1[NWORDS_ORDER] = {0};
    digit_t beta_copy2[NWORDS_ORDER] = {0};
    ec_point_52t pts[6], pts1[6];
    ec_point_52t eb_a24, eab_a24;

    memset(snap, 0, sizeof(*snap));

    ec_curve_init(&e0_64);
    if (use_curve_e0) {
        e0_64 = CURVE_E0;
    }

    mp_64to52(&e0.A.re, &e0_64.A.re);
    mp_64to52(&e0.A.im, &e0_64.A.im);
    mp_64to52(&e0.C.re, &e0_64.C.re);
    mp_64to52(&e0.C.im, &e0_64.C.im);
    ec64to52(&e0.A24, &e0_64.A24);
    e0.is_A24_computed_and_normalized = true;

    mp_64to52(&ea.A.re, &pk->EA.A.re);
    mp_64to52(&ea.A.im, &pk->EA.A.im);
    mp_64to52(&ea.C.re, &pk->EA.C.re);
    mp_64to52(&ea.C.im, &pk->EA.C.im);
    ec64to52(&ea.A24, &pk->EA.A24);
    ea.is_A24_computed_and_normalized = pk->EA.is_A24_computed_and_normalized;

    snap->init_a24_all_zero = fp2_52_all_zero(&e0.A24.X) && fp2_52_all_zero(&ea.A24.X);
    snap->init_c24_all_zero = fp2_52_all_zero(&e0.A24.Z) && fp2_52_all_zero(&ea.A24.Z);

    ec64to52(&e0_two.P, &BASIS_EVEN.P);
    ec64to52(&e0_two.Q, &BASIS_EVEN.Q);
    ec64to52(&e0_two.PmQ, &BASIS_EVEN.PmQ);
    ec64to52(&e0_xy.P, &BASIS_C.P);
    ec64to52(&e0_xy.Q, &BASIS_C.Q);
    ec64to52(&e0_xy.PmQ, &BASIS_C.PmQ);
    ec64to52(&ea_two.P, &pk->PQ2.P);
    ec64to52(&ea_two.Q, &pk->PQ2.Q);
    ec64to52(&ea_two.PmQ, &pk->PQ2.PmQ);
    ec64to52(&ea_xy.P, &pk->PQxy.P);
    ec64to52(&ea_xy.Q, &pk->PQxy.Q);
    ec64to52(&ea_xy.PmQ, &pk->PQxy.PmQ);
    ec64to52(&e0_three.P, &BASIS_THREE.P);
    ec64to52(&e0_three.Q, &BASIS_THREE.Q);
    ec64to52(&e0_three.PmQ, &BASIS_THREE.PmQ);
    ec64to52(&ea_three.P, &pk->PQ3.P);
    ec64to52(&ea_three.Q, &pk->PQ3.Q);
    ec64to52(&ea_three.PmQ, &pk->PQ3.PmQ);

    ladder3pt_2x4x1x1w(&k1,
                       &k2,
                       &e0_three.P,
                       &e0_three.Q,
                       &e0_three.PmQ,
                       &ea_three.P,
                       &ea_three.Q,
                       &ea_three.PmQ,
                       &e0.A,
                       &ea.A,
                       beta_scalar,
                       260);

    scalar_e0 = e0_64;
    scalar_ea = pk->EA;
    AC_to_A24(&scalar_e0.A24, &scalar_e0);
    scalar_e0.is_A24_computed_and_normalized = true;
    if (!scalar_ea.is_A24_computed_and_normalized) {
        AC_to_A24(&scalar_ea.A24, &scalar_ea);
        scalar_ea.is_A24_computed_and_normalized = true;
    }

    memcpy(beta_copy1, beta_scalar, sizeof(beta_copy1));
    memcpy(beta_copy2, beta_scalar, sizeof(beta_copy2));
    ec_ladder3pt_bits_local(&scalar_k1,
                            beta_copy1,
                            260,
                            &BASIS_THREE.P,
                            &BASIS_THREE.Q,
                            &BASIS_THREE.PmQ,
                            &scalar_e0);
    ec_ladder3pt_bits_local(&scalar_k2,
                            beta_copy2,
                            260,
                            &pk->PQ3.P,
                            &pk->PQ3.Q,
                            &pk->PQ3.PmQ,
                            &scalar_ea);

    ec52to64(&vec_k1, &k1);
    ec52to64(&vec_k2, &k2);

    snap->k1_all_zero = point52_all_zero(&k1);
    snap->k2_all_zero = point52_all_zero(&k2);
    snap->k1_scalar_all_zero = ec_is_zero(&scalar_k1);
    snap->k2_scalar_all_zero = ec_is_zero(&scalar_k2);
    snap->k1_scalar_mismatch = !ec_is_equal(&scalar_k1, &vec_k1);
    snap->k2_scalar_mismatch = !ec_is_equal(&scalar_k2, &vec_k2);

    pts[0] = e0_two.P;
    pts[1] = e0_two.Q;
    pts[2] = e0_two.PmQ;
    pts[3] = e0_xy.P;
    pts[4] = e0_xy.Q;
    pts[5] = e0_xy.PmQ;

    pts1[0] = ea_two.P;
    pts1[1] = ea_two.Q;
    pts1[2] = ea_two.PmQ;
    pts1[3] = ea_xy.P;
    pts1[4] = ea_xy.Q;
    pts1[5] = ea_xy.PmQ;

    eb_a24 = e0.A24;
    eab_a24 = ea.A24;

    vec_3isog(&k1, &eb_a24, pts, 164);
    snap->eb_a24_all_zero = fp2_52_all_zero(&eb_a24.X);
    snap->eb_c24_all_zero = fp2_52_all_zero(&eb_a24.Z);
    snap->eb_inputs_all_zero_count += point52_all_zero(&pts[0]);
    snap->eb_inputs_all_zero_count += point52_all_zero(&pts[1]);

    vec_3isog(&k2, &eab_a24, pts1, 164);
    snap->eab_a24_all_zero = fp2_52_all_zero(&eab_a24.X);
    snap->eab_c24_all_zero = fp2_52_all_zero(&eab_a24.Z);
    snap->eab_inputs_all_zero_count += point52_all_zero(&pts1[0]);
    snap->eab_inputs_all_zero_count += point52_all_zero(&pts1[1]);

    snap->a24_all_zero = fp2_52_all_zero(&eb_a24.X) && fp2_52_all_zero(&eab_a24.X);
    snap->c24_all_zero = fp2_52_all_zero(&eb_a24.Z) && fp2_52_all_zero(&eab_a24.Z);

    snap->inputs_all_zero_count += point52_all_zero(&pts[0]);
    snap->inputs_all_zero_count += point52_all_zero(&pts[1]);
    snap->inputs_all_zero_count += point52_all_zero(&pts1[0]);
    snap->inputs_all_zero_count += point52_all_zero(&pts1[1]);

    if (captured_boundary != NULL) {
        captured_boundary->slot_points[0] = pts[0];
        captured_boundary->slot_points[1] = pts[1];
        captured_boundary->slot_points[2] = pts1[0];
        captured_boundary->slot_points[3] = pts1[1];
        memcpy(&captured_boundary->eb_a24_x, &eb_a24.X, sizeof(fp2_52t));
        memcpy(&captured_boundary->eb_a24_z, &eb_a24.Z, sizeof(fp2_52t));
        memcpy(&captured_boundary->eab_a24_x, &eab_a24.X, sizeof(fp2_52t));
        memcpy(&captured_boundary->eab_a24_z, &eab_a24.Z, sizeof(fp2_52t));
        copy_scalar_words(captured_boundary->w1, omega_scalar);
        copy_scalar_words(captured_boundary->w2, omega_inv_scalar);
        captured_boundary->kbits = 129;
    }

    xMUL_4x1x1x2w(&pts[0],
                  &pts[1],
                  &pts1[0],
                  &pts1[1],
                  omega_scalar,
                  omega_inv_scalar,
                  129,
                  &eb_a24.X,
                  &eab_a24.X,
                  &eb_a24.Z,
                  &eab_a24.Z);

    snap->outputs_all_zero_count += point52_all_zero(&pts[0]);
    snap->outputs_all_zero_count += point52_all_zero(&pts[1]);
    snap->outputs_all_zero_count += point52_all_zero(&pts1[0]);
    snap->outputs_all_zero_count += point52_all_zero(&pts1[1]);
}

static int
run_layer4_pipeline_localization(int rounds)
{
    int pass = 1;

    for (int r = 0; r < rounds; r++) {
        poke_sk_t sk;
        poke_pk_t pk;
        ibz_t beta, omega, omega_inv, A;
        digit_t beta_scalar[NWORDS_ORDER] = {0};
        digit_t omega_scalar[NWORDS_ORDER] = {0};
        digit_t omega_inv_scalar[NWORDS_ORDER] = {0};
        layer4_snapshot_t buggy;
        layer4_snapshot_t fixed;

        memset(&sk, 0, sizeof(sk));
        memset(&pk, 0, sizeof(pk));

        ibz_init(&beta);
        ibz_init(&omega);
        ibz_init(&omega_inv);
        ibz_init(&A);

        ibz_div_2exp(&A, &TORSION_PLUS_2POWER, 2);
        local_ibz_random_unit(&beta, &TORSION_PLUS_3POWER);
        local_ibz_random_unit(&omega, &A);
        ibz_invmod(&omega_inv, &omega, &A);
        ibz_to_digits(beta_scalar, &beta);
        ibz_to_digits(omega_scalar, &omega);
        ibz_to_digits(omega_inv_scalar, &omega_inv);

        if (!keygen(&sk, &pk)) {
            printf("[Layer4] keygen failed at round %d\n", r);
            ibz_finalize(&A);
            ibz_finalize(&omega_inv);
            ibz_finalize(&omega);
            ibz_finalize(&beta);
            return 0;
        }

        run_encrypt_prefix_case(&pk, 0, beta_scalar, omega_scalar, omega_inv_scalar, &buggy, NULL);
        run_encrypt_prefix_case(&pk, 1, beta_scalar, omega_scalar, omega_inv_scalar, &fixed, NULL);

        ibz_finalize(&A);
        ibz_finalize(&omega_inv);
        ibz_finalize(&omega);
        ibz_finalize(&beta);

        printf("[Layer4][round=%d] buggy: initA24_zero=%d initC24_zero=%d K1_zero=%d K2_zero=%d K1s_zero=%d K2s_zero=%d K1_mis=%d K2_mis=%d EB(A24,C24)=(%d,%d) EAB(A24,C24)=(%d,%d) EB_in_zero=%d EAB_in_zero=%d in_zero=%d out_zero=%d A24_zero=%d C24_zero=%d\n",
               r,
               buggy.init_a24_all_zero,
               buggy.init_c24_all_zero,
               buggy.k1_all_zero,
               buggy.k2_all_zero,
               buggy.k1_scalar_all_zero,
               buggy.k2_scalar_all_zero,
               buggy.k1_scalar_mismatch,
               buggy.k2_scalar_mismatch,
               buggy.eb_a24_all_zero,
               buggy.eb_c24_all_zero,
               buggy.eab_a24_all_zero,
               buggy.eab_c24_all_zero,
               buggy.eb_inputs_all_zero_count,
               buggy.eab_inputs_all_zero_count,
               buggy.inputs_all_zero_count,
               buggy.outputs_all_zero_count,
               buggy.a24_all_zero,
               buggy.c24_all_zero);
        printf("[Layer4][round=%d] fixed: initA24_zero=%d initC24_zero=%d K1_zero=%d K2_zero=%d K1s_zero=%d K2s_zero=%d K1_mis=%d K2_mis=%d EB(A24,C24)=(%d,%d) EAB(A24,C24)=(%d,%d) EB_in_zero=%d EAB_in_zero=%d in_zero=%d out_zero=%d A24_zero=%d C24_zero=%d\n",
               r,
               fixed.init_a24_all_zero,
               fixed.init_c24_all_zero,
               fixed.k1_all_zero,
               fixed.k2_all_zero,
               fixed.k1_scalar_all_zero,
               fixed.k2_scalar_all_zero,
               fixed.k1_scalar_mismatch,
               fixed.k2_scalar_mismatch,
               fixed.eb_a24_all_zero,
               fixed.eb_c24_all_zero,
               fixed.eab_a24_all_zero,
               fixed.eab_c24_all_zero,
               fixed.eb_inputs_all_zero_count,
               fixed.eab_inputs_all_zero_count,
               fixed.inputs_all_zero_count,
               fixed.outputs_all_zero_count,
               fixed.a24_all_zero,
               fixed.c24_all_zero);

        if (!(buggy.inputs_all_zero_count > fixed.inputs_all_zero_count
              || buggy.outputs_all_zero_count > fixed.outputs_all_zero_count
              || buggy.init_a24_all_zero > fixed.init_a24_all_zero
              || buggy.init_c24_all_zero > fixed.init_c24_all_zero
              || buggy.a24_all_zero > fixed.a24_all_zero
              || buggy.c24_all_zero > fixed.c24_all_zero)) {
            pass = 0;
            printf("[Layer4] no degradation signal between buggy and fixed curve-init path at round %d\n", r);
            break;
        }
    }

    printf("[Layer4] encrypt pipeline localization: %s (rounds=%d)\n", pass ? "PASS" : "FAIL", rounds);
    return pass;
}

static int
capture_real_boundary(xmul_boundary_t *boundary)
{
    poke_sk_t sk;
    poke_pk_t pk;
    ibz_t beta, omega, omega_inv, A;
    digit_t beta_scalar[NWORDS_ORDER] = {0};
    digit_t omega_scalar[NWORDS_ORDER] = {0};
    digit_t omega_inv_scalar[NWORDS_ORDER] = {0};
    layer4_snapshot_t snap;

    memset(&sk, 0, sizeof(sk));
    memset(&pk, 0, sizeof(pk));
    memset(boundary, 0, sizeof(*boundary));

    ibz_init(&beta);
    ibz_init(&omega);
    ibz_init(&omega_inv);
    ibz_init(&A);

    ibz_div_2exp(&A, &TORSION_PLUS_2POWER, 2);
    local_ibz_random_unit(&beta, &TORSION_PLUS_3POWER);
    local_ibz_random_unit(&omega, &A);
    ibz_invmod(&omega_inv, &omega, &A);
    ibz_to_digits(beta_scalar, &beta);
    ibz_to_digits(omega_scalar, &omega);
    ibz_to_digits(omega_inv_scalar, &omega_inv);

    if (!keygen(&sk, &pk)) {
        ibz_finalize(&A);
        ibz_finalize(&omega_inv);
        ibz_finalize(&omega);
        ibz_finalize(&beta);
        printf("[xMUL-boundary] keygen failed during boundary capture\n");
        return 0;
    }

    run_encrypt_prefix_case(&pk, 0, beta_scalar, omega_scalar, omega_inv_scalar, &snap, boundary);

    ibz_finalize(&A);
    ibz_finalize(&omega_inv);
    ibz_finalize(&omega);
    ibz_finalize(&beta);
    return 1;
}

static xmul_case_class_t
run_lane_oracle_case(const char *label,
                     const xmul_boundary_t *boundary,
                     const digit_t w1[7],
                     const digit_t w2[7],
                     unsigned kbits,
                     int print_lane_lines)
{
    ec_point_52t vec_in[4];
    ec_point_52t vec_out52[4];
    ec_point_t scalar_in[4], vec_out[4], scalar_out[4];
    ec_point_t eb_a24_64, eab_a24_64;
    int has_internal = 0;
    int has_input = 0;

    vec_in[0] = boundary->slot_points[0];
    vec_in[1] = boundary->slot_points[1];
    vec_in[2] = boundary->slot_points[2];
    vec_in[3] = boundary->slot_points[3];

    ec52to64(&scalar_in[0], &vec_in[0]);
    ec52to64(&scalar_in[1], &vec_in[1]);
    ec52to64(&scalar_in[2], &vec_in[2]);
    ec52to64(&scalar_in[3], &vec_in[3]);

    vec_out52[0] = vec_in[0];
    vec_out52[1] = vec_in[1];
    vec_out52[2] = vec_in[2];
    vec_out52[3] = vec_in[3];

    xMUL_4x1x1x2w(&vec_out52[0],
                  &vec_out52[1],
                  &vec_out52[2],
                  &vec_out52[3],
                  w1,
                  w2,
                  kbits,
                  &boundary->eb_a24_x,
                  &boundary->eab_a24_x,
                  &boundary->eb_a24_z,
                  &boundary->eab_a24_z);

    ec52to64(&vec_out[0], &vec_out52[0]);
    ec52to64(&vec_out[1], &vec_out52[1]);
    ec52to64(&vec_out[2], &vec_out52[2]);
    ec52to64(&vec_out[3], &vec_out52[3]);

    fp2_52to64_local(&eb_a24_64.x, &boundary->eb_a24_x);
    fp2_52to64_local(&eb_a24_64.z, &boundary->eb_a24_z);
    fp2_52to64_local(&eab_a24_64.x, &boundary->eab_a24_x);
    fp2_52to64_local(&eab_a24_64.z, &boundary->eab_a24_z);

    for (int lane = 0; lane < 4; lane++) {
        const digit_t *lane_scalar = (lane == 0 || lane == 2) ? w1 : w2;
        const ec_point_t *lane_a24 = (lane < 2) ? &eb_a24_64 : &eab_a24_64;
        const char *curve_id = (lane < 2) ? "EB" : "EAB";
        const char *scalar_id = (lane == 0 || lane == 2) ? "w1" : "w2";
        int input_zero = point64_all_zero(&scalar_in[lane]);
        int scalar_zero;
        int vec_zero;
        int eq;

        xMULv2(&scalar_out[lane], &scalar_in[lane], lane_scalar, (int)kbits, lane_a24);
        scalar_zero = point64_all_zero(&scalar_out[lane]);
        vec_zero = point64_all_zero(&vec_out[lane]);
        eq = cmp_point_projective_local(&scalar_out[lane], &vec_out[lane]);

        if (print_lane_lines) {
            printf("XMUL_LANE case=%s lane=%d curve=%s scalar=%s input_zero=%d output_zero_scalar=%d output_zero_vector=%d eq=%s\n",
                   label,
                   lane,
                   curve_id,
                   scalar_id,
                   input_zero,
                   scalar_zero,
                   vec_zero,
                   eq ? "PASS" : "FAIL");
        }

        if (!eq) {
            if (input_zero) {
                has_input = 1;
            } else {
                has_internal = 1;
            }
        }

        if (scalar_zero && vec_zero && !input_zero) {
            has_internal = 1;
        }
    }

    if (has_internal) {
        return XMUL_CASE_INTERNAL_BUG;
    }
    if (has_input) {
        return XMUL_CASE_INPUT_BUG;
    }
    return XMUL_CASE_PASS;
}

static int
run_xmul_boundary_classification(void)
{
    xmul_boundary_t boundary;
    digit_t zero_scalar[7];
    digit_t one_scalar[7];
    digit_t topbit_scalar[7];
    xmul_case_class_t real_case;
    xmul_case_class_t case_k0;
    xmul_case_class_t case_k1;
    xmul_case_class_t case_top;
    xmul_case_class_t case_real_mix;
    const char *token;

    clear_scalar_bits(zero_scalar);
    clear_scalar_bits(one_scalar);
    clear_scalar_bits(topbit_scalar);
    one_scalar[0] = 1;
    topbit_scalar[2] = 1;

    if (!capture_real_boundary(&boundary)) {
        return 0;
    }

    printf("[xMUL-boundary] frozen real boundary lane oracle\n");
    real_case = run_lane_oracle_case("real_boundary", &boundary, boundary.w1, boundary.w2, boundary.kbits, 1);

    printf("[xMUL-boundary] edge-case matrix\n");
    case_k0 = run_lane_oracle_case("kbits0", &boundary, zero_scalar, zero_scalar, 0, 1);
    case_k1 = run_lane_oracle_case("kbits1", &boundary, one_scalar, zero_scalar, 1, 1);
    case_top = run_lane_oracle_case("top_bit_only_129", &boundary, topbit_scalar, topbit_scalar, 129, 1);
    case_real_mix = run_lane_oracle_case("mixed_real_captured", &boundary, boundary.w1, boundary.w2, boundary.kbits, 1);

    printf("XMUL_EDGE_CASE case=kbits0 verdict=%s\n", xmul_case_class_name(case_k0));
    printf("XMUL_EDGE_CASE case=kbits1 verdict=%s\n", xmul_case_class_name(case_k1));
    printf("XMUL_EDGE_CASE case=top_bit_only_129 verdict=%s\n", xmul_case_class_name(case_top));
    printf("XMUL_EDGE_CASE case=mixed_real_captured verdict=%s\n", xmul_case_class_name(case_real_mix));

    if (real_case == XMUL_CASE_PASS) {
        token = "XMUL_BOUNDARY_PASS";
    } else if (real_case == XMUL_CASE_INPUT_BUG) {
        token = "XMUL_BOUNDARY_INPUT_BUG";
    } else {
        token = "XMUL_BOUNDARY_INTERNAL_BUG";
    }

    printf("%s\n", token);
    return 1;
}

int
main(int argc, char **argv)
{
    int rounds = 1;
    int layer1_rounds = 2000;

    if (argc > 1) {
        rounds = atoi(argv[1]);
        if (rounds <= 0) {
            rounds = 1;
        }
    }

    srand(20260215);

    printf("============================================================\n");
    printf("CONTRACT_STATUS=NORMALIZED_A_OVER_C\n");
    printf("xMUL 4-way layered debug test (Layer1->Layer4)\n");
    printf("Layer2 uses keygen-generated legal points as requested\n");
    printf("============================================================\n");

    int l1_fp = run_layer1_fp4(layer1_rounds);
    int l1_fp2 = run_layer1_fp2(layer1_rounds);
    int l1 = l1_fp && l1_fp2;
    int l2 = run_layer2_xdbladd_from_keygen(rounds);
    int l3 = run_layer3_xmul_4way(rounds);
    int l4 = run_layer4_pipeline_localization(rounds);
    int l5 = run_xmul_boundary_classification();

    printf("------------------------------------------------------------\n");
    printf("Layer1: %s\n", l1 ? "PASS" : "FAIL");
    printf("Layer2: %s\n", l2 ? "PASS" : "FAIL");
    printf("Layer3: %s\n", l3 ? "PASS" : "FAIL");
    printf("Layer4: %s\n", l4 ? "PASS" : "FAIL");
    printf("Layer5: %s\n", l5 ? "PASS" : "FAIL");
    printf("------------------------------------------------------------\n");

    return (l1 && l2 && l3 && l4 && l5) ? 0 : 1;
}
