#include <curve.h>
#include <curve_extras.h>
#include <ec.h>
#include <endomorphism_action.h>
#include <fp2.h>
#include <rng.h>

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define BETA_BITS 260
#define DEFAULT_LAYER1_ROUNDS 400
#define DEFAULT_LAYER_ROUNDS 20

extern void swap_points_2x4x1x1w(vfp2_t *x3z3x2z2, vfp2_t *z1x1_A, int swap);
extern void xDBLADD_2x4x1x1w(vfp2_t *x3z3x2z2, const vfp2_t *z1x1_A);
extern void xDBLADD_2x4x1x1w_trace(vfp2_t *h2_out,
                                   vfp2_t *x5z5x4z4_out,
                                   vfp2_t *z1x1x2A_out,
                                   vfp2_t *x5z5z2z4_out,
                                   vfp2_t *x7z7x6z6_out,
                                   vfp2_t *x3z3x2z2_out,
                                   const vfp2_t *x3z3x2z2_in,
                                   const vfp2_t *z1x1_A);
extern void xDBLADD_normalized(ec_point_t *R,
                               ec_point_t *S,
                               ec_point_t const *P,
                               ec_point_t const *Q,
                               ec_point_t const *PQ,
                               ec_point_t const *A24);
extern void xDBL_A24_normalized(ec_point_t *Q, ec_point_t const *P, ec_point_t const *A24);

static void unpack_vfp2_8(fp2_52t out[8], const vfp2_t *v);
static void fp2_52_to_64(fp2_t *dst, const fp2_52t *src);
static void build_ladder_state(vfp2_t *x3z3x2z2,
                               vfp2_t *z1x1_A,
                               const ec_point_52t *P,
                               const ec_point_52t *Q,
                               const ec_point_52t *PQ,
                               const ec_point_52t *_P,
                               const ec_point_52t *_Q,
                               const ec_point_52t *_PQ,
                               const fp2_52t *A,
                               const fp2_52t *_A);

static uint32_t
random_u32(void)
{
    uint32_t x = 0;
    randombytes((unsigned char *)&x, sizeof(x));
    return x;
}

static void
random_fp(fp_t *x)
{
    uint8_t buf[8 * NWORDS_FIELD];
    randombytes(buf, sizeof(buf));
    fp_decode_reduce(x, buf, sizeof(buf));
}

static void
random_fp2(fp2_t *x)
{
    random_fp(&x->re);
    random_fp(&x->im);
}

static void
random_curve_normalized(ec_curve_t *curve)
{
    ec_curve_init(curve);
    random_fp2(&curve->A);
    fp2_set_one(&curve->C);
    AC_to_A24(&curve->A24, curve);
    curve->is_A24_computed_and_normalized = true;
}

static void
set_scalar_with_actual_bits(digit_t m[NWORDS_ORDER], unsigned actual_bits)
{
    memset(m, 0, NWORDS_ORDER * sizeof(digit_t));
    if (actual_bits == 0) {
        return;
    }

    unsigned nbytes = (actual_bits + 7u) >> 3;
    randombytes((unsigned char *)m, nbytes);
    if (actual_bits & 7u) {
        unsigned rem = actual_bits & 7u;
        unsigned char mask = (unsigned char)((1u << rem) - 1u);
        ((unsigned char *)m)[nbytes - 1] &= mask;
    }
}

static int
fp52_equal(const fp52_t a, const fp52_t b)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        if (a[i] != b[i]) {
            return 0;
        }
    }
    return 1;
}

static int
fp2_52_equal(const fp2_52t *a, const fp2_52t *b)
{
    return fp52_equal(a->re, b->re) && fp52_equal(a->im, b->im);
}

static int
fp52_ge_mod_p(const fp52_t a)
{
    for (int i = FP52_LIMBS - 1; i >= 0; i--) {
        if (a[i] > P52[i]) {
            return 1;
        }
        if (a[i] < P52[i]) {
            return 0;
        }
    }
    return 1;
}

static void
fp52_sub_mod_p_once(fp52_t a)
{
    uint64_t borrow = 0;

    for (int i = 0; i < FP52_LIMBS; i++) {
        uint64_t bi = P52[i] + borrow;
        if (a[i] >= bi) {
            a[i] -= bi;
            borrow = 0;
        } else {
            a[i] = (a[i] + (1ULL << FP52_RADIX)) - bi;
            borrow = 1;
        }
    }
}

static void
fp52_canonical_modp(fp52_t out, const fp52_t in)
{
    memcpy(out, in, sizeof(fp52_t));
    for (int i = 0; i < 16; i++) {
        if (!fp52_ge_mod_p(out)) {
            break;
        }
        fp52_sub_mod_p_once(out);
    }
}

static void
fp2_52_canonical_modp(fp2_52t *out, const fp2_52t *in)
{
    fp52_canonical_modp(out->re, in->re);
    fp52_canonical_modp(out->im, in->im);
}

static int
fp2_52_equiv_modp(const fp2_52t *a, const fp2_52t *b)
{
    fp2_52t ac, bc;

    fp2_52_canonical_modp(&ac, a);
    fp2_52_canonical_modp(&bc, b);
    return fp2_52_equal(&ac, &bc);
}

static void
extract_fp2_lane_64(fp2_t *out, const vfp2_t *v, int lane)
{
    fp2_52t t;
    get_channel_8x1w(t.re, &v->re, lane);
    get_channel_8x1w(t.im, &v->im, lane);
    fp2_52_canonical_modp(&t, &t);
    fp2_52_to_64(out, &t);
}

static void
extract_fp2_lane_52(fp2_52t *out, const vfp2_t *v, int lane)
{
    get_channel_8x1w(out->re, &v->re, lane);
    get_channel_8x1w(out->im, &v->im, lane);
}

static int
find_matching_lane(const vfp2_t *v, const fp2_t *target)
{
    fp2_52t lane_val, target52;

    mp_64to52(&target52.re, &target->re);
    mp_64to52(&target52.im, &target->im);

    for (int lane = 0; lane < 8; lane++) {
        extract_fp2_lane_52(&lane_val, v, lane);
        if (fp2_52_equiv_modp(&lane_val, &target52)) {
            return lane;
        }
    }
    return -1;
}

static int
vfp2_lane_equiv(const vfp2_t *a, const vfp2_t *b, int lane)
{
    fp2_52t la, lb;

    extract_fp2_lane_52(&la, a, lane);
    extract_fp2_lane_52(&lb, b, lane);
    return fp2_52_equiv_modp(&la, &lb);
}

static void
fp2_52_broadcast(vfp2_t *v, const fp2_52t *a)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        v->re.limb[i] = VSET1(a->re[i]);
        v->im.limb[i] = VSET1(a->im[i]);
    }
}

static void
fp2_52_add_model(fp2_52t *r, const fp2_52t *a, const fp2_52t *b)
{
    vfp2_t va, vb, vr;

    fp2_52_broadcast(&va, a);
    fp2_52_broadcast(&vb, b);
    fp2_add_8x1x1w(&vr, &va, &vb);
    extract_fp2_lane_52(r, &vr, 0);
    fp2_52_canonical_modp(r, r);
}

static void
fp2_52_sub_model(fp2_52t *r, const fp2_52t *a, const fp2_52t *b)
{
    vfp2_t va, vb, vr;

    fp2_52_broadcast(&va, a);
    fp2_52_broadcast(&vb, b);
    fp2_sub_8x1x1w(&vr, &va, &vb);
    extract_fp2_lane_52(r, &vr, 0);
    fp2_52_canonical_modp(r, r);
}

static void
fp2_52_mul_model(fp2_52t *r, const fp2_52t *a, const fp2_52t *b)
{
    vfp2_t va, vb, vr;

    fp2_52_broadcast(&va, a);
    fp2_52_broadcast(&vb, b);
    fp2_mul_8x1x1w(&vr, &va, &vb);
    extract_fp2_lane_52(r, &vr, 0);
    fp2_52_canonical_modp(r, r);
}

static void
fp2_52_sqr_model(fp2_52t *r, const fp2_52t *a)
{
    vfp2_t va, vr;

    fp2_52_broadcast(&va, a);
    fp2_sqr_8x1x1w(&vr, &va);
    extract_fp2_lane_52(r, &vr, 0);
    fp2_52_canonical_modp(r, r);
}

static void
x2_dbl_model_52(ec_point_52t *out, const ec_point_52t *in, const fp2_52t *A)
{
    fp2_52t t0, t1, u, v, w;

    fp2_52_sqr_model(&t0, &in->X);
    fp2_52_sqr_model(&t1, &in->Z);
    fp2_52_sub_model(&u, &t0, &t1);
    fp2_52_sqr_model(&u, &u);
    fp2_52_add_model(&out->X, &u, &u);
    fp2_52_add_model(&out->X, &out->X, &out->X);

    fp2_52_mul_model(&u, &in->X, &in->Z);
    fp2_52_add_model(&v, &t0, &t1);
    fp2_52_mul_model(&w, A, &u);
    fp2_52_add_model(&v, &v, &w);
    fp2_52_mul_model(&out->Z, &u, &v);
    fp2_52_add_model(&out->Z, &out->Z, &out->Z);
    fp2_52_add_model(&out->Z, &out->Z, &out->Z);
    fp2_52_add_model(&out->Z, &out->Z, &out->Z);
    fp2_52_add_model(&out->Z, &out->Z, &out->Z);

    fp2_52_canonical_modp(&out->X, &out->X);
    fp2_52_canonical_modp(&out->Z, &out->Z);
}

static void
swap_points_52(ec_point_52t *a, ec_point_52t *b, int swap)
{
    if (swap) {
        ec_point_52t t;
        t = *a;
        *a = *b;
        *b = t;
    }
}

static void
scalar_xdbladd_2x4_model_52(ec_point_52t *x3, ec_point_52t *x2, const ec_point_52t *x1, const fp2_52t *A)
{
    fp2_52t t0, t1, u, v;
    ec_point_52t x2_new, x3_new;

    fp2_52_mul_model(&t0, &x2->X, &x3->X);
    fp2_52_mul_model(&t1, &x2->Z, &x3->Z);
    fp2_52_sub_model(&u, &t0, &t1);
    fp2_52_sqr_model(&u, &u);
    fp2_52_mul_model(&x3_new.X, &x1->Z, &u);

    fp2_52_mul_model(&t0, &x2->X, &x3->Z);
    fp2_52_mul_model(&t1, &x3->X, &x2->Z);
    fp2_52_sub_model(&v, &t0, &t1);
    fp2_52_sqr_model(&v, &v);
    fp2_52_mul_model(&x3_new.Z, &x1->X, &v);

    x2_dbl_model_52(&x2_new, x2, A);

    x2->X = x2_new.X;
    x2->Z = x2_new.Z;
    fp2_52_canonical_modp(&x3->X, &x3_new.X);
    fp2_52_canonical_modp(&x3->Z, &x3_new.Z);
}

static void
scalar_xdbladd_2x4_model(ec_point_t *x3, ec_point_t *x2, const ec_point_t *x1, const fp2_t *A)
{
    fp2_t t0, t1, u, v;
    fp2_t x3_new_x, x3_new_z;
    fp2_t x2_new_x, x2_new_z;

    fp2_mul(&t0, &x2->x, &x3->x);
    fp2_mul(&t1, &x2->z, &x3->z);
    fp2_sub(&u, &t0, &t1);
    fp2_sqr(&u, &u);
    fp2_mul(&x3_new_x, &x1->z, &u);

    fp2_mul(&t0, &x2->x, &x3->z);
    fp2_mul(&t1, &x3->x, &x2->z);
    fp2_sub(&v, &t0, &t1);
    fp2_sqr(&v, &v);
    fp2_mul(&x3_new_z, &x1->x, &v);

    fp2_sqr(&t0, &x2->x);
    fp2_sqr(&t1, &x2->z);
    fp2_sub(&u, &t0, &t1);
    fp2_sqr(&u, &u);
    fp2_add(&x2_new_x, &u, &u);
    fp2_add(&x2_new_x, &x2_new_x, &x2_new_x);

    fp2_mul(&u, &x2->x, &x2->z);
    fp2_add(&v, &t0, &t1);
    fp2_mul(&t0, A, &u);
    fp2_add(&v, &v, &t0);
    fp2_mul(&x2_new_z, &u, &v);
    fp2_add(&x2_new_z, &x2_new_z, &x2_new_z);
    fp2_add(&x2_new_z, &x2_new_z, &x2_new_z);
    fp2_add(&x2_new_z, &x2_new_z, &x2_new_z);
    fp2_add(&x2_new_z, &x2_new_z, &x2_new_z);

    fp2_copy(&x3->x, &x3_new_x);
    fp2_copy(&x3->z, &x3_new_z);
    fp2_copy(&x2->x, &x2_new_x);
    fp2_copy(&x2->z, &x2_new_z);
}

static void
scalar_ladder3pt_bits_prev_kernel_model(ec_point_t *r,
                                        const digit_t *m,
                                        size_t mbitlen,
                                        const ec_point_t *p,
                                        const ec_point_t *q,
                                        const ec_point_t *pq,
                                        const fp2_t *A)
{
    ec_point_t x1, x2, x3;
    int prevbit = 0;

    copy_point(&x2, q);
    copy_point(&x1, p);
    copy_point(&x3, pq);

    for (size_t i = 0; i < mbitlen; i++) {
        int bit = (m[i >> 6] >> (i & 63)) & 1;
        int swap = bit ^ prevbit;
        digit_t mask = 0 - (digit_t)swap;

        prevbit = bit;
        swap_points(&x1, &x3, mask);
        scalar_xdbladd_2x4_model(&x3, &x2, &x1, A);
    }

    swap_points(&x1, &x3, (digit_t)(0 - (digit_t)prevbit));
    copy_point(r, &x1);
}

static void
scalar_ladder3pt_bits_prev_kernel_model_52(ec_point_52t *r,
                                           const digit_t *m,
                                           size_t mbitlen,
                                           const ec_point_52t *p,
                                           const ec_point_52t *q,
                                           const ec_point_52t *pq,
                                           const fp2_52t *A)
{
    ec_point_52t x1, x2, x3;
    int prevbit = 0;

    x2 = *q;
    x1 = *p;
    x3 = *pq;

    for (size_t i = 0; i < mbitlen; i++) {
        int bit = (m[i >> 6] >> (i & 63)) & 1;
        int swap = bit ^ prevbit;

        prevbit = bit;
        swap_points_52(&x1, &x3, swap);
        scalar_xdbladd_2x4_model_52(&x3, &x2, &x1, A);
    }

    swap_points_52(&x1, &x3, prevbit);
    *r = x1;
}

static int
vfp2_limbs_fit_52(const vfp2_t *v)
{
    fp2_52t lanes[8];
    unpack_vfp2_8(lanes, v);

    for (int lane = 0; lane < 8; lane++) {
        for (int i = 0; i < FP52_LIMBS; i++) {
            if ((lanes[lane].re[i] & ~FP52_MASK) != 0 || (lanes[lane].im[i] & ~FP52_MASK) != 0) {
                return 0;
            }
        }
    }
    return 1;
}

static void
fp2_52_to_64(fp2_t *dst, const fp2_52t *src)
{
    mp_52to64(&dst->re, &src->re);
    mp_52to64(&dst->im, &src->im);
}

static int
fp2_52_equiv_64(const fp2_52t *a, const fp2_52t *b)
{
    return fp2_52_equiv_modp(a, b);
}

static int
fp2_64_equiv_modp(const fp2_t *a, const fp2_t *b)
{
    fp2_52t a52, b52;

    mp_64to52(&a52.re, &a->re);
    mp_64to52(&a52.im, &a->im);
    mp_64to52(&b52.re, &b->re);
    mp_64to52(&b52.im, &b->im);
    return fp2_52_equiv_modp(&a52, &b52);
}

static void
point64_canonical_modp(ec_point_t *out, const ec_point_t *in)
{
    fp2_52t x52, z52;

    mp_64to52(&x52.re, &in->x.re);
    mp_64to52(&x52.im, &in->x.im);
    mp_64to52(&z52.re, &in->z.re);
    mp_64to52(&z52.im, &in->z.im);

    fp2_52_canonical_modp(&x52, &x52);
    fp2_52_canonical_modp(&z52, &z52);

    mp_52to64(&out->x.re, &x52.re);
    mp_52to64(&out->x.im, &x52.im);
    mp_52to64(&out->z.re, &z52.re);
    mp_52to64(&out->z.im, &z52.im);
}

static void
point52_canonical_modp(ec_point_52t *out, const ec_point_52t *in)
{
    fp2_52_canonical_modp(&out->X, &in->X);
    fp2_52_canonical_modp(&out->Z, &in->Z);
}

static int
point52_equal(const ec_point_52t *a, const ec_point_52t *b)
{
    return fp2_52_equal(&a->X, &b->X) && fp2_52_equal(&a->Z, &b->Z);
}

static int
point52_equiv_modp(const ec_point_52t *a, const ec_point_52t *b)
{
    return fp2_52_equiv_modp(&a->X, &b->X) && fp2_52_equiv_modp(&a->Z, &b->Z);
}

static int
point52_projective_equal(const ec_point_52t *a, const ec_point_52t *b)
{
    fp2_52t lhs, rhs;
    fp2_52t zero = {0};
    int a_is_zero = fp2_52_equal(&a->X, &zero) && fp2_52_equal(&a->Z, &zero);
    int b_is_zero = fp2_52_equal(&b->X, &zero) && fp2_52_equal(&b->Z, &zero);

    if (a_is_zero || b_is_zero) {
        return a_is_zero && b_is_zero;
    }

    fp2_52_mul_model(&lhs, &a->X, &b->Z);
    fp2_52_mul_model(&rhs, &b->X, &a->Z);
    return fp2_52_equiv_modp(&lhs, &rhs);
}

static int
point64_equal(const ec_point_t *a, const ec_point_t *b)
{
    ec_point_t ac, bc;

    point64_canonical_modp(&ac, a);
    point64_canonical_modp(&bc, b);
    return ec_is_equal(&ac, &bc);
}

static void
pack_vfp2_8(vfp2_t *v, const fp2_52t a[8])
{
    fp52_t re[8], im[8];

    for (int i = 0; i < 8; i++) {
        memcpy(re[i], a[i].re, sizeof(fp52_t));
        memcpy(im[i], a[i].im, sizeof(fp52_t));
    }

    fp8_pack_8elements(&v->re, re);
    fp8_pack_8elements(&v->im, im);
}

static void
unpack_vfp2_8(fp2_52t out[8], const vfp2_t *v)
{
    fp52_t re[8], im[8];

    fp8_unpack_8elements(re, &v->re);
    fp8_unpack_8elements(im, &v->im);

    for (int i = 0; i < 8; i++) {
        memcpy(out[i].re, re[i], sizeof(fp52_t));
        memcpy(out[i].im, im[i], sizeof(fp52_t));
    }
}

static int
vfp2_equal(const vfp2_t *a, const vfp2_t *b)
{
    fp2_52t va[8], vb[8];
    unpack_vfp2_8(va, a);
    unpack_vfp2_8(vb, b);

    for (int i = 0; i < 8; i++) {
        if (!fp2_52_equal(&va[i], &vb[i])) {
            return 0;
        }
    }
    return 1;
}

static int
vfp2_equiv_modp(const vfp2_t *a, const vfp2_t *b)
{
    fp2_52t va[8], vb[8];
    unpack_vfp2_8(va, a);
    unpack_vfp2_8(vb, b);

    for (int i = 0; i < 8; i++) {
        if (!fp2_52_equiv_modp(&va[i], &vb[i])) {
            return 0;
        }
    }
    return 1;
}

static int
vfp2_first_mismatch_lane_modp(const vfp2_t *a, const vfp2_t *b)
{
    fp2_52t va[8], vb[8];
    unpack_vfp2_8(va, a);
    unpack_vfp2_8(vb, b);

    for (int i = 0; i < 8; i++) {
        if (!fp2_52_equiv_modp(&va[i], &vb[i])) {
            return i;
        }
    }
    return -1;
}

static void
random_fp2_52(fp2_52t *x)
{
    fp2_t t;
    random_fp2(&t);
    mp_64to52(&x->re, &t.re);
    mp_64to52(&x->im, &t.im);
    fp2_52_canonical_modp(x, x);
}

static void
premix_model_8x1x1w(vfp2_t *r,
                    vfp2_t *s,
                    const vfp2_t *a,
                    const vfp2_t *b,
                    const vfp2_t *c)
{
    fp2_52t aa[8], bb[8], cc[8], rr[8], ss[8];

    unpack_vfp2_8(aa, a);
    unpack_vfp2_8(bb, b);
    unpack_vfp2_8(cc, c);

    for (int grp = 0; grp < 2; grp++) {
        int base = grp * 4;

        rr[base + 3] = aa[base + 3];
        rr[base + 2] = aa[base + 2];
        rr[base + 1] = bb[base + 1];
        rr[base + 0] = aa[base + 0];

        ss[base + 3] = cc[base + 3];
        ss[base + 2] = cc[base + 2];
        ss[base + 1] = bb[base + 0];
        ss[base + 0] = cc[base + 0];
    }

    pack_vfp2_8(r, rr);
    pack_vfp2_8(s, ss);
}

static void
postmix_model_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b)
{
    fp2_52t aa[8], bb[8], rr[8], t;

    unpack_vfp2_8(aa, a);
    unpack_vfp2_8(bb, b);

    for (int grp = 0; grp < 2; grp++) {
        int base = grp * 4;

        rr[base + 3] = aa[base + 3];
        rr[base + 2] = aa[base + 2];

        fp2_52_sub_model(&rr[base + 1], &bb[base + 1], &bb[base + 0]);

        fp2_52_add_model(&t, &aa[base + 1], &aa[base + 1]);
        fp2_52_add_model(&rr[base + 0], &t, &aa[base + 0]);
    }

    pack_vfp2_8(r, rr);
}

static void
set_vfp2_lane(vfp2_t *v, int lane, const fp2_52t *val)
{
    fp2_52t lanes[8];
    unpack_vfp2_8(lanes, v);
    lanes[lane] = *val;
    pack_vfp2_8(v, lanes);
}

static void
set_scalar_pattern_bits(digit_t m[NWORDS_ORDER], unsigned pattern, unsigned nbits)
{
    memset(m, 0, NWORDS_ORDER * sizeof(digit_t));
    for (unsigned i = 0; i < nbits; i++) {
        if ((pattern >> i) & 1u) {
            m[i >> 6] |= ((digit_t)1 << (i & 63));
        }
    }
}

static void
prepare_first_step_state(vfp2_t *state,
                         vfp2_t *aux,
                         ec_curve_t *curve1,
                         ec_curve_t *curve2,
                         int bit)
{
    ec_point_52t p1_52, q1_52, pq1_52;
    ec_point_52t p2_52, q2_52, pq2_52;
    fp2_52t a1_52, a2_52;

    random_curve_normalized(curve1);
    random_curve_normalized(curve2);

    ec64to52(&p1_52, &BASIS_THREE.P);
    ec64to52(&q1_52, &BASIS_THREE.Q);
    ec64to52(&pq1_52, &BASIS_THREE.PmQ);

    ec64to52(&p2_52, &BASIS_C.P);
    ec64to52(&q2_52, &BASIS_C.Q);
    ec64to52(&pq2_52, &BASIS_C.PmQ);

    mp_64to52(&a1_52.re, &curve1->A.re);
    mp_64to52(&a1_52.im, &curve1->A.im);
    mp_64to52(&a2_52.re, &curve2->A.re);
    mp_64to52(&a2_52.im, &curve2->A.im);

    build_ladder_state(state,
                       aux,
                       &p1_52,
                       &q1_52,
                       &pq1_52,
                       &p2_52,
                       &q2_52,
                       &pq2_52,
                       &a1_52,
                       &a2_52);

    swap_points_2x4x1x1w(state, aux, bit);
}

static void
scalar_ladder3pt_bits(ec_point_t *r,
                      const digit_t *m,
                      size_t mbitlen,
                      const ec_point_t *p,
                      const ec_point_t *q,
                      const ec_point_t *pq,
                      const ec_curve_t *curve)
{
    ec_point_t x0, x1, x2;

    copy_point(&x0, q);
    copy_point(&x1, p);
    copy_point(&x2, pq);

    for (size_t i = 0; i < mbitlen; i++) {
        int bit = (m[i >> 6] >> (i & 63)) & 1;
        digit_t mask = 0 - (digit_t)(bit == 0);

        swap_points(&x1, &x2, mask);
        xDBLADD_normalized(&x0, &x1, &x0, &x1, &x2, &curve->A24);
        swap_points(&x1, &x2, mask);
    }

    copy_point(r, &x1);
}

static void
scalar_ladder3pt_bits_prev(ec_point_t *r,
                           const digit_t *m,
                           size_t mbitlen,
                           const ec_point_t *p,
                           const ec_point_t *q,
                           const ec_point_t *pq,
                           const ec_curve_t *curve)
{
    ec_point_t x0, x1, x2;
    int prevbit = 0;

    copy_point(&x0, q);
    copy_point(&x1, p);
    copy_point(&x2, pq);

    for (size_t i = 0; i < mbitlen; i++) {
        int bit = (m[i >> 6] >> (i & 63)) & 1;
        int swap = bit ^ prevbit;
        digit_t mask = 0 - (digit_t)swap;

        prevbit = bit;
        swap_points(&x1, &x2, mask);
        xDBLADD_normalized(&x0, &x1, &x0, &x1, &x2, &curve->A24);
    }

    swap_points(&x1, &x2, (digit_t)(0 - (digit_t)prevbit));
    copy_point(r, &x1);
}

static void
build_ladder_state(vfp2_t *x3z3x2z2,
                   vfp2_t *z1x1_A,
                   const ec_point_52t *P,
                   const ec_point_52t *Q,
                   const ec_point_52t *PQ,
                   const ec_point_52t *_P,
                   const ec_point_52t *_Q,
                   const ec_point_52t *_PQ,
                   const fp2_52t *A,
                   const fp2_52t *_A)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        x3z3x2z2->re.limb[i] = _SET(PQ->X.re[i], PQ->Z.re[i], Q->X.re[i], Q->Z.re[i],
                                    _PQ->X.re[i], _PQ->Z.re[i], _Q->X.re[i], _Q->Z.re[i]);
        x3z3x2z2->im.limb[i] = _SET(PQ->X.im[i], PQ->Z.im[i], Q->X.im[i], Q->Z.im[i],
                                    _PQ->X.im[i], _PQ->Z.im[i], _Q->X.im[i], _Q->Z.im[i]);

        z1x1_A->re.limb[i] = _SET(P->Z.re[i], P->X.re[i], 0, A->re[i],
                                  _P->Z.re[i], _P->X.re[i], 0, _A->re[i]);
        z1x1_A->im.limb[i] = _SET(P->Z.im[i], P->X.im[i], 0, A->im[i],
                                  _P->Z.im[i], _P->X.im[i], 0, _A->im[i]);
    }
}

static void
extract_point_from_channels(ec_point_52t *p,
                            const vfp2_t *v,
                            int x_lane,
                            int z_lane)
{
    get_channel_8x1w(p->X.re, &v->re, x_lane);
    get_channel_8x1w(p->X.im, &v->im, x_lane);
    get_channel_8x1w(p->Z.re, &v->re, z_lane);
    get_channel_8x1w(p->Z.im, &v->im, z_lane);
    fp2_52_canonical_modp(&p->X, &p->X);
    fp2_52_canonical_modp(&p->Z, &p->Z);
}

static void
run_vector_ladder_two_lanes(ec_point_t *out1,
                            ec_point_t *out2,
                            const ec_basis_t *basis1,
                            const ec_basis_t *basis2,
                            const ec_curve_t *curve1,
                            const ec_curve_t *curve2,
                            const digit_t *m,
                            size_t mbitlen)
{
    ec_point_52t p1_52, q1_52, pq1_52;
    ec_point_52t p2_52, q2_52, pq2_52;
    fp2_52t a1_52, a2_52;
    ec_point_52t r1_52, r2_52;
    ec_point_52t chk1_52, chk2_52;

    ec64to52(&p1_52, &basis1->P);
    ec64to52(&q1_52, &basis1->Q);
    ec64to52(&pq1_52, &basis1->PmQ);

    ec64to52(&p2_52, &basis2->P);
    ec64to52(&q2_52, &basis2->Q);
    ec64to52(&pq2_52, &basis2->PmQ);

    mp_64to52(&a1_52.re, &curve1->A.re);
    mp_64to52(&a1_52.im, &curve1->A.im);
    mp_64to52(&a2_52.re, &curve2->A.re);
    mp_64to52(&a2_52.im, &curve2->A.im);

    ladder3pt_2x4x1x1w(&r1_52,
                       &r2_52,
                       &p1_52,
                       &q1_52,
                       &pq1_52,
                       &p2_52,
                       &q2_52,
                       &pq2_52,
                       &a1_52,
                       &a2_52,
                       m,
                       mbitlen);

    point52_canonical_modp(&r1_52, &r1_52);
    point52_canonical_modp(&r2_52, &r2_52);

    ec52to64(out1, &r1_52);
    ec52to64(out2, &r2_52);

    ec64to52(&chk1_52, out1);
    ec64to52(&chk2_52, out2);
    if (!point52_equiv_modp(&r1_52, &chk1_52) || !point52_equiv_modp(&r2_52, &chk2_52)) {
        printf("[Layer2-DBG] final ladder output 52<->64 roundtrip unstable\n");
    }
}

static void
point64_to52_canonical(ec_point_52t *out, const ec_point_t *in)
{
    ec64to52(out, in);
    point52_canonical_modp(out, out);
}

static void
run_vector_ladder_two_lanes_52(ec_point_52t *out1,
                               ec_point_52t *out2,
                               const ec_basis_t *basis1,
                               const ec_basis_t *basis2,
                               const ec_curve_t *curve1,
                               const ec_curve_t *curve2,
                               const digit_t *m,
                               size_t mbitlen)
{
    ec_point_52t p1_52, q1_52, pq1_52;
    ec_point_52t p2_52, q2_52, pq2_52;
    fp2_52t a1_52, a2_52;

    ec64to52(&p1_52, &basis1->P);
    ec64to52(&q1_52, &basis1->Q);
    ec64to52(&pq1_52, &basis1->PmQ);

    ec64to52(&p2_52, &basis2->P);
    ec64to52(&q2_52, &basis2->Q);
    ec64to52(&pq2_52, &basis2->PmQ);

    mp_64to52(&a1_52.re, &curve1->A.re);
    mp_64to52(&a1_52.im, &curve1->A.im);
    mp_64to52(&a2_52.re, &curve2->A.re);
    mp_64to52(&a2_52.im, &curve2->A.im);

    ladder3pt_2x4x1x1w(out1,
                       out2,
                       &p1_52,
                       &q1_52,
                       &pq1_52,
                       &p2_52,
                       &q2_52,
                       &pq2_52,
                       &a1_52,
                       &a2_52,
                       m,
                       mbitlen);

    point52_canonical_modp(out1, out1);
    point52_canonical_modp(out2, out2);
}

static void
run_vector_ladder_two_lanes_custom_52(ec_point_52t *out1,
                                      ec_point_52t *out2,
                                      const ec_basis_t *basis1,
                                      const ec_basis_t *basis2,
                                      const ec_curve_t *curve1,
                                      const ec_curve_t *curve2,
                                      const digit_t *m,
                                      size_t mbitlen,
                                      int mode)
{
    ec_point_52t p1_52, q1_52, pq1_52;
    ec_point_52t p2_52, q2_52, pq2_52;
    fp2_52t a1_52, a2_52;
    vfp2_t state, aux;
    int prevbit = (mode == 1) ? 1 : 0;

    ec64to52(&p1_52, &basis1->P);
    ec64to52(&q1_52, &basis1->Q);
    ec64to52(&pq1_52, &basis1->PmQ);
    ec64to52(&p2_52, &basis2->P);
    ec64to52(&q2_52, &basis2->Q);
    ec64to52(&pq2_52, &basis2->PmQ);

    mp_64to52(&a1_52.re, &curve1->A.re);
    mp_64to52(&a1_52.im, &curve1->A.im);
    mp_64to52(&a2_52.re, &curve2->A.re);
    mp_64to52(&a2_52.im, &curve2->A.im);

    build_ladder_state(&state,
                       &aux,
                       &p1_52,
                       &q1_52,
                       &pq1_52,
                       &p2_52,
                       &q2_52,
                       &pq2_52,
                       &a1_52,
                       &a2_52);

    for (size_t i = 0; i < mbitlen; i++) {
        int bit = (m[i >> 6] >> (i & 63)) & 1;

        if (mode == 3 || mode == 4) {
            int swap = (mode == 3) ? (bit == 0) : (bit == 1);
            swap_points_2x4x1x1w(&state, &aux, swap);
            xDBLADD_2x4x1x1w(&state, &aux);
            swap_points_2x4x1x1w(&state, &aux, swap);
        } else {
            int b = (mode == 2) ? (bit ^ 1) : bit;
            int swap = b ^ prevbit;
            prevbit = b;
            swap_points_2x4x1x1w(&state, &aux, swap);
            xDBLADD_2x4x1x1w(&state, &aux);
        }
    }

    if (mode == 0 || mode == 1 || mode == 2) {
        swap_points_2x4x1x1w(&state, &aux, prevbit);
    }

    extract_point_from_channels(out1, &aux, 6, 7);
    extract_point_from_channels(out2, &aux, 2, 3);
    point52_canonical_modp(out1, out1);
    point52_canonical_modp(out2, out2);
}

static int
run_ladder_case(const ec_basis_t *basis1,
                const ec_basis_t *basis2,
                const ec_curve_t *curve1,
                const ec_curve_t *curve2,
                const digit_t *m,
                size_t mbitlen,
                int verbose)
{
    ec_point_t scalar_r1, scalar_r2;
    ec_point_t vec_r1, vec_r2;

    scalar_ladder3pt_bits(&scalar_r1, m, mbitlen, &basis1->P, &basis1->Q, &basis1->PmQ, curve1);
    scalar_ladder3pt_bits(&scalar_r2, m, mbitlen, &basis2->P, &basis2->Q, &basis2->PmQ, curve2);

    run_vector_ladder_two_lanes(&vec_r1, &vec_r2, basis1, basis2, curve1, curve2, m, mbitlen);

    int ok1 = point64_equal(&scalar_r1, &vec_r1);
    int ok2 = point64_equal(&scalar_r2, &vec_r2);

    if (!(ok1 && ok2) && verbose) {
        ec_point_t scalar_prev_r1, scalar_prev_r2;

        scalar_ladder3pt_bits_prev(&scalar_prev_r1, m, mbitlen, &basis1->P, &basis1->Q, &basis1->PmQ, curve1);
        scalar_ladder3pt_bits_prev(&scalar_prev_r2, m, mbitlen, &basis2->P, &basis2->Q, &basis2->PmQ, curve2);

        printf("    mismatch: mbitlen=%zu m[0]=0x%016llx\n",
               mbitlen,
               (unsigned long long)m[0]);
        printf("      lane0 scalar==vec: %s\n", ok1 ? "YES" : "NO");
        printf("      lane1 scalar==vec: %s\n", ok2 ? "YES" : "NO");
        printf("      lane0 scalar-prev==vec: %s\n", point64_equal(&scalar_prev_r1, &vec_r1) ? "YES" : "NO");
        printf("      lane1 scalar-prev==vec: %s\n", point64_equal(&scalar_prev_r2, &vec_r2) ? "YES" : "NO");
    }

    return ok1 && ok2;
}

static void
find_point_lane_pair(const vfp2_t *v, const ec_point_52t *target, int *x_lane, int *z_lane)
{
    ec_point_52t t;

    *x_lane = -1;
    *z_lane = -1;

    for (int x = 0; x < 8; x++) {
        for (int z = 0; z < 8; z++) {
            extract_point_from_channels(&t, v, x, z);
            if (point52_projective_equal(&t, target)) {
                *x_lane = x;
                *z_lane = z;
                return;
            }
        }
    }
}

static void
debug_fixed_case_stepwise_prev_52(const ec_basis_t *basis1,
                                  const ec_basis_t *basis2,
                                  const ec_curve_t *curve1,
                                  const ec_curve_t *curve2,
                                  const digit_t *m,
                                  size_t mbitlen)
{
    ec_point_52t p1_52, q1_52, pq1_52;
    ec_point_52t p2_52, q2_52, pq2_52;
    fp2_52t a1_52, a2_52;
    vfp2_t state, aux;

    ec_point_t mx1_0, mx2_0, mx3_0;
    ec_point_t mx1_1, mx2_1, mx3_1;
    ec_point_52t mx1_0_52, mx2_0_52, mx3_0_52;
    ec_point_52t mx1_1_52, mx2_1_52, mx3_1_52;
    ec_point_52t vx1_0, vx2_0, vx3_0;
    ec_point_52t vx1_1, vx2_1, vx3_1;
    ec_point_52t vout_0, vout_1;
    ec_point_52t sout_0, sout_1;
    vfp2_t tstate, taux;
    int prevbit = 0;

    ec64to52(&p1_52, &basis1->P);
    ec64to52(&q1_52, &basis1->Q);
    ec64to52(&pq1_52, &basis1->PmQ);
    ec64to52(&p2_52, &basis2->P);
    ec64to52(&q2_52, &basis2->Q);
    ec64to52(&pq2_52, &basis2->PmQ);

    mp_64to52(&a1_52.re, &curve1->A.re);
    mp_64to52(&a1_52.im, &curve1->A.im);
    mp_64to52(&a2_52.re, &curve2->A.re);
    mp_64to52(&a2_52.im, &curve2->A.im);

    build_ladder_state(&state,
                       &aux,
                       &p1_52,
                       &q1_52,
                       &pq1_52,
                       &p2_52,
                       &q2_52,
                       &pq2_52,
                       &a1_52,
                       &a2_52);

    mx2_0_52 = q1_52;
    mx1_0_52 = p1_52;
    mx3_0_52 = pq1_52;
    mx2_1_52 = q2_52;
    mx1_1_52 = p2_52;
    mx3_1_52 = pq2_52;

    for (size_t i = 0; i < mbitlen; i++) {
        int bit = (m[i >> 6] >> (i & 63)) & 1;
        int swap = bit ^ prevbit;
        prevbit = bit;

        swap_points_52(&mx1_0_52, &mx3_0_52, swap);
        swap_points_52(&mx1_1_52, &mx3_1_52, swap);
        swap_points_2x4x1x1w(&state, &aux, swap);

        extract_point_from_channels(&vx2_0, &state, 5, 4);
        extract_point_from_channels(&vx1_0, &aux, 6, 7);
        extract_point_from_channels(&vx3_0, &state, 7, 6);
        extract_point_from_channels(&vx2_1, &state, 1, 0);
        extract_point_from_channels(&vx1_1, &aux, 2, 3);
        extract_point_from_channels(&vx3_1, &state, 3, 2);

        if (!point52_projective_equal(&vx2_0, &mx2_0_52) || !point52_projective_equal(&vx1_0, &mx1_0_52)
            || !point52_projective_equal(&vx3_0, &mx3_0_52) || !point52_projective_equal(&vx2_1, &mx2_1_52)
            || !point52_projective_equal(&vx1_1, &mx1_1_52) || !point52_projective_equal(&vx3_1, &mx3_1_52)) {
            printf("[Plan-Step52] pre-xDBLADD mapping mismatch at step=%zu bit=%d\n", i, bit);
            printf("[Plan-Step52] lane0 (x2/x1/x3) match: %s/%s/%s\n",
                   point52_projective_equal(&vx2_0, &mx2_0_52) ? "Y" : "N",
                   point52_projective_equal(&vx1_0, &mx1_0_52) ? "Y" : "N",
                   point52_projective_equal(&vx3_0, &mx3_0_52) ? "Y" : "N");
            printf("[Plan-Step52] lane1 (x2/x1/x3) match: %s/%s/%s\n",
                   point52_projective_equal(&vx2_1, &mx2_1_52) ? "Y" : "N",
                   point52_projective_equal(&vx1_1, &mx1_1_52) ? "Y" : "N",
                   point52_projective_equal(&vx3_1, &mx3_1_52) ? "Y" : "N");
            return;
        }

        scalar_xdbladd_2x4_model_52(&mx3_0_52, &mx2_0_52, &mx1_0_52, &a1_52);
        scalar_xdbladd_2x4_model_52(&mx3_1_52, &mx2_1_52, &mx1_1_52, &a2_52);
        xDBLADD_2x4x1x1w(&state, &aux);

        extract_point_from_channels(&vx2_0, &state, 5, 4);
        extract_point_from_channels(&vx3_0, &state, 7, 6);
        extract_point_from_channels(&vx2_1, &state, 1, 0);
        extract_point_from_channels(&vx3_1, &state, 3, 2);
        if (!point52_projective_equal(&vx2_0, &mx2_0_52) || !point52_projective_equal(&vx3_0, &mx3_0_52)
            || !point52_projective_equal(&vx2_1, &mx2_1_52) || !point52_projective_equal(&vx3_1, &mx3_1_52)) {
            printf("[Plan-Step52] post-xDBLADD model mismatch at step=%zu bit=%d\n", i, bit);
            printf("[Plan-Step52] lane0 (x2/x3) match: %s/%s\n",
                   point52_projective_equal(&vx2_0, &mx2_0_52) ? "Y" : "N",
                   point52_projective_equal(&vx3_0, &mx3_0_52) ? "Y" : "N");
            printf("[Plan-Step52] lane1 (x2/x3) match: %s/%s\n",
                   point52_projective_equal(&vx2_1, &mx2_1_52) ? "Y" : "N",
                   point52_projective_equal(&vx3_1, &mx3_1_52) ? "Y" : "N");
            {
                int sx0, sz0, sx1, sz1;
                int ax0, az0, ax1, az1;
                int sx30, sz30, sx31, sz31;
                int ax30, az30, ax31, az31;
                find_point_lane_pair(&state, &mx2_0_52, &sx0, &sz0);
                find_point_lane_pair(&state, &mx2_1_52, &sx1, &sz1);
                find_point_lane_pair(&aux, &mx2_0_52, &ax0, &az0);
                find_point_lane_pair(&aux, &mx2_1_52, &ax1, &az1);
                find_point_lane_pair(&state, &mx3_0_52, &sx30, &sz30);
                find_point_lane_pair(&state, &mx3_1_52, &sx31, &sz31);
                find_point_lane_pair(&aux, &mx3_0_52, &ax30, &az30);
                find_point_lane_pair(&aux, &mx3_1_52, &ax31, &az31);
                printf("[Plan-Step52] model-x2 lane0 found in state at (x,z)=(%d,%d)\n", sx0, sz0);
                printf("[Plan-Step52] model-x2 lane1 found in state at (x,z)=(%d,%d)\n", sx1, sz1);
                printf("[Plan-Step52] model-x2 lane0 found in aux   at (x,z)=(%d,%d)\n", ax0, az0);
                printf("[Plan-Step52] model-x2 lane1 found in aux   at (x,z)=(%d,%d)\n", ax1, az1);
                printf("[Plan-Step52] model-x3 lane0 found in state at (x,z)=(%d,%d)\n", sx30, sz30);
                printf("[Plan-Step52] model-x3 lane1 found in state at (x,z)=(%d,%d)\n", sx31, sz31);
                printf("[Plan-Step52] model-x3 lane0 found in aux   at (x,z)=(%d,%d)\n", ax30, az30);
                printf("[Plan-Step52] model-x3 lane1 found in aux   at (x,z)=(%d,%d)\n", ax31, az31);
            }
            return;
        }
    }

    swap_points_52(&mx1_0_52, &mx3_0_52, prevbit);
    swap_points_52(&mx1_1_52, &mx3_1_52, prevbit);
    sout_0 = mx1_0_52;
    sout_1 = mx1_1_52;

    tstate = state;
    taux = aux;
    swap_points_2x4x1x1w(&tstate, &taux, prevbit);
    extract_point_from_channels(&vout_0, &taux, 6, 7);
    extract_point_from_channels(&vout_1, &taux, 2, 3);

    printf("[Plan-Step52] final default extraction lane0==kernel-model: %s\n",
           point52_projective_equal(&vout_0, &sout_0) ? "YES" : "NO");
    printf("[Plan-Step52] final default extraction lane1==kernel-model: %s\n",
           point52_projective_equal(&vout_1, &sout_1) ? "YES" : "NO");

    {
        int lx0, lz0, lx1, lz1;
        find_point_lane_pair(&taux, &sout_0, &lx0, &lz0);
        find_point_lane_pair(&taux, &sout_1, &lx1, &lz1);
        printf("[Plan-Step52] lane0 kernel-model found in z1x1_A at (x,z)=(%d,%d)\n", lx0, lz0);
        printf("[Plan-Step52] lane1 kernel-model found in z1x1_A at (x,z)=(%d,%d)\n", lx1, lz1);
    }
}

static void
run_fixed_case_debug_plan(void)
{
    digit_t m[NWORDS_ORDER] = {0};
    digit_t m_inv[NWORDS_ORDER] = {0};
    ec_curve_t curve1 = CURVE_E0;
    ec_curve_t curve2 = CURVE_E0;
    ec_point_t scalar_plain_0, scalar_plain_1;
    ec_point_t scalar_plain_inv_0, scalar_plain_inv_1;
    ec_point_t scalar_prev_0, scalar_prev_1;
    ec_point_t scalar_kernel_0, scalar_kernel_1;
    ec_point_52t scalar_plain_52_0, scalar_plain_52_1;
    ec_point_52t scalar_plain_inv_52_0, scalar_plain_inv_52_1;
    ec_point_52t scalar_prev_52_0, scalar_prev_52_1;
    ec_point_52t scalar_kernel_52_0, scalar_kernel_52_1;
    ec_point_52t vec_52_0, vec_52_1;
    ec_point_52t vec_m1_0, vec_m1_1;
    ec_point_52t vec_m2_0, vec_m2_1;
    ec_point_52t vec_m3_0, vec_m3_1;
    ec_point_52t vec_m4_0, vec_m4_1;

    set_scalar_pattern_bits(m, 0x2u, 2);
    set_scalar_pattern_bits(m_inv, 0x1u, 2);

    scalar_ladder3pt_bits(&scalar_plain_0, m, 2, &BASIS_THREE.P, &BASIS_THREE.Q, &BASIS_THREE.PmQ, &curve1);
    scalar_ladder3pt_bits(&scalar_plain_1, m, 2, &BASIS_C.P, &BASIS_C.Q, &BASIS_C.PmQ, &curve2);
    scalar_ladder3pt_bits(&scalar_plain_inv_0, m_inv, 2, &BASIS_THREE.P, &BASIS_THREE.Q, &BASIS_THREE.PmQ, &curve1);
    scalar_ladder3pt_bits(&scalar_plain_inv_1, m_inv, 2, &BASIS_C.P, &BASIS_C.Q, &BASIS_C.PmQ, &curve2);
    scalar_ladder3pt_bits_prev(&scalar_prev_0, m, 2, &BASIS_THREE.P, &BASIS_THREE.Q, &BASIS_THREE.PmQ, &curve1);
    scalar_ladder3pt_bits_prev(&scalar_prev_1, m, 2, &BASIS_C.P, &BASIS_C.Q, &BASIS_C.PmQ, &curve2);
    scalar_ladder3pt_bits_prev_kernel_model(&scalar_kernel_0, m, 2, &BASIS_THREE.P, &BASIS_THREE.Q, &BASIS_THREE.PmQ, &curve1.A);
    scalar_ladder3pt_bits_prev_kernel_model(&scalar_kernel_1, m, 2, &BASIS_C.P, &BASIS_C.Q, &BASIS_C.PmQ, &curve2.A);

    point64_to52_canonical(&scalar_plain_52_0, &scalar_plain_0);
    point64_to52_canonical(&scalar_plain_52_1, &scalar_plain_1);
    point64_to52_canonical(&scalar_plain_inv_52_0, &scalar_plain_inv_0);
    point64_to52_canonical(&scalar_plain_inv_52_1, &scalar_plain_inv_1);
    point64_to52_canonical(&scalar_prev_52_0, &scalar_prev_0);
    point64_to52_canonical(&scalar_prev_52_1, &scalar_prev_1);
    point64_to52_canonical(&scalar_kernel_52_0, &scalar_kernel_0);
    point64_to52_canonical(&scalar_kernel_52_1, &scalar_kernel_1);

    run_vector_ladder_two_lanes_52(&vec_52_0,
                                   &vec_52_1,
                                   &BASIS_THREE,
                                   &BASIS_C,
                                   &curve1,
                                   &curve2,
                                   m,
                                   2);
    run_vector_ladder_two_lanes_custom_52(&vec_m1_0,
                                          &vec_m1_1,
                                          &BASIS_THREE,
                                          &BASIS_C,
                                          &curve1,
                                          &curve2,
                                          m,
                                          2,
                                          1);
    run_vector_ladder_two_lanes_custom_52(&vec_m2_0,
                                          &vec_m2_1,
                                          &BASIS_THREE,
                                          &BASIS_C,
                                          &curve1,
                                          &curve2,
                                          m,
                                          2,
                                          2);
    run_vector_ladder_two_lanes_custom_52(&vec_m3_0,
                                          &vec_m3_1,
                                          &BASIS_THREE,
                                          &BASIS_C,
                                          &curve1,
                                          &curve2,
                                          m,
                                          2,
                                          3);
    run_vector_ladder_two_lanes_custom_52(&vec_m4_0,
                                          &vec_m4_1,
                                          &BASIS_THREE,
                                          &BASIS_C,
                                          &curve1,
                                          &curve2,
                                          m,
                                          2,
                                          4);

    printf("[Plan-FIX] case bits=2 pattern=0x2 on CURVE_E0\n");
    printf("[Plan-FIX] scalar(bits)==scalar(prev) lane0 exact/proj: %s/%s\n",
           point52_equiv_modp(&scalar_plain_52_0, &scalar_prev_52_0) ? "YES" : "NO",
           point52_projective_equal(&scalar_plain_52_0, &scalar_prev_52_0) ? "YES" : "NO");
    printf("[Plan-FIX] scalar(bits)==scalar(prev) lane1 exact/proj: %s/%s\n",
           point52_equiv_modp(&scalar_plain_52_1, &scalar_prev_52_1) ? "YES" : "NO",
           point52_projective_equal(&scalar_plain_52_1, &scalar_prev_52_1) ? "YES" : "NO");
    printf("[Plan-FIX] vec52==scalar(bits) lane0 exact/proj: %s/%s\n",
           point52_equiv_modp(&vec_52_0, &scalar_plain_52_0) ? "YES" : "NO",
           point52_projective_equal(&vec_52_0, &scalar_plain_52_0) ? "YES" : "NO");
    printf("[Plan-FIX] vec52==scalar(bits) lane1 exact/proj: %s/%s\n",
           point52_equiv_modp(&vec_52_1, &scalar_plain_52_1) ? "YES" : "NO",
           point52_projective_equal(&vec_52_1, &scalar_plain_52_1) ? "YES" : "NO");
    printf("[Plan-FIX] vec52==scalar(bits^0x3) lane0 exact/proj: %s/%s\n",
           point52_equiv_modp(&vec_52_0, &scalar_plain_inv_52_0) ? "YES" : "NO",
           point52_projective_equal(&vec_52_0, &scalar_plain_inv_52_0) ? "YES" : "NO");
    printf("[Plan-FIX] vec52==scalar(bits^0x3) lane1 exact/proj: %s/%s\n",
           point52_equiv_modp(&vec_52_1, &scalar_plain_inv_52_1) ? "YES" : "NO",
           point52_projective_equal(&vec_52_1, &scalar_plain_inv_52_1) ? "YES" : "NO");
    printf("[Plan-FIX] vec52==scalar(prev) lane0 exact/proj: %s/%s\n",
           point52_equiv_modp(&vec_52_0, &scalar_prev_52_0) ? "YES" : "NO",
           point52_projective_equal(&vec_52_0, &scalar_prev_52_0) ? "YES" : "NO");
    printf("[Plan-FIX] vec52==scalar(prev) lane1 exact/proj: %s/%s\n",
           point52_equiv_modp(&vec_52_1, &scalar_prev_52_1) ? "YES" : "NO",
           point52_projective_equal(&vec_52_1, &scalar_prev_52_1) ? "YES" : "NO");
    printf("[Plan-FIX] vec52==kernel-model lane0 exact/proj: %s/%s\n",
           point52_equiv_modp(&vec_52_0, &scalar_kernel_52_0) ? "YES" : "NO",
           point52_projective_equal(&vec_52_0, &scalar_kernel_52_0) ? "YES" : "NO");
    printf("[Plan-FIX] vec52==kernel-model lane1 exact/proj: %s/%s\n",
           point52_equiv_modp(&vec_52_1, &scalar_kernel_52_1) ? "YES" : "NO",
           point52_projective_equal(&vec_52_1, &scalar_kernel_52_1) ? "YES" : "NO");
    printf("[Plan-FIX] mode1(prev=1) == scalar(bits) lane0/lane1 proj: %s/%s\n",
           point52_projective_equal(&vec_m1_0, &scalar_plain_52_0) ? "YES" : "NO",
           point52_projective_equal(&vec_m1_1, &scalar_plain_52_1) ? "YES" : "NO");
    printf("[Plan-FIX] mode2(bit^1) == scalar(bits) lane0/lane1 proj: %s/%s\n",
           point52_projective_equal(&vec_m2_0, &scalar_plain_52_0) ? "YES" : "NO",
           point52_projective_equal(&vec_m2_1, &scalar_plain_52_1) ? "YES" : "NO");
    printf("[Plan-FIX] mode3(two-swap b0) == scalar(bits) lane0/lane1 proj: %s/%s\n",
           point52_projective_equal(&vec_m3_0, &scalar_plain_52_0) ? "YES" : "NO",
           point52_projective_equal(&vec_m3_1, &scalar_plain_52_1) ? "YES" : "NO");
    printf("[Plan-FIX] mode4(two-swap b1) == scalar(bits) lane0/lane1 proj: %s/%s\n",
           point52_projective_equal(&vec_m4_0, &scalar_plain_52_0) ? "YES" : "NO",
           point52_projective_equal(&vec_m4_1, &scalar_plain_52_1) ? "YES" : "NO");

    debug_fixed_case_stepwise_prev_52(&BASIS_THREE,
                                      &BASIS_C,
                                      &curve1,
                                      &curve2,
                                      m,
                                      2);
}

static void
debug_first_xdbladd_step(const ec_basis_t *basis1,
                         const ec_basis_t *basis2,
                         const ec_curve_t *curve1,
                         const ec_curve_t *curve2,
                         const digit_t *m,
                         size_t mbitlen)
{
    ec_point_52t p1_52, q1_52, pq1_52;
    ec_point_52t p2_52, q2_52, pq2_52;
    fp2_52t a1_52, a2_52;
    fp2_52t zero_52 = {0};
    vfp2_t state, aux;
    vfp2_t tstate, taux;

    ec_point_t sx0_0, sx1_0, sx2_0;
    ec_point_t sx0_1, sx1_1, sx2_1;
    ec_point_t vxr0, vxr1;
    ec_point_t pre_x3_0, pre_x2_0, pre_x1_0;
    ec_point_t pre_x3_1, pre_x2_1, pre_x1_1;
    ec_point_52t pre_x2_52_0, pre_x2_52_1;
    ec_point_t pre_x2_0_swz, pre_x2_1_swz;
    ec_point_t exp_x3_0, exp_x2_0;
    ec_point_t exp_x3_1, exp_x2_1;
    ec_point_t got_x3_0, got_x2_0, got_x1_0;
    ec_point_t got_x3_1, got_x2_1, got_x1_1;
    ec_point_52t got_x2_52_0, got_x2_52_1;
    ec_point_52t exp_x2_52_0, exp_x2_52_1;
    fp2_52t a52_0, a52_1;
    ec_point_t got_x2_0_swz, got_x2_1_swz;
    ec_point_t dep_x2a_0, dep_x2b_0, dep_x2a_1, dep_x2b_1;
    vfp2_t dep_state_a, dep_aux_a, dep_state_b, dep_aux_b;
    vfp2_t dep_h2_a, dep_h2_b, dep_sqr_a, dep_sqr_b, dep_prea_a, dep_prea_b, dep_preb_a, dep_preb_b, dep_mul2_a, dep_mul2_b, dep_out_a, dep_out_b;
    vfp2_t pre_state_vec, pre_aux_vec;
    vfp2_t trace_h2, trace_sqr, trace_prea, trace_preb, trace_mul2, trace_out;
    vfp2_t trace_mul_self;
    ec_point_t dbl_x2_0, dbl_x2_1;
    ec_point_t dbl_x2_0_swz, dbl_x2_1_swz;
    ec_point_t trace_x2_0, trace_x2_1;
    fp2_t a64_0, a64_1;
    fp2_t mix_x0, mix_z0, mix_x1, mix_z1;
    fp2_t sqr_e0, sqr_f0, sqr_e1, sqr_f1;
    fp2_t mul_a0, mul_b0, mul_a1, mul_b1;
    fp2_52t pre_x2_raw0, pre_x2_raw1, pre_x2_rt0, pre_x2_rt1;
    fp2_52t exp_b52_0, exp_a52_0, exp_b52_1, exp_a52_1;
    fp2_52t got_b52_0, got_a52_0, got_b52_1, got_a52_1;
    fp2_52t exp_s52_0, exp_t52_0, exp_z452_0, exp_s52_1, exp_t52_1, exp_z452_1;
    fp2_52t got_s52_0, got_aprea52_0, got_t52_0, got_z452_0, got_s52_1, got_aprea52_1, got_t52_1, got_z452_1;
    fp2_52t t52_a, t52_b, u52;
    fp2_t exp_h2_u0, exp_h2_v0, exp_h2_s0, exp_h2_t0, exp_h2_sx30, exp_h2_tx30, exp_sqr_e0, exp_sqr_f0, exp_mul_a0, exp_mul_b0;
    fp2_t exp_h2_u1, exp_h2_v1, exp_h2_s1, exp_h2_t1, exp_h2_sx31, exp_h2_tx31, exp_sqr_e1, exp_sqr_f1, exp_mul_a1, exp_mul_b1;
    fp2_t t0, t1, t2;
    ec_point_52t t52;
    int prevbit = 0;

    ec64to52(&p1_52, &basis1->P);
    ec64to52(&q1_52, &basis1->Q);
    ec64to52(&pq1_52, &basis1->PmQ);
    ec64to52(&p2_52, &basis2->P);
    ec64to52(&q2_52, &basis2->Q);
    ec64to52(&pq2_52, &basis2->PmQ);

    mp_64to52(&a1_52.re, &curve1->A.re);
    mp_64to52(&a1_52.im, &curve1->A.im);
    mp_64to52(&a2_52.re, &curve2->A.re);
    mp_64to52(&a2_52.im, &curve2->A.im);

    build_ladder_state(&state, &aux, &p1_52, &q1_52, &pq1_52, &p2_52, &q2_52, &pq2_52, &a1_52, &a2_52);

    copy_point(&sx0_0, &basis1->Q);
    copy_point(&sx1_0, &basis1->P);
    copy_point(&sx2_0, &basis1->PmQ);
    copy_point(&sx0_1, &basis2->Q);
    copy_point(&sx1_1, &basis2->P);
    copy_point(&sx2_1, &basis2->PmQ);

    for (size_t i = 0; i < mbitlen; i++) {
        int bit = (m[i >> 6] >> (i & 63)) & 1;
        int vswap = bit ^ prevbit;
        digit_t smask = 0 - (digit_t)(bit == 0);

        prevbit = bit;

        swap_points_2x4x1x1w(&state, &aux, vswap);

        if (i == 0) {
            dep_state_a = state;
            dep_aux_a = aux;
            dep_state_b = state;
            dep_aux_b = aux;

            swap_points_2x4x1x1w(&dep_state_b, &dep_aux_b, 1);

            xDBLADD_2x4x1x1w_trace(&dep_h2_a, &dep_sqr_a, &dep_prea_a, &dep_preb_a, &dep_mul2_a, &dep_out_a, &dep_state_a, &dep_aux_a);
            xDBLADD_2x4x1x1w_trace(&dep_h2_b, &dep_sqr_b, &dep_prea_b, &dep_preb_b, &dep_mul2_b, &dep_out_b, &dep_state_b, &dep_aux_b);
            printf("[Layer2-DBG] dep h2 lane5 stable under x3/x1 swap: %s\n", vfp2_lane_equiv(&dep_h2_a, &dep_h2_b, 5) ? "YES" : "NO");
            printf("[Layer2-DBG] dep h2 lane4 stable under x3/x1 swap: %s\n", vfp2_lane_equiv(&dep_h2_a, &dep_h2_b, 4) ? "YES" : "NO");
            printf("[Layer2-DBG] dep h2 lane1 stable under x3/x1 swap: %s\n", vfp2_lane_equiv(&dep_h2_a, &dep_h2_b, 1) ? "YES" : "NO");
            printf("[Layer2-DBG] dep h2 lane0 stable under x3/x1 swap: %s\n", vfp2_lane_equiv(&dep_h2_a, &dep_h2_b, 0) ? "YES" : "NO");
            printf("[Layer2-DBG] dep sqr lane5 stable under x3/x1 swap: %s\n", vfp2_lane_equiv(&dep_sqr_a, &dep_sqr_b, 5) ? "YES" : "NO");
            printf("[Layer2-DBG] dep sqr lane4 stable under x3/x1 swap: %s\n", vfp2_lane_equiv(&dep_sqr_a, &dep_sqr_b, 4) ? "YES" : "NO");
            printf("[Layer2-DBG] dep sqr lane1 stable under x3/x1 swap: %s\n", vfp2_lane_equiv(&dep_sqr_a, &dep_sqr_b, 1) ? "YES" : "NO");
            printf("[Layer2-DBG] dep sqr lane0 stable under x3/x1 swap: %s\n", vfp2_lane_equiv(&dep_sqr_a, &dep_sqr_b, 0) ? "YES" : "NO");
            printf("[Layer2-DBG] dep mul2 lane5 stable under x3/x1 swap: %s\n", vfp2_lane_equiv(&dep_mul2_a, &dep_mul2_b, 5) ? "YES" : "NO");
            printf("[Layer2-DBG] dep mul2 lane4 stable under x3/x1 swap: %s\n", vfp2_lane_equiv(&dep_mul2_a, &dep_mul2_b, 4) ? "YES" : "NO");
            printf("[Layer2-DBG] dep mul2 lane1 stable under x3/x1 swap: %s\n", vfp2_lane_equiv(&dep_mul2_a, &dep_mul2_b, 1) ? "YES" : "NO");
            printf("[Layer2-DBG] dep mul2 lane0 stable under x3/x1 swap: %s\n", vfp2_lane_equiv(&dep_mul2_a, &dep_mul2_b, 0) ? "YES" : "NO");

            xDBLADD_2x4x1x1w(&dep_state_a, &dep_aux_a);
            xDBLADD_2x4x1x1w(&dep_state_b, &dep_aux_b);

            extract_point_from_channels(&t52, &dep_state_a, 5, 4);
            ec52to64(&dep_x2a_0, &t52);
            extract_point_from_channels(&t52, &dep_state_b, 5, 4);
            ec52to64(&dep_x2b_0, &t52);
            extract_point_from_channels(&t52, &dep_state_a, 1, 0);
            ec52to64(&dep_x2a_1, &t52);
            extract_point_from_channels(&t52, &dep_state_b, 1, 0);
            ec52to64(&dep_x2b_1, &t52);

            if (!point64_equal(&dep_x2a_0, &dep_x2b_0) || !point64_equal(&dep_x2a_1, &dep_x2b_1)) {
                printf("[Layer2-DBG] x2-dependency break at step=0: x2 changes when swapping x1/x3\n");
                printf("[Layer2-DBG] lane0 x2 independent of x1/x3: %s\n", point64_equal(&dep_x2a_0, &dep_x2b_0) ? "YES" : "NO");
                printf("[Layer2-DBG] lane1 x2 independent of x1/x3: %s\n", point64_equal(&dep_x2a_1, &dep_x2b_1) ? "YES" : "NO");
            }
        }

        extract_point_from_channels(&t52, &state, 7, 6);
        ec52to64(&pre_x3_0, &t52);
        extract_point_from_channels(&t52, &state, 5, 4);
        pre_x2_52_0 = t52;
        ec52to64(&pre_x2_0, &t52);
        extract_point_from_channels(&t52, &state, 4, 5);
        ec52to64(&pre_x2_0_swz, &t52);
        extract_point_from_channels(&t52, &aux, 6, 7);
        ec52to64(&pre_x1_0, &t52);
        extract_fp2_lane_64(&a64_0, &aux, 4);

        extract_point_from_channels(&t52, &state, 3, 2);
        ec52to64(&pre_x3_1, &t52);
        extract_point_from_channels(&t52, &state, 1, 0);
        pre_x2_52_1 = t52;
        ec52to64(&pre_x2_1, &t52);
        extract_point_from_channels(&t52, &state, 0, 1);
        ec52to64(&pre_x2_1_swz, &t52);
        extract_point_from_channels(&t52, &aux, 2, 3);
        ec52to64(&pre_x1_1, &t52);
        extract_fp2_lane_64(&a64_1, &aux, 0);
        extract_fp2_lane_52(&a52_0, &aux, 4);
        extract_fp2_lane_52(&a52_1, &aux, 0);

        if (i == 0) {
            printf("[Layer2-DBG] map lane0 pre_x2==scalar_x0: %s\n", point64_equal(&pre_x2_0, &sx0_0) ? "YES" : "NO");
            printf("[Layer2-DBG] map lane1 pre_x2==scalar_x0: %s\n", point64_equal(&pre_x2_1, &sx0_1) ? "YES" : "NO");
            printf("[Layer2-DBG] map lane0 pre_x3==(swap?x1:x2): %s\n", point64_equal(&pre_x3_0, vswap ? &sx1_0 : &sx2_0) ? "YES" : "NO");
            printf("[Layer2-DBG] map lane0 pre_x1==(swap?x2:x1): %s\n", point64_equal(&pre_x1_0, vswap ? &sx2_0 : &sx1_0) ? "YES" : "NO");
            printf("[Layer2-DBG] map lane1 pre_x3==(swap?x1:x2): %s\n", point64_equal(&pre_x3_1, vswap ? &sx1_1 : &sx2_1) ? "YES" : "NO");
            printf("[Layer2-DBG] map lane1 pre_x1==(swap?x2:x1): %s\n", point64_equal(&pre_x1_1, vswap ? &sx2_1 : &sx1_1) ? "YES" : "NO");
            extract_fp2_lane_52(&pre_x2_raw0, &state, 5);
            extract_fp2_lane_52(&pre_x2_raw1, &state, 1);
            mp_64to52(&pre_x2_rt0.re, &pre_x2_0.x.re);
            mp_64to52(&pre_x2_rt0.im, &pre_x2_0.x.im);
            mp_64to52(&pre_x2_rt1.re, &pre_x2_1.x.re);
            mp_64to52(&pre_x2_rt1.im, &pre_x2_1.x.im);
            printf("[Layer2-DBG] pre_x2 lane0 roundtrip(52<->64) X stable: %s\n", fp2_52_equiv_modp(&pre_x2_raw0, &pre_x2_rt0) ? "YES" : "NO");
            printf("[Layer2-DBG] pre_x2 lane1 roundtrip(52<->64) X stable: %s\n", fp2_52_equiv_modp(&pre_x2_raw1, &pre_x2_rt1) ? "YES" : "NO");
        }

        copy_point(&exp_x3_0, &pre_x3_0);
        copy_point(&exp_x2_0, &pre_x2_0);
        copy_point(&exp_x3_1, &pre_x3_1);
        copy_point(&exp_x2_1, &pre_x2_1);
        scalar_xdbladd_2x4_model(&exp_x3_0, &exp_x2_0, &pre_x1_0, &a64_0);
        scalar_xdbladd_2x4_model(&exp_x3_1, &exp_x2_1, &pre_x1_1, &a64_1);

        pre_state_vec = state;
        pre_aux_vec = aux;
        xDBLADD_2x4x1x1w(&state, &aux);

        extract_point_from_channels(&t52, &state, 7, 6);
        ec52to64(&got_x3_0, &t52);
        extract_point_from_channels(&t52, &state, 5, 4);
        got_x2_52_0 = t52;
        ec52to64(&got_x2_0, &t52);
        extract_point_from_channels(&t52, &state, 4, 5);
        ec52to64(&got_x2_0_swz, &t52);
        extract_point_from_channels(&t52, &aux, 6, 7);
        ec52to64(&got_x1_0, &t52);

        extract_point_from_channels(&t52, &state, 3, 2);
        ec52to64(&got_x3_1, &t52);
        extract_point_from_channels(&t52, &state, 1, 0);
        got_x2_52_1 = t52;
        ec52to64(&got_x2_1, &t52);
        extract_point_from_channels(&t52, &state, 0, 1);
        ec52to64(&got_x2_1_swz, &t52);
        extract_point_from_channels(&t52, &aux, 2, 3);
        ec52to64(&got_x1_1, &t52);

        if (!point64_equal(&exp_x3_0, &got_x3_0) || !point64_equal(&exp_x2_0, &got_x2_0)
            || !point64_equal(&pre_x1_0, &got_x1_0) || !point64_equal(&exp_x3_1, &got_x3_1)
            || !point64_equal(&exp_x2_1, &got_x2_1) || !point64_equal(&pre_x1_1, &got_x1_1)) {
            fp2_t sx, sz;
            ec_point_t scaled_point;
            xDBL_A24_normalized(&dbl_x2_0, &pre_x2_0, &curve1->A24);
            xDBL_A24_normalized(&dbl_x2_1, &pre_x2_1, &curve2->A24);
            xDBL_A24_normalized(&dbl_x2_0_swz, &pre_x2_0_swz, &curve1->A24);
            xDBL_A24_normalized(&dbl_x2_1_swz, &pre_x2_1_swz, &curve2->A24);
            x2_dbl_model_52(&exp_x2_52_0, &pre_x2_52_0, &a52_0);
            x2_dbl_model_52(&exp_x2_52_1, &pre_x2_52_1, &a52_1);

            fp2_52_sqr_model(&t52_a, &pre_x2_52_0.X);
            fp2_52_sqr_model(&t52_b, &pre_x2_52_0.Z);
            fp2_52_add_model(&t52_a, &t52_a, &t52_b);
            fp2_52_mul_model(&u52, &pre_x2_52_0.X, &pre_x2_52_0.Z);
            fp2_52_add_model(&exp_s52_0, &t52_a, &t52_a);
            fp2_52_add_model(&exp_t52_0, &u52, &u52);
            fp2_52_add_model(&exp_t52_0, &exp_t52_0, &exp_t52_0);
            fp2_52_sqr_model(&exp_z452_0, &exp_t52_0);
            fp2_52_mul_model(&exp_b52_0, &u52, &t52_a);
            fp2_52_add_model(&exp_b52_0, &exp_b52_0, &exp_b52_0);
            fp2_52_mul_model(&exp_a52_0, &u52, &u52);
            fp2_52_mul_model(&exp_a52_0, &exp_a52_0, &a52_0);
            fp2_52_add_model(&exp_a52_0, &exp_a52_0, &exp_a52_0);
            fp2_52_add_model(&exp_a52_0, &exp_a52_0, &exp_a52_0);

            fp2_52_sqr_model(&t52_a, &pre_x2_52_1.X);
            fp2_52_sqr_model(&t52_b, &pre_x2_52_1.Z);
            fp2_52_add_model(&t52_a, &t52_a, &t52_b);
            fp2_52_mul_model(&u52, &pre_x2_52_1.X, &pre_x2_52_1.Z);
            fp2_52_add_model(&exp_s52_1, &t52_a, &t52_a);
            fp2_52_add_model(&exp_t52_1, &u52, &u52);
            fp2_52_add_model(&exp_t52_1, &exp_t52_1, &exp_t52_1);
            fp2_52_sqr_model(&exp_z452_1, &exp_t52_1);
            fp2_52_mul_model(&exp_b52_1, &u52, &t52_a);
            fp2_52_add_model(&exp_b52_1, &exp_b52_1, &exp_b52_1);
            fp2_52_mul_model(&exp_a52_1, &u52, &u52);
            fp2_52_mul_model(&exp_a52_1, &exp_a52_1, &a52_1);
            fp2_52_add_model(&exp_a52_1, &exp_a52_1, &exp_a52_1);
            fp2_52_add_model(&exp_a52_1, &exp_a52_1, &exp_a52_1);

            xDBLADD_2x4x1x1w_trace(&trace_h2,
                                   &trace_sqr,
                                   &trace_prea,
                                   &trace_preb,
                                   &trace_mul2,
                                   &trace_out,
                                   &pre_state_vec,
                                   &pre_aux_vec);

            extract_fp2_lane_52(&got_b52_0, &trace_mul2, 5);
            extract_fp2_lane_52(&got_a52_0, &trace_mul2, 4);
            extract_fp2_lane_52(&got_b52_1, &trace_mul2, 1);
            extract_fp2_lane_52(&got_a52_1, &trace_mul2, 0);
            extract_fp2_lane_52(&got_s52_0, &trace_prea, 5);
            extract_fp2_lane_52(&got_s52_1, &trace_prea, 1);
            extract_fp2_lane_52(&got_aprea52_0, &trace_prea, 4);
            extract_fp2_lane_52(&got_aprea52_1, &trace_prea, 0);
            extract_fp2_lane_52(&got_t52_0, &trace_preb, 5);
            extract_fp2_lane_52(&got_t52_1, &trace_preb, 1);
            extract_fp2_lane_52(&got_z452_0, &trace_preb, 4);
            extract_fp2_lane_52(&got_z452_1, &trace_preb, 0);
            fp2_52_canonical_modp(&got_b52_0, &got_b52_0);
            fp2_52_canonical_modp(&got_a52_0, &got_a52_0);
            fp2_52_canonical_modp(&got_b52_1, &got_b52_1);
            fp2_52_canonical_modp(&got_a52_1, &got_a52_1);
            fp2_52_canonical_modp(&got_s52_0, &got_s52_0);
            fp2_52_canonical_modp(&got_s52_1, &got_s52_1);
            fp2_52_canonical_modp(&got_aprea52_0, &got_aprea52_0);
            fp2_52_canonical_modp(&got_aprea52_1, &got_aprea52_1);
            fp2_52_canonical_modp(&got_t52_0, &got_t52_0);
            fp2_52_canonical_modp(&got_t52_1, &got_t52_1);
            fp2_52_canonical_modp(&got_z452_0, &got_z452_0);
            fp2_52_canonical_modp(&got_z452_1, &got_z452_1);

            printf("[Layer2-DBG] xDBLADD kernel-model mismatch at step=%zu bit=%d prevbit=%d\n", i, bit, prevbit);
            printf("[Layer2-DBG] lane0 x3 model==vec: %s\n", point64_equal(&exp_x3_0, &got_x3_0) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 x2 model==vec: %s\n", point64_equal(&exp_x2_0, &got_x2_0) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 x2 model52.X==vec52.X: %s\n", fp2_52_equiv_modp(&exp_x2_52_0.X, &got_x2_52_0.X) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 x2 model52.Z==vec52.Z: %s\n", fp2_52_equiv_modp(&exp_x2_52_0.Z, &got_x2_52_0.Z) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 B-model52==trace_mul2: %s\n", fp2_52_equiv_modp(&exp_b52_0, &got_b52_0) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 A-model52==trace_mul2: %s\n", fp2_52_equiv_modp(&exp_a52_0, &got_a52_0) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 premix z1x1x2A.third==2(x^2+z^2): %s\n", fp2_52_equiv_modp(&exp_s52_0, &got_s52_0) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 premix z1x1x2A.fourth==A: %s\n", fp2_52_equiv_modp(&a52_0, &got_aprea52_0) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 premix x5z5z2z4.third==4xz: %s\n", fp2_52_equiv_modp(&exp_t52_0, &got_t52_0) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 premix x5z5z2z4.fourth==16x^2z^2: %s\n", fp2_52_equiv_modp(&exp_z452_0, &got_z452_0) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 premix direct r.fourth==aux.lane4: %s\n", vfp2_lane_equiv(&trace_prea, &pre_aux_vec, 4) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 premix direct r.third==h2.lane5: %s\n", vfp2_lane_equiv(&trace_prea, &trace_h2, 5) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 premix direct s.third==h2.lane4: %s\n", vfp2_lane_equiv(&trace_preb, &trace_h2, 4) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 premix direct s.fourth==sqr.lane4: %s\n", vfp2_lane_equiv(&trace_preb, &trace_sqr, 4) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 x1 hold==vec: %s\n", point64_equal(&pre_x1_0, &got_x1_0) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 x2.X exact==vec: %s\n", fp2_64_equiv_modp(&exp_x2_0.x, &got_x2_0.x) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 x2.Z exact==vec: %s\n", fp2_64_equiv_modp(&exp_x2_0.z, &got_x2_0.z) ? "YES" : "NO");
            fp2_copy(&sx, &exp_x2_0.x);
            fp2_copy(&sz, &exp_x2_0.z);
            fp2_add(&sx, &sx, &sx);
            fp2_add(&sz, &sz, &sz);
            printf("[Layer2-DBG] lane0 x2.X vec==(2*exp): %s\n", fp2_64_equiv_modp(&sx, &got_x2_0.x) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 x2.Z vec==(2*exp): %s\n", fp2_64_equiv_modp(&sz, &got_x2_0.z) ? "YES" : "NO");
            fp2_add(&sx, &sx, &sx);
            fp2_add(&sz, &sz, &sz);
            printf("[Layer2-DBG] lane0 x2.X vec==(4*exp): %s\n", fp2_64_equiv_modp(&sx, &got_x2_0.x) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 x2.Z vec==(4*exp): %s\n", fp2_64_equiv_modp(&sz, &got_x2_0.z) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 x2 vec==xDBL_A24_norm: %s\n", point64_equal(&dbl_x2_0, &got_x2_0) ? "YES" : "NO");
            copy_point(&scaled_point, &got_x2_0);
            fp2_add(&scaled_point.x, &scaled_point.x, &scaled_point.x);
            fp2_add(&scaled_point.x, &scaled_point.x, &scaled_point.x);
            printf("[Layer2-DBG] lane0 (4*vec.X,vec.Z)==xDBL: %s\n", point64_equal(&dbl_x2_0, &scaled_point) ? "YES" : "NO");
            copy_point(&scaled_point, &got_x2_0);
            fp2_add(&scaled_point.z, &scaled_point.z, &scaled_point.z);
            fp2_add(&scaled_point.z, &scaled_point.z, &scaled_point.z);
            printf("[Layer2-DBG] lane0 (vec.X,4*vec.Z)==xDBL: %s\n", point64_equal(&dbl_x2_0, &scaled_point) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 x2 vec==xDBL_A24_norm(swz-in): %s\n", point64_equal(&dbl_x2_0_swz, &got_x2_0) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 x2(swz) model==vec: %s\n", point64_equal(&exp_x2_0, &got_x2_0_swz) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 x2 vec==pre-x2: %s\n", point64_equal(&pre_x2_0, &got_x2_0) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 x3 model==vec: %s\n", point64_equal(&exp_x3_1, &got_x3_1) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 x2 model==vec: %s\n", point64_equal(&exp_x2_1, &got_x2_1) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 x2 model52.X==vec52.X: %s\n", fp2_52_equiv_modp(&exp_x2_52_1.X, &got_x2_52_1.X) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 x2 model52.Z==vec52.Z: %s\n", fp2_52_equiv_modp(&exp_x2_52_1.Z, &got_x2_52_1.Z) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 B-model52==trace_mul2: %s\n", fp2_52_equiv_modp(&exp_b52_1, &got_b52_1) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 A-model52==trace_mul2: %s\n", fp2_52_equiv_modp(&exp_a52_1, &got_a52_1) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 premix z1x1x2A.third==2(x^2+z^2): %s\n", fp2_52_equiv_modp(&exp_s52_1, &got_s52_1) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 premix z1x1x2A.fourth==A: %s\n", fp2_52_equiv_modp(&a52_1, &got_aprea52_1) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 premix x5z5z2z4.third==4xz: %s\n", fp2_52_equiv_modp(&exp_t52_1, &got_t52_1) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 premix x5z5z2z4.fourth==16x^2z^2: %s\n", fp2_52_equiv_modp(&exp_z452_1, &got_z452_1) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 premix direct r.fourth==aux.lane0: %s\n", vfp2_lane_equiv(&trace_prea, &pre_aux_vec, 0) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 premix direct r.third==h2.lane1: %s\n", vfp2_lane_equiv(&trace_prea, &trace_h2, 1) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 premix direct s.third==h2.lane0: %s\n", vfp2_lane_equiv(&trace_preb, &trace_h2, 0) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 premix direct s.fourth==sqr.lane0: %s\n", vfp2_lane_equiv(&trace_preb, &trace_sqr, 0) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 x1 hold==vec: %s\n", point64_equal(&pre_x1_1, &got_x1_1) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 x2.X exact==vec: %s\n", fp2_64_equiv_modp(&exp_x2_1.x, &got_x2_1.x) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 x2.Z exact==vec: %s\n", fp2_64_equiv_modp(&exp_x2_1.z, &got_x2_1.z) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 x2 vec==xDBL_A24_norm: %s\n", point64_equal(&dbl_x2_1, &got_x2_1) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 x2 vec==xDBL_A24_norm(swz-in): %s\n", point64_equal(&dbl_x2_1_swz, &got_x2_1) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 x2(swz) model==vec: %s\n", point64_equal(&exp_x2_1, &got_x2_1_swz) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 x2 vec==pre-x2: %s\n", point64_equal(&pre_x2_1, &got_x2_1) ? "YES" : "NO");

            fp2_mul_8x1x1w(&trace_mul_self, &trace_h2, &trace_h2);

            extract_fp2_lane_64(&sqr_f0, &trace_sqr, 5);
            extract_fp2_lane_64(&sqr_e0, &trace_sqr, 4);
            extract_fp2_lane_64(&mul_b0, &trace_mul2, 5);
            extract_fp2_lane_64(&mul_a0, &trace_mul2, 4);

            fp2_sub(&mix_x0, &sqr_f0, &sqr_e0);
            fp2_add(&mix_z0, &mul_b0, &mul_b0);
            fp2_add(&mix_z0, &mix_z0, &mul_a0);

            extract_fp2_lane_64(&sqr_f1, &trace_sqr, 1);
            extract_fp2_lane_64(&sqr_e1, &trace_sqr, 0);
            extract_fp2_lane_64(&mul_b1, &trace_mul2, 1);
            extract_fp2_lane_64(&mul_a1, &trace_mul2, 0);

            fp2_sub(&mix_x1, &sqr_f1, &sqr_e1);
            fp2_add(&mix_z1, &mul_b1, &mul_b1);
            fp2_add(&mix_z1, &mix_z1, &mul_a1);

            fp2_sqr(&t0, &pre_x2_0.x);
            fp2_sqr(&t1, &pre_x2_0.z);
            fp2_mul(&t2, &pre_x2_0.x, &pre_x2_0.z);
            fp2_mul(&exp_h2_u0, &pre_x2_0.x, &pre_x3_0.x);
            fp2_mul(&sx, &pre_x2_0.z, &pre_x3_0.z);
            fp2_sub(&exp_h2_u0, &exp_h2_u0, &sx);
            fp2_add(&exp_h2_u0, &exp_h2_u0, &exp_h2_u0);
            fp2_mul(&exp_h2_v0, &pre_x2_0.x, &pre_x3_0.z);
            fp2_mul(&sx, &pre_x3_0.x, &pre_x2_0.z);
            fp2_sub(&exp_h2_v0, &exp_h2_v0, &sx);
            fp2_add(&exp_h2_v0, &exp_h2_v0, &exp_h2_v0);
            fp2_add(&exp_h2_s0, &t0, &t1);
            fp2_add(&exp_h2_s0, &exp_h2_s0, &exp_h2_s0);
            fp2_add(&exp_h2_t0, &t2, &t2);
            fp2_add(&exp_h2_t0, &exp_h2_t0, &exp_h2_t0);
            fp2_sqr(&t0, &pre_x3_0.x);
            fp2_sqr(&t1, &pre_x3_0.z);
            fp2_mul(&t2, &pre_x3_0.x, &pre_x3_0.z);
            fp2_add(&exp_h2_sx30, &t0, &t1);
            fp2_add(&exp_h2_sx30, &exp_h2_sx30, &exp_h2_sx30);
            fp2_add(&exp_h2_tx30, &t2, &t2);
            fp2_add(&exp_h2_tx30, &exp_h2_tx30, &exp_h2_tx30);
            fp2_sqr(&t0, &pre_x2_0.x);
            fp2_sqr(&t1, &pre_x2_0.z);
            fp2_mul(&t2, &pre_x2_0.x, &pre_x2_0.z);
            fp2_add(&exp_sqr_f0, &t0, &t1);
            fp2_sqr(&exp_sqr_f0, &exp_sqr_f0);
            fp2_add(&exp_sqr_f0, &exp_sqr_f0, &exp_sqr_f0);
            fp2_add(&exp_sqr_f0, &exp_sqr_f0, &exp_sqr_f0);
            fp2_sqr(&exp_sqr_e0, &t2);
            fp2_add(&exp_sqr_e0, &exp_sqr_e0, &exp_sqr_e0);
            fp2_add(&exp_sqr_e0, &exp_sqr_e0, &exp_sqr_e0);
            fp2_add(&exp_sqr_e0, &exp_sqr_e0, &exp_sqr_e0);
            fp2_add(&exp_sqr_e0, &exp_sqr_e0, &exp_sqr_e0);
            fp2_mul(&exp_mul_b0, &t2, &t0);
            fp2_add(&exp_mul_b0, &exp_mul_b0, &exp_mul_b0);
            fp2_mul(&exp_mul_a0, &a64_0, &t2);
            fp2_mul(&exp_mul_a0, &exp_mul_a0, &t2);
            fp2_add(&exp_mul_a0, &exp_mul_a0, &exp_mul_a0);
            fp2_add(&exp_mul_a0, &exp_mul_a0, &exp_mul_a0);

            fp2_sqr(&t0, &pre_x2_1.x);
            fp2_sqr(&t1, &pre_x2_1.z);
            fp2_mul(&t2, &pre_x2_1.x, &pre_x2_1.z);
            fp2_mul(&exp_h2_u1, &pre_x2_1.x, &pre_x3_1.x);
            fp2_mul(&sx, &pre_x2_1.z, &pre_x3_1.z);
            fp2_sub(&exp_h2_u1, &exp_h2_u1, &sx);
            fp2_add(&exp_h2_u1, &exp_h2_u1, &exp_h2_u1);
            fp2_mul(&exp_h2_v1, &pre_x2_1.x, &pre_x3_1.z);
            fp2_mul(&sx, &pre_x3_1.x, &pre_x2_1.z);
            fp2_sub(&exp_h2_v1, &exp_h2_v1, &sx);
            fp2_add(&exp_h2_v1, &exp_h2_v1, &exp_h2_v1);
            fp2_add(&exp_h2_s1, &t0, &t1);
            fp2_add(&exp_h2_s1, &exp_h2_s1, &exp_h2_s1);
            fp2_add(&exp_h2_t1, &t2, &t2);
            fp2_add(&exp_h2_t1, &exp_h2_t1, &exp_h2_t1);
            fp2_sqr(&t0, &pre_x3_1.x);
            fp2_sqr(&t1, &pre_x3_1.z);
            fp2_mul(&t2, &pre_x3_1.x, &pre_x3_1.z);
            fp2_add(&exp_h2_sx31, &t0, &t1);
            fp2_add(&exp_h2_sx31, &exp_h2_sx31, &exp_h2_sx31);
            fp2_add(&exp_h2_tx31, &t2, &t2);
            fp2_add(&exp_h2_tx31, &exp_h2_tx31, &exp_h2_tx31);
            fp2_sqr(&t0, &pre_x2_1.x);
            fp2_sqr(&t1, &pre_x2_1.z);
            fp2_mul(&t2, &pre_x2_1.x, &pre_x2_1.z);
            fp2_add(&exp_sqr_f1, &t0, &t1);
            fp2_sqr(&exp_sqr_f1, &exp_sqr_f1);
            fp2_add(&exp_sqr_f1, &exp_sqr_f1, &exp_sqr_f1);
            fp2_add(&exp_sqr_f1, &exp_sqr_f1, &exp_sqr_f1);
            fp2_sqr(&exp_sqr_e1, &t2);
            fp2_add(&exp_sqr_e1, &exp_sqr_e1, &exp_sqr_e1);
            fp2_add(&exp_sqr_e1, &exp_sqr_e1, &exp_sqr_e1);
            fp2_add(&exp_sqr_e1, &exp_sqr_e1, &exp_sqr_e1);
            fp2_add(&exp_sqr_e1, &exp_sqr_e1, &exp_sqr_e1);
            fp2_mul(&exp_mul_b1, &t2, &t0);
            fp2_add(&exp_mul_b1, &exp_mul_b1, &exp_mul_b1);
            fp2_mul(&exp_mul_a1, &a64_1, &t2);
            fp2_mul(&exp_mul_a1, &exp_mul_a1, &t2);
            fp2_add(&exp_mul_a1, &exp_mul_a1, &exp_mul_a1);
            fp2_add(&exp_mul_a1, &exp_mul_a1, &exp_mul_a1);

            extract_point_from_channels(&t52, &trace_out, 5, 4);
            ec52to64(&trace_x2_0, &t52);
            extract_point_from_channels(&t52, &trace_out, 1, 0);
            ec52to64(&trace_x2_1, &t52);

            printf("[Layer2-DBG] trace(out) lane0 x2==vec: %s\n", point64_equal(&trace_x2_0, &got_x2_0) ? "YES" : "NO");
            printf("[Layer2-DBG] trace(out) lane1 x2==vec: %s\n", point64_equal(&trace_x2_1, &got_x2_1) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 mix(X=F-E) matches vec.X: %s\n", fp2_64_equiv_modp(&mix_x0, &got_x2_0.x) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 mix(Z=2B+A) matches vec.Z: %s\n", fp2_64_equiv_modp(&mix_z0, &got_x2_0.z) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 mix(X=F-E) matches model.X: %s\n", fp2_64_equiv_modp(&mix_x0, &exp_x2_0.x) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 mix(Z=2B+A) matches model.Z: %s\n", fp2_64_equiv_modp(&mix_z0, &exp_x2_0.z) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 mix(X=F-E) matches vec.X: %s\n", fp2_64_equiv_modp(&mix_x1, &got_x2_1.x) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 mix(Z=2B+A) matches vec.Z: %s\n", fp2_64_equiv_modp(&mix_z1, &got_x2_1.z) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 mix(X=F-E) matches model.X: %s\n", fp2_64_equiv_modp(&mix_x1, &exp_x2_1.x) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 mix(Z=2B+A) matches model.Z: %s\n", fp2_64_equiv_modp(&mix_z1, &exp_x2_1.z) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 trace F==4(x^2+z^2)^2: %s\n", fp2_64_equiv_modp(&sqr_f0, &exp_sqr_f0) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 trace E==16(xz)^2: %s\n", fp2_64_equiv_modp(&sqr_e0, &exp_sqr_e0) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 trace B==2*xz*(x^2+z^2): %s\n", fp2_64_equiv_modp(&mul_b0, &exp_mul_b0) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 trace A==4*A*(xz)^2: %s\n", fp2_64_equiv_modp(&mul_a0, &exp_mul_a0) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 trace F==4(x^2+z^2)^2: %s\n", fp2_64_equiv_modp(&sqr_f1, &exp_sqr_f1) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 trace E==16(xz)^2: %s\n", fp2_64_equiv_modp(&sqr_e1, &exp_sqr_e1) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 trace B==2*xz*(x^2+z^2): %s\n", fp2_64_equiv_modp(&mul_b1, &exp_mul_b1) ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 trace A==4*A*(xz)^2: %s\n", fp2_64_equiv_modp(&mul_a1, &exp_mul_a1) ? "YES" : "NO");
            fp2_copy(&sx, &exp_sqr_f0);
            fp2_add(&sx, &sx, &sx);
            printf("[Layer2-DBG] lane0 trace F==(2*expected): %s\n", fp2_64_equiv_modp(&sqr_f0, &sx) ? "YES" : "NO");
            fp2_add(&sx, &sx, &sx);
            printf("[Layer2-DBG] lane0 trace F==(4*expected): %s\n", fp2_64_equiv_modp(&sqr_f0, &sx) ? "YES" : "NO");
            fp2_copy(&sx, &exp_sqr_e0);
            fp2_add(&sx, &sx, &sx);
            printf("[Layer2-DBG] lane0 trace E==(2*expected): %s\n", fp2_64_equiv_modp(&sqr_e0, &sx) ? "YES" : "NO");
            fp2_add(&sx, &sx, &sx);
            printf("[Layer2-DBG] lane0 trace E==(4*expected): %s\n", fp2_64_equiv_modp(&sqr_e0, &sx) ? "YES" : "NO");
            fp2_copy(&sx, &exp_mul_b0);
            fp2_add(&sx, &sx, &sx);
            printf("[Layer2-DBG] lane0 trace B==(2*expected): %s\n", fp2_64_equiv_modp(&mul_b0, &sx) ? "YES" : "NO");
            fp2_add(&sx, &sx, &sx);
            printf("[Layer2-DBG] lane0 trace B==(4*expected): %s\n", fp2_64_equiv_modp(&mul_b0, &sx) ? "YES" : "NO");
            fp2_copy(&sx, &exp_mul_a0);
            fp2_add(&sx, &sx, &sx);
            printf("[Layer2-DBG] lane0 trace A==(2*expected): %s\n", fp2_64_equiv_modp(&mul_a0, &sx) ? "YES" : "NO");
            fp2_add(&sx, &sx, &sx);
            printf("[Layer2-DBG] lane0 trace A==(4*expected): %s\n", fp2_64_equiv_modp(&mul_a0, &sx) ? "YES" : "NO");
            printf("[Layer2-DBG] sqr-vs-mul lane5: %s\n", vfp2_lane_equiv(&trace_sqr, &trace_mul_self, 5) ? "YES" : "NO");
            printf("[Layer2-DBG] sqr-vs-mul lane4: %s\n", vfp2_lane_equiv(&trace_sqr, &trace_mul_self, 4) ? "YES" : "NO");
            printf("[Layer2-DBG] sqr-vs-mul lane1: %s\n", vfp2_lane_equiv(&trace_sqr, &trace_mul_self, 1) ? "YES" : "NO");
            printf("[Layer2-DBG] sqr-vs-mul lane0: %s\n", vfp2_lane_equiv(&trace_sqr, &trace_mul_self, 0) ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 expected-F found in trace_sqr lane: %d\n", find_matching_lane(&trace_sqr, &exp_sqr_f0));
            printf("[Layer2-DBG] lane0 expected-E found in trace_sqr lane: %d\n", find_matching_lane(&trace_sqr, &exp_sqr_e0));
            printf("[Layer2-DBG] lane0 expected-B found in trace_mul2 lane: %d\n", find_matching_lane(&trace_mul2, &exp_mul_b0));
            printf("[Layer2-DBG] lane0 expected-A found in trace_mul2 lane: %d\n", find_matching_lane(&trace_mul2, &exp_mul_a0));
            printf("[Layer2-DBG] lane0 expected-2(x^2+z^2) in trace_h2 lane: %d\n", find_matching_lane(&trace_h2, &exp_h2_s0));
            printf("[Layer2-DBG] lane0 expected-4xz in trace_h2 lane: %d\n", find_matching_lane(&trace_h2, &exp_h2_t0));
            printf("[Layer2-DBG] lane1 expected-2(x^2+z^2) in trace_h2 lane: %d\n", find_matching_lane(&trace_h2, &exp_h2_s1));
            printf("[Layer2-DBG] lane1 expected-4xz in trace_h2 lane: %d\n", find_matching_lane(&trace_h2, &exp_h2_t1));
            printf("[Layer2-DBG] lane0 expected-2(x2x3-z2z3) in trace_h2 lane: %d\n", find_matching_lane(&trace_h2, &exp_h2_u0));
            printf("[Layer2-DBG] lane0 expected-2(x2z3-x3z2) in trace_h2 lane: %d\n", find_matching_lane(&trace_h2, &exp_h2_v0));
            printf("[Layer2-DBG] lane1 expected-2(x2x3-z2z3) in trace_h2 lane: %d\n", find_matching_lane(&trace_h2, &exp_h2_u1));
            printf("[Layer2-DBG] lane1 expected-2(x2z3-x3z2) in trace_h2 lane: %d\n", find_matching_lane(&trace_h2, &exp_h2_v1));
            printf("[Layer2-DBG] lane0 expected-2(x3^2+z3^2) in trace_h2 lane: %d\n", find_matching_lane(&trace_h2, &exp_h2_sx30));
            printf("[Layer2-DBG] lane0 expected-4*x3z3 in trace_h2 lane: %d\n", find_matching_lane(&trace_h2, &exp_h2_tx30));
            printf("[Layer2-DBG] lane1 expected-2(x3^2+z3^2) in trace_h2 lane: %d\n", find_matching_lane(&trace_h2, &exp_h2_sx31));
            printf("[Layer2-DBG] lane1 expected-4*x3z3 in trace_h2 lane: %d\n", find_matching_lane(&trace_h2, &exp_h2_tx31));
            return;
        }

        if (!vfp2_limbs_fit_52(&state) || !vfp2_limbs_fit_52(&aux)) {
            printf("[Layer2-DBG] non-52bit limb at step=%zu bit=%d prevbit=%d\n", i, bit, prevbit);
            return;
        }

        fp2_52t laneA0, laneA1, laneZ0, laneZ1;
        get_channel_8x1w(laneA0.re, &aux.re, 4);
        get_channel_8x1w(laneA0.im, &aux.im, 4);
        get_channel_8x1w(laneA1.re, &aux.re, 0);
        get_channel_8x1w(laneA1.im, &aux.im, 0);
        get_channel_8x1w(laneZ0.re, &aux.re, 5);
        get_channel_8x1w(laneZ0.im, &aux.im, 5);
        get_channel_8x1w(laneZ1.re, &aux.re, 1);
        get_channel_8x1w(laneZ1.im, &aux.im, 1);

        if (!fp2_52_equal(&laneA0, &a1_52) || !fp2_52_equal(&laneA1, &a2_52)
            || !fp2_52_equal(&laneZ0, &zero_52) || !fp2_52_equal(&laneZ1, &zero_52)) {
            printf("[Layer2-DBG] aux invariant break at step=%zu bit=%d prevbit=%d\n", i, bit, prevbit);
            printf("[Layer2-DBG] A/0 lanes were modified unexpectedly\n");
            return;
        }

        swap_points(&sx1_0, &sx2_0, smask);
        xDBLADD_normalized(&sx0_0, &sx1_0, &sx0_0, &sx1_0, &sx2_0, &curve1->A24);
        swap_points(&sx1_0, &sx2_0, smask);

        swap_points(&sx1_1, &sx2_1, smask);
        xDBLADD_normalized(&sx0_1, &sx1_1, &sx0_1, &sx1_1, &sx2_1, &curve2->A24);
        swap_points(&sx1_1, &sx2_1, smask);

        tstate = state;
        taux = aux;
        swap_points_2x4x1x1w(&tstate, &taux, prevbit);

        extract_point_from_channels(&t52, &taux, 6, 7);
        ec52to64(&vxr0, &t52);
        extract_point_from_channels(&t52, &taux, 2, 3);
        ec52to64(&vxr1, &t52);

        int ok_prev0 = point64_equal(&vxr0, &sx1_0);
        int ok_prev1 = point64_equal(&vxr1, &sx1_1);

        tstate = state;
        taux = aux;
        swap_points_2x4x1x1w(&tstate, &taux, 1 - prevbit);
        extract_point_from_channels(&t52, &taux, 6, 7);
        ec52to64(&vxr0, &t52);
        extract_point_from_channels(&t52, &taux, 2, 3);
        ec52to64(&vxr1, &t52);

        int ok_inv0 = point64_equal(&vxr0, &sx1_0);
        int ok_inv1 = point64_equal(&vxr1, &sx1_1);

        if (!ok_prev0 || !ok_prev1) {
            printf("[Layer2-DBG] first divergence at step=%zu bit=%d prevbit=%d\n", i, bit, prevbit);
            printf("[Layer2-DBG] lane0 with final-swap(prevbit): %s\n", ok_prev0 ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 with final-swap(prevbit): %s\n", ok_prev1 ? "YES" : "NO");
            printf("[Layer2-DBG] lane0 with final-swap(1-prev): %s\n", ok_inv0 ? "YES" : "NO");
            printf("[Layer2-DBG] lane1 with final-swap(1-prev): %s\n", ok_inv1 ? "YES" : "NO");
            return;
        }
    }

    printf("[Layer2-DBG] no per-step divergence up to mbitlen=%zu\n", mbitlen);
}

static int
run_layer1_fp(int rounds)
{
    int pass_add = 1;
    int pass_sub = 1;
    int pass_mul = 1;

    for (int t = 0; t < rounds; t++) {
        fp_t a64[8], b64[8];
        fp_t exp_add64[8], exp_sub64[8], exp_mul64[8];
        fp52_t a52[8], b52[8];
        fp52_t exp_add52[8], exp_sub52[8], exp_mul52[8];
        fp52_t got52[8];
        fp8_52 va, vb, vr;

        for (int i = 0; i < 8; i++) {
            random_fp(&a64[i]);
            random_fp(&b64[i]);

            fp_add(&exp_add64[i], &a64[i], &b64[i]);
            fp_sub(&exp_sub64[i], &a64[i], &b64[i]);
            fp_mul(&exp_mul64[i], &a64[i], &b64[i]);

            mp_64to52(&a52[i], &a64[i]);
            mp_64to52(&b52[i], &b64[i]);
            mp_64to52(&exp_add52[i], &exp_add64[i]);
            mp_64to52(&exp_sub52[i], &exp_sub64[i]);
            mp_64to52(&exp_mul52[i], &exp_mul64[i]);
        }

        fp8_pack_8elements(&va, a52);
        fp8_pack_8elements(&vb, b52);

        fp8_add_mod(&vr, &va, &vb);
        fp8_unpack_8elements(got52, &vr);
        if (pass_add) {
            for (int i = 0; i < 8; i++) {
                if (!fp52_equal(exp_add52[i], got52[i])) {
                    pass_add = 0;
                    printf("[Layer1-FP] fp8_add_mod mismatch at round=%d lane=%d\n", t, i);
                    break;
                }
            }
        }

        fp8_sub_mod(&vr, &va, &vb);
        fp8_unpack_8elements(got52, &vr);
        if (pass_sub) {
            for (int i = 0; i < 8; i++) {
                if (!fp52_equal(exp_sub52[i], got52[i])) {
                    pass_sub = 0;
                    printf("[Layer1-FP] fp8_sub_mod mismatch at round=%d lane=%d\n", t, i);
                    break;
                }
            }
        }

        fp8_montgomery_mul(&vr, &va, &vb);
        fp8_unpack_8elements(got52, &vr);
        if (pass_mul) {
            for (int i = 0; i < 8; i++) {
                if (!fp52_equal(exp_mul52[i], got52[i])) {
                    pass_mul = 0;
                    printf("[Layer1-FP] fp8_montgomery_mul mismatch at round=%d lane=%d\n", t, i);
                    break;
                }
            }
        }
    }

    printf("[Layer1-FP] fp8_add_mod: %s\n", pass_add ? "PASS" : "FAIL");
    printf("[Layer1-FP] fp8_sub_mod: %s\n", pass_sub ? "PASS" : "FAIL");
    printf("[Layer1-FP] fp8_montgomery_mul: %s\n", pass_mul ? "PASS" : "FAIL");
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
        fp2_t a64[8], b64[8];
        fp2_t exp_add64[8], exp_sub64[8], exp_mul64[8], exp_sqr64[8];
        fp2_52t a52[8], b52[8];
        fp2_52t exp_add52[8], exp_sub52[8], exp_mul52[8], exp_sqr52[8];
        fp2_52t got52[8];
        vfp2_t va, vb, vr;

        for (int i = 0; i < 8; i++) {
            random_fp2(&a64[i]);
            random_fp2(&b64[i]);

            fp2_add(&exp_add64[i], &a64[i], &b64[i]);
            fp2_sub(&exp_sub64[i], &a64[i], &b64[i]);
            fp2_mul(&exp_mul64[i], &a64[i], &b64[i]);
            fp2_sqr(&exp_sqr64[i], &a64[i]);

            mp_64to52(&a52[i].re, &a64[i].re);
            mp_64to52(&a52[i].im, &a64[i].im);
            mp_64to52(&b52[i].re, &b64[i].re);
            mp_64to52(&b52[i].im, &b64[i].im);

            mp_64to52(&exp_add52[i].re, &exp_add64[i].re);
            mp_64to52(&exp_add52[i].im, &exp_add64[i].im);
            mp_64to52(&exp_sub52[i].re, &exp_sub64[i].re);
            mp_64to52(&exp_sub52[i].im, &exp_sub64[i].im);
            mp_64to52(&exp_mul52[i].re, &exp_mul64[i].re);
            mp_64to52(&exp_mul52[i].im, &exp_mul64[i].im);
            mp_64to52(&exp_sqr52[i].re, &exp_sqr64[i].re);
            mp_64to52(&exp_sqr52[i].im, &exp_sqr64[i].im);
        }

        pack_vfp2_8(&va, a52);
        pack_vfp2_8(&vb, b52);

        fp2_add_8x1x1w(&vr, &va, &vb);
        unpack_vfp2_8(got52, &vr);
        if (pass_add) {
            for (int i = 0; i < 8; i++) {
                if (!fp2_52_equiv_64(&exp_add52[i], &got52[i])) {
                    pass_add = 0;
                    printf("[Layer1-FP2] fp2_add_8x1x1w mismatch at round=%d lane=%d\n", t, i);
                    break;
                }
            }
        }

        fp2_sub_8x1x1w(&vr, &va, &vb);
        unpack_vfp2_8(got52, &vr);
        if (pass_sub) {
            for (int i = 0; i < 8; i++) {
                if (!fp2_52_equiv_64(&exp_sub52[i], &got52[i])) {
                    pass_sub = 0;
                    printf("[Layer1-FP2] fp2_sub_8x1x1w mismatch at round=%d lane=%d\n", t, i);
                    break;
                }
            }
        }

        fp2_mul_8x1x1w(&vr, &va, &vb);
        unpack_vfp2_8(got52, &vr);
        if (pass_mul) {
            for (int i = 0; i < 8; i++) {
                if (!fp2_52_equiv_64(&exp_mul52[i], &got52[i])) {
                    pass_mul = 0;
                    printf("[Layer1-FP2] fp2_mul_8x1x1w mismatch at round=%d lane=%d\n", t, i);
                    break;
                }
            }
        }

        fp2_sqr_8x1x1w(&vr, &va);
        unpack_vfp2_8(got52, &vr);
        if (pass_sqr) {
            for (int i = 0; i < 8; i++) {
                if (!fp2_52_equiv_64(&exp_sqr52[i], &got52[i])) {
                    pass_sqr = 0;
                    printf("[Layer1-FP2] fp2_sqr_8x1x1w mismatch at round=%d lane=%d\n", t, i);
                    break;
                }
            }
        }
    }

    printf("[Layer1-FP2] fp2_add_8x1x1w: %s\n", pass_add ? "PASS" : "FAIL");
    printf("[Layer1-FP2] fp2_sub_8x1x1w: %s\n", pass_sub ? "PASS" : "FAIL");
    printf("[Layer1-FP2] fp2_mul_8x1x1w: %s\n", pass_mul ? "PASS" : "FAIL");
    printf("[Layer1-FP2] fp2_sqr_8x1x1w: %s\n", pass_sqr ? "PASS" : "FAIL");
    return pass_add && pass_sub && pass_mul && pass_sqr;
}

static int
run_layer1(int rounds)
{
    int fp_ok = run_layer1_fp(rounds);
    int fp2_ok = run_layer1_fp2(rounds);
    int pass = fp_ok && fp2_ok;

    printf("[Layer1] dependency check: %s (rounds=%d)\n", pass ? "PASS" : "FAIL", rounds);
    return pass;
}

static int
run_layer2_swap(int rounds)
{
    int pass = 1;
    ec_point_52t p0, q0, pq0;
    ec_point_52t p1, q1, pq1;

    ec64to52(&p0, &BASIS_THREE.P);
    ec64to52(&q0, &BASIS_THREE.Q);
    ec64to52(&pq0, &BASIS_THREE.PmQ);
    ec64to52(&p1, &BASIS_C.P);
    ec64to52(&q1, &BASIS_C.Q);
    ec64to52(&pq1, &BASIS_C.PmQ);

    for (int r = 0; r < rounds; r++) {
        fp2_t a0_64, a1_64;
        fp2_52t a0_52, a1_52;

        vfp2_t state, aux;
        vfp2_t state0, aux0;
        vfp2_t state1, aux1;

        ec_point_52t x1_0_before, x2_0_before, x3_0_before;
        ec_point_52t x1_1_before, x2_1_before, x3_1_before;
        ec_point_52t x1_0_after, x2_0_after, x3_0_after;
        ec_point_52t x1_1_after, x2_1_after, x3_1_after;

        random_fp2(&a0_64);
        random_fp2(&a1_64);
        mp_64to52(&a0_52.re, &a0_64.re);
        mp_64to52(&a0_52.im, &a0_64.im);
        mp_64to52(&a1_52.re, &a1_64.re);
        mp_64to52(&a1_52.im, &a1_64.im);

        build_ladder_state(&state, &aux, &p0, &q0, &pq0, &p1, &q1, &pq1, &a0_52, &a1_52);
        state0 = state;
        aux0 = aux;

        swap_points_2x4x1x1w(&state0, &aux0, 0);
        if (!vfp2_equal(&state, &state0) || !vfp2_equal(&aux, &aux0)) {
            printf("[Layer2-SWAP] swap=0 changed state at round=%d\n", r);
            pass = 0;
            break;
        }

        extract_point_from_channels(&x3_0_before, &state, 7, 6);
        extract_point_from_channels(&x2_0_before, &state, 5, 4);
        extract_point_from_channels(&x1_0_before, &aux, 6, 7);

        extract_point_from_channels(&x3_1_before, &state, 3, 2);
        extract_point_from_channels(&x2_1_before, &state, 1, 0);
        extract_point_from_channels(&x1_1_before, &aux, 2, 3);

        state1 = state;
        aux1 = aux;
        swap_points_2x4x1x1w(&state1, &aux1, 1);

        extract_point_from_channels(&x3_0_after, &state1, 7, 6);
        extract_point_from_channels(&x2_0_after, &state1, 5, 4);
        extract_point_from_channels(&x1_0_after, &aux1, 6, 7);

        extract_point_from_channels(&x3_1_after, &state1, 3, 2);
        extract_point_from_channels(&x2_1_after, &state1, 1, 0);
        extract_point_from_channels(&x1_1_after, &aux1, 2, 3);

        if (!point52_equal(&x3_0_after, &x1_0_before) || !point52_equal(&x1_0_after, &x3_0_before)
            || !point52_equal(&x2_0_after, &x2_0_before)) {
            printf("[Layer2-SWAP] lane0 swap relation failed at round=%d\n", r);
            pass = 0;
            break;
        }

        if (!point52_equal(&x3_1_after, &x1_1_before) || !point52_equal(&x1_1_after, &x3_1_before)
            || !point52_equal(&x2_1_after, &x2_1_before)) {
            printf("[Layer2-SWAP] lane1 swap relation failed at round=%d\n", r);
            pass = 0;
            break;
        }
    }

    printf("[Layer2-SWAP] swap_points_2x4x1x1w: %s (rounds=%d)\n", pass ? "PASS" : "FAIL", rounds);
    return pass;
}

static int
run_layer2_premix_mapping(int rounds)
{
    int pass = 1;

    for (int r = 0; r < rounds; r++) {
        ec_curve_t curve1, curve2;
        vfp2_t state, aux;
        vfp2_t h2, sqr, prea, preb, mul2, out;
        vfp2_t exp_prea, exp_preb;
        int bit = (int)(random_u32() & 1u);

        prepare_first_step_state(&state, &aux, &curve1, &curve2, bit);
        xDBLADD_2x4x1x1w_trace(&h2, &sqr, &prea, &preb, &mul2, &out, &state, &aux);
        premix_model_8x1x1w(&exp_prea, &exp_preb, &aux, &h2, &sqr);

        if (!vfp2_equiv_modp(&exp_prea, &prea) || !vfp2_equiv_modp(&exp_preb, &preb)) {
            int lane_r = vfp2_first_mismatch_lane_modp(&exp_prea, &prea);
            int lane_s = vfp2_first_mismatch_lane_modp(&exp_preb, &preb);
            printf("[Layer2-PREMIX] mismatch at round=%d bit=%d lane_r=%d lane_s=%d\n", r, bit, lane_r, lane_s);
            pass = 0;
            break;
        }
    }

    printf("[Layer2-PREMIX] premix lane mapping: %s (rounds=%d)\n", pass ? "PASS" : "FAIL", rounds);
    return pass;
}

static int
run_layer2_postmix_algebra(int rounds)
{
    int pass = 1;

    for (int r = 0; r < rounds; r++) {
        ec_curve_t curve1, curve2;
        vfp2_t state, aux;
        vfp2_t h2, sqr, prea, preb, mul2, out;
        vfp2_t exp_out;
        int bit = (int)(random_u32() & 1u);

        prepare_first_step_state(&state, &aux, &curve1, &curve2, bit);
        xDBLADD_2x4x1x1w_trace(&h2, &sqr, &prea, &preb, &mul2, &out, &state, &aux);
        postmix_model_8x1x1w(&exp_out, &mul2, &sqr);

        if (!vfp2_equiv_modp(&exp_out, &out)) {
            int lane = vfp2_first_mismatch_lane_modp(&exp_out, &out);
            printf("[Layer2-POSTMIX] mismatch at round=%d bit=%d lane=%d\n", r, bit, lane);
            pass = 0;
            break;
        }
    }

    printf("[Layer2-POSTMIX] postmix algebra <D|C|F-E|2B+A>: %s (rounds=%d)\n", pass ? "PASS" : "FAIL", rounds);
    return pass;
}

static int
run_layer2_trace_stage_consistency(int rounds)
{
    int pass = 1;

    for (int r = 0; r < rounds; r++) {
        ec_curve_t curve1, curve2;
        vfp2_t state, aux;
        vfp2_t h2, sqr, prea, preb, mul2, out;
        vfp2_t out_direct, sqr_from_mul;
        vfp2_t exp_prea, exp_preb, exp_out;
        int bit = (int)(random_u32() & 1u);

        prepare_first_step_state(&state, &aux, &curve1, &curve2, bit);
        xDBLADD_2x4x1x1w_trace(&h2, &sqr, &prea, &preb, &mul2, &out, &state, &aux);

        out_direct = state;
        xDBLADD_2x4x1x1w(&out_direct, &aux);
        fp2_mul_8x1x1w(&sqr_from_mul, &h2, &h2);
        premix_model_8x1x1w(&exp_prea, &exp_preb, &aux, &h2, &sqr);
        postmix_model_8x1x1w(&exp_out, &mul2, &sqr);

        if (!vfp2_equiv_modp(&out, &out_direct) || !vfp2_equiv_modp(&sqr, &sqr_from_mul)
            || !vfp2_equiv_modp(&exp_prea, &prea) || !vfp2_equiv_modp(&exp_preb, &preb)
            || !vfp2_equiv_modp(&exp_out, &out)) {
            printf("[Layer2-TRACE] stage consistency mismatch at round=%d bit=%d\n", r, bit);
            if (!vfp2_equiv_modp(&out, &out_direct)) {
                printf("[Layer2-TRACE] out(trace) vs out(direct) first bad lane=%d\n",
                       vfp2_first_mismatch_lane_modp(&out, &out_direct));
            }
            if (!vfp2_equiv_modp(&sqr, &sqr_from_mul)) {
                printf("[Layer2-TRACE] sqr vs h2*h2 first bad lane=%d\n",
                       vfp2_first_mismatch_lane_modp(&sqr, &sqr_from_mul));
            }
            if (!vfp2_equiv_modp(&exp_prea, &prea)) {
                printf("[Layer2-TRACE] premix-r first bad lane=%d\n",
                       vfp2_first_mismatch_lane_modp(&exp_prea, &prea));
            }
            if (!vfp2_equiv_modp(&exp_preb, &preb)) {
                printf("[Layer2-TRACE] premix-s first bad lane=%d\n",
                       vfp2_first_mismatch_lane_modp(&exp_preb, &preb));
            }
            if (!vfp2_equiv_modp(&exp_out, &out)) {
                printf("[Layer2-TRACE] postmix first bad lane=%d\n",
                       vfp2_first_mismatch_lane_modp(&exp_out, &out));
            }
            pass = 0;
            break;
        }
    }

    printf("[Layer2-TRACE] xDBLADD stage-by-stage consistency: %s (rounds=%d)\n", pass ? "PASS" : "FAIL", rounds);
    return pass;
}

static int
run_layer2_x2_independence(int rounds)
{
    int pass = 1;

    for (int r = 0; r < rounds; r++) {
        ec_curve_t curve1, curve2;
        vfp2_t state, aux;
        vfp2_t out_base, out_mut;
        fp2_52t rnd;
        fp2_52t x2x_base0, x2z_base0, x2x_base1, x2z_base1;
        fp2_52t x2x_mut0, x2z_mut0, x2x_mut1, x2z_mut1;
        int bit = (int)(random_u32() & 1u);
        int pre_steps = (int)(random_u32() % 10u);

        prepare_first_step_state(&state, &aux, &curve1, &curve2, bit);

        for (int s = 0; s < pre_steps; s++) {
            int b = (int)(random_u32() & 1u);
            swap_points_2x4x1x1w(&state, &aux, b);
            xDBLADD_2x4x1x1w(&state, &aux);
        }

        out_base = state;
        xDBLADD_2x4x1x1w(&out_base, &aux);

        out_mut = state;

        random_fp2_52(&rnd);
        set_vfp2_lane(&out_mut, 7, &rnd);
        random_fp2_52(&rnd);
        set_vfp2_lane(&out_mut, 6, &rnd);
        random_fp2_52(&rnd);
        set_vfp2_lane(&out_mut, 3, &rnd);
        random_fp2_52(&rnd);
        set_vfp2_lane(&out_mut, 2, &rnd);

        random_fp2_52(&rnd);
        set_vfp2_lane(&aux, 7, &rnd);
        random_fp2_52(&rnd);
        set_vfp2_lane(&aux, 6, &rnd);
        random_fp2_52(&rnd);
        set_vfp2_lane(&aux, 3, &rnd);
        random_fp2_52(&rnd);
        set_vfp2_lane(&aux, 2, &rnd);

        xDBLADD_2x4x1x1w(&out_mut, &aux);

        extract_fp2_lane_52(&x2x_base0, &out_base, 5);
        extract_fp2_lane_52(&x2z_base0, &out_base, 4);
        extract_fp2_lane_52(&x2x_base1, &out_base, 1);
        extract_fp2_lane_52(&x2z_base1, &out_base, 0);

        extract_fp2_lane_52(&x2x_mut0, &out_mut, 5);
        extract_fp2_lane_52(&x2z_mut0, &out_mut, 4);
        extract_fp2_lane_52(&x2x_mut1, &out_mut, 1);
        extract_fp2_lane_52(&x2z_mut1, &out_mut, 0);

        if (!fp2_52_equiv_modp(&x2x_base0, &x2x_mut0) || !fp2_52_equiv_modp(&x2z_base0, &x2z_mut0)
            || !fp2_52_equiv_modp(&x2x_base1, &x2x_mut1) || !fp2_52_equiv_modp(&x2z_base1, &x2z_mut1)) {
            printf("[Layer2-X2IND] x2 changed after mutating x1/x3 at round=%d bit=%d pre_steps=%d\n",
                   r,
                   bit,
                   pre_steps);
            pass = 0;
            break;
        }
    }

    printf("[Layer2-X2IND] x2 independence from x1/x3: %s (rounds=%d)\n", pass ? "PASS" : "FAIL", rounds);
    return pass;
}

static int
run_layer2_kernel_model_ladder(int rounds)
{
    int pass = 1;
    ec_point_52t p0_52, q0_52, pq0_52;
    ec_point_52t p1_52, q1_52, pq1_52;

    ec64to52(&p0_52, &BASIS_THREE.P);
    ec64to52(&q0_52, &BASIS_THREE.Q);
    ec64to52(&pq0_52, &BASIS_THREE.PmQ);
    ec64to52(&p1_52, &BASIS_C.P);
    ec64to52(&q1_52, &BASIS_C.Q);
    ec64to52(&pq1_52, &BASIS_C.PmQ);

    for (int r = 0; r < rounds; r++) {
        ec_curve_t curve1, curve2;
        fp2_52t a52_0, a52_1;
        random_curve_normalized(&curve1);
        random_curve_normalized(&curve2);

        mp_64to52(&a52_0.re, &curve1.A.re);
        mp_64to52(&a52_0.im, &curve1.A.im);
        mp_64to52(&a52_1.re, &curve2.A.re);
        mp_64to52(&a52_1.im, &curve2.A.im);

        for (int j = 0; j < 12; j++) {
            digit_t m[NWORDS_ORDER] = {0};
            unsigned bits = (random_u32() % 64u) + 1u;
            ec_point_52t sk52_0, sk52_1;
            ec_point_52t vec52_0, vec52_1;

            set_scalar_with_actual_bits(m, bits);

            scalar_ladder3pt_bits_prev_kernel_model_52(&sk52_0,
                                                       m,
                                                       bits,
                                                       &p0_52,
                                                       &q0_52,
                                                       &pq0_52,
                                                       &a52_0);
            scalar_ladder3pt_bits_prev_kernel_model_52(&sk52_1,
                                                       m,
                                                       bits,
                                                       &p1_52,
                                                       &q1_52,
                                                       &pq1_52,
                                                       &a52_1);

            run_vector_ladder_two_lanes_52(&vec52_0,
                                           &vec52_1,
                                           &BASIS_THREE,
                                           &BASIS_C,
                                           &curve1,
                                           &curve2,
                                           m,
                                           bits);

            if (!point52_projective_equal(&sk52_0, &vec52_0)
                || !point52_projective_equal(&sk52_1, &vec52_1)) {
                printf("[Layer2-KMODEL] mismatch at round=%d bits=%u\n", r, bits);
                printf("[Layer2-KMODEL] m[0]=0x%016llx\n", (unsigned long long)m[0]);
                printf("[Layer2-KMODEL] lane0 match: %s\n",
                       point52_projective_equal(&sk52_0, &vec52_0) ? "YES" : "NO");
                printf("[Layer2-KMODEL] lane1 match: %s\n",
                       point52_projective_equal(&sk52_1, &vec52_1) ? "YES" : "NO");
                debug_fixed_case_stepwise_prev_52(&BASIS_THREE,
                                                  &BASIS_C,
                                                  &curve1,
                                                  &curve2,
                                                  m,
                                                  bits);
                pass = 0;
                break;
            }
        }

        if (!pass) {
            break;
        }
    }

    printf("[Layer2-KMODEL] vector ladder vs kernel scalar model: %s (rounds=%d)\n",
           pass ? "PASS" : "FAIL",
           rounds);
    return pass;
}

static int
run_layer2_minimal_ladder(int rounds)
{
    int pass = 1;
    const unsigned max_bits = 6;

    for (int r = 0; r < rounds; r++) {
        ec_curve_t curve1, curve2;
        random_curve_normalized(&curve1);
        random_curve_normalized(&curve2);

        for (unsigned bits = 1; bits <= max_bits; bits++) {
            unsigned npatterns = 1u << bits;

            for (unsigned pattern = 0; pattern < npatterns; pattern++) {
                digit_t m[NWORDS_ORDER] = {0};
                set_scalar_pattern_bits(m, pattern, bits);

                if (!run_ladder_case(&BASIS_THREE, &BASIS_C, &curve1, &curve2, m, bits, 0)) {
                    printf("[Layer2-MIN] mismatch at round=%d bits=%u pattern=0x%x\n", r, bits, pattern);
                    run_ladder_case(&BASIS_THREE, &BASIS_C, &curve1, &curve2, m, bits, 1);
                    debug_first_xdbladd_step(&BASIS_THREE, &BASIS_C, &curve1, &curve2, m, bits);
                    pass = 0;
                    break;
                }
            }

            if (!pass) {
                break;
            }
        }

        if (!pass) {
            break;
        }
    }

    printf("[Layer2-MIN] minimal bits exhaustive (1..6): %s (rounds=%d)\n", pass ? "PASS" : "FAIL", rounds);
    return pass;
}

static int
run_layer2_short_ladder(int rounds)
{
    int pass = 1;
    const size_t bit_windows[] = {1, 2, 3, 4, 8, 16, 32, 64};
    const size_t nwindows = sizeof(bit_windows) / sizeof(bit_windows[0]);

    for (int r = 0; r < rounds; r++) {
        ec_curve_t curve1, curve2;

        random_curve_normalized(&curve1);
        random_curve_normalized(&curve2);

        for (size_t i = 0; i < nwindows; i++) {
            digit_t m[NWORDS_ORDER] = {0};
            unsigned window = (unsigned)bit_windows[i];
            unsigned actual = random_u32() % (window + 1u);

            set_scalar_with_actual_bits(m, actual);
            if (!run_ladder_case(&BASIS_THREE, &BASIS_C, &curve1, &curve2, m, bit_windows[i], 0)) {
                printf("[Layer2-SHORT] mismatch at round=%d window=%u actual_bits=%u\n", r, window, actual);
                run_ladder_case(&BASIS_THREE, &BASIS_C, &curve1, &curve2, m, bit_windows[i], 1);
                debug_first_xdbladd_step(&BASIS_THREE, &BASIS_C, &curve1, &curve2, m, bit_windows[i]);
                pass = 0;
                break;
            }
        }

        if (!pass) {
            break;
        }
    }

    printf("[Layer2-SHORT] ladder short-window check: %s (rounds=%d)\n", pass ? "PASS" : "FAIL", rounds);
    return pass;
}

static int
run_layer3_fixed260(int rounds)
{
    int pass = 1;
    const unsigned edge_cases[] = {
        0, 1, 2, 3, 7, 8, 15, 16, 31, 32, 63, 64, 127, 128, 129, 191, 255, 259
    };
    const size_t ncases = sizeof(edge_cases) / sizeof(edge_cases[0]);

    for (int r = 0; r < rounds; r++) {
        ec_curve_t curve1, curve2, curve2_alt;

        random_curve_normalized(&curve1);
        random_curve_normalized(&curve2);

        for (size_t i = 0; i < ncases; i++) {
            digit_t m[NWORDS_ORDER] = {0};
            set_scalar_with_actual_bits(m, edge_cases[i]);

            if (!run_ladder_case(&BASIS_THREE, &BASIS_C, &curve1, &curve2, m, BETA_BITS, 0)) {
                printf("[Layer3-260] mismatch at round=%d actual_bits=%u (fixed scan=260)\n", r, edge_cases[i]);
                run_ladder_case(&BASIS_THREE, &BASIS_C, &curve1, &curve2, m, BETA_BITS, 1);
                pass = 0;
                break;
            }
        }

        if (!pass) {
            break;
        }

        for (int j = 0; j < 12; j++) {
            digit_t m[NWORDS_ORDER] = {0};
            unsigned actual = random_u32() % BETA_BITS;

            set_scalar_with_actual_bits(m, actual);
            if (!run_ladder_case(&BASIS_THREE, &BASIS_C, &curve1, &curve2, m, BETA_BITS, 0)) {
                printf("[Layer3-260] mismatch at round=%d random_actual_bits=%u (fixed scan=260)\n", r, actual);
                run_ladder_case(&BASIS_THREE, &BASIS_C, &curve1, &curve2, m, BETA_BITS, 1);
                pass = 0;
                break;
            }

            random_curve_normalized(&curve2_alt);
            ec_point_t lane1_a, lane2_a;
            ec_point_t lane1_b, lane2_b;

            run_vector_ladder_two_lanes(&lane1_a,
                                        &lane2_a,
                                        &BASIS_THREE,
                                        &BASIS_C,
                                        &curve1,
                                        &curve2,
                                        m,
                                        BETA_BITS);

            run_vector_ladder_two_lanes(&lane1_b,
                                        &lane2_b,
                                        &BASIS_THREE,
                                        &BASIS_EVEN,
                                        &curve1,
                                        &curve2_alt,
                                        m,
                                        BETA_BITS);

            if (!point64_equal(&lane1_a, &lane1_b)) {
                printf("[Layer3-260] lane-isolation failed at round=%d actual_bits=%u\n", r, actual);
                pass = 0;
                break;
            }
        }

        if (!pass) {
            break;
        }
    }

    printf("[Layer3-260] fixed-260 ladder check: %s (rounds=%d)\n", pass ? "PASS" : "FAIL", rounds);
    return pass;
}

int
main(int argc, char **argv)
{
    int rounds = DEFAULT_LAYER_ROUNDS;
    int layer1_rounds = DEFAULT_LAYER1_ROUNDS;

    if (argc > 1) {
        rounds = atoi(argv[1]);
        if (rounds <= 0) {
            rounds = DEFAULT_LAYER_ROUNDS;
        }
    }
    if (argc > 2) {
        layer1_rounds = atoi(argv[2]);
        if (layer1_rounds <= 0) {
            layer1_rounds = DEFAULT_LAYER1_ROUNDS;
        }
    }

    printf("============================================================\n");
    printf("ladder3pt_2x4x1x1w deep diagnostic test\n");
    printf("Fixed scan bits: %d (actual scalar bits may be smaller)\n", BETA_BITS);
    printf("Layer rounds: %d, Layer1 rounds: %d\n", rounds, layer1_rounds);
    printf("============================================================\n");

    {
        digit_t m[NWORDS_ORDER] = {0};
        ec_curve_t cf0, cf1;
        cf0 = CURVE_E0;
        cf1 = CURVE_E0;
        set_scalar_with_actual_bits(m, 12);
        printf("[Sanity-E0] ladder case (12 bits): %s\n",
               run_ladder_case(&BASIS_THREE, &BASIS_C, &cf0, &cf1, m, 12, 0) ? "PASS" : "FAIL");
    }

    run_fixed_case_debug_plan();

    int l1 = run_layer1(layer1_rounds);
    int l2_swap = run_layer2_swap(rounds);
    int l2_premix = run_layer2_premix_mapping(rounds);
    int l2_postmix = run_layer2_postmix_algebra(rounds);
    int l2_trace = run_layer2_trace_stage_consistency(rounds);
    int l2_x2ind = run_layer2_x2_independence(rounds);
    int l2_kmodel = run_layer2_kernel_model_ladder(rounds);
    int l2_min = run_layer2_minimal_ladder(rounds);
    int l2_short = run_layer2_short_ladder(rounds);
    int l3 = run_layer3_fixed260(rounds);

    printf("------------------------------------------------------------\n");
    printf("Layer1 (fp/fp2 deps):         %s\n", l1 ? "PASS" : "FAIL");
    printf("Layer2a (swap kernel):         %s\n", l2_swap ? "PASS" : "FAIL");
    printf("Layer2b (premix mapping):      %s\n", l2_premix ? "PASS" : "FAIL");
    printf("Layer2c (postmix algebra):     %s\n", l2_postmix ? "PASS" : "FAIL");
    printf("Layer2d (trace consistency):   %s\n", l2_trace ? "PASS" : "FAIL");
    printf("Layer2e (x2 independence):     %s\n", l2_x2ind ? "PASS" : "FAIL");
    printf("Layer2f (kernel-model eq):     %s\n", l2_kmodel ? "PASS" : "FAIL");
    printf("Layer2g (minimal ladder):      %s\n", l2_min ? "PASS" : "FAIL");
    printf("Layer2h (short ladder):        %s\n", l2_short ? "PASS" : "FAIL");
    printf("Layer3  (fixed-260 ladder):    %s\n", l3 ? "PASS" : "FAIL");
    printf("------------------------------------------------------------\n");

    if (!l1) {
        printf("Diagnosis: likely lower-level dependency issue (fp/fp2).\n");
    } else if (!(l2_swap && l2_premix && l2_postmix && l2_trace && l2_x2ind && l2_kmodel && l2_min && l2_short)) {
        printf("Diagnosis: likely 2x4x1x1 ladder kernel issue (swap/xDBLADD path).\n");
    } else if (!l3) {
        printf("Diagnosis: likely ladder process issue (260-bit scan flow).\n");
    } else {
        printf("Diagnosis: no mismatch observed in deep layered checks.\n");
    }

    return (l1 && l2_swap && l2_premix && l2_postmix && l2_trace && l2_x2ind && l2_kmodel && l2_min && l2_short && l3) ? 0 : 1;
}
