#ifndef VEC_LAYOUT_H
#define VEC_LAYOUT_H

#include "curve.h"
#include "fp431_vec.h"
#include "fp2_52.h"

static inline void
vfp2_pack_logical_8x1x1w(vfp2_t *out, const fp2_52t in[8])
{
    // INPUT in[0..7] maps to logical channels 0..7.
    // OUTPUT physical lanes 7..0 = in[0] | in[1] | ... | in[7].
    for (int i = 0; i < FP52_LIMBS; i++) {
        out->re.limb[i] = VSET(in[0].re[i], in[1].re[i], in[2].re[i], in[3].re[i],
                               in[4].re[i], in[5].re[i], in[6].re[i], in[7].re[i]);
        out->im.limb[i] = VSET(in[0].im[i], in[1].im[i], in[2].im[i], in[3].im[i],
                               in[4].im[i], in[5].im[i], in[6].im[i], in[7].im[i]);
    }
}

static inline void
vfp2_get_logical_channel_8x1x1w(fp2_52t *out, const vfp2_t *in, int logical)
{
    const int ch = 7 - logical;

    get_channel_8x1w(out->re, &in->re, ch);
    get_channel_8x1w(out->im, &in->im, ch);
}

static inline void
fp2_to52_vec_boundary(fp2_52t *out, const fp2_t *in)
{
    mp_64to52(&out->re, &in->re);
    mp_64to52(&out->im, &in->im);
}

static inline void
fp8_pack_fp2_4x2x1w(fp8_52 *out,
                    const fp2_52t *a0,
                    const fp2_52t *a1,
                    const fp2_52t *a2,
                    const fp2_52t *a3)
{
    // OUTPUT lanes 7..0 = < a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re >.
    for (int i = 0; i < FP52_LIMBS; i++) {
        out->limb[i] = VSET(a0->im[i], a0->re[i],
                            a1->im[i], a1->re[i],
                            a2->im[i], a2->re[i],
                            a3->im[i], a3->re[i]);
    }
}

static inline void
fp8_unpack_fp2_slot_4x2x1w(fp2_52t *out, const fp8_52 *in, unsigned slot)
{
    const int re_lane = 6 - 2 * (int)slot;
    const int im_lane = re_lane + 1;

    get_channel_8x1w(out->re, in, re_lane);
    get_channel_8x1w(out->im, in, im_lane);
}

static inline void
fp8_pack_fp2_pair_2x4x1w(fp8_52 *out, const fp2_52t *low, const fp2_52t *high)
{
    // OUTPUT lanes 7..0 = < 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re >.
    for (int i = 0; i < FP52_LIMBS; i++) {
        out->limb[i] = VSET(0, high->im[i], 0, high->re[i],
                            0, low->im[i], 0, low->re[i]);
    }
}

static inline void
fp8_unpack_fp2_pair_2x4x1w(fp2_52t *low, fp2_52t *high, const fp8_52 *in)
{
    get_channel_8x1w(low->re, in, 0);
    get_channel_8x1w(low->im, in, 2);
    get_channel_8x1w(high->re, in, 4);
    get_channel_8x1w(high->im, in, 6);
}

static inline void
vfp2_pack_physical_8x1x1x1w(vfp2_t *out, const fp2_52t in[8])
{
    // OUTPUT physical lanes 7..0 = in[7] | in[6] | ... | in[0].
    for (int i = 0; i < FP52_LIMBS; i++) {
        out->re.limb[i] = VSET(in[7].re[i], in[6].re[i], in[5].re[i], in[4].re[i],
                               in[3].re[i], in[2].re[i], in[1].re[i], in[0].re[i]);
        out->im.limb[i] = VSET(in[7].im[i], in[6].im[i], in[5].im[i], in[4].im[i],
                               in[3].im[i], in[2].im[i], in[1].im[i], in[0].im[i]);
    }
}

static inline void
vpoint_pack_physical_8x1x1x1w(vpoint_proj_t *out, const ec_point_52t in[8])
{
    // OUTPUT physical lanes 7..0 = in[7] | in[6] | ... | in[0].
    for (int i = 0; i < FP52_LIMBS; i++) {
        out->X.re.limb[i] = VSET(in[7].X.re[i], in[6].X.re[i], in[5].X.re[i], in[4].X.re[i],
                                 in[3].X.re[i], in[2].X.re[i], in[1].X.re[i], in[0].X.re[i]);
        out->X.im.limb[i] = VSET(in[7].X.im[i], in[6].X.im[i], in[5].X.im[i], in[4].X.im[i],
                                 in[3].X.im[i], in[2].X.im[i], in[1].X.im[i], in[0].X.im[i]);
        out->Z.re.limb[i] = VSET(in[7].Z.re[i], in[6].Z.re[i], in[5].Z.re[i], in[4].Z.re[i],
                                 in[3].Z.re[i], in[2].Z.re[i], in[1].Z.re[i], in[0].Z.re[i]);
        out->Z.im.limb[i] = VSET(in[7].Z.im[i], in[6].Z.im[i], in[5].Z.im[i], in[4].Z.im[i],
                                 in[3].Z.im[i], in[2].Z.im[i], in[1].Z.im[i], in[0].Z.im[i]);
    }
}

static inline void
vpoint_unpack_physical_8x1x1x1w(ec_point_52t out[8], const vpoint_proj_t *in)
{
    for (int lane = 0; lane < 8; lane++) {
        get_channel_8x1w(out[lane].X.re, &in->X.re, lane);
        get_channel_8x1w(out[lane].X.im, &in->X.im, lane);
        get_channel_8x1w(out[lane].Z.re, &in->Z.re, lane);
        get_channel_8x1w(out[lane].Z.im, &in->Z.im, lane);
    }
}

#endif
