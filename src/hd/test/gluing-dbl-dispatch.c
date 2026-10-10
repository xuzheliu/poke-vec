#include <curve.h>
#include <stdio.h>

static unsigned ladder_doublings, dblw_doublings;
void __real_xDBLADD_4x2x1x1w(vfp2_t *, vfp2_t *, const vfp2_t *, const vfp2_t *);
void __real_gluing_dblw_iter(vfp2_t *, vfp2_t *, const vfp2_t *, const vfp2_t *,
                            const vfp2_t *, const fp8_t *, const vfp2_t *, unsigned);
void
__wrap_xDBLADD_4x2x1x1w(vfp2_t *P, vfp2_t *Q, const vfp2_t *D, const vfp2_t *A)
{
    ladder_doublings++;
    __real_xDBLADD_4x2x1x1w(P, Q, D, A);
}
void
__wrap_gluing_dblw_iter(vfp2_t *out_xy, vfp2_t *out_tz,
                       const vfp2_t *xy, const vfp2_t *tz,
                       const vfp2_t *A, const fp8_t *inv3,
                       const vfp2_t *one, unsigned n)
{
    dblw_doublings += n;
    __real_gluing_dblw_iter(out_xy, out_tz, xy, tz, A, inv3, one, n);
}
int
hd_gluing_dbl_dispatch(void)
{
    if (!dblw_doublings || ladder_doublings) {
        fprintf(stderr, "gluing dispatch: packed xDBLADD=%u, DBLW=%u\n",
                ladder_doublings, dblw_doublings);
        return 1;
    }
    return 0;
}
