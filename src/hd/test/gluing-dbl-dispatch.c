#include <fpx.h>
#include <stdio.h>

static unsigned gluing_doublings;

void __real_gluing_dblw_iter(vfp2_t *, vfp2_t *, const vfp2_t *, const vfp2_t *,
                            const vfp2_t *, const fp8_t *, const vfp2_t *, unsigned);

void
__wrap_gluing_dblw_iter(vfp2_t *out_xy, vfp2_t *out_tz,
                       const vfp2_t *xy, const vfp2_t *tz,
                       const vfp2_t *A, const fp8_t *inv3,
                       const vfp2_t *one, unsigned n)
{
    gluing_doublings += n;
    __real_gluing_dblw_iter(out_xy, out_tz, xy, tz, A, inv3, one, n);
}

int
hd_gluing_dbl_dispatch(void)
{
    if (gluing_doublings == 0) {
        fprintf(stderr, "gluing integration: DBLW was never called\n");
        return 1;
    }
    return 0;
}
