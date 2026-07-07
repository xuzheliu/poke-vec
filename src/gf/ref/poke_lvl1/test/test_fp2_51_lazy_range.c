#include "test_radix51_common.h"

#include <stdlib.h>

#ifdef FP2_R51_VEC_SOURCE
static int
is_ident_char_local(char c)
{
    return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') ||
           (c >= '0' && c <= '9') || c == '_';
}

static char *
read_source_file_local(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (fp == NULL) {
        printf("[FAIL] cannot open %s\n", path);
        return NULL;
    }
    if (fseek(fp, 0, SEEK_END) != 0) {
        fclose(fp);
        printf("[FAIL] cannot seek %s\n", path);
        return NULL;
    }
    long len = ftell(fp);
    if (len < 0 || fseek(fp, 0, SEEK_SET) != 0) {
        fclose(fp);
        printf("[FAIL] cannot size %s\n", path);
        return NULL;
    }

    char *buf = malloc((size_t)len + 1);
    if (buf == NULL) {
        fclose(fp);
        printf("[FAIL] cannot allocate source buffer\n");
        return NULL;
    }
    if (fread(buf, 1, (size_t)len, fp) != (size_t)len) {
        free(buf);
        fclose(fp);
        printf("[FAIL] cannot read %s\n", path);
        return NULL;
    }
    buf[len] = '\0';
    fclose(fp);
    return buf;
}

static const char *
find_function_name_local(const char *src, const char *name)
{
    const size_t len = strlen(name);
    const char *p = src;

    while ((p = strstr(p, name)) != NULL) {
        const char before = (p == src) ? '\0' : p[-1];
        const char after = p[len];
        if (!is_ident_char_local(before) && !is_ident_char_local(after)) {
            return p;
        }
        p += len;
    }
    return NULL;
}

static const char *
find_function_body_end_local(const char *open)
{
    int depth = 0;

    for (const char *p = open; *p != '\0'; p++) {
        if (*p == '{') {
            depth++;
        } else if (*p == '}') {
            depth--;
            if (depth == 0) {
                return p;
            }
        }
    }
    return NULL;
}

static int
check_input_tightening_local(const char *src, const char *func, const char *core_marker, int expect_4p)
{
    const char *name = find_function_name_local(src, func);
    if (name == NULL) {
        printf("[FAIL] missing function %s\n", func);
        return 0;
    }

    const char *open = strchr(name, '{');
    if (open == NULL) {
        printf("[FAIL] missing body for %s\n", func);
        return 0;
    }
    const char *close = find_function_body_end_local(open);
    if (close == NULL) {
        printf("[FAIL] unterminated body for %s\n", func);
        return 0;
    }

    const char *core = strstr(open, core_marker);
    if (core == NULL || core > close) {
        printf("[FAIL] missing core marker for %s\n", func);
        return 0;
    }

    const char *hit4p = strstr(open, "fp8_51_cond_sub4p");
    const char *hit2p = strstr(open, "fp8_51_cond_sub2p");

    if (!expect_4p && hit4p != NULL && hit4p < core) {
        printf("[FAIL] %s still compresses lazy input with fp8_51_cond_sub4p\n", func);
        return 0;
    }
    if (expect_4p && (hit4p == NULL || hit4p > core)) {
        printf("[FAIL] %s does not trim lazy input to fp8_51_cond_sub4p\n", func);
        return 0;
    }
    if (hit2p != NULL && hit2p < core) {
        printf("[FAIL] %s still compresses lazy input with fp8_51_cond_sub2p\n", func);
        return 0;
    }
    return 1;
}

static int
check_no_output_tightening_local(const char *src, const char *func, const char *output_marker)
{
    const char *name = find_function_name_local(src, func);
    if (name == NULL) {
        printf("[FAIL] missing function %s\n", func);
        return 0;
    }

    const char *open = strchr(name, '{');
    if (open == NULL) {
        printf("[FAIL] missing body for %s\n", func);
        return 0;
    }
    const char *close = find_function_body_end_local(open);
    if (close == NULL) {
        printf("[FAIL] unterminated body for %s\n", func);
        return 0;
    }

    const char *output = strstr(open, output_marker);
    if (output == NULL || output > close) {
        printf("[FAIL] missing output marker for %s\n", func);
        return 0;
    }

    const char *hit4p = strstr(output, "fp8_51_cond_sub4p");
    const char *hit2p = strstr(output, "fp8_51_cond_sub2p");
    if ((hit4p != NULL && hit4p < close) || (hit2p != NULL && hit2p < close)) {
        printf("[FAIL] %s still tightens output after the output marker\n", func);
        return 0;
    }
    return 1;
}

static int
check_r51p863_source_contract(void)
{
    int ok = 1;
    char *src = read_source_file_local(FP2_R51_VEC_SOURCE);

    if (src == NULL) {
        return 0;
    }
    ok &= check_input_tightening_local(src, "fp2_51_mul8x1x1", "VMACLO", 1);
    ok &= check_input_tightening_local(src, "fp2_51_sqr8x1x1", "fp8_51_mul(&r->im", 1);
    ok &= check_input_tightening_local(src, "fp2_51_mul4x2x1", "VMACLO", 1);
    ok &= check_input_tightening_local(src, "fp2_51_sqr4x2x1", "fp8_51_mul(&product", 1);
    ok &= check_no_output_tightening_local(src, "fp2_51_mul8x1x1", "fp8_51_rdcsgn(&r->im");
    ok &= check_no_output_tightening_local(src, "fp2_51_sqr8x1x1", "fp8_51_add_raw(&r->im, &r->im, &r->im)");
    ok &= check_no_output_tightening_local(src, "fp2_51_mul4x2x1", "fp8_51_rdcsgn(r, z)");
    ok &= check_no_output_tightening_local(src, "fp2_51_sqr4x2x1", "fp8_51_add_raw(&product_double, &product, &product)");
    free(src);
    return ok;
}
#endif

static void
fp51_add_p_raw(fp51_t *x)
{
    __uint128_t carry = 0;

    for (size_t i = 0; i < FP51_LIMBS; i++) {
        carry += (__uint128_t)(*x)[i] + P51[i];
        (*x)[i] = (uint64_t)carry & FP51_MASK;
        carry >>= FP51_RADIX;
    }
}

static void
fp51_double_p(fp51_t out)
{
    __uint128_t carry = 0;

    for (size_t i = 0; i < FP51_LIMBS; i++) {
        carry += (__uint128_t)P51[i] + P51[i];
        out[i] = (uint64_t)carry & FP51_MASK;
        carry >>= FP51_RADIX;
    }
}

static int
fp51_lt(const fp51_t a, const fp51_t b)
{
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        if (a[i] != b[i]) {
            return a[i] < b[i];
        }
    }
    return 0;
}

static int
fp51_lt_2p(const fp51_t x)
{
    fp51_t two_p;

    fp51_double_p(two_p);
    return fp51_lt(x, two_p);
}

static int
fp2_51_lt_2p(const fp2_51t *x)
{
    return fp51_lt_2p(x->re) && fp51_lt_2p(x->im);
}

static int
check_fp2_lanes_lt_2p(const fp2_51t out[8], int lanes, const char *label)
{
    for (int lane = 0; lane < lanes; lane++) {
        if (!fp2_51_lt_2p(&out[lane])) {
            printf("[FAIL] %s lane%d output not below 2p\n", label, lane);
            return 0;
        }
    }
    return 1;
}

static int
main_case(void)
{
    fp2_t a64, b64, expected;
    fp2_51t a51[8], b51[8], out51[8];
    vfp2_51 va, vb, vr;
    fp8_51 va4, vb4, vr4;

    r51_set_fp2(&a64, 0x4a7c15bf58476d1cULL);
    r51_set_fp2(&b64, 0x85a308d313198a2eULL);
    r51_fp2_from64(&a51[0], &a64);
    r51_fp2_from64(&b51[0], &b64);

    for (int lane = 0; lane < 8; lane++) {
        a51[lane] = a51[0];
        b51[lane] = b51[0];
        for (int add = 0; add < (lane & 7); add++) {
            fp51_add_p_raw(&a51[lane].re);
            fp51_add_p_raw(&a51[lane].im);
        }
        for (int add = 0; add < ((lane + 1) & 7); add++) {
            fp51_add_p_raw(&b51[lane].re);
            fp51_add_p_raw(&b51[lane].im);
        }
    }

    r51_pack_vfp2(&va, a51);
    r51_pack_vfp2(&vb, b51);
    fp2_51_mul8x1x1(&vr, &va, &vb);
    r51_unpack_vfp2(out51, &vr);

    fp2_mul(&expected, &a64, &b64);
    if (!r51_check_fp2(&expected, &out51[0], "dirty mul8x1x1 lane0")) {
        return 0;
    }
    if (!r51_check_fp2(&expected, &out51[7], "dirty mul8x1x1 lane7")) {
        return 0;
    }
    if (!check_fp2_lanes_lt_2p(out51, 8, "dirty mul8x1x1")) {
        return 0;
    }

    fp2_51_sqr8x1x1(&vr, &va);
    r51_unpack_vfp2(out51, &vr);
    fp2_sqr(&expected, &a64);
    if (!r51_check_fp2(&expected, &out51[3], "dirty sqr8x1x1 lane3")) {
        return 0;
    }
    if (!check_fp2_lanes_lt_2p(out51, 8, "dirty sqr8x1x1")) {
        return 0;
    }

    r51_pack_fp2_4x2(&va4, a51);
    r51_pack_fp2_4x2(&vb4, b51);
    fp2_51_mul4x2x1(&vr4, &va4, &vb4);
    r51_unpack_fp2_4x2(out51, &vr4);

    fp2_mul(&expected, &a64, &b64);
    for (int lane = 0; lane < 4; lane++) {
        if (!r51_check_fp2(&expected, &out51[lane], "dirty mul4x2x1")) {
            return 0;
        }
    }
    if (!check_fp2_lanes_lt_2p(out51, 4, "dirty mul4x2x1")) {
        return 0;
    }

    fp2_51_sqr4x2x1(&vr4, &va4);
    r51_unpack_fp2_4x2(out51, &vr4);

    fp2_sqr(&expected, &a64);
    for (int lane = 0; lane < 4; lane++) {
        if (!r51_check_fp2(&expected, &out51[lane], "dirty sqr4x2x1")) {
            return 0;
        }
    }
    if (!check_fp2_lanes_lt_2p(out51, 4, "dirty sqr4x2x1")) {
        return 0;
    }

#ifdef FP2_R51_VEC_SOURCE
    if (!check_r51p863_source_contract()) {
        return 0;
    }
#endif

    return 1;
}

int
main(void)
{
    if (!main_case()) {
        printf("fp2_51_lazy_range: mismatch\n");
        return 1;
    }
    printf("fp2_51_lazy_range: all checks passed\n");
    return 0;
}
