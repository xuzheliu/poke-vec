#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static char *
read_file(const char *path)
{
    FILE *fp = fopen(path, "rb");
    long len;
    char *buf;

    if (fp == NULL) {
        printf("reduction contract: cannot open %s\n", path);
        return NULL;
    }
    if (fseek(fp, 0, SEEK_END) != 0) {
        fclose(fp);
        return NULL;
    }
    len = ftell(fp);
    if (len < 0) {
        fclose(fp);
        return NULL;
    }
    if (fseek(fp, 0, SEEK_SET) != 0) {
        fclose(fp);
        return NULL;
    }

    buf = malloc((size_t)len + 1);
    if (buf == NULL) {
        fclose(fp);
        return NULL;
    }
    if (fread(buf, 1, (size_t)len, fp) != (size_t)len) {
        free(buf);
        fclose(fp);
        return NULL;
    }
    buf[len] = '\0';
    fclose(fp);
    return buf;
}

static int
reject_snippet(const char *path, const char *text, const char *snippet)
{
    if (strstr(text, snippet) == NULL) {
        return 1;
    }
    printf("reduction contract: %s still contains forbidden entry input normalization: %s\n",
           path, snippet);
    return 0;
}

int
hd_reduction_contract_correctness(void)
{
    int ok = 1;
    const char *paths[] = {
        HD_REDUCTION_CONTRACT_CHAIN_PATH,
        HD_REDUCTION_CONTRACT_POKE_PATH,
    };

    for (size_t i = 0; i < sizeof(paths) / sizeof(paths[0]); i++) {
        char *text = read_file(paths[i]);

        if (text == NULL) {
            return 1;
        }
        ok &= reject_snippet(paths[i], text, "kernel_norm");
        ok &= reject_snippet(paths[i], text, "t1m2_norm");
        ok &= reject_snippet(paths[i], text, "theta_chain_point_51_normalize_boundary(&kernel_norm[lane])");
        ok &= reject_snippet(paths[i], text, "theta_chain_point_51_normalize_boundary(&t1m2_norm[lane])");
        ok &= reject_snippet(paths[i], text, "point51_normalize_boundary_local(&kernel_norm[lane])");
        ok &= reject_snippet(paths[i], text, "point51_normalize_boundary_local(&t1m2_norm[lane])");
        free(text);
    }

    if (!ok) {
        return 1;
    }
    printf("reduction contract: PASS\n");
    return 0;
}
