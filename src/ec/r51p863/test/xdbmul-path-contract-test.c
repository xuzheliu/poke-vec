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
        printf("xdbmul path contract: cannot open %s\n", path);
        return NULL;
    }
    if (fseek(fp, 0, SEEK_END) != 0) {
        fclose(fp);
        return NULL;
    }
    len = ftell(fp);
    if (len < 0 || fseek(fp, 0, SEEK_SET) != 0) {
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
    printf("xdbmul path contract: %s still contains forbidden fallback: %s\n",
           path, snippet);
    return 0;
}

int
main(int argc, char **argv)
{
    char *text;
    int ok = 1;

    if (argc != 2) {
        printf("usage: %s <curve.c>\n", argv[0]);
        return 1;
    }

    text = read_file(argv[1]);
    if (text == NULL) {
        return 1;
    }

    ok &= reject_snippet(argv[1], text, "xDBLMUL_4x_4x2x1w(S4");

    free(text);

    if (!ok) {
        return 1;
    }
    printf("xdbmul path contract: PASS\n");
    return 0;
}
