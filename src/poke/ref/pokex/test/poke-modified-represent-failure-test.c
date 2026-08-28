#include "poke.h"

#include <klpt.h>

#include <stdio.h>

static unsigned represent_calls;

int
__wrap_represent_integer(quat_alg_elem_t *gamma,
                         ibz_t *norm,
                         const quat_alg_t *algebra)
{
    (void)gamma;
    (void)norm;
    (void)algebra;
    represent_calls++;
    return 0;
}

int
main(void)
{
    poke_sk_t secret_key = { 0 };
    poke_pk_t public_key = { 0 };

    if (keygen(&secret_key, &public_key) != 0) {
        printf("modified keygen accepted represent_integer failure\n");
        return 1;
    }
    if (represent_calls != 1) {
        printf("unexpected represent_integer calls: %u\n", represent_calls);
        return 1;
    }
    printf("modified keygen represent_integer failure: PASS\n");
    return 0;
}
