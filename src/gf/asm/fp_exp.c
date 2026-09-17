#include <fp.h>

#if NWORDS_FIELD == 7
#include "poke_lvl1/fp_exp_chain.h"
#elif NWORDS_FIELD == 11
#include "poke_lvl3/fp_exp_chain.h"
#elif NWORDS_FIELD == 14
#include "poke_lvl5/fp_exp_chain.h"
#else
#error "No POKE exponent chain for this field size"
#endif

static void
square_n(fp_t *a, unsigned int count)
{
    for (unsigned int i = 0; i < count; i++)
        fp_sqr(a, a);
}

/* Private to POKE_GF_EXP_CHAIN builds. The schedule, loop lengths and table
 * indices depend only on the compile-time prime. Input/output may alias;
 * every intermediate remains in the backend's canonical Montgomery domain.
 * No zero shortcut: the same positive exponent is computed for every input. */
void
poke_fp_exp3div4(fp_t *out, const fp_t *a)
{
    fp_t powers[POKE_EXP_ODD_COUNT + (POKE_EXP_BLOCK_DOUBLINGS != 0)];
    fp_t scratch, acc;
    memcpy(powers[0], *a, sizeof(fp_t));
    if (POKE_EXP_ODD_COUNT > 1) {
        fp_sqr(&scratch, &powers[0]);
        for (unsigned int i = 1; i < POKE_EXP_ODD_COUNT; i++)
            fp_mul(&powers[i], &powers[i - 1], &scratch);
    }
#if POKE_EXP_BLOCK_DOUBLINGS
    memcpy(powers[POKE_EXP_ODD_COUNT], powers[(1U << (POKE_EXP_WINDOW - 1)) - 1], sizeof(fp_t));
    unsigned int width = POKE_EXP_WINDOW;
    for (unsigned int i = 0; i < POKE_EXP_BLOCK_DOUBLINGS; i++) {
        memcpy(scratch, powers[POKE_EXP_ODD_COUNT], sizeof(fp_t));
        square_n(&powers[POKE_EXP_ODD_COUNT], width);
        fp_mul(&powers[POKE_EXP_ODD_COUNT], &powers[POKE_EXP_ODD_COUNT], &scratch);
        width *= 2;
    }
#endif
    memcpy(acc, powers[POKE_EXP_INITIAL], sizeof(fp_t));
    for (unsigned int i = 0; i < sizeof(poke_exp_steps) / sizeof(poke_exp_steps[0]); i++) {
        square_n(&acc, poke_exp_steps[i].squares);
        unsigned int index = poke_exp_steps[i].power;
        if (index != 255)
            fp_mul(&acc, &acc, &powers[index]);
    }
    memcpy(*out, acc, sizeof(fp_t));
}
