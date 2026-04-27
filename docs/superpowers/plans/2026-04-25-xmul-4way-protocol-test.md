# xMUL 4-Way Protocol Test Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add a dedicated `poke_lvl1` CTest that verifies `xMUL_4x1x1x2w` against scalar `xMULv2` on the two-curve production boundary used by `poke.c`.

**Architecture:** Create one focused protocol-boundary test source under `src/poke/ref/pokex/test/` and register it only for `poke_lvl1`. The test constructs `EB`/`EAB` using the same pre-xMUL flow as `poke.c`, runs the vectorized xMUL over four lanes, and compares each lane against scalar `xMULv2` using projective equality after RADIX-52 to RADIX-64 conversion.

**Tech Stack:** C99, CMake/CTest, Clang AVX-512 flags, GMP-backed `ibz_t`, existing POKE/EC/GF/GF_VEC libraries.

---

## File Structure

- Create: `src/poke/ref/pokex/test/xmul-4way-protocol-test.c`
  - Owns only the dedicated `xMUL_4x1x1x2w` protocol-boundary oracle test.
  - Builds legal test boundaries using existing `keygen`, `ladder3pt_2x4x1x1w`, and `vec_3isog` helpers.
  - Uses scalar `xMULv2` as the per-lane oracle.
  - Fails closed with nonzero exit status on any setup, safety, or comparison failure.

- Modify: `src/poke/ref/poke_lvl1/test/CMakeLists.txt`
  - Add `xmul-4way-protocol.test_${SVARIANT_LOWER}` executable.
  - Link the same libraries as other protocol vector tests.
  - Add AVX-512 compile options.
  - Register the CTest entry.

- Do not modify: `src/ec/ref/poke_lvl1/test/vec-ec-test.c`
  - Leave the existing E0-only smoke test intact.

- Do not modify: `src/ec/ref/poke_ecx/curve.c`
  - Do not change production xMUL implementation for this test.
  - If trace output is still enabled with `#define XMUL4_TRACE 1`, handle that as a separate cleanup only after confirming with the user; the new test should not depend on trace output.

## Task 1: Register A Failing Dedicated Test Target

**Files:**
- Create: `src/poke/ref/pokex/test/xmul-4way-protocol-test.c`
- Modify: `src/poke/ref/poke_lvl1/test/CMakeLists.txt`

- [ ] **Step 1: Add an intentionally failing test skeleton**

Create `src/poke/ref/pokex/test/xmul-4way-protocol-test.c` with this initial content:

```c
#include <stdio.h>

int
main(void)
{
    printf("XMUL4_PROTOCOL_SKELETON status=FAIL\n");
    return 1;
}
```

- [ ] **Step 2: Register the executable and CTest target**

In `src/poke/ref/poke_lvl1/test/CMakeLists.txt`, add the following block after the existing `xmul-layers-test_${SVARIANT_LOWER}` block and before unrelated vector-tail tests:

```cmake
add_executable(xmul-4way-protocol.test_${SVARIANT_LOWER} ${POKEX_DIR}/test/xmul-4way-protocol-test.c)
target_include_directories(xmul-4way-protocol.test_${SVARIANT_LOWER} PRIVATE
    ${INC_POKE}
    ${INC_POKE_${SVARIANT_UPPER}}
    ${INC_EC}
    ${INC_GF}
    ${INC_GF_${SVARIANT_UPPER}}
    ${INC_INTBIG}
    ${INC_QUATERNION}
    ${INC_ID2ISO}
    ${INC_COMMON}
    ${INC_PRECOMP_${SVARIANT_UPPER}}
    ${INC_HD}
    ${INC_PUBLIC}
    ${PROJECT_SOURCE_DIR}/src/hd/ref/include
    ${PROJECT_SOURCE_DIR}/src/gf/ref/poke_lvl1
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/include
    ${PROJECT_SOURCE_DIR}/src/gf_vec/ref/poke_lvl1
)
target_link_libraries(xmul-4way-protocol.test_${SVARIANT_LOWER}
    ${LIB_POKE_${SVARIANT_UPPER}}
    ${LIB_EC_${SVARIANT_UPPER}}
    ${LIB_GF_${SVARIANT_UPPER}}
    poke_gf_vec_${SVARIANT_LOWER}
    ${LIB_ID2ISO_${SVARIANT_UPPER}}
    ${LIB_HD_${SVARIANT_UPPER}}
    ${LIB_INTBIG}
    ${GMP}
    poke_common_sys
    ${GMP}
)

if(NOT MSVC)
    target_compile_options(xmul-4way-protocol.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(xmul-4way-protocol.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
endif()

add_test(xmul-4way-protocol.test_${SVARIANT_LOWER} xmul-4way-protocol.test_${SVARIANT_LOWER} 1)
```

- [ ] **Step 3: Configure/build the new target**

Run from `build/`:

```bash
cmake --build . --target xmul-4way-protocol.test_poke_lvl1
```

Expected: build succeeds and produces `build/src/poke/ref/poke_lvl1/test/xmul-4way-protocol.test_poke_lvl1`.

- [ ] **Step 4: Verify the skeleton fails closed**

Run from `build/`:

```bash
ctest -V -R "^xmul-4way-protocol.test_poke_lvl1$"
```

Expected: CTest reports the test failed, and output includes:

```text
XMUL4_PROTOCOL_SKELETON status=FAIL
```

## Task 2: Implement Boundary Construction Helpers

**Files:**
- Modify: `src/poke/ref/pokex/test/xmul-4way-protocol-test.c`

- [ ] **Step 1: Replace the skeleton includes and helper types**

Replace the skeleton file with the initial test harness scaffolding below. This compiles helper definitions but still returns failure until the oracle runner is added in the next task.

```c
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

typedef struct xmul4_boundary_t {
    ec_point_52t slot_points[4];
    fp2_52t eb_a24_x;
    fp2_52t eb_a24_z;
    fp2_52t eab_a24_x;
    fp2_52t eab_a24_z;
    digit_t omega_scalar[NWORDS_ORDER];
    digit_t omega_inv_scalar[NWORDS_ORDER];
} xmul4_boundary_t;

typedef struct xmul4_case_t {
    const char *name;
    digit_t w1[NWORDS_ORDER];
    digit_t w2[NWORDS_ORDER];
    unsigned kbits;
} xmul4_case_t;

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

static int
point64_all_zero(const ec_point_t *p)
{
    return fp2_is_zero(&p->x) && fp2_is_zero(&p->z);
}

static int
projective_point_equal(const ec_point_t *a, const ec_point_t *b)
{
    int a_zero = point64_all_zero(a);
    int b_zero = point64_all_zero(b);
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
a24_points_equal(const fp2_52t *x1,
                 const fp2_52t *z1,
                 const fp2_52t *x2,
                 const fp2_52t *z2)
{
    ec_point_t a;
    ec_point_t b;

    fp2_52to64_local(&a.x, x1);
    fp2_52to64_local(&a.z, z1);
    fp2_52to64_local(&b.x, x2);
    fp2_52to64_local(&b.z, z2);

    return projective_point_equal(&a, &b);
}

static void
copy_scalar_words(digit_t dst[NWORDS_ORDER], const digit_t src[NWORDS_ORDER])
{
    memcpy(dst, src, NWORDS_ORDER * sizeof(digit_t));
}

static void
clear_scalar_words(digit_t dst[NWORDS_ORDER])
{
    memset(dst, 0, NWORDS_ORDER * sizeof(digit_t));
}

static int
scalar_all_zero(const digit_t src[NWORDS_ORDER])
{
    for (int i = 0; i < NWORDS_ORDER; i++) {
        if (src[i] != 0) {
            return 0;
        }
    }
    return 1;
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
set_one_scalar(digit_t dst[NWORDS_ORDER])
{
    clear_scalar_words(dst);
    dst[0] = 1;
}

static void
set_topbit_129_scalar(digit_t dst[NWORDS_ORDER])
{
    clear_scalar_words(dst);
    dst[2] = 1;
}

int
main(int argc, char **argv)
{
    (void)argc;
    (void)argv;
    printf("XMUL4_PROTOCOL_HELPERS status=READY\n");
    return 1;
}
```

- [ ] **Step 2: Build the helper scaffold**

Run from `build/`:

```bash
cmake --build . --target xmul-4way-protocol.test_poke_lvl1
```

Expected: build succeeds. If compilation fails, fix include paths or type names before continuing.

- [ ] **Step 3: Verify the scaffold still fails closed**

Run from `build/`:

```bash
ctest -V -R "^xmul-4way-protocol.test_poke_lvl1$"
```

Expected: CTest reports failure, and output includes:

```text
XMUL4_PROTOCOL_HELPERS status=READY
```

## Task 3: Add Real Boundary Capture And Safety Checks

**Files:**
- Modify: `src/poke/ref/pokex/test/xmul-4way-protocol-test.c`

- [ ] **Step 1: Add boundary capture function before `main`**

Insert this function above `main`:

```c
static int
capture_protocol_boundary(xmul4_boundary_t *boundary)
{
    poke_sk_t sk;
    poke_pk_t pk;
    ibz_t beta, omega, omega_inv, modulus;
    digit_t beta_scalar[NWORDS_ORDER] = {0};
    ec_basis_52t e0_two, e0_xy, e0_three, ea_two, ea_xy, ea_three;
    ec_curve_t e0_64;
    ec_curve_52t e0, ea;
    ec_point_52t k1, k2;
    ec_point_52t pts[6], pts1[6];
    ec_point_52t eb_a24, eab_a24;

    memset(&sk, 0, sizeof(sk));
    memset(&pk, 0, sizeof(pk));
    memset(boundary, 0, sizeof(*boundary));
    memset(&e0, 0, sizeof(e0));
    memset(&ea, 0, sizeof(ea));

    ibz_init(&beta);
    ibz_init(&omega);
    ibz_init(&omega_inv);
    ibz_init(&modulus);

    ibz_div_2exp(&modulus, &TORSION_PLUS_2POWER, 2);
    local_ibz_random_unit(&beta, &TORSION_PLUS_3POWER);
    local_ibz_random_unit(&omega, &modulus);
    ibz_invmod(&omega_inv, &omega, &modulus);
    ibz_to_digits(beta_scalar, &beta);
    ibz_to_digits(boundary->omega_scalar, &omega);
    ibz_to_digits(boundary->omega_inv_scalar, &omega_inv);

    if (!keygen(&sk, &pk)) {
        printf("XMUL4_PROTOCOL_SETUP keygen=FAIL\n");
        ibz_finalize(&modulus);
        ibz_finalize(&omega_inv);
        ibz_finalize(&omega);
        ibz_finalize(&beta);
        return 0;
    }

    e0_64 = CURVE_E0;
    AC_to_A24(&e0_64.A24, &e0_64);

    mp_64to52(&e0.A.re, &e0_64.A.re);
    mp_64to52(&e0.A.im, &e0_64.A.im);
    mp_64to52(&e0.C.re, &e0_64.C.re);
    mp_64to52(&e0.C.im, &e0_64.C.im);
    ec64to52(&e0.A24, &e0_64.A24);
    e0.is_A24_computed_and_normalized = true;

    mp_64to52(&ea.A.re, &pk.EA.A.re);
    mp_64to52(&ea.A.im, &pk.EA.A.im);
    mp_64to52(&ea.C.re, &pk.EA.C.re);
    mp_64to52(&ea.C.im, &pk.EA.C.im);
    ec64to52(&ea.A24, &pk.EA.A24);
    ea.is_A24_computed_and_normalized = pk.EA.is_A24_computed_and_normalized;

    ec64to52(&e0_two.P, &BASIS_EVEN.P);
    ec64to52(&e0_two.Q, &BASIS_EVEN.Q);
    ec64to52(&e0_two.PmQ, &BASIS_EVEN.PmQ);
    ec64to52(&e0_xy.P, &BASIS_C.P);
    ec64to52(&e0_xy.Q, &BASIS_C.Q);
    ec64to52(&e0_xy.PmQ, &BASIS_C.PmQ);
    ec64to52(&e0_three.P, &BASIS_THREE.P);
    ec64to52(&e0_three.Q, &BASIS_THREE.Q);
    ec64to52(&e0_three.PmQ, &BASIS_THREE.PmQ);

    ec64to52(&ea_two.P, &pk.PQ2.P);
    ec64to52(&ea_two.Q, &pk.PQ2.Q);
    ec64to52(&ea_two.PmQ, &pk.PQ2.PmQ);
    ec64to52(&ea_xy.P, &pk.PQxy.P);
    ec64to52(&ea_xy.Q, &pk.PQxy.Q);
    ec64to52(&ea_xy.PmQ, &pk.PQxy.PmQ);
    ec64to52(&ea_three.P, &pk.PQ3.P);
    ec64to52(&ea_three.Q, &pk.PQ3.Q);
    ec64to52(&ea_three.PmQ, &pk.PQ3.PmQ);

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
    vec_3isog(&k2, &eab_a24, pts1, 164);

    boundary->slot_points[0] = pts[0];
    boundary->slot_points[1] = pts[1];
    boundary->slot_points[2] = pts1[0];
    boundary->slot_points[3] = pts1[1];
    memcpy(&boundary->eb_a24_x, &eb_a24.X, sizeof(fp2_52t));
    memcpy(&boundary->eb_a24_z, &eb_a24.Z, sizeof(fp2_52t));
    memcpy(&boundary->eab_a24_x, &eab_a24.X, sizeof(fp2_52t));
    memcpy(&boundary->eab_a24_z, &eab_a24.Z, sizeof(fp2_52t));

    ibz_finalize(&modulus);
    ibz_finalize(&omega_inv);
    ibz_finalize(&omega);
    ibz_finalize(&beta);
    return 1;
}
```

- [ ] **Step 2: Add boundary safety check function before `main`**

Insert this function above `main`:

```c
static int
validate_boundary(const xmul4_boundary_t *boundary)
{
    int ok = 1;

    if (fp2_52_all_zero(&boundary->eb_a24_x) || fp2_52_all_zero(&boundary->eb_a24_z)) {
        printf("XMUL4_PROTOCOL_BOUNDARY check=EB_A24_NONZERO status=FAIL\n");
        ok = 0;
    }
    if (fp2_52_all_zero(&boundary->eab_a24_x) || fp2_52_all_zero(&boundary->eab_a24_z)) {
        printf("XMUL4_PROTOCOL_BOUNDARY check=EAB_A24_NONZERO status=FAIL\n");
        ok = 0;
    }
    if (a24_points_equal(&boundary->eb_a24_x,
                         &boundary->eb_a24_z,
                         &boundary->eab_a24_x,
                         &boundary->eab_a24_z)) {
        printf("XMUL4_PROTOCOL_BOUNDARY check=TWO_DISTINCT_CURVES status=FAIL\n");
        ok = 0;
    }
    for (int lane = 0; lane < 4; lane++) {
        if (point52_all_zero(&boundary->slot_points[lane])) {
            printf("XMUL4_PROTOCOL_BOUNDARY check=INPUT_NONZERO lane=%d status=FAIL\n", lane);
            ok = 0;
        }
    }

    if (ok) {
        printf("XMUL4_PROTOCOL_BOUNDARY status=PASS\n");
    }
    return ok;
}
```

- [ ] **Step 3: Update `main` to capture and validate one boundary**

Replace the current `main` with:

```c
int
main(int argc, char **argv)
{
    int rounds = 1;
    int ok = 1;

    if (argc > 1) {
        rounds = atoi(argv[1]);
        if (rounds <= 0) {
            rounds = 1;
        }
    }

    for (int round = 0; round < rounds; round++) {
        xmul4_boundary_t boundary;
        if (!capture_protocol_boundary(&boundary)) {
            ok = 0;
            break;
        }
        if (!validate_boundary(&boundary)) {
            ok = 0;
            break;
        }
    }

    printf("XMUL4_PROTOCOL_SUMMARY rounds=%d status=%s\n", rounds, ok ? "PASS" : "FAIL");
    return ok ? 0 : 1;
}
```

- [ ] **Step 4: Build and run boundary validation**

Run from `build/`:

```bash
cmake --build . --target xmul-4way-protocol.test_poke_lvl1
ctest -V -R "^xmul-4way-protocol.test_poke_lvl1$"
```

Expected: the test should pass boundary validation and output:

```text
XMUL4_PROTOCOL_BOUNDARY status=PASS
XMUL4_PROTOCOL_SUMMARY rounds=1 status=PASS
```

If this fails, investigate boundary construction before adding xMUL comparisons.

## Task 4: Add Scalar Cases And Lane Oracle Comparisons

**Files:**
- Modify: `src/poke/ref/pokex/test/xmul-4way-protocol-test.c`

- [ ] **Step 1: Add scalar case builder helpers before `main`**

Insert these functions above `main`:

```c
static int
generate_fresh_omega_pair(digit_t w1[NWORDS_ORDER], digit_t w2[NWORDS_ORDER])
{
    ibz_t omega, omega_inv, modulus;

    ibz_init(&omega);
    ibz_init(&omega_inv);
    ibz_init(&modulus);

    ibz_div_2exp(&modulus, &TORSION_PLUS_2POWER, 2);
    local_ibz_random_unit(&omega, &modulus);
    ibz_invmod(&omega_inv, &omega, &modulus);
    ibz_to_digits(w1, &omega);
    ibz_to_digits(w2, &omega_inv);

    ibz_finalize(&modulus);
    ibz_finalize(&omega_inv);
    ibz_finalize(&omega);
    return 1;
}

static int
build_scalar_cases(xmul4_case_t cases[5], const xmul4_boundary_t *boundary)
{
    memset(cases, 0, 5 * sizeof(xmul4_case_t));

    cases[0].name = "real_omega";
    copy_scalar_words(cases[0].w1, boundary->omega_scalar);
    copy_scalar_words(cases[0].w2, boundary->omega_inv_scalar);
    cases[0].kbits = 129;

    cases[1].name = "fresh_omega";
    generate_fresh_omega_pair(cases[1].w1, cases[1].w2);
    cases[1].kbits = 129;

    cases[2].name = "w1_one_w2_real_inv";
    set_one_scalar(cases[2].w1);
    copy_scalar_words(cases[2].w2, boundary->omega_inv_scalar);
    cases[2].kbits = 129;

    cases[3].name = "w1_real_w2_one";
    copy_scalar_words(cases[3].w1, boundary->omega_scalar);
    set_one_scalar(cases[3].w2);
    cases[3].kbits = 129;

    cases[4].name = "top_bit_only_129";
    set_topbit_129_scalar(cases[4].w1);
    set_topbit_129_scalar(cases[4].w2);
    cases[4].kbits = 129;

    return 5;
}
```

- [ ] **Step 2: Add lane oracle runner before `main`**

Insert this function above `main`:

```c
static int
run_scalar_case(const xmul4_boundary_t *boundary, const xmul4_case_t *test_case, int round)
{
    ec_point_52t vec_out52[4];
    ec_point_t scalar_in[4];
    ec_point_t scalar_out[4];
    ec_point_t vec_out[4];
    ec_point_t eb_a24_64;
    ec_point_t eab_a24_64;
    int ok = 1;

    if (scalar_all_zero(test_case->w1) && scalar_all_zero(test_case->w2)) {
        printf("XMUL4_PROTOCOL_CASE case=%s round=%d check=SCALARS_NONZERO status=FAIL\n",
               test_case->name,
               round);
        return 0;
    }

    for (int lane = 0; lane < 4; lane++) {
        vec_out52[lane] = boundary->slot_points[lane];
        ec52to64(&scalar_in[lane], &boundary->slot_points[lane]);
    }

    fp2_52to64_local(&eb_a24_64.x, &boundary->eb_a24_x);
    fp2_52to64_local(&eb_a24_64.z, &boundary->eb_a24_z);
    fp2_52to64_local(&eab_a24_64.x, &boundary->eab_a24_x);
    fp2_52to64_local(&eab_a24_64.z, &boundary->eab_a24_z);

    xMUL_4x1x1x2w(&vec_out52[0],
                  &vec_out52[1],
                  &vec_out52[2],
                  &vec_out52[3],
                  test_case->w1,
                  test_case->w2,
                  test_case->kbits,
                  &boundary->eb_a24_x,
                  &boundary->eab_a24_x,
                  &boundary->eb_a24_z,
                  &boundary->eab_a24_z);

    for (int lane = 0; lane < 4; lane++) {
        const digit_t *lane_scalar = (lane == 0 || lane == 2) ? test_case->w1 : test_case->w2;
        const ec_point_t *lane_a24 = (lane < 2) ? &eb_a24_64 : &eab_a24_64;
        const char *curve_id = (lane < 2) ? "EB" : "EAB";
        const char *scalar_id = (lane == 0 || lane == 2) ? "w1" : "w2";
        int input_zero;
        int scalar_zero;
        int vector_zero;
        int eq;

        ec52to64(&vec_out[lane], &vec_out52[lane]);
        xMULv2(&scalar_out[lane], &scalar_in[lane], lane_scalar, (int)test_case->kbits, lane_a24);

        input_zero = point64_all_zero(&scalar_in[lane]);
        scalar_zero = point64_all_zero(&scalar_out[lane]);
        vector_zero = point64_all_zero(&vec_out[lane]);
        eq = projective_point_equal(&scalar_out[lane], &vec_out[lane]);

        printf("XMUL4_PROTOCOL_LANE case=%s round=%d lane=%d curve=%s scalar=%s input_zero=%d scalar_zero=%d vector_zero=%d eq=%s\n",
               test_case->name,
               round,
               lane,
               curve_id,
               scalar_id,
               input_zero,
               scalar_zero,
               vector_zero,
               eq ? "PASS" : "FAIL");

        if (!eq) {
            ok = 0;
        }
        if (!input_zero && scalar_zero && vector_zero) {
            ok = 0;
        }
    }

    printf("XMUL4_PROTOCOL_CASE case=%s round=%d status=%s\n",
           test_case->name,
           round,
           ok ? "PASS" : "FAIL");
    return ok;
}
```

- [ ] **Step 3: Update `main` to run all scalar cases**

Replace `main` with:

```c
int
main(int argc, char **argv)
{
    int rounds = 1;
    int ok = 1;
    int total_cases = 0;
    int total_lanes = 0;

    if (argc > 1) {
        rounds = atoi(argv[1]);
        if (rounds <= 0) {
            rounds = 1;
        }
    }

    for (int round = 0; round < rounds; round++) {
        xmul4_boundary_t boundary;
        xmul4_case_t cases[5];
        int case_count;

        if (!capture_protocol_boundary(&boundary)) {
            ok = 0;
            break;
        }
        if (!validate_boundary(&boundary)) {
            ok = 0;
            break;
        }

        case_count = build_scalar_cases(cases, &boundary);
        for (int i = 0; i < case_count; i++) {
            total_cases++;
            total_lanes += 4;
            if (!run_scalar_case(&boundary, &cases[i], round)) {
                ok = 0;
            }
        }
    }

    printf("XMUL4_PROTOCOL_SUMMARY rounds=%d cases=%d lanes=%d status=%s\n",
           rounds,
           total_cases,
           total_lanes,
           ok ? "PASS" : "FAIL");
    return ok ? 0 : 1;
}
```

- [ ] **Step 4: Build and run the oracle test**

Run from `build/`:

```bash
cmake --build . --target xmul-4way-protocol.test_poke_lvl1
ctest -V -R "^xmul-4way-protocol.test_poke_lvl1$"
```

Expected on success:

```text
XMUL4_PROTOCOL_CASE case=real_omega round=0 status=PASS
XMUL4_PROTOCOL_CASE case=fresh_omega round=0 status=PASS
XMUL4_PROTOCOL_CASE case=w1_one_w2_real_inv round=0 status=PASS
XMUL4_PROTOCOL_CASE case=w1_real_w2_one round=0 status=PASS
XMUL4_PROTOCOL_CASE case=top_bit_only_129 round=0 status=PASS
XMUL4_PROTOCOL_SUMMARY rounds=1 cases=5 lanes=20 status=PASS
```

If any lane fails, stop and investigate whether the failure is due to xMUL implementation, boundary construction, or scalar oracle setup.

## Task 5: Verify Test Integration And Existing Smoke Coverage

**Files:**
- No source edits expected unless verification exposes a compile or registration issue.

- [ ] **Step 1: Run the dedicated test directly through CTest**

Run from `build/`:

```bash
ctest -V -R "^xmul-4way-protocol.test_poke_lvl1$"
```

Expected: `100% tests passed` for that regex and summary line:

```text
XMUL4_PROTOCOL_SUMMARY rounds=1 cases=5 lanes=20 status=PASS
```

- [ ] **Step 2: Run the existing EC smoke test**

Run from `build/`:

```bash
ctest -V -R "^vec-ec.test_poke_lvl1$"
```

Expected: existing test still passes and includes:

```text
xMUL_4x1x1x2w:       10/10 passed
Final Result: ALL TESTS PASSED
```

- [ ] **Step 3: Confirm the new test is registered**

Run from `build/`:

```bash
ctest -N -R "xmul-4way-protocol.test_poke_lvl1"
```

Expected: exactly one test listed:

```text
Test #...: xmul-4way-protocol.test_poke_lvl1
```

## Self-Review

- Spec coverage: The plan creates a new dedicated `poke_lvl1` test, uses two curves (`EB` and `EAB`), uses flow points from the pre-xMUL boundary, derives `w1/w2` from `omega/omega_inv` like `poke.c`, includes additional scalar cases, performs per-lane scalar oracle comparison, and fails closed via exit status.
- Placeholder scan: No deferred implementation placeholders remain.
- Type consistency: The plan uses `ec_point_52t`, `fp2_52t`, `ec_point_t`, `digit_t[NWORDS_ORDER]`, `xMUL_4x1x1x2w`, `xMULv2`, `keygen`, `ladder3pt_2x4x1x1w`, and `vec_3isog` consistently with existing test code.
- Commit handling: No commit steps are included because commits require explicit user request in this environment.
