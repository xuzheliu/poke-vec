# vxadd xADD Comparison Test Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add a focused POKE lvl1 differential test that compares `vxadd_2x4x1x1w` with scalar `xADD` over multiple valid `xP`, `xQ`, `x(P-Q)` triples from `E0`, `EB`, and `EAB`.

**Architecture:** Add one dedicated test binary under the POKE lvl1 test suite. The test uses the existing scalar encryption fixture to obtain protocol-shaped `EB` and `EAB` triples, then compares only differential xADD outputs; it does not cover pairing or biextension code.

**Tech Stack:** C99, CMake, poke lvl1 AVX-512 vector EC code, scalar `xADD`, existing `poke-encrypt-fixture.c` replay helpers.

---

## File Structure

- Create `src/poke/ref/pokex/test/poke-vxadd-xadd-test.c`: focused test source; embeds the existing encryption fixture to get scalar replay checkpoints and runs the `vxadd` vs `xADD` comparisons.
- Modify `src/poke/ref/poke_lvl1/test/CMakeLists.txt`: add `poke-vxadd-xadd.test_${SVARIANT_LOWER}` executable, include directories, link libraries, AVX-512 flags, and `add_test` registration.

Implementation must not create git commits unless the user explicitly requests them.

### Task 1: Add Focused vxadd/xADD Test Source

**Files:**
- Create: `src/poke/ref/pokex/test/poke-vxadd-xadd-test.c`

- [ ] **Step 1: Add the test source**

Create `src/poke/ref/pokex/test/poke-vxadd-xadd-test.c` with this content:

```c
#include <stdio.h>
#include <string.h>

#include <curve.h>
#include <curve_extras.h>
#include <endomorphism_action.h>

#define main poke_encrypt_fixture_embedded_main
#include "poke-encrypt-fixture.c"
#undef main

typedef struct vxadd_case_t {
    const char *name;
    const char *lane0_label;
    const ec_basis_t *lane0;
    const char *lane1_label;
    const ec_basis_t *lane1;
} vxadd_case_t;

static int
point64_all_zero_vxadd(const ec_point_t *p)
{
    return fp2_is_zero(&p->x) && fp2_is_zero(&p->z);
}

static int
basis_has_zero_point_vxadd(const ec_basis_t *basis)
{
    return point64_all_zero_vxadd(&basis->P)
        || point64_all_zero_vxadd(&basis->Q)
        || point64_all_zero_vxadd(&basis->PmQ);
}

static int
projective_point_equal_vxadd(const ec_point_t *a, const ec_point_t *b)
{
    int a_zero = point64_all_zero_vxadd(a);
    int b_zero = point64_all_zero_vxadd(b);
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
check_lane_output(const char *case_name,
                  const char *lane_label,
                  int lane,
                  const ec_point_t *scalar_out,
                  const ec_point_t *vector_out)
{
    int scalar_zero = point64_all_zero_vxadd(scalar_out);
    int vector_zero = point64_all_zero_vxadd(vector_out);
    int equal = projective_point_equal_vxadd(scalar_out, vector_out);
    int ok = equal && (!vector_zero || scalar_zero);

    printf("VXADD_XADD_CASE name=%s lane=%d label=%s scalar_zero=%d vector_zero=%d eq=%s status=%s\n",
           case_name,
           lane,
           lane_label,
           scalar_zero,
           vector_zero,
           equal ? "PASS" : "FAIL",
           ok ? "PASS" : "FAIL");

    return ok;
}

static int
run_vxadd_case(const vxadd_case_t *test_case)
{
    ec_point_t scalar0 = {0};
    ec_point_t scalar1 = {0};
    ec_point_t vector0 = {0};
    ec_point_t vector1 = {0};
    ec_point_52t p0 = {0}, q0 = {0}, pmq0 = {0};
    ec_point_52t p1 = {0}, q1 = {0}, pmq1 = {0};
    ec_point_52t r0 = {0}, r1 = {0};
    int ok = 1;

    if (basis_has_zero_point_vxadd(test_case->lane0)) {
        printf("VXADD_XADD_CASE name=%s lane=0 label=%s check=INPUT_NONZERO status=FAIL\n",
               test_case->name,
               test_case->lane0_label);
        ok = 0;
    }
    if (basis_has_zero_point_vxadd(test_case->lane1)) {
        printf("VXADD_XADD_CASE name=%s lane=1 label=%s check=INPUT_NONZERO status=FAIL\n",
               test_case->name,
               test_case->lane1_label);
        ok = 0;
    }
    if (!ok) {
        return 0;
    }

    xADD(&scalar0,
         &test_case->lane0->P,
         &test_case->lane0->Q,
         &test_case->lane0->PmQ);
    xADD(&scalar1,
         &test_case->lane1->P,
         &test_case->lane1->Q,
         &test_case->lane1->PmQ);

    ec64to52(&p0, &test_case->lane0->P);
    ec64to52(&q0, &test_case->lane0->Q);
    ec64to52(&pmq0, &test_case->lane0->PmQ);
    ec64to52(&p1, &test_case->lane1->P);
    ec64to52(&q1, &test_case->lane1->Q);
    ec64to52(&pmq1, &test_case->lane1->PmQ);

    vxadd_2x4x1x1w(&r0, &r1, &p0, &q0, &pmq0, &p1, &q1, &pmq1);

    ec52to64(&vector0, &r0);
    ec52to64(&vector1, &r1);

    if (!check_lane_output(test_case->name,
                           test_case->lane0_label,
                           0,
                           &scalar0,
                           &vector0)) {
        ok = 0;
    }
    if (!check_lane_output(test_case->name,
                           test_case->lane1_label,
                           1,
                           &scalar1,
                           &vector1)) {
        ok = 0;
    }

    return ok;
}

int
main(void)
{
    scalar_encrypt_replay_checkpoints_t checkpoints = {0};
    poke_ct_t scalar_ct = {0};
    int ok = 1;
    int passed = 0;

    if (!scalar_encrypt_replay(&scalar_ct, &checkpoints)) {
        printf("VXADD_XADD_SETUP status=FAIL\n");
        return 1;
    }

    const vxadd_case_t cases[] = {
        { "e0_two_e0_xy", "E0_two", &BASIS_EVEN, "E0_xy", &BASIS_C },
        { "eb_two_eab_two", "EB_two", &checkpoints.E0_two_after_eval, "EAB_two", &checkpoints.EA_two_after_eval },
        { "eb_xy_eab_xy", "EB_xy", &checkpoints.E0_xy_after_eval, "EAB_xy", &checkpoints.EA_xy_after_eval },
        { "e0_two_eb_two", "E0_two", &BASIS_EVEN, "EB_two", &checkpoints.E0_two_after_eval },
        { "e0_xy_eab_xy", "E0_xy", &BASIS_C, "EAB_xy", &checkpoints.EA_xy_after_eval },
    };
    const int case_count = (int)(sizeof(cases) / sizeof(cases[0]));

    for (int i = 0; i < case_count; i++) {
        if (run_vxadd_case(&cases[i])) {
            passed++;
        } else {
            ok = 0;
        }
    }

    printf("VXADD_XADD_SUMMARY cases=%d lanes=%d passed=%d status=%s\n",
           case_count,
           2 * case_count,
           passed,
           ok ? "PASS" : "FAIL");

    return ok ? 0 : 1;
}
```

- [ ] **Step 2: Verify the source follows the intended boundary**

Check the new source manually for these concrete properties:

- It calls `vxadd_2x4x1x1w` exactly once per `run_vxadd_case`.
- It calls scalar `xADD` once for each lane in the same case.
- It does not call pairing, biextension, `vec_biscalar_8x1w`, or `xMUL_4x1x1x2w`.
- It compares projective equality after converting vector outputs back to RADIX-64.

### Task 2: Register the CMake Test Target

**Files:**
- Modify: `src/poke/ref/poke_lvl1/test/CMakeLists.txt`

- [ ] **Step 1: Add the executable target near the other POKE vector encryption tests**

Insert this block after the existing `poke-encrypt-stage-mask.test_${SVARIANT_LOWER}` registration or near the other vector test targets:

```cmake
add_executable(poke-vxadd-xadd.test_${SVARIANT_LOWER} ${POKEX_DIR}/test/poke-vxadd-xadd-test.c)
target_include_directories(poke-vxadd-xadd.test_${SVARIANT_LOWER} PRIVATE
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
target_link_libraries(poke-vxadd-xadd.test_${SVARIANT_LOWER}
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
    target_compile_options(poke-vxadd-xadd.test_${SVARIANT_LOWER} PRIVATE
        -mavx512f -mavx512ifma -mavx512vl -mavx512dq
    )
else()
    target_compile_options(poke-vxadd-xadd.test_${SVARIANT_LOWER} PRIVATE /arch:AVX512)
endif()
add_test(poke-vxadd-xadd.test_${SVARIANT_LOWER} poke-vxadd-xadd.test_${SVARIANT_LOWER})
```

- [ ] **Step 2: Check CMake target naming**

Ensure the target name is exactly `poke-vxadd-xadd.test_${SVARIANT_LOWER}` and the generated lvl1 test is `poke-vxadd-xadd.test_poke_lvl1`.

### Task 3: Build and Verify

**Files:**
- Test: `src/poke/ref/pokex/test/poke-vxadd-xadd-test.c`
- Test: `src/poke/ref/poke_lvl1/test/CMakeLists.txt`

- [ ] **Step 1: Configure if the build tree does not know the new target**

Run if needed:

```bash
cmake -S . -B build -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release
```

Expected: CMake configure completes without errors.

- [ ] **Step 2: Build the new test target**

Run:

```bash
cmake --build build --target poke-vxadd-xadd.test_poke_lvl1
```

Expected: the target compiles and links without errors.

- [ ] **Step 3: Run the focused test**

Run:

```bash
ctest --test-dir build -V -R "poke-vxadd-xadd.test_poke_lvl1"
```

Expected output contains `VXADD_XADD_SUMMARY cases=5 lanes=10 passed=5 status=PASS` and ctest reports the test passed.

- [ ] **Step 4: Run adjacent regression tests**

Run:

```bash
ctest --test-dir build -V -R "vec-ec.test_poke_lvl1|poke-encrypt-stage-mask.test_poke_lvl1|poke-encrypt-full-diff.test_poke_lvl1"
```

Expected: all selected tests pass. If an adjacent test fails, inspect whether the failure is pre-existing or caused by the new CMake/source changes before reporting completion.

## Self-Review Notes

- Spec coverage: the plan adds a dedicated test, covers `E0`, `EB`, and `EAB` triples, avoids pairing/biextension, and verifies projective equality plus zero checks.
- Placeholder scan: no deferred implementation sections are present.
- Type consistency: all code uses existing `ec_basis_t`, `ec_point_t`, `ec_point_52t`, `scalar_encrypt_replay_checkpoints_t`, `ec64to52`, `ec52to64`, `vxadd_2x4x1x1w`, and `xADD` names already present in the repository.
