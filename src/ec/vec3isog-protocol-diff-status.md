# vec3isog-protocol-diff Current Status (poke_lvl1)

## Scope

This note summarizes the **current state** of:

- `vec3isog-protocol-diff.test_poke_lvl1`
- the newly added **shared-kernel chain** (scalar `isogB.ker_plus / isogB_prime.ker_plus` converted to RADIX-52 and fed into `vec_3isog`)

and provides the exact compile/run commands.

---

## Current Test Status

Test target:

- `vec3isog-protocol-diff.test_poke_lvl1`

Current result:

- **FAIL**

Reason at high level:

- Under both chains (ladder-kernel and shared-kernel), vectorized `vec_3isog` outputs do not match scalar `ec_eval_three` outputs in projective comparison.

---

## Detailed Result Summary

### 1) Input curve parameter sanity check

Observed runtime output:

- `fixture_E0_A_zero=YES`
- `fixture_E0_C_zero=NO`
- `fixture_E0_A24_X_zero=NO`
- `fixture_E0_A24_Z_zero=NO`
- `fixture_EA_A_zero=NO`
- `fixture_EA_C_zero=NO`
- `fixture_EA_A24_X_zero=NO`
- `fixture_EA_A24_Z_zero=NO`

Interpretation:

- `A` may be zero.
- `C` is non-zero for both E0 and EA (healthy).
- A24 is not zeroed in this setup.

### 2) Kernel consistency

Observed runtime output:

- `kernel_ladder_match_EB=PASS`
- `kernel_ladder_match_EAB=FAIL`
- `kernel_input_shared_EB=PASS`
- `kernel_input_shared_EAB=PASS`

Interpretation:

- The original ladder-derived EAB kernel can diverge from scalar reference.
- The added shared-kernel chain successfully forces same kernel inputs for both EB/EAB.

### 3) Consistency results (vector vs scalar)

#### Chain A: ladder-derived kernels

- `vec_ladder_match_summary=EB:0/6 EAB:0/6 A24:0/2`
- `CHAIN_LADDER_STATUS=FAIL`

#### Chain B: shared scalar kernels converted to RADIX-52

- `vec_shared_kernel_match_summary=EB:0/6 EAB:0/6 A24:0/2`
- `CHAIN_SHARED_KERNEL_STATUS=FAIL`

Interpretation:

- Even with identical kernels / points / curve parameters as input, all 12 point slots and both A24 outputs remain mismatched.

### 4) Zero-detection results

Observed runtime output:

- `vec_ladder_pts_all_zero_slots=0/12`
- `vec_shared_kernel_pts_all_zero_slots=0/12`
- `scalar_ref_pts_all_zero_slots=0/12`
- per-slot zero checks (`*_slot_i_zero`) are `NO`
- `*_EB_A24_X_zero=NO`, `*_EB_A24_Z_zero=NO`, `*_EAB_A24_X_zero=NO`, `*_EAB_A24_Z_zero=NO`

Interpretation:

- This is **not** an all-zero degeneration case.

### 5) Final counters (shared-kernel chain used for final status)

- `shared_r_mismatches=0`
- `shared_pts_mismatches=12`
- `shared_a24_mismatches=2`
- `VEC3ISOG_PROTOCOL_DIFF_STATUS=FAIL`

---

## Files touched for this test evolution

- `src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff-test.c`
- `src/ec/ref/poke_lvl1/test/CMakeLists.txt`

---

## How to compile and run

## A) Build + direct run (recommended)

From project root:

```bash
cd /home/luuuxuuz/work/poke/build-local
cmake --build . --target vec3isog-protocol-diff.test_poke_lvl1
./src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff.test_poke_lvl1 --fixture-only
```

## B) Run via ctest

```bash
cd /home/luuuxuuz/work/poke/build-local
ctest -V -R "vec3isog-protocol-diff.test_poke_lvl1"
```

## C) If build-local not configured yet

```bash
cd /home/luuuxuuz/work/poke
cmake -S . -B build-local -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release
cmake --build build-local --target vec3isog-protocol-diff.test_poke_lvl1
cd /home/luuuxuuz/work/poke/build-local
./src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff.test_poke_lvl1 --fixture-only
```
