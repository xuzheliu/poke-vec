# AGENTS.md — poke-vec Knowledge Base

**Updated:** 2026-06-06
**Project:** C99 isogeny-based post-quantum cryptography (POKE + INKE protocols)

## OVERVIEW

poke-vec implements POKE (point-based key exchange) and INKE (intermediate-curve-based key exchange) — the most efficient isogeny-based PKE/KEM schemes. Core stack: **C99, Clang-only, GMP, CMake, SageMath** for constant generation. Historical variants are `poke_lvl1`, `poke_lvl3`, `poke_lvl5`, `inke_lvl1`, `inke_lvl3`, and `inke_lvl5`; the default active build now focuses on `poke_lvl1`.

## STRUCTURE

```
poke-vec/
├── CMakeLists.txt         # Root: defines SVARIANT_S list, options
├── .cmake/                # Build logic modules (poke_variant.cmake, flags.cmake, target.cmake)
├── include/               # Single public header: rng.h
├── scripts/               # SageMath/Python scripts for precomputation
├── src/
│   ├── common/generic/    # AES, FIPS202, RNG, bench.h — variant-independent
│   ├── intbig/ref/generic/# GMP wrapper (ibz_t, ibq_t)
│   ├── gf/ref/            # Scalar finite field: fp_t/fp2_t plus variant wiring and lvl1 backend switch
│   ├── gf/opt/            # lvl1 RADIX-52 AVX-512 field kernels plus scalar fp2_52 helpers
│   ├── ec/ref/            # Reference elliptic curves, isogenies, biextension, POKE EC basis/ops
│   ├── ec/opt/            # lvl1 RADIX-52 AVX-512 curve, odd-Weil dlog, vector EC tests
│   ├── quaternion/ref/    # Quaternion algebra, ideals, LLL lattice reduction
│   ├── klpt/ref/          # KLPT algorithm (ideal decomposition)
│   ├── id2iso/ref/        # Ideal-to-isogeny translation
│   ├── hd/ref/            # Higher-dimensional (theta-based) scalar isogenies
│   ├── hd/opt/            # lvl1 packed AVX-512IFMA theta-chain kernels, design notes, tests
│   ├── poke/ref/          # Reference protocol layer: POKE + INKE
│   ├── poke/opt/          # Optimized lvl1 POKE protocol path + vector/HD/dlog regressions
│   └── precomp/ref/       # Generated C constants (per variant)
└── verify_constants.py    # Sanity-check generated constants against SageMath
```

## WHERE TO LOOK

| Task | Location |
|------|----------|
| Build logic / selectors | `.cmake/AGENTS.md`, `.cmake/*.cmake`, root `CMakeLists.txt` |
| Common RNG/AES/SHAKE/bench | `src/common/AGENTS.md`, `src/common/generic/` |
| GMP big integers | `src/intbig/AGENTS.md`, `src/intbig/ref/generic/` |
| Field arithmetic | `src/gf/ref/gfx/fp.c`, `fp2.c` |
| POKE lvl1 scalar GF backend switch | `src/gf/ref/poke_lvl1/CMakeLists.txt`, `fp_p431.c`, `fp_p431_radix52.c` |
| Vectorized field arithmetic | `src/gf/opt/gfx/fp2_vec.c`, `fp2_52.c`, `src/gf/opt/poke_lvl1/fp431_vec.h` |
| Curve / isogeny operations | `src/ec/ref/ecx/` |
| Vectorized curve arithmetic | `src/ec/opt/vec_ecx/curve.c`, `src/ec/opt/include/curve.h` |
| Cubical / odd-Weil vector design/tests | `src/ec/opt/cubical_ladder.md`, `cubical_vecdesign.md`, `dlog_weil_parallel_design.md`, `src/ec/opt/poke_lvl1/test/` |
| POKE-specific EC | `src/ec/ref/poke_ecx/` |
| Quaternion / LLL / ideals | `src/quaternion/ref/generic/` |
| KLPT algorithm | `src/klpt/ref/klptx/`, per-variant `klpt.c` |
| Ideal-to-isogeny | `src/id2iso/ref/id2isox/id2iso.c` |
| HD theta isogenies | `src/hd/ref/hdx/theta_isogenies.c` |
| HD theta opt implementation | `src/hd/opt/hdx/chain.c`, `gluing_step.c`, `generic_step.c`, `spiliting_step.c`, `src/hd/opt/include/hd_opt.h` |
| HD theta opt design notes | `src/hd/opt/chain.md`, `gluing_step.md`, `GENERIC_STEP.md`, `spiliting_step.md`, `DESIGN.md` |
| Protocol entry points | `src/poke/ref/pokex/poke.c`, `src/poke/opt/pokex/poke.c`, `src/poke/ref/inkex/inke.c` |
| PKE/KEM-style API | `keygen`, `encrypt`, `decrypt`, `encaps`, `decaps` declared in `src/poke/ref/include/poke.h` / `inke.h` |
| Generated constants | `src/precomp/ref/<variant>/include/` |
| Constant generation | `scripts/precompute_*.sage`, `scripts/ec_params.py` |
| Public headers | `src/gf/ref/include/`, `src/ec/ref/include/`, `src/poke/ref/include/` |
| Benchmarking | `src/common/generic/include/bench.h` |
| Paper/evidence map | `paper/AGENTS.md`, `paper/README.md`, `paper/main.tex` |

More specific `AGENTS.md` files under `src/` override or narrow these
project-level notes. Read the nearest one before changing a subsystem.

## SOURCE CODE PATTERN — `*x` directories

Modules use a **`<module>x/` pattern** for variant-independent shared code compiled into each variant:
- `src/gf/ref/gfx/` — shared fp/fp2 implementation; compiled into each `poke_lvl*/inke_lvl*` target
- `src/ec/ref/ecx/` — shared EC implementation
- `src/ec/ref/poke_ecx/` — POKE-specific EC extensions
- `src/ec/opt/vec_ecx/curve.c` — lvl1 curve-side vectorized kernels (`xDBLADD_*`, `xMUL_*`, `vxadd_*`, `ladder3pt_*`, `cubical_ladder2x_*`, `vec_3isog`)
- `src/ec/opt/vec_ecx/biextension_vec.c` and `dlog_weil_parallel.c` — vector cubical ladders and odd-Weil parallel dlog front-end
- `src/poke/ref/pokex/` — reference POKE protocol core (`poke.c`)
- `src/poke/opt/pokex/` — optimized lvl1 POKE protocol core (`poke.c`) plus protocol-shaped vector tests
- `src/poke/ref/inkex/` — INKE protocol core
- `src/hd/ref/hdx/` — theta structure + isogenies
- `src/hd/opt/hdx/` — lvl1 packed theta-chain kernels (`chain.c`, `gluing_step.c`, `generic_step.c`, `spiliting_step.c`)
- `src/id2iso/ref/id2isox/` — ideal-to-isogeny core
- `src/klpt/ref/klptx/` — KLPT shared tools
- `src/quaternion/ref/generic/` — all quaternion algebra (no variant specialization)

Per-variant dirs (`poke_lvl1/`, `inke_lvl3/`, etc.) provide `CMakeLists.txt` wiring plus variant-specific files. The active variant list comes from `POKE_ACTIVE_VARIANTS` and defaults to `poke_lvl1`. Lvl1 field code has a backend switch: `POKE_LVL1_GF_BACKEND=fiat64` keeps the scalar `fp_p431.c` backend, while `modarith52` uses `fp_p431_radix52.c` and intentionally builds only GF targets. Lvl1 vectorized field code is organized under `src/gf/opt/`: shared vectorized fp2 code in `gfx/fp2_vec.c`, scalar RADIX-52 helpers in `gfx/fp2_52.c`, and P431/RADIX-52 helpers in `poke_lvl1/fp431_vec.h`. Lvl1 vectorized curve code is organized under `src/ec/opt/`: public vector declarations in `include/curve.h`, implementation in `vec_ecx/`, and pure EC vector tests in `poke_lvl1/test/`. HD opt code is lvl1-only and compiled into the `poke_lvl1` HD target under `POKE_BUILD_TYPE=opt`; explicitly enabled non-lvl1 variants still use `src/hd/ref`. The current optimized protocol tree is lvl1-only for POKE; add variants through `POKE_ACTIVE_VARIANTS` when you need reference fallbacks.

## BUILD SYSTEM

```bash
# Initial build
mkdir -p build && cd build
cmake -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release ..
make precomp   # Run SageMath scripts → generate src/precomp/ref/<variant>/
make           # Build all targets

# Windows/Ninja
cmake -G Ninja -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release ..
ninja precomp && ninja
```

**CMake options:**
| Option | Default | Effect |
|--------|---------|--------|
| `ENABLE_STRICT` | OFF | `-Werror -Wextra` |
| `ENABLE_TESTS` | ON | Compile test binaries |
| `ENABLE_CT_TESTING` | OFF | Constant-time testing |
| `ENABLE_GMP_BUILD` | OFF | Download+build GMP from source |
| `POKE_REF_PROFILE` | OFF | Enable reference POKE keygen/decrypt stage timing output |
| `POKE_BUILD_TYPE` | `ref` | Implementation selector. `ref` builds selected variants; `opt` selects the optimized lvl1 POKE path where present. |
| `POKE_ACTIVE_VARIANTS` | `poke_lvl1` | Semicolon-separated variants to build. Add POKE lvl3/lvl5 or INKE variants explicitly when needed. |
| `POKE_LVL1_GF_BACKEND` | `fiat64` | POKE lvl1 scalar GF backend. `fiat64` builds the full stack; `modarith52` is GF-only and skips EC/id2iso/HD/protocol targets. |

**Variant loop:** `.cmake/poke_variant.cmake` iterates `SVARIANT_S`, setting `SVARIANT_LOWER`/`SVARIANT_UPPER`. Add a new variant → append to `SVARIANT_S` in root `CMakeLists.txt`.

**AVX-512:** `src/gf/ref/poke_lvl1/CMakeLists.txt` compiles `src/gf/opt/gfx/fp2_vec.c` and `fp2_52.c` with AVX-512 flags; `src/ec/opt/poke_lvl1`, `src/hd/opt`, and `src/poke/opt/poke_lvl1` add their own AVX-512 flags for lvl1 optimized code. Only `poke_lvl1` has vectorized support.

**Repository hygiene:** keep CMake output in `build/` or another `build-*` directory. Do not commit root-level `CMakeFiles/`, `Testing/`, `CMakeCache.txt`, `Makefile`, temporary debug files, or retired workflow caches such as `.sisyphus/`.

## TESTS

```bash
cd build
ctest -V                          # All tests
ctest -V -R "poke-test_poke"       # POKE protocol smoke tests
ctest -V -R "inke-test|inke-kem-test"  # INKE protocol/KEM tests
ctest -V -R "poke-test_poke_lvl5" # Specific variant
ctest -V -R "kem-test|inke-kem-test" # KEM API tests
ctest -V -R "vec-ec.test_poke_lvl1"  # Vectorized EC vs scalar
ctest -V -R "ladder3pt|biscalar-8x" # Vector ladder/biscalar comparison tests
ctest -V -R "cubical-ladder2x-weil.test_poke_lvl1" # cladder2x vs scalar Weil-odd ratio
ctest -V -R "cubical-ladder8x|dlog-weil-parallel" # odd-Weil parallel dlog path
ctest -V -R "hd-gluing-step|hd-generic-step" # lvl1 HD opt scalar-vs-vector checks
ctest -V -R "poke_test_gf_poke_lvl1_fp_backend" # selected lvl1 GF backend

# Run directly (first arg = iteration count):
./src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 100
./src/gf/ref/poke_lvl5/test/fp-test_poke_lvl5 test 100
./src/ec/opt/poke_lvl1/test/cubical-ladder2x-bench_poke_lvl1 20 30
./src/ec/opt/poke_lvl1/test/dlog-weil-parallel-bench_poke_lvl1 20 30
```

**Test naming:** `<category>-test_<variant>` or `<category>.test_<variant>`.
**⚠ biextension tests** are non-constant-time — testing only, never production.

## CODE CONVENTIONS

### Functions
```c
// Return type on its own line; brace on parameter line
void
fp2_mul(fp2_t *out, const fp2_t *a, const fp2_t *b)
{
    // 4 spaces, no tabs
}
```

### Naming
- Functions: `snake_case` with module prefix — `fp_add`, `fp2_mul`, `quat_alg_norm`
- Types: `snake_case` + `_t` suffix — `fp_t`, `fp2_t`, `quat_alg_elem_t`
- Constants/macros: `UPPER_SNAKE_CASE` — `NWORDS_FIELD`, `FP_ENCODED_BYTES`
- Struct members: `snake_case` — `elem->denom`, `elem->coord[i]`

### Includes
- System: `#include <stdint.h>` (angle brackets)
- Local/internal: `#include "internal.h"` (quotes)
- Public API: `#include <quaternion.h>` (angle brackets)

### Memory: init/finalize pairs
```c
ibz_t a, b;
ibz_init(&a); ibz_init(&b);
// ...
ibz_finalize(&b); ibz_finalize(&a);  // reverse order
```
Types requiring this: `ibz_t`, `ibq_t`, `quat_alg_elem_t`, `quat_order_t`, `quat_left_ideal_t`.

### Error handling
- Failable functions return `int`: `1` = success, `0` = failure
- Programming invariants: `assert()`
- Boolean results: `uint32_t` — `0xFFFFFFFF` = true, `0x00000000` = false

### Constant-time
- Use `fp_select()`, `fp_cswap()` — never data-dependent branches in crypto
- Control mask: must be `0x00000000` or `0xFFFFFFFF` (not arbitrary bool)

## COMMON PITFALLS

1. **Missing init/finalize** — `ibz_t`, quaternion types must be init'd before use, finalized in reverse order
2. **Montgomery form** — `fp_t` stored in Montgomery rep; use `fp_tomont()`/`fp_frommont()` at boundaries
3. **Radix mismatch** — scalar uses RADIX-64, vectorized uses RADIX-52; **cannot compare limbs directly** — convert to canonical form first (`fp_frommont` → byte representation)
4. **Variant-specific includes** — always include `<fp_constants.h>` from the correct precomp variant
5. **GMP linking** — always link `${GMP}` when using `ibz_*` / `ibq_*`
6. **Pointer dereference in macros** — use `&((*x)[i])` not `&(*x[i])`
7. **Zero divisor** — `ibz_t` division and `quat_alg_elem_t` denominator must never be 0
8. **FIPS202 state** — do not use shake state after `_finalize`
9. **Vectorized bugs** — lvl1 RADIX-52 vectorized field, EC, dlog, and HD paths cross module boundaries; see local `AGENTS.md` files before changing them
10. **id2iso edge case** — `scalars_minus = (0,0)` path in `id2iso.c:735` is known-buggy
11. **Vector lane order** — existing `_SET(...)` arguments map to physical channels `7..0`; document logical-to-physical mappings before coding new `8x1x1w` layouts
12. **Cubical/odd-Weil boundaries** — tests convert normalized scalar cubical inputs to RADIX-52 and convert vector outputs back to scalar before `ratio`/`weil_odd` checks; the optimized protocol reaches cubical ladders through the parallel dlog front-end

## ANTI-PATTERNS

- Branching on secret data (violates constant-time)
- Using `uint32_t` conditionals with values other than `0x00000000`/`0xFFFFFFFF`
- Comparing vectorized and scalar `fp_t` limb-by-limb
- Calling FIPS202 API after `_finalize`
- Linking without `${GMP}` when using big-integer operations
- Hard-coding field element widths — use `NWORDS_FIELD`

## REFERENCES

- [POKE Paper](https://eprint.iacr.org/2024/624)
- [INKE Paper](https://eprint.iacr.org/2025/1458)
- [SQISign Reference](https://github.com/SQISign/sqisign2d-west-ac24)
