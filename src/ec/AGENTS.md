# src/ec — Elliptic Curves & Isogenies

## OVERVIEW

Montgomery-model elliptic curve arithmetic, isogeny computation (xisog/xeval), biextension maps, and point basis generation. Two code layers: `ecx/` (shared, all variants) and `poke_ecx/` (POKE-protocol-specific extensions).

## STRUCTURE

```
src/ec/ref/
├── ecx/           # Shared: basis.c, biextension.c, curve.c, ec.c,
│                  #         isog_chains.c, kps.c, xeval.c, xisog.c
├── poke_ecx/      # POKE extensions: basis.c, curve.c, ec.c
├── include/       # biextension.h, curve.h, curve_extras.h, ec.h, isog.h
└── <variant>/     # CMakeLists.txt; poke_lvl1 adds AVX-512 flags + vec tests
    └── test/      # Per-variant tests
```

## WHERE TO LOOK

| Task | File |
|------|------|
| Point doubling/addition | `ecx/ec.c` |
| x-only isogeny (Montgomery) | `ecx/xisog.c`, `ecx/xeval.c` |
| Kernel-point set computation | `ecx/kps.c` |
| Isogeny chains | `ecx/isog_chains.c` |
| Basis (2-torsion/3-torsion) | `ecx/basis.c` |
| Biextension (pairing-like) | `ecx/biextension.c` |
| POKE curve ops (kbits clamp) | `poke_ecx/curve.c` |
| lvl1 vectorized curve ops | `poke_ecx/curve.c`, `include/curve.h` |
| POKE EC | `poke_ecx/ec.c`, `poke_ecx/basis.c` |
| Public headers | `include/ec.h`, `include/isog.h` |

## IMPORTANT NOTES

- **`poke_ecx/curve.c:235`** — `kbits` must be ≤ 448 at call site; clamp exists as safety only
- **biextension tests** — non-constant-time; `SECURITY NOTE` comment in test file; never production
- **poke_lvl1 only** — `vec-ec-test.c` and `ladder3pt-*` tests compare scalar vs AVX-512 paths
- **POKE vs INKE** — INKE variants link `ecx/` only; `poke_ecx/` is compiled into poke variants

## TESTS

```bash
ctest -V -R "biextension.test_<variant>"   # Biextension (non-CT, test only)
ctest -V -R "vec-ec.test_poke_lvl1"        # Vectorized vs scalar EC (poke_lvl1 only)
ctest -V -R "ladder3pt-deep.test_poke_lvl1"
ctest -V -R "ladder3pt-compare.test_poke_lvl1"
```

## PITFALLS

- `basis.c` x-coordinate selection rule: point `(0:0)` is always avoided — rely on `ecx/basis.c` convention, do not override
- Biextension is intentionally non-CT; never used in production code paths

## VECTORIZED IMPLEMENTATION (POKE LVL1 ONLY)

### Overview

The `poke_ecx/curve.c` provides AVX-512 vectorized implementations of elliptic curve operations for POKE Level 1. These functions use RADIX-52 finite field arithmetic and offer significant performance improvements over scalar implementations.

**Key Characteristics:**
- **Location**: `src/ec/ref/poke_ecx/curve.c`
- **Target**: POKE Level 1 (`poke_lvl1`) only
- **ISA**: AVX-512 (requires `-mavx512f -mavx512ifma`)
- **Data Types**: `ec_point_52t`, `fp2_52t` (RADIX-52), `vpoint_proj_t`, `vfp2_t` (AVX-512 vectors)

### Naming Convention

Vectorized functions use a `_NxMxPxQ` suffix indicating parallelism levels:
- `N` = number of curve operations in parallel
- `M` = number of Fp2 operations per curve op
- `P` = number of Fp operations per Fp2 op  
- `Q` = number of limbs/way (1 = scalar limb, 2 = vectorized limbs)

Examples:
- `_8x1x1x1w` = 8-way parallel (8 curve ops, 1 Fp2 per op, 1 Fp per Fp2, 1 limb)
- `_4x1x1x2w` = 4-way parallel using 2-lane SIMD per field element
- `_2x4x1x1w` = 2-way parallel, 4 Fp2 ops per curve

### Vectorized vs Scalar Function Mapping

| Vectorized Function (curve.c) | Scalar Equivalent (ec.c) | Description |
|------------------------------|-------------------------|-------------|
| `ladder3pt_2x4x1x1w` | `ec_ladder3pt` | 3-point ladder for scalar mult: R = P + m*Q |
| `xDBLMUL_8x1x1x1w` | `xDBLMUL` | Double scalar multiplication: S = k*P + l*Q |
| `vec_biscalar_8x1w` | `xDBLMUL` | Wrapper for 8-way double scalar mult |
| `xMUL_4x1x1x2w` | `xMUL` / `xMULv2` | Single scalar multiplication: Q = k*P |
| `xDBL_8x1x1x1w` | `xDBL` / `xDBL_A24` | Point doubling |
| `xADD_8x1x1x1w` | `xADD` | Point addition (differential) |
| `xADD_2x4x1x1w` | `xADD` | 2-way parallel point addition |
| `xDBLADD_4x1x1x2w` | `xDBLADD` | Combined double-and-add |
| `xDBLADD_2x4x1x1w` | `xDBLADD` | 2-way parallel double-and-add |
| `get_3_isog_1x2x2x2w` | `get_3_isog` | 3-isogeny coefficient computation |
| `eval_3_isog_8x1x1x1w` | `eval_3_isog` | 3-isogeny point evaluation |
| `xTPL_1x2x2x2w` | `xTPL` | Point tripling |
| `vec_3isog` | `ec_eval_three` | Full 3-isogeny chain evaluation |

### Core Vectorized Operations

#### Scalar Multiplication (3-point ladder)
```c
// Scalar version (ec.c)
void ec_ladder3pt(ec_point_t *R, digit_t *const m, 
                  ec_point_t const *P, ec_point_t const *Q, 
                  ec_point_t const *PQ, ec_curve_t const *A);

// Vectorized version (curve.c) - 2x4x1x1w
void ladder3pt_2x4x1x1w(ec_point_52t *R, ec_point_52t *_R,
                        const ec_point_52t *P, const ec_point_52t *Q, 
                        const ec_point_52t *PQ,
                        const ec_point_52t *_P, const ec_point_52t *_Q,
                        const ec_point_52t *_PQ,
                        fp2_52t *A, fp2_52t *_A,
                        const digit_t *m, size_t mbitlen);
```
- Computes 2 independent ladder3pt operations in parallel
- Uses HEY20 algorithm for efficient xDBLADD implementation

#### Double Scalar Multiplication
```c
// Scalar version (ec.c)
void xDBLMUL(ec_point_t *S, ec_point_t const *P, digit_t const *k,
             ec_point_t const *Q, digit_t const *l,
             ec_point_t const *PQ, const ec_curve_t *curve);

// Vectorized version (curve.c) - 8x1x1x1w
void xDBLMUL_8x1x1x1w(vpoint_proj_t *S, const vpoint_proj_t *P, 
                      const uint64_t *k, const vpoint_proj_t *Q, 
                      const uint64_t *l, const vpoint_proj_t *PQ,
                      const vfp2_t *A24plus, const vfp2_t *C24);
```
- Computes 8 independent double scalar multiplications in parallel
- Uses Algorithm 8.8 from the reference implementation
- Input scalars are arrays of 8 values (stride = NWORDS_ORDER = 7)

### Data Layout for Vectorized Operations

#### 8x1x1x1w Layout
Each ZMM register (512-bit) holds 8 lanes of 64-bit values:
```
ZMM lane layout: [lane7 | lane6 | lane5 | lane4 | lane3 | lane2 | lane1 | lane0]
                 63..56  55..48  47..40  39..32  31..24  23..16  15..8   7..0
```

#### 4x1x1x2w Layout  
Each "slot" occupies 2 lanes for RADIX-52 arithmetic:
```
slot0 -> lanes 0,1    slot1 -> lanes 2,3    slot2 -> lanes 4,5    slot3 -> lanes 6,7
MASK_SLOT02 = 0x33 (00110011b)
MASK_SLOT13 = 0xCC (11001100b)
```

### Testing Vectorized Implementations

Tests compare vectorized results against scalar implementations:

```bash
# Comprehensive vectorized EC tests (poke_lvl1 only)
ctest -V -R "vec-ec.test_poke_lvl1"

# Ladder3pt deep comparison tests
ctest -V -R "ladder3pt-deep.test_poke_lvl1"

# Ladder3pt comparison tests  
ctest -V -R "ladder3pt-compare.test_poke_lvl1"

# Biscalar multiplication tests
ctest -V -R "biscalar-8x.test_poke_lvl1"
```

**Important Testing Note**: 
- Vectorized implementation uses RADIX-52 representation
- Scalar implementation uses RADIX-64 representation
- **Do NOT compare limbs directly** - convert to canonical form first using `fp_frommont` or compare final results after normalization

### Helper Functions

| Helper | Purpose |
|--------|---------|
| `vpoint4_pack/unpack` | Pack/unpack 4 points to/from vector registers |
| `vpoint4_cswap_mask` | Conditional swap of vectorized points using AVX-512 mask |
| `vfp2_4_broadcast_scalar` | Broadcast scalar fp2 to all vector lanes |
| `get_channel_8x1w` | Extract single lane from 8-way vector |
| `_SET` macro | Pack 8 uint64_t values into ZMM register |

### Known Issues & Limitations

1. **Vectorized RADIX-52 pitfalls**: lvl1 `fp2_sqr`/`fp2_mul` vector paths live in `src/gf/ref/poke_lvl1/`; read `ladder3pt-debug-summary.md` before changing them
2. **poke_lvl1 only**: Vectorized code is only compiled for Level 1 parameters
3. **Alignment**: Some operations require specific memory alignment for optimal performance
4. **Consistency**: When comparing vectorized vs scalar, always normalize results first
