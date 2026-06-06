# src/precomp + scripts/ — Constant Generation

**Updated:** 2026-06-06

## OVERVIEW

SageMath scripts generate variant-specific C constants from `poke_parameters.txt`. Output is committed to `src/precomp/ref/<variant>/`. Regenerate with `make precomp` after modifying scripts or parameters.

Script-side rules live in `scripts/AGENTS.md`; this file documents generated
outputs and consumers.

## SCRIPTS (scripts/)

| Script | Generates | Consumer |
|--------|-----------|---------|
| `precompute_gf_constants.sage` | `gf_constants.{c,h}` | `gf/` |
| `precompute_torsion_constants.sage` | `torsion_constants.{c,h}` | `ec/`, `id2iso/` |
| `precompute_endomorphism_action.sage` | `endomorphism_action.{c,h}` | `id2iso/`, `hd/` |
| `precompute_klpt_constants.sage` | `klpt_constants.{c,h}` | `klpt/` |
| `precompute_quaternion_data.sage` | `quaternion_data.{c,h}` | `quaternion/` |
| `precompute_sizes.sage` | `encoded_sizes.h` | `poke/` |
| `ec_params.py` | `ec_params.h` | `ec/` |
| `parameters.py` | (helper) | All scripts |
| `cformat.py` | (helper) | All scripts |

## PRECOMP STRUCTURE

```
src/precomp/ref/<variant>/
├── poke_parameters.txt    # Source of truth for this variant
├── include/               # All generated .h files (8 headers)
│   ├── fp_constants.h     # NWORDS_FIELD, BITS, field-specific macros
│   ├── gf_constants.h
│   ├── torsion_constants.h
│   ├── endomorphism_action.h
│   ├── klpt_constants.h
│   ├── quaternion_data.h
│   ├── encoded_sizes.h
│   └── ec_params.h
└── *.c                    # Generated source files (large constant arrays)
```

## VARIANT DIFFERENCES

| Variant | `NWORDS_FIELD` | `NWORDS_ORDER` | `BITS` |
|---------|----------------|----------------|--------|
| `poke_lvl1` | 7 | 7 | 432 |
| `poke_lvl3` | 11 | 11 | 648 |
| `poke_lvl5` | 14 | 14 | 863 |
| `inke_lvl1` | 7 | 7 | 392 |
| `inke_lvl3` | 10 | 10 | 583 |
| `inke_lvl5` | 13 | 13 | 777 |

## ADD A NEW VARIANT

1. Create `src/precomp/ref/<new_variant>/poke_parameters.txt`
2. Add `<new_variant>` to `SVARIANT_S` in root `CMakeLists.txt`
3. Run `make precomp` — scripts read `poke_parameters.txt` and write all generated files
4. Verify with `python3 verify_constants.py`

## PITFALLS

- Generated files are in-tree; `make precomp` overwrites them — do not edit generated `.c`/`.h` manually
- `fp_constants.h` must be included from the **correct variant's** precomp dir; CMake wires `INC_PRECOMP_<VARIANT>` for this
- Array format in `.c` files has 16-bit, 32-bit, and 64-bit digit variants; determined by target platform in `target.cmake`
