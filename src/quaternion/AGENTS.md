# src/quaternion — Quaternion Algebra & Lattice Reduction

**Updated:** 2026-06-06

## OVERVIEW

Maximal orders, left ideals, LLL lattice reduction, and linear algebra over quaternion algebras. **Variant-independent** — single `generic/` implementation, no per-variant duplication. Used by KLPT and id2iso.

## STRUCTURE

```
src/quaternion/ref/generic/
├── algebra.c      # Quaternion algebra element arithmetic
├── dim2.c         # 2-dimensional operations (heuristic subalgorithms)
├── dim4.c         # 4-dimensional operations
├── finit.c        # Initialization of algebra structures
├── ideal.c        # Ideal arithmetic (norm, product, equivalence)
├── integers.c     # Integer helpers
├── lattice.c      # Lattice basis, Gram matrix, gram-schmidt
├── lll.c          # LLL lattice reduction
├── matkermod.c    # Matrix kernel mod n
├── printer.c      # Debug printing
├── internal.h     # Internal types (not public)
└── include/       # quaternion.h  (public API)
```

## KEY TYPES

All require `*_init()` / `*_finalize()` in **reverse** order:
- `quat_alg_elem_t` — element in basis `(1, i, j, ij)` with `ibq_t denom`
- `quat_order_t` — maximal order
- `quat_left_ideal_t` — left ideal of an order

**Invariant:** `denom` on `quat_alg_elem_t` must never be 0.

## WHERE TO LOOK

| Task | File |
|------|------|
| Element mul/add/norm | `algebra.c` |
| Ideal norm, product | `ideal.c` |
| LLL reduction | `lll.c` |
| Lattice gram matrix | `lattice.c` |
| Algebra init | `finit.c` |
| Public API | `include/quaternion.h` |

## PITFALLS

- **`lattice.c:477`** — hard-coded right multiplication table for "standard" basis (WARNING comment); extending basis requires manual update
- **`dim2.c:576`** — heuristic subalgorithm that may fail; handles failure explicitly
- **`ideal.c:154`** — LLL must not backtrack (2-norm must increase); assertion guards this
- Elements always in basis `(1, i, j, ij)` with `i²=-1`; never assume different basis
- Sign of divisor in `ibz_t` division is ignored; result always non-negative

## ANTI-PATTERNS

- Using `quat_alg_elem_t` without `quat_alg_elem_init()` — undefined behavior
- Setting `denom = 0` on any `quat_alg_elem_t`
- Linking without `${GMP}` — all `ibz_*` / `ibq_*` require GMP
