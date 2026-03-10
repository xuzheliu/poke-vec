Task: Add manual header guard for curve.h by defining CURVE_H before including it in poke-encrypt-vec-fixtures.h

- Implemented change: Replaced the pattern
  #ifndef CURVE_H
  #include <curve.h>
  #endif
with
  #define CURVE_H
  #include <curve.h>

- Observed: Build proceeded far but encountered duplicate type definitions across translation units due to curve.h lacking an internal header guard. The new approach relies on CURVE_H being set before any inclusion of curve.h in the TU to prevent redefinition, but since some test sources include curve.h directly as well, duplicates still occur in the absence of an internal guard in curve.h.

- Next steps: Consider reintroducing a more robust include guard strategy that ensures curve.h content is included at most once per translation unit without requiring changes to curve.h itself. Potential options include wrapping all curve.h dependencies behind a single include point or updating test files to include curve.h only through a single umbrella header that guards the include.

- Verification plan (QA):
  1) Confirm CURVE_H is defined before the include line in poke-encrypt-vec-fixtures.h. (Evidence: search log .sisyphus/evidence/task-8-guard.log)
  2) Build targets poke-encrypt-vec-layout.test_poke_lvl1, poke-encrypt-vec-tail.test_poke_lvl1, poke-encrypt-vec-diag.test_poke_lvl1 and ensure they build. If duplicates persist, adjust include strategy as described above.
