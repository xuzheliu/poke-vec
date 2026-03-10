Task: Fix CURVE_H inclusion guard for poke-encrypt-vec-tail-test.c
- Added: #define CURVE_H before #include <curve.h> to prevent duplicate inclusion.
- Affected file: src/poke/ref/pokex/test/poke-encrypt-vec-tail-test.c
- Verification: re-run build/tests; see evidence logs for tail-guard and final build status.
