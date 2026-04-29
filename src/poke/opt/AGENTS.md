# src/poke/opt - Optimized POKE Protocol

## SCOPE

This directory owns the optimized `poke_lvl1` POKE protocol path and protocol-shaped vector regression tests. It uses RADIX-52/AVX-512 field helpers from `src/gf/opt/` and vector curve kernels from `src/ec/opt/`.

There is no optimized POKE lvl3/lvl5 protocol target yet.

## STRUCTURE

```text
src/poke/opt/
|-- pokex/         # Optimized POKE implementation and test fixtures
`-- poke_lvl1/     # CMake wiring and opt tests
```

## KEY FILES

| Task | File |
|------|------|
| Optimized POKE protocol | `pokex/poke.c` |
| Opt CMake wiring | `poke_lvl1/CMakeLists.txt` |
| Opt test registration | `poke_lvl1/test/CMakeLists.txt` |
| Protocol-shaped xMUL test | `pokex/test/xmul-4way-protocol-test.c` |
| VXADD/XADD comparison | `pokex/test/poke-vxadd-xadd-test.c` |
| Encrypt vector layout test | `pokex/test/poke-encrypt-vec-layout-test.c` |
| Encrypt tail mapping test | `pokex/test/poke-encrypt-vec-tail-test.c` |
| Biscalar tail test | `pokex/test/poke-encrypt-biscalar-tail-test.c` |
| Full encrypt differential | `pokex/test/poke-encrypt-full-diff.c` |
| Shared encrypt comparison helpers | `pokex/test/poke-encrypt-comparison.*`, `pokex/test/poke-encrypt-fixture.*` |

## BUILD NOTES

- `POKE_BUILD_TYPE=opt` wires this path for `poke_lvl1`.
- Opt tests add AVX-512 flags and include both scalar and vector EC/GF headers.
- `poke-test_poke_lvl1` and `poke-kem-test_poke_lvl1` reuse reference test sources but link the optimized POKE implementation.
- `poke-encrypt-profile_poke_lvl1` is a diagnostic executable built with `POKE_ENCRYPT_PROFILE=1`; it is not registered as a default ctest.

## REGRESSION TESTS

```bash
ctest -V -R "poke-test_poke_lvl1"
ctest -V -R "poke-kem-test_poke_lvl1"
ctest -V -R "xmul-4way-protocol.test_poke_lvl1"
ctest -V -R "poke-vxadd-xadd.test_poke_lvl1"
ctest -V -R "poke-encrypt-vec-layout.test_poke_lvl1"
ctest -V -R "poke-encrypt-vec-tail.test_poke_lvl1"
ctest -V -R "poke-encrypt-biscalar-tail.test_poke_lvl1"
ctest -V -R "poke-encrypt-full-diff.test_poke_lvl1"
ctest -V -R "poke-encrypt-comparison.test_poke_lvl1"
```

## PITFALLS

- `opt/pokex/poke.c` exports the same public POKE symbols as `ref/pokex/poke_1way.c`.
- Scalar-oracle comparisons must normalize RADIX-52 vector values before comparing against RADIX-64 scalar values.
- Keep EC-only vector tests in `src/ec/opt/poke_lvl1/test/`; keep protocol-shaped tests here.
- Before changing encrypt vectorization, run the tail, layout, and full-differential tests together.
