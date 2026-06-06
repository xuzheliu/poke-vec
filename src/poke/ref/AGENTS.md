# src/poke/ref - Reference POKE & INKE

**Updated:** 2026-06-06

## SCOPE

This directory owns the reference protocol implementations, public protocol headers, KEM wrappers, and reference tests for POKE and INKE.

Optimized lvl1 POKE protocol code is out of scope here and lives under `src/poke/opt/`.

## STRUCTURE

```text
src/poke/ref/
|-- pokex/         # Reference POKE implementation and POKE tests
|-- inkex/         # Reference INKE implementation and INKE tests
|-- include/       # poke.h, inke.h
`-- <variant>/     # Per-variant CMake wiring and tests
```

## WHERE TO LOOK

| Task | File |
|------|------|
| Reference POKE encryption/KEM | `pokex/poke.c` |
| Reference POKE tests | `pokex/test/` |
| Reference INKE protocol | `inkex/inke.c` |
| Reference INKE tests | `inkex/test/` |
| Public POKE API | `include/poke.h` |
| Public INKE API | `include/inke.h` |
| Per-variant CMake wiring | `<variant>/CMakeLists.txt` |

## BUILD NOTES

- `POKE_BUILD_TYPE=ref` builds reference POKE variants from this tree.
- `POKE_BUILD_TYPE=opt` can still use selected reference variants from this tree when they are listed in `POKE_ACTIVE_VARIANTS` and have no optimized protocol path.
- `POKE_REF_PROFILE=ON` defines `POKE_REF_PROFILE=1` for reference POKE variants and prints keygen/decrypt stage timing at process exit.
- Keep vector protocol fixtures and AVX-512-only tests under `src/poke/opt/`.
- The public POKE symbols collide with opt POKE symbols; do not link `ref/pokex/poke.c` and `opt/pokex/poke.c` into the same POKE target.

## TESTS

```bash
ctest -V -R "poke-test_poke"
ctest -V -R "poke-kem-test"
ctest -V -R "inke-test|inke-kem-test"
ctest -V -R "kem-test"
```

Most protocol test binaries accept a single integer argument as loop count and print timing for keygen/encrypt/decrypt or encaps/decaps.

## PITFALLS

- Do not include `poke.h` and `inke.h` in the same translation unit without wrappers or symbol renames.
- Serialized lengths come from generated precomp headers; never duplicate them in protocol code.
- Reference protocol code should use scalar EC/GF APIs unless a CMake target explicitly belongs to the opt path.
- Profiling output is diagnostic and not part of protocol behavior; keep it behind `POKE_REF_PROFILE`.
