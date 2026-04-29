# src/poke - Protocol Layer (POKE & INKE)

## OVERVIEW

Top-level cryptographic protocols. The reference POKE and INKE implementations live under `ref/`. The current optimized protocol implementation lives under `opt/` and only targets `poke_lvl1`.

Use the local AGENTS files for implementation-specific guidance:

- `src/poke/ref/AGENTS.md` - reference POKE/INKE protocol code, KEM wrappers, ref tests
- `src/poke/opt/AGENTS.md` - optimized lvl1 POKE protocol path and vector regression tests

## STRUCTURE

```text
src/poke/
|-- ref/
|   |-- pokex/         # Reference POKE implementation and tests
|   |-- inkex/         # Reference INKE implementation and tests
|   |-- include/       # poke.h, inke.h
|   `-- <variant>/     # Ref CMake wiring and per-variant tests
`-- opt/
    |-- pokex/         # Optimized lvl1 POKE implementation and test fixtures
    `-- poke_lvl1/     # Opt CMake wiring and protocol-shaped vector tests
```

`POKE_BUILD_TYPE=ref` builds the reference protocol variants. `POKE_BUILD_TYPE=opt` wires optimized `poke_lvl1` plus reference INKE variants; it does not provide optimized POKE lvl3/lvl5 protocol targets.

## KEY API

The public headers expose generic function names specialized by the included header and types:

```c
int keygen(poke_sk_t *sk, poke_pk_t *pk);
int encrypt(poke_ct_t *ct, const poke_pk_t *pk,
            const unsigned char *m, size_t m_len,
            const unsigned char *seed, size_t seed_len);
int decrypt(unsigned char *m, size_t *m_len, const poke_ct_t *ct,
            const poke_sk_t *sk);
int encaps(unsigned char *key, poke_ct_t *ct, const poke_pk_t *pk);
int decaps(unsigned char *key, poke_ct_t *ct, const poke_pk_t *pk,
           const poke_sk_t *sk, unsigned char *dummy_m);
```

Do not include `poke.h` and `inke.h` in the same translation unit unless wrappers or symbol renames are added; the function names intentionally collide.

## DEPENDENCY CHAIN

```text
poke_1way.c / opt/poke.c / inke.c
  |-- id2iso/       (ideal -> isogeny, used in keygen)
  |-- hd/           (HD isogenies)
  |-- ec/ + poke_ecx/  (curve arithmetic; poke_ecx only for POKE)
  |-- klpt/         (ideal decomposition)
  |-- quaternion/   (quaternion algebra)
  `-- precomp/      (encoded_sizes.h, torsion_constants.h)
```

## TEST INDEX

```bash
ctest -V -R "poke-test_poke"                  # Reference/opt smoke tests by build type
ctest -V -R "inke-test|inke-kem-test"         # Reference INKE tests
ctest -V -R "kem-test"                        # KEM-style tests
ctest -V -R "xmul-4way-protocol|poke-encrypt" # Opt lvl1 vector/protocol regressions
```

## PITFALLS

- `pokex/` and `inkex/` have separate test sources; keep INKE tests named `inke-*`.
- Serialized sizes come from `src/precomp/ref/<variant>/include/encoded_sizes.h`; never hard-code byte lengths.
- `ref/pokex/poke_1way.c` and `opt/pokex/poke.c` export the same public POKE symbols; build only one POKE implementation for a given target.
