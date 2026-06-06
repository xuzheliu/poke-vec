# src/poke - Protocol Layer (POKE & INKE)

**Updated:** 2026-06-06

## OVERVIEW

Top-level cryptographic protocols. The reference POKE and INKE implementations live under `ref/`. The current optimized protocol implementation lives under `opt/` and only targets `poke_lvl1`; it uses lvl1 vector EC kernels, parallel odd-Weil dlog, and packed HD theta-chain helpers.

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

`POKE_BUILD_TYPE=ref` builds the selected reference protocol variants from `POKE_ACTIVE_VARIANTS`. `POKE_BUILD_TYPE=opt` wires optimized `poke_lvl1`; any explicitly enabled non-lvl1 variant falls back to the reference protocol implementation.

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
ref/poke.c / opt/poke.c / inke.c
  |-- id2iso/       (ideal -> isogeny, used in keygen)
  |-- hd/           (HD isogenies; opt POKE lvl1 uses hd_opt packed chain)
  |-- ec/ + poke_ecx/  (curve arithmetic, vector EC/dlog in opt lvl1; poke_ecx only for POKE)
  |-- klpt/         (ideal decomposition)
  |-- quaternion/   (quaternion algebra)
  `-- precomp/      (encoded_sizes.h, torsion_constants.h)
```

## TEST INDEX

```bash
ctest -V -R "poke-test_poke"                  # Reference/opt smoke tests by build type
ctest -V -R "inke-test|inke-kem-test"         # Reference INKE tests
ctest -V -R "kem-test"                        # KEM-style tests
ctest -V -R "xmul-4way-protocol|xdbmul-protocol-input|cubical-postmix-protocol-input"
ctest -V -R "poke-encrypt"                    # Opt lvl1 vector/protocol regressions
ctest -V -R "hd-generic-step|dlog-weil-parallel" # Opt dependencies used by POKE lvl1
```

## PITFALLS

- `pokex/` and `inkex/` have separate test sources; keep INKE tests named `inke-*`.
- Serialized sizes come from `src/precomp/ref/<variant>/include/encoded_sizes.h`; never hard-code byte lengths.
- `ref/pokex/poke.c` and `opt/pokex/poke.c` export the same public POKE symbols; build only one POKE implementation for a given target.
- Opt POKE lvl1 converts between scalar and RADIX-52 representations at protocol boundaries; do not compare raw limbs across those forms.
