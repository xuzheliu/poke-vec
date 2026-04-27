# src/poke — Protocol Layer (POKE & INKE)

## OVERVIEW

Top-level cryptographic protocols. `pokex/` implements POKE (KeyGen + Encrypt + Decrypt + KEM). `inkex/` implements INKE (same API shape, different intermediate-curve approach). Both share test infrastructure.

## STRUCTURE

```
src/poke/ref/
├── pokex/         # poke.c (keygen/enc/dec), poke_1way.c (KEM wrapper)
│   └── test/      # poke-test.c, poke-kem-test.c
├── inkex/         # inke.c (keygen/enc/dec)
│   └── test/      # poke-test.c (reused), poke-kem-test.c
├── include/       # poke.h, inke.h  (public API)
└── <variant>/     # CMakeLists.txt only
    └── test/      # poke-test_<variant>, poke-kem-test_<variant>
```

## KEY API (poke.h / inke.h)

```c
// POKE
int poke_keygen(poke_pk_t *pk, poke_sk_t *sk);
int poke_encrypt(poke_ct_t *ct, const poke_pk_t *pk, const uint8_t *msg);
int poke_decrypt(uint8_t *msg, const poke_ct_t *ct, const poke_sk_t *sk);

// KEM (poke_1way.c)
int poke_kem_keygen(poke_kem_pk_t *pk, poke_kem_sk_t *sk);
int poke_kem_encaps(poke_kem_ct_t *ct, uint8_t *ss, const poke_kem_pk_t *pk);
int poke_kem_decaps(uint8_t *ss, const poke_kem_ct_t *ct, const poke_kem_sk_t *sk);
```

## DIFFERENCE: POKE vs INKE

| | POKE | INKE |
|--|------|------|
| Keygen cost | Higher | Higher |
| Encrypt cost | Moderate | Lower |
| Decrypt cost | Moderate | Lower |
| EC layer | `poke_ecx/` + `ecx/` | `ecx/` only |
| Key type | Point-based | Intermediate-curve-based |

## TESTS

```bash
# All protocol variants
ctest -V -R "poke-test*"
ctest -V -R "inke*"

# KEM specifically
ctest -V -R "kem-test"

# Run directly with iteration count:
./build/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 100
```

**Test binary accepts:** single integer argument = loop count. Prints keygen/encrypt/decrypt timing in nsec.

## DEPENDENCY CHAIN

```
poke.c / inke.c
  ├── id2iso/       (ideal → isogeny, used in keygen)
  ├── hd/           (HD isogenies)
  ├── ec/ + poke_ecx/  (curve arithmetic)
  ├── klpt/         (ideal decomposition)
  ├── quaternion/   (quaternion algebra)
  └── precomp/      (encoded_sizes.h, torsion_constants.h)
```

## PITFALLS

- `pokex/` and `inkex/` share test source (`poke-test.c` is symlinked/copied for INKE); always check which variant's test CMakeLists.txt you're editing
- Serialized sizes come from `precomp/<variant>/include/encoded_sizes.h`; never hard-code byte lengths
- Vectorized encryption path is lvl1-only and uses the RADIX-52 field code in `src/gf/ref/poke_lvl1/`; check `src/ec/ref/poke_lvl1/test/ladder3pt-debug-summary.md` before changing it
