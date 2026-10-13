# Alternative p863 public bases for validation

`gen_validation_params.py` creates reproducible public bases without SageMath.
It retains the p863 prime, the curve `y² = x³ + x`, and the torsion orders.
For a scalar `k` coprime to `p + 1`, it replaces every public basis
`(P, Q, P-Q)` by `([k]P, [k]Q, [k](P-Q))`.

Using the same scalar for all bases preserves relations between them. Scalar
multiplication commutes with endomorphisms, so the existing action matrices,
annihilator ideal, and distortion map remain applicable. These are new public
coordinates for testing the same parameter set; they are not independently
generated setups or a new security level.

Before writing output, the script checks curve membership, exact point orders,
and recovery of each original point using the inverse scalar. Its manifest
records the seed, scalar, modulus, and source/output SHA-256 hashes. It rejects
existing output directories and paths overlapping the source parameter directory.

Run from the repository root:

```sh
python3 tests/validation/test_validation_params.py
python3 tests/validation/gen_validation_params.py \
  --seed p863-reduction-1 --output /tmp/p863-validation-params
```

The generated coordinates differ from the original frozen KATs. Validate them
in a disposable source copy by generating fresh KATs with the reference backend,
then comparing the optimized backend against those vectors:

```sh
validation_root=$(mktemp -d /tmp/p863-public-bases.XXXXXX)
mkdir "$validation_root/source"
cp -a CMakeLists.txt .cmake include src scripts tests "$validation_root/source/"
python3 tests/validation/gen_validation_params.py \
  --seed p863-reduction-1 --output "$validation_root/params"
cp -a "$validation_root/params/." \
  "$validation_root/source/src/precomp/ref/poke_lvl5/"

cmake -S "$validation_root/source" -B "$validation_root/ref" \
  -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release \
  -DPOKE_BUILD_TYPE=ref -DPOKE_ACTIVE_VARIANTS=poke_lvl5 \
  -DCMAKE_C_FLAGS=-DKAT_CASES=16
cmake --build "$validation_root/ref" -j 8 \
  --target poke-pke-kat-generate_poke_lvl5
"$validation_root/ref/src/kat/poke-pke-kat-generate_poke_lvl5" \
  > "$validation_root/source/src/kat/vectors/poke_lvl5_pke_kat.h"

cmake -S "$validation_root/source" -B "$validation_root/opt" \
  -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release \
  -DPOKE_BUILD_TYPE=opt -DPOKE_ACTIVE_VARIANTS=poke_lvl5
cmake --build "$validation_root/opt" -j 8
ctest --test-dir "$validation_root/opt" --output-on-failure -j 4
"$validation_root/opt/src/poke/avx512/r51p863/test/poke-test_poke_lvl5" 100
"$validation_root/opt/src/poke/avx512/r51p863/test/poke-kem-test_poke_lvl5" 50
```

Use a fresh directory and a different `--seed` to exercise another public basis.
The optimized backend requires AVX-512IFMA, BMI2, and ADX hardware.
