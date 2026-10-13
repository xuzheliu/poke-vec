# p863 HD correctness tests

`hd-correctness.test_poke_lvl5` includes scalar/vector comparisons for the HD
kernels and the following range tests in `boundary-test.c`:

- 32,768 eight-way and 16,384 four-way Fp2 squares with components below `8p`,
  checked against independent GMP Montgomery arithmetic. Cases include an edge
  grid around multiples of `p`, deterministic random inputs, output limb/range
  checks, agreement between layouts, and in-place calls.
- 16,384 Fp2 multiplications covering `6p × 2p` inputs and `8p` inputs multiplied
  by every row of the ten splitting matrices, with GMP and alias checks.
- 32,768 `4p × 4p` inputs for each M8/M4 implementation (including the alternate
  REDC schedules), checking normalized limbs, natural main-kernel bounds (`re <2p`, `im <3p`),
  the comparison kernels' `2p` bounds, GMP values, and both output aliases. The first case is `4p-5` in all four
  components; an exhaustive 11-value edge grid and random inputs near `4p` follow.
- 64 batches of equivalent inputs lifted by multiples of `p`, exercising
  GenericEval, theta doubling, 2x/4x/8x layouts, and batch sizes 1 through 17.
- Direct squaring of lazy ProductToTheta-style sums, compared with reduced
  representatives.

The wide-square oracle checks natural output bounds (`re <7p`, `im <6p`),
GMP values, carried limbs, and exact aliasing. The bound is derived more tightly
in the GF contract as `1+144/(R/p)` and `1+128/(R/p)` respectively. It does not
authorize general Fp2 multiplication of two arbitrary inputs below `8p`.

A separate consumer regression exercises 1,024 batches of S8 -> M2,
M4x4 -> M4, S4 -> M6, and S4 -> S4. It requires intermediates above `2p`,
compares with explicitly contracted representatives, and verifies that every
consumer result is carried and below `2p`. Existing complete theta, gluing,
chain, scalar-oracle, and protocol tests retain their final range checks.

```sh
ctest --test-dir build-opt --output-on-failure \
  -R '^(hd-correctness|hd-sqisign-schedule)\.test_poke_lvl5$'
```

See [the public-basis validation workflow](../../../../../tests/validation/README.md)
for generating new protocol inputs and reference KATs.

The actual chain also has inline `#ifndef NDEBUG` checks in `chain.c`:

- Exact order 8 of the four initial elliptic projections and independent
  nonzero order-2 images on each factor.
- The gluing squared-theta frame and its four nonzero projective factors.
- Compatibility of each nonterminal kernel with the computed inverse frame
  (SQIsign Algorithm 8.31, including the cached-inverse path).
- No splitting immediately after gluing or a nonterminal generic step.
  Failures print the step, chain length, and splitting mask.
- Exhaustion of the strategy, exactly one terminal splitting index, the
  product relation `a*d=b*c`, and nonsingular output Montgomery curves.

These checks apply at the chain call sites, where the kernel and phase
requirements are known. The low-level arithmetic tests also accept arbitrary
field tuples, which need not satisfy geometric kernel conditions. Diagnostic
copies are reduced before equality/zero tests; lazy production values are kept.

On Unix platforms with linker `--wrap` support, the Debug correctness runner
also replaces the affine DBLW seeds by order-two points, injects a broken
inverse frame, and supplies an early product codomain. Each child must abort at the corresponding assertion, rather
than merely failing the final output check. Fault injection is confined to the
test executable.

```sh
cmake -S . -B build-p863-debug -DCMAKE_C_COMPILER=clang \
  -DCMAKE_BUILD_TYPE=Debug '-DCMAKE_C_FLAGS_DEBUG=-O1 -g' \
  -DPOKE_BUILD_TYPE=opt -DPOKE_ACTIVE_VARIANTS=poke_lvl5
cmake --build build-p863-debug -j 8
ctest --test-dir build-p863-debug --output-on-failure
```

The checks follow [SQIsign specification 2.0.1](https://sqisign.org/spec/sqisign-20250707.pdf),
with coordinate conventions checked against the scalar implementation. In
particular, the literal second equality in Algorithm 8.38, line 22, rejects the
existing valid chain fixtures: it equates the second kernel's x/y coordinates
after applying the inverse frame. It is not installed as an assertion. The
unambiguous gluing frame/factor checks and Algorithm 8.31 checks are installed.

A deterministic KeyGen failure was found at case 1669 of the Debug sweep.
The double-scalar multiplication produced an Fp2 imaginary component above `2p`,
violating the following subtraction's range contract and corrupting the kernel
before the first isogeny. The consuming arithmetic boundary must restore the required range before
its biased subtraction; this regression exercises that requirement with all
HD assertions enabled. The test DRBG reproducer is registered in CTest as
`poke-keygen-range.test_poke_lvl5`:

```sh
cmake --build build-p863-debug --target poke-keygen-debug-repro_poke_lvl5
build-p863-debug/src/poke/avx512/r51p863/test/poke-keygen-debug-repro_poke_lvl5 1669
```

The expected result is `keygen=1`. Case `0` is a passing control.
The earlier unrecorded random failure cannot be identified with this case solely
from its common error message.

The product-curve regression checks zero and random inputs, every equivalent
representative lifted by 0 through `3p`, and exact in-place output. It checks
carried limbs and the strict `<2p` output bound before scalar normalization,
then compares the original signed A/C coordinates with scalar formulas. This
covers the exact `8p` intermediate from negating a zero fourth-power sum.

Gluing regressions check carried raw images below `8p`, then pass them directly
to in-place generic evaluation and compare with evaluation of contracted copies.
Scalar gluing oracles still check both ordinary and special images. Splitting
index checks include equivalent representatives lifted by `p`.

Final product-point writeback also checks every `P + k*p` representative for
`k = 0..7` against a `<2p` frame, both exact input aliases, carried limbs,
strict `<2p` outputs, and the scalar point-conversion oracle.
