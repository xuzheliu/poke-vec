# Finite-field implementations

The public build families remain `ref`, `asm`, and `opt`. The `opt` build
selects `r51p431` or `r52p431` for level 1 with `POKE_OPT_LVL1_BACKEND`,
and uses `r51p648` and `r51p863` for levels 3 and 5.

Each RADIX-51 backend contains three arithmetic files:

| File | Contents |
| --- | --- |
| `fp431.c`, `fp648.c`, or `fp863.c` | Base-field vector arithmetic |
| `fp2.c` | Extension-field vector arithmetic and scalar/vector boundary operations |
| `fpx.h` | Backend parameters, types, declarations, and inline arithmetic helpers |

Consumers include `fpx.h` from the selected backend. Ordinary vector operations
use their actual radix-independent names, such as `fpmul_mont_8x1w` and
`fp2_mul_4x2x1w`; there is no macro alias layer mapping them to `_51` symbols.
The lane-layout suffixes continue to distinguish different vector packings.

RADIX-51 conditional vector subtraction uses `fp_condsub_8x1w` with `P51`, `P51_X2`,
or `P51_X4` explicitly supplied by the caller. The parameter `subtrahend`
is the integer C being subtracted, encoded in carried radix-51 limbs. It
requires 0<C<R and carried a<R; one conditional subtraction gives a result
below C only when a<2C. RADIX-52 keeps production entries
`fp_condsubp_8x1w`, `fp_condsub2p_8x1w`, and `fp_condsub4p_8x1w` for
the corresponding fixed subtrahends. Biased subtraction uses
`mp_subadd8x1w` with `2p`, `4p`, or `8p`: limbwise bias-add and subtraction
share one signed carry pass. Inputs and constants must have carried limbs,
and the integer result must be in `[0, R)`. Output limbs are fully carried,
and either input may alias the output. RADIX-52 uses the same schedule and
completes every carry before IFMA. The exact-representative tests in
`test/biased-sub-test.h` cover all three biases and aliasing. Packed carry
propagation is shared through `mp_carry4x2w`. Modular add/sub compositions used only by GF tests and packed
normalization used only by EC diagnostics stay in those tests. Generic fp8
packing and unpacking used only by tests live in `test/fp8-layout.h`; levels 1
and 3 pack and extract Tate pairing results directly at their production call
site, preserving the backend-specific unpacking masks.
Fp4 packing and extraction are expanded at their arithmetic and test call sites;
there are no standalone fp4 pack/unpack interfaces.

Multiplication retains both integrated Montgomery kernels and raw products with
separate reduction. Signed reduction remains distinct from ordinary reduction.
Standalone base-field vector square kernels without production callers have
been removed, together with their dedicated tests and benchmarks. Squaring via
`fpmul_mont_8x1w(r, a, a)` remains covered by scalar comparisons. Fp2 vector
square kernels are used by the curve and HD layers and remain in `fp2.c`.
Unused standalone product-domain normalization has been removed.
Copy/forward reduction wrappers and raw-product
folding wrappers have been removed. The fp4 reduction benchmark performs its
own input copy on level 1, where `fp4_redc` modifies the product buffer.

Comparison-only Fp2 multiplication paths and their private product helpers are
grouped at the end of each `fp2.c`. Packed raw add and biased subtract callers use
`mp_add8x1w` and `mp_subadd8x1w(..., P51_X2)` directly. The two-lane Fp4 kernels split the
low and high halves between lanes during multiplication. RADIX-51 accumulates
IFMA high halves before doubling once at each column's consumption. The raw
product representation and signed reducer interface remain unchanged.

`fp2_mul_2x2x2w` and `fp2_sqr_2x2x2w` accept components below `4p` and
return fully carried components below `2p`, with zero padding and output/input
aliasing support. RADIX-51 inputs may retain the extra bit left by a partial
carry: each limb must be below `2^52`, the IFMA operand limit. RADIX-52 inputs
must be carried to 52-bit limbs. Squaring forms `(a0+a1)(a0-a1+4p)` and
`(2a0)*a1` with vector signed carries. For P863, `R/p > 27` is insufficient
to guarantee that REDC alone produces values below `2p`. Multiplication reduces
only its first input modulo `2p`, giving a numerator below `16p² < pR`.
Squaring performs one conditional subtraction of `2p` after REDC. P431/P648
have enough headroom without this correction.

The `8x1x1w` and `4x2x1w` Fp2 squares form the imaginary numerator
`(2a0)*a1` before Montgomery reduction. For input components below `8p`,
the real numerator `(a0+a1)*(a0-a1+8p)` is at most `144p²` and the
imaginary numerator is below `128p²`. P431 (both radices) and P648 therefore
return both components below `2p` without a conditional output subtraction.
P648 prepares both packed factors in one carry pass.

P863 exposes `sqr2p` and `sqr4p` square entries alongside the existing `8p`
entry. Their bias matches the input bound, and they use an uncorrected
integrated Montgomery core. The conditional correction counts per call are:

| P863 square input | 8x1x1w | 4x2x1w |
| --- | ---: | ---: |
| `<=2p` | 0 | 0 |
| `<=4p` | 2 | 1 |
| `<=8p` | 4 | 2 |

All return both components below `2p` and support exact input/output aliasing.
The old square's canonical base-field multiplications cost 6 and 3 conditional
subtractions respectively, independent of the actual input bound. The public
base-field `fpmul_mont_8x1w` keeps its existing canonical correction.

P863 `fp2_mul_8x1x1w` and `fp2_mul_4x2x1w` accept carried components
`a<Ap, b<Bp`, with `A,B<=12` and `AB<=24`, and return `<2p`. Signed real
reduction needs only one `pR` correction because `AB<R/p`. The imaginary
REDC result is `<3p` and gets one conditional `2p` subtraction. Their `mullazy`
entries omit this subtraction: callers maintaining the `<2p` invariant must
prove `AB<=12`. In particular `2x2`, `2x4`, and `2x6` need no correction;
`8x2`, `6x4`, and `12x2` use the general entry without input contraction.
These are public call-site contracts, not data-dependent dispatch.

P863 packed `fp2_mul2p_2x2x2w` accepts a first operand `<2p` and a second
operand `<4p`. It avoids the general packed multiply's input contraction.
Three of the four xTPL multiplies use it; the multiply of two sum/difference
terms retains the `<4p` entry. The raw packed carry allowance remains unchanged.

The curve-local `fpadd_4x2w` uses AVXSIKE's name and fused addition modulo `2p`.
Internal 3-isogeny stack reloads reuse carried coordinates below `2p` directly;
scalar/vector ABI boundaries retain their own normalization requirements.
The curve's reduced packed add/sub completes signed carry after adding back
`2p`: masking the high top limb too early can add a spurious Montgomery radix
`R` when the result is small. RADIX-52 additionally completes the high-half
carry in its packed Hadamard and biased add/sub before the next IFMA operation;
unlike RADIX-51, it has no spare operand bit for a partial carry.

`fp2_vec_normalize` propagates carries and performs two conditional subtractions
per component, canonicalizing carried values below `3p`. At EC xADD outputs,
carried components below `2p` are tested for equality to `0` or `p` directly
in packed form. Adjacent real/imaginary lane masks are combined per coordinate;
no reduction or unpacking is needed just to test for zero. Successful outputs
retain the `<2p` range accepted by subsequent arithmetic or conversion.
EC uses `fp_condsub_8x1w` directly with fixed subtractions of `4p`, `2p`, and `p`
for carried xDBLMUL outputs below `6p`. Conversion to scalar arithmetic uses `mp_51to64`
without prior reduction: its rescaling multiplication already returns canonical
scalar values (the lazy integer must fit the scalar field storage width).
Projective point normalization also involves inversion and is a separate operation.

`fp8_t` and `fp4_t` hold packed base-field vectors; `vfp2_t` holds separate
real and imaginary vectors. `fp_vec_t` and `fp2_vec_t` hold individual values
in the vector backend's limb layout. They are distinct from the scalar
`fp_t` and `fp2_t` types. Boundary helpers use the `fp2_vec_` prefix. Copying,
zero/one initialization and fp4 constant loading are written directly at their call sites; value
comparison used only by HD tests lives in `src/hd/test/fp2-vec-test.h`.
Explicit conversion names such as `mp_51to64` and `fp2_64to51` retain their
source and destination radix. These conversions also adjust the Montgomery
domain; changing a type name does not make the representations interchangeable.

`include/intrinsics.h` provides the AVX-512 instruction wrappers shared by all
four opt backends. The opt GF targets publish this include directory to their
consumers. Prime constants, radix parameters, and packing masks stay in backend
headers. The `ref` and `asm` families do not consume this vector header.

Each target links one vector backend for its security level. Backend selection
determines both the source files and the matching headers; linking multiple
implementations with identical symbols into one executable would require a
separate namespace design.

The RADIX-51 backends reuse the [scalar assembly kernels](asm/README.md).
Their range, aliasing, encoding, and Montgomery-domain contracts still apply.

Kernel names distinguish integer operations (`mp_add8x1w`,
`mp2_add_8x1x1w`, `mp2_subadd2p_8x1x1w`) from modular operations.
Fixed-bias packed forwarding entries and local shuffle helpers are expanded at
their call sites. RADIX-51 header carries, mixed add/sub, and packed product
combination use explicit fixed-limb sequences, retaining their original order.
P863 `sqr2p`/`sqr4p` entries spell out their setup and corrections directly.

P863 `fpmul_lazy_8x1w` accepts nonnegative products up to `144p²` and
returns `<7p` without canonical correction. `fpmul_mont_8x1w` calls that
shared core and conditionally subtracts `4p`, `2p`, then `p`, returning `<p`.
The lazy Fp entry is used by the range-specific Fp2 squares; the canonical
entry is used by the `2x4x1w` Fp2 multiply/square. Both have production callers.
This Fp lazy range differs from the Fp2 `mullazy` contract above.

RADIX-52 fixed-bias production entries `fp_subadd4p_8x1w` and
`fp_subadd8p_8x1w` retain their range semantics. The former duplicate
`fp8_add_raw_carry` name is removed; carried integer sums use `mp_add8x1w`.
`mp_addc8x1w` adds an explicit constant (the c is not carry-in), and
`mp_sub8x1w` discards the final borrow modulo R. Packed `mp_carry4x2w`
normalizes an existing accumulator; it does not add a second operand or
reduce modulo p. Plain limbwise adds can deliberately leave carry deferred.

RADIX-52 modular add/sub compositions and packed conditional p correction
used only by diagnostics now live in `test/fp52-arith.h`. The diagnostic
name `mp_condsubp_4x1w` counts four field elements; the underlying storage
still uses two physical lanes per element. Constant packed loads are
written at their actual call sites. The unused lane-by-lane scalar
canonicalization chain was removed: it was not a production optimization
for avoiding conversions to radix 64. The Montgomery boundary conversions
and production vector normalizers remain required.
