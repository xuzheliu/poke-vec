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
use their actual radix-independent names, such as `fp8_montgomery_mul` and
`fp2_mul_4x2x1w`; there is no macro alias layer mapping them to `_51` symbols.
The lane-layout suffixes continue to distinguish different vector packings.

Conditional vector subtraction uses `fp8_cond_sub_const` with `P51`, `P51_X2`,
or `P51_X4` explicitly supplied by the caller. Biased subtraction uses
`fp8_sub_add_const` with `2p`, `4p`, or `8p`: limbwise bias-add and subtraction
share one signed carry pass. Inputs and constants must have carried limbs,
and the integer result must be in `[0, R)`. Output limbs are fully carried,
and either input may alias the output. RADIX-52 uses the same schedule and
completes every carry before IFMA. The exact-representative tests in
`test/biased-sub-test.h` cover all three biases and aliasing. Packed carry
propagation is shared through `fp4_carry_complete`. Modular add/sub compositions used only by GF tests and packed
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
`fp8_montgomery_mul(r, a, a)` remains covered by scalar comparisons. Fp2 vector
square kernels are used by the curve and HD layers and remain in `fp2.c`.
Unused standalone product-domain normalization has been removed.
Copy/forward reduction wrappers and raw-product
folding wrappers have been removed. The fp4 reduction benchmark performs its
own input copy on level 1, where `fp4_redc` modifies the product buffer.

Comparison-only Fp2 multiplication paths and their private product helpers are
grouped at the end of each `fp2.c`. Packed raw add and biased subtract callers use
`mp8_add` and `fp8_sub_add2p` directly. The two-lane Fp4 kernels split the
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
The curve-local `fpadd_4x2w` uses AVXSIKE's name and fused addition modulo `2p`.
Internal 3-isogeny stack reloads reuse carried coordinates below `2p` directly;
scalar/vector ABI boundaries retain their own normalization requirements.
The curve's reduced packed add/sub completes signed carry after adding back
`2p`: masking the high top limb too early can add a spurious Montgomery radix
`R` when the result is small. RADIX-52 additionally completes the high-half
carry in its packed Hadamard and biased add/sub before the next IFMA operation;
unlike RADIX-51, it has no spare operand bit for a partial carry.

`fp2_vec_normalize` propagates carries and performs two conditional subtractions
per component, canonicalizing carried values below `3p`. EC's
`fp51_normalize_boundary` instead compares already carried limbs and subtracts
up to 16 times (level 1) or 128 times (levels 3/5), with data-dependent stopping.
These contracts differ, so the two operations are not interchangeable. Projective
point normalization also involves inversion and is a separate operation.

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
