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
or `P51_X4` explicitly supplied by the caller. The less frequently used `4p`
and `8p` biased subtractions are expanded at their Fp2 call sites, retaining
a temporary for output/input aliasing. Packed conditional addition is local
to `fp2.c`. Modular add/sub compositions used only by GF tests and packed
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
grouped at the end of each `fp2.c`. Single-call finishing/shuffle helpers are
expanded in their callers; packed raw add and biased subtract callers use
`mp8_add` and `fp8_sub_add2p` directly. Packed subtraction compensates a borrow
with one addition of `P51_X4`, replacing four additions of `P51` modulo the
radix capacity. Levels 3 and 5 unpack and repack only once for this correction.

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
