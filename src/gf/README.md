# Finite-field implementations

The public build families remain `ref`, `asm`, and `opt`. The `opt` build
selects `r51p431` or `r52p431` for level 1 with `POKE_OPT_LVL1_BACKEND`,
and uses `r51p648` and `r51p863` for levels 3 and 5.

Vector backends and their tests live under `avx512/`. Each RADIX-51 backend
contains three arithmetic files:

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
`avx512/test/biased-sub-test.h` cover all three biases and aliasing. Packed carry
propagation is shared through `mp_carry4x2w`. Modular add/sub compositions used only by GF tests and packed
normalization used only by EC diagnostics stay in those tests. Generic fp8
packing and unpacking used only by tests live in `avx512/test/fp8-layout.h`; levels 1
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

`fp2_mul_2x2x2w` and `fp2_sqr_2x2x2w` support zero padding and
output/input aliasing. P431/P648 RADIX-51 accept components below `12p`
for both operations. P431 RADIX-52 accepts components below `12p` for
multiplication and below `4p` for squaring. P863 multiplication uses the
product bounds below, and its square accepts components below `4p`.
RADIX-51 inputs may retain
an extra bit after partial carry: each limb must be below `2^52`, the IFMA
operand limit. RADIX-52 inputs must be carried to 52-bit limbs. Outputs are
fully carried. Squaring forms `(a0+a1)(a0-a1+kp)` and `(2a0)*a1` before REDC,
with `k=12` for P431/P648 RADIX-51 and `k=4` for the other two backends.
P431/P648 return both components below `2p`. P863 preserves the natural wider
output described below; packed multiplication does not contract its first input.

P863 uses `R=2^867` and `rho=R/p=27.6142555167`. For a nonnegative product
integer `T`, Montgomery reduction returns `(T+m*p)/R`, with `0<=m<R`, hence
`REDC(T)<T/R+p`. Signed real products first receive `pR` when negative;
this requires the negative magnitude to be at most `pR`. This product-domain
correction preserves a nonnegative result and remains part of signed REDC.
All returned integers must fit below `R`; IFMA operand width and signed
column accumulation bounds are separate requirements.

The P863 main `8x1x1w`, `4x2x1w`, `2x4x1w`, and `2x2x2w` multiplication/square
kernels do no conditional input or output subtraction. Their natural output
bounds, in multiples of `p`, are:

| Kernel and input components | Real output | Imaginary output |
| --- | ---: | ---: |
| `8x1x1w` / `4x2x1w` multiplication, `a<Ap,b<Bp` | `<2` | `<1+2AB/rho` |
| `sqr2p`, inputs `<=2p` | `<1+9/rho` | `<1+8/rho` |
| `sqr4p`, inputs `<=4p` | `<1+36/rho` | `<1+32/rho` |
| generic square, inputs `<=8p` | `<1+144/rho` | `<1+128/rho` |
| `2x2x2w` multiplication, `a<Ap,b<Bp` | `<2` | `<1+2AB/rho` |
| `2x2x2w` square, inputs `<4p` | `<1+36/rho` | `<1+32/rho` |
| `2x4x1w` multiplication, `a<Ap,b<Bp` | `<3+AB/rho` | `<2+2AB/rho` |
| `2x4x1w` square, inputs `<4p` | `<3+16/rho` | `<2+32/rho` |

Main multiplication accepts carried components with `A,B<=12` and `AB<=24`.
The `2x2x2w` layout also accepts partial carries with limbs below `2^52`.
For `8x1x1w`, `4x2x1w`, and `2x2x2w`, the real signed numerator has magnitude
below `AB*p^2<pR`; the imaginary
numerator is below `2AB*p^2`. Thus the largest imaginary output is below
`2.739p`. With separate input component bounds `(Ar,Ai)p` and `(Br,Bi)p`,
the real output is below `2p` when `max(Ar*Br,Ai*Bi)<rho`, and the imaginary
output is below `2p` when `Ar*Bi+Ai*Br<rho`. The Karatsuba `8x1x1w` layout
also requires each input's real-plus-imaginary sum below `R`. In particular,
`2x4`, `2x6`, and `3x4` multiplication naturally returns below `2p`.
The P863 `_2rdc` and `_1rdc` comparison multipliers retain carried inputs
below `4p` and use the same natural `re<2p`, `im<(1+32/rho)p<3p`
outputs, with no final conditional subtraction. Their benchmark rows keep
the original operation names and timing loops.
The former `mullazy` and packed `mul2p` entries share the default arithmetic
and have been removed; callers state their concrete input bounds.

The square bias is `Kp` for the entry accepting components up to `Kp`.
For `a,b<=Kp`, `(a+b)*(a-b+Kp)<=9*K^2*p^2/4` and `2ab<=2*K^2*p^2`.
Consequently S2 returns below `2p`; S4 returns real below `2.304p` and imaginary
below `2.159p`; S8 returns real below `6.215p` and imaginary below `5.636p`.
Exact input/output aliasing is supported throughout.

Callers propagate these bounds until the next operation requires a contraction.
For example, S8 followed by multiplication by components below `2p` has an
imaginary numerator below `2*(6.214698+5.635288)*p^2<pR`, so both outputs return
below `2p` without an intervening conditional subtraction. Two S4 operations
also return below `2p` naturally: after the first, the second real numerator
is at most `(2.303675+2)^2*p^2<pR`. Fixed-bias subtraction, Hadamard transforms,
zero tests, and scalar/vector boundaries retain their own input contracts.
`fp_condsub_8x1w` and packed `fp_condsub_4x2w` perform explicit caller-selected
subtractions where needed. The packed entry first completes partial carries.

P431 RADIX-51 and P648 have `R/p` approximately `324005749.63887835` and
`38309.53313509727`. Their main `8x1x1w`, `4x2x1w`, and `2x2x2w` squares
use a `12p` bias and accept components below `12p`. For inputs below `Ap`,
where `6<=A<=12`, the real numerator is below `(A+6)^2*p^2` and the
imaginary numerator is below `2A^2*p^2`. With inputs below `8p`, the real
outputs are therefore below `(1+196/rho)p`: `1.000000605p` and
`1.005116221p`, respectively. At the full `12p` input bound, they are below
`(1+324/rho)p`: `1.000001p` and `1.008457425p`.
Their current multiplication/square kernels
already avoid the P863 output contractions removed here. P431's main M8/M4
signed core retains its unconditional `pR` bias and final conditional subtraction
of `p`, preserving its existing output contract below `2p`.

Vector Fp2 addition/subtraction uses integer `mp2_add_8x1x1w`,
`mp2_subadd2p_8x1x1w`, and `mp2_subadd4p_8x1x1w`. Packed `4x2x1w` and
`2x4x1w` formulas use `mp_add8x1w` and `mp_subadd8x1w` with their chosen
bias directly. The former modular `fp2_add_*`/`fp2_sub_*` entries are removed.
Callers maintain `0<=a-b+kp<R` and select a contraction only where the next
operation requires it. Fixed-bias packed differences complete signed carry;
masking the high top limb too early can add a spurious Montgomery radix `R`
when the result is small. RADIX-52 additionally completes the high-half
carry in its packed Hadamard and biased add/sub before the next IFMA operation;
unlike RADIX-51, it has no spare operand bit for a partial carry.

`fp2_vec_normalize` propagates carries and performs two conditional subtractions
per component, canonicalizing carried values below `3p`. At EC xADD outputs,
carried components below `2p` are tested for equality to `0` or `p` directly
in packed form. Adjacent real/imaginary lane masks are combined per coordinate;
no reduction or unpacking is needed just to test for zero. Successful outputs
retain the `<2p` range accepted by subsequent arithmetic or conversion.
EC uses `fp_condsub_8x1w` directly with caller-selected fixed subtractions.
Each P863 xDBLMUL iteration routes states below `2p`, so its selected output
needs only one subtraction of `p` for canonicalization. Conversion to scalar arithmetic uses `mp_51to64`
without prior reduction: its rescaling multiplication already returns canonical
scalar values (the lazy integer must fit the scalar field storage width).
Projective point normalization also involves inversion and is a separate operation.

`fp8_t` and `fp4_t` hold packed base-field vectors; `vfp2_t` holds separate
real and imaginary vectors. `fp_vec_t` and `fp2_vec_t` hold individual values
in the vector backend's limb layout. They are distinct from the scalar
`fp_t` and `fp2_t` types. Boundary helpers use the `fp2_vec_` prefix. Copying,
zero/one initialization and fp4 constant loading are written directly at their call sites; value
comparison used only by HD tests lives in `src/hd/avx512/test/fp2-vec-test.h`.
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
P863 `sqr2p`/`sqr4p` entries spell out their bias and factor setup directly.

P863 `fpmul_mont_8x1w` accepts nonnegative products up to `144p²` and
returns `<7p` without conditional subtraction. Products below `pR`, including
those of two operands below `2p`, return `<2p` directly. The `2x4x1w` Fp2
multiply requires carried components `a<Ap,b<Bp`, `A,B<=12`, `AB<=24`; its
square accepts components below `4p`. Component products are therefore below
`pR` and reduce below `2p` naturally before mixed add/sub. The finish returns
`re=REDC(ac)-REDC(bd)+2p` and `im=REDC(ad)+REDC(bc)`, both below `4p`,
without a conditional subtraction. Outputs are fully carried and inactive
lanes are zero, including when inputs contain nonzero inactive lanes.
P431/P648 and RADIX-52 use the same finish with components below `12p` for
multiply and square: their component products remain below `pR`.
The RADIX-52 packed `2x2x2w` multiply also accepts carried components below
`12p` and naturally returns below `2p`; its square retains inputs below `4p`.
RADIX-52 `8x1x1w` and `4x2x1w` squares accept real components below `12p`
and imaginary components below `8p`. Their `8p` bias gives real numerator
`(re+4p)^2-(im-4p)^2<256p^2` and imaginary numerator `<192p^2`;
both are below `pR` and return below `2p`. Factor carries keep every IFMA
operand limb below `2^52`.
The curve conversion forming `A/3` proves its product below `pR` at the call
site. Base-field benchmarks call this uncorrected production entry, as on
P431/P648; their dependent multiplication/square chains keep operands below `2p`.

RADIX-52 fixed-bias production entries `fp_subadd4p_8x1w` and
`fp_subadd8p_8x1w` retain their range semantics. The former duplicate
`fp8_add_raw_carry` name is removed; carried integer sums use `mp_add8x1w`.
`mp_addc8x1w` adds an explicit constant (the c is not carry-in), and
`mp_sub8x1w` discards the final borrow modulo R. Packed `mp_carry4x2w`
normalizes an existing accumulator; it does not add a second operand or
reduce modulo p. Plain limbwise adds can deliberately leave carry deferred.

RADIX-52 modular add/sub compositions and packed conditional p correction
used only by diagnostics now live in `avx512/test/fp52-arith.h`. The diagnostic
name `mp_condsubp_4x1w` counts four field elements; the underlying storage
still uses two physical lanes per element. Constant packed loads are
written at their actual call sites. The unused lane-by-lane scalar
canonicalization chain was removed: it was not a production optimization
for avoiding conversions to radix 64. The Montgomery boundary conversions
and production vector normalizers remain required.
