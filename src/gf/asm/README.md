# Scalar x64 field backend

This backend implements Fp add/subtract/negate/halve/multiply/square,
Montgomery conversion, fused Fp2 multiplication and dedicated Fp2 squaring
in scalar BMI2/ADX assembly. It uses the SysV AMD64 ABI on Linux. It does
not require AVX-512.
Fp2 componentwise operations, inversion, square roots and encoding reuse
the reference C orchestration over these kernels. The ASM build selects a
generated fixed exponent chain for the shared `(p-3)/4` exponentiation.
EC, HD and protocol code are the same C sources as the reference build.

`POKE_MATCHED_BASELINE=ON` selects `poke_modified.c` at every level; leaving
it off selects `poke.c`. Use the same setting in a scalar C control build.
Each build links exactly one GF backend per variant. No runtime dispatch
or whole-protocol assembly copy is involved.

The current radix-51 vector backends also compile these same per-level
`fp.S`, `fp2.S`, `constants.c` and `fp_exp.c` sources for their scalar field calls.
Scalar calculation blocks use `fp_t`/`fp2_t` throughout; conversion to/from
`fp2_vec_t` occurs at vector boundaries. The three former `fp2_51.c` scalar
implementations and their modarith files have been removed. The vector
`fpx.h` headers declare layout conversion, selection, zero checks and boundary
normalization alongside vector arithmetic;
the boundary definitions live alongside vector packing in each backend's `fp2.c`.

The 51-to-64 conversion propagates radix-51 carries before repacking. Its
rescaling multiplication scans the full-width, possibly lazy value with
a canonical fixed multiplicand, just as Montgomery conversion does. It
therefore returns a canonical ASM-domain value before scalar arithmetic.

## Representation and ranges

The public layout and Montgomery domain match `ref/fiat64` exactly:

| Variant | Prime bits | Limbs n | R | v2(p+1) | z | h limbs |
| --- | ---: | ---: | --- | ---: | ---: | ---: |
| poke_lvl1 | 431 | 7 | 2^448 | 129 | 2 | 5 |
| poke_lvl3 | 648 | 11 | 2^704 | 192 | 3 | 8 |
| poke_lvl5 | 863 | 14 | 2^896 | 256 | 4 | 10 |

Here beta=2^64, p=beta^z*h-1 and R=beta^n. Public arithmetic takes
canonical inputs in [0,p) and returns canonical outputs in [0,p).
Montgomery conversion additionally supports a full-width input in [0,R),
as used by the existing decoder. Exact output/input aliasing is supported,
including `fp2_mul(&a, &a, &a)`; partial byte overlaps are not an API contract.

Canonical outputs are necessary: the C equality tests compare limbs, and
`poke_modified.c` hashes some field representations directly. The assembly
backend preserves the existing domain, constants, sizes and byte encoding.

## Kernels

The merged multiplication follows Longa, *Efficient Algorithms for Large
Prime Characteristic Fields and Their Application to Bilinear Pairings*,
[TCHES 2023, Algorithm 5](https://eprint.iacr.org/2022/367.pdf), with B=1.
Each round adds one or two operand rows to u, takes q=u mod beta, then uses

    u <- floor(u/beta) + q*h*beta^(z-1).

This is `(u+q*p)/beta` because q cancels the low limb against the -1 in p.
The zero limbs of p+1 cost no multiplications. Fp2 multiplication uses
`a0*b0 + a1*(p-b1)` and `a0*b1 + a1*b0`; p-b1 may equal p internally.
Fp2 squaring uses `(a0+a1)*(a0-a1+p)` and `(2*a0)*a1`.

For canonical inputs the two-product numerators are below 2*p^2, and
the square's real numerator is below 4*p^2. All three primes satisfy
8*p < R, so these nonnegative numerators are below p*R. Each result is
below 2*p and one branchless subtraction returns the canonical residue.
During a merged loop u < 3*p before adding the next rows, and the expanded
accumulator fits n+1 words. Conversion scans the unrestricted input and
uses a fixed multiplicand below p, preserving the same accumulator bound.

The Level-I accumulator stays in registers. Levels III/V retain nine/eight
accumulator words in registers and only spill the remaining words. Level III
temporarily saves the output pointer to free rdi, and caches one dirty stack
word in rbp across eligible rows. First product rows initialize the accumulator
directly. Unrolled kernels rotate logical locations instead of moving limbs.
Level-V Fp2 multiplication processes two rounds per iteration, then restores
the loop-entry mapping; each component uses seven public iterations. MULX
leaves flags unchanged; ADCX and ADOX carry the low and high partial products
separately. Cache flushes use MOV so neither carry chain is disturbed.

Level-III/V Fp2 squaring calls one shared, fully expanded `fp2_product` body
for its real and imaginary components. Both calls use the same Longa B=1
product/reduction schedule as before; the shared body reduces the instruction
working set when multiplication and squaring alternate. Level I retains both
products inline. The internal product accepts factors below 2*p: each merged
round has u < a+p < 3*p, and T < 4*p^2 < p*R gives a result below 2*p before
the final conditional subtraction. This does not widen the public `fp_mul`
contract. The square stages all four factors before the first output store,
preserving exact aliases, and aligns the stack to 16 bytes before both calls.
`fp2_product` preserves the SysV callee-saved registers and has no public C
declaration.

Level-I Fp squaring reuses the integrated multiply through a tail jump.
Levels III/V use symmetric column squaring with integrated reduction, requiring
154/245 MULX instructions instead of the multiplier's 209/336. Each column
uses a three-word accumulator; off-diagonal products are doubled before adding
the diagonal and reduction contributions. Output is staged until all input
words have been consumed, preserving aliases.

`fp_frommont` performs only the n Montgomery folds and one conditional
subtraction, supporting the full-width input interval `[0,R)`. Halving uses
`(a+(a&1)*p)/2`, without computing an inverse of two.

Level-I/III addition and subtraction keep all result words in registers.
Both inputs are consumed before any output store. The original result is
saved to output while the conditional correction remains in registers;
conditional moves select the canonical value without secret-dependent control
flow. Level III saves four callee-saved registers for this schedule.

## Fixed exponentiation

`POKE_GF_EXP_CHAIN` selects `fp_exp.c` for ASM and the RADIX-51 backends.
The reference build retains its original binary exponentiation. Each generated
schedule computes exactly `(p-3)/4`, including for zero, and serves inversion,
square roots and the quadratic-residue predicate. An odd-power sliding window
reuses its all-ones entry to build a longer block for the exponent's trailing
ones. The generator compares 3-to-6-bit windows and selects by total square and
multiply count, including precomputation; this is an arithmetic heuristic,
not a claim of optimal timing on every processor.

| Variant | Original inverse S / M | Current inverse S / M |
| --- | ---: | ---: |
| poke_lvl1 | 448 / 285 | 433 / 82 |
| poke_lvl3 | 704 / 409 | 649 / 108 |
| poke_lvl5 | 896 / 526 | 864 / 137 |

Here S/M count calls to Fp square/multiply. The plan and all loop bounds/table
indices depend only on the compile-time prime. Inputs are copied before output
is written, so exact aliases are supported. An integer-exponent interpreter
checks every candidate plan without reducing exponents modulo p-1. A separate
GMP oracle checks field values, zero, aliases, inversion, quadratic character,
square-root sign and actual S/M call budgets; its linker counters are test-only.

The SQIsign Broadwell implementation is an ABI/scheduling reference, not a
drop-in prime backend. Its single-nonzero-limb p+1 assumption does not hold
for POKE. The emitted POKE kernels are generated by this repository's own
script. Local comparisons also covered a three-product Karatsuba Fp2
candidate at Levels III/V. The selected schedules are not a claim of global
optimality; repeat the comparisons on the native-Linux publication CPU.

## Generation and validation

Ordinary builds use the committed `.S`, `constants.c`, and exponent-chain
headers; Python and Sage are not needed to compile them. Local generators and
their Python tests live in the ignored `asm-generators/` directory at the
repository root. That directory, including its README, is excluded from commits.
When it is present and Python 3 is available, CMake registers these developer
targets:

```sh
cmake --build build-asm --target asm-generate
cmake --build build-asm --target asm-check-generated
ctest --test-dir build-asm --output-on-failure -R '^poke_test_gf_.*_asm$'
```

Edit `asm-generators/gen_fp_asm.py` or `asm-generators/gen_fp_exp.py`, then
regenerate. Parameter input is the
existing `src/precomp/ref/poke_lvl*/poke_parameters.txt`; the precomputation
sources are not rewritten. The GMP test checks boundary and random inputs,
Montgomery conversions, canonical residues, exact aliases, inversion,
square roots and callee-saved registers. Protocol KATs check the byte-level
compatibility with the committed vectors.

A checkout without the local generator directory builds the committed outputs
and runs the C arithmetic tests. CMake registers generation targets and the
Python generator test only when the local tools are available.

The field benchmark reports serialized TSC ticks per call, with dependent
chains and warmup. Pin externally, for example:

```sh
taskset -c 7 build-asm/src/gf/asm/poke_lvl1/poke_bench_gf_poke_lvl1_asm 100000
```

Use repeated alternating runs of identically built controls and candidates,
and also measure full protocol operations. TSC ticks are not core-clock
cycles. WSL timings are development evidence, not native-Linux paper data.
