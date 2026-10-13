# P863 HD vector kernels

Range recovery belongs to the consumer that needs it. M8/M4 return natural
Montgomery representatives: real components below `2p`, imaginary components
below `3p` for the general `AB <= 24` input domain. `AB <= 12` returns both
components below `2p`. S8 returns real below `6.215p` and imaginary below
`5.636p`; S4 returns real below `2.304p` and imaginary below `2.159p`.
S2 returns both below `2p`. All these outputs have carried RADIX-51 limbs.

The fixed `+2p`/`+4p` Hadamard kernels require input components below `2p`.
Their callers perform the required contractions immediately before that linear
stage. The resulting two-layer H4 is below `8p`. Generic evaluation multiplies
it directly by its prepared frame `I <2p`, then contracts the imaginary product
at the following H4 or public no-H output boundary. The general batch entries
accept `I <8p` and contract it once before batching.

The first `4x4` multiplication in codomain construction and `3m1s` precomputation
keeps its imaginary result below `3p`. Its next multiplication has the other
operand below `4p`, so `AB <= 12` restores both components below `2p` naturally.
The precomputation H4 still contracts to `4p` before its symmetric seed product.

`theta_dbl_2x` leaves the second S8 result wide. Multiplication by the prepared
`dual_products <2p` has imaginary numerator below `23.700p^2 < pR` and restores
both components below `2p` before H4. The final `8x2` multiplication contracts
its imaginary result at the public output boundary.

ADDComponents computes `lambda = t2-t3+2p` directly and retains `gamma <6p`.
Its S4 result feeds gamma without a contraction: the imaginary numerator is
below `26.775p^2 < pR`. In ordinary gluing evaluation, the initial two `4x4`
products may have imaginary components below `3p`; the column multiplications
by the change matrix (`row 0 <3p`, other rows `<2p`) restore `2p` naturally.
The two four-term sums contract to `4p` before their symmetric multiplication.
The yyxx and special-evaluation frames must be below `2p`; they consume an H4
result below `8p` directly. Ordinary and special gluing images remain below
`8p`; the following theta square consumes them without output contraction.

`spiliting_step.c` contracts pair squares before biased Hadamards and zero
tests. Conversion to product curves uses two consecutive S4 operations: the
first output may exceed `2p`, while the second naturally returns below `2p`.
Scalar/EC output retains its required range. Carried splitting candidates
below `2p` test for zero by comparing with both `0` and `p`.

Fp2 addition and subtraction stay as carried integer operations in HD. In the
change-of-basis construction, determinant differences go directly to scalar
conversion and inversion. Row-0 pair sums feed the next multiplication and
accumulation without an intermediate `2p` contract; only the completed row is
contracted for its consumers.

Product-curve conversion keeps the fourth-power sum below `4p`, its double
below `8p`, and the negation at most `8p`. It packs A/C before the `8p`, `4p`,
`2p` corrections; the first correction handles the exact `8p` representative
when the sum is zero. The original signs of A and C are preserved. Product-point
conversion packs the raw X/Z sums and differences before one `2p` correction
per component. All public curve and point outputs remain carried and below
`2p`.

Final splitting keeps all four matrix-row sums below `8p`. Matrix coefficients
have one nonzero component below `p`, so each product is below `2p`. Only the
shared null frame is packed and contracted by `4p`, then `2p`; all three point
batches multiply their raw `<8p` rows by that `<2p` frame. The existing imaginary
correction remains before the `+2p` difference. Four matrix applications thus
use two vector conditional subtractions instead of 32, saving 30 per chain.

Shared gluing doubling keeps the first doubled square below `2.652p`; its S4
returns below `2p` since `(2.652+2)^2 < R/p`. This reduces vector conditional
subtractions from 12 to 10 per round.

Ordinary and special gluing evaluation return carried components below `8p`.
Their chain consumers start with squaring: theta doubling, generic evaluation,
and codomain construction with `bool1 == 0`. Codomain construction with
`bool1 != 0` still requires `<2p` before its initial Hadamard. Each gluing
evaluation saves four vector conditional subtractions: `12 + 4*g` per chain,
where `g` is the number of ordinary stack slots at the gluing handoff.

The terminal splitting zero test compares carried `<2p` candidates directly
with `0` and `p`, saving four further vector conditional subtractions per chain.
