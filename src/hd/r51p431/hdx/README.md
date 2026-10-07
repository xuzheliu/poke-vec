# hdx opt

Reserved for shared AVX-512IFMA HD theta kernels. Planned first targets are
`ThetaDBL`, `GenericEval`, and then the `(2,2)`-isogeny chain.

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

Shared gluing doubling keeps the second square input below `6p` and the final
product inputs below `6p` and `8p`. The Montgomery headroom restores `<2p`
naturally, reducing vector conditional subtractions from 12 to 6 per round.

Ordinary and special gluing evaluation return carried components below `8p`.
Their chain consumers start with squaring: theta doubling, generic evaluation,
and codomain construction with `bool1 == 0`. Codomain construction with
`bool1 != 0` still requires `<2p` before its initial Hadamard. Each gluing
evaluation saves four vector conditional subtractions: `12 + 4*g` per chain,
where `g` is the number of ordinary stack slots at the gluing handoff.

The terminal splitting zero test compares carried `<2p` candidates directly
with `0` and `p`, saving four further vector conditional subtractions per chain.
