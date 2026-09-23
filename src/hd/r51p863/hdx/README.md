# P863 HD vector kernels

`generic_step.c` implements theta precomputation, doubling, codomain construction,
and batched evaluation. Multiplication/squaring boundaries return components
below `2p`; the two-layer H4 then produces components below `8p`.

The production chain uses `generic_eval_hp_2p` and `generic_eval_hp_no_h_2p`.
Their input points may be below `8p`, and their precomputed `I` must be below
`2p`, as returned by codomain multiplication. They multiply `H(S(P)) <8p`
directly by `I <2p`, with the single imaginary output correction supplied by
Fp2 multiplication. No per-point input contraction is needed. These entries
copy `I` before updating slots, preserving alias behavior. The general batch
entries still accept `I <8p`; they reduce it once to `<2p` before batching.
The unbatched 2x/4x/8x interfaces retain their existing `<8p` input contract.

`theta_dbl_2x` likewise consumes the final H4 output directly in an `8x2`
product. Its null/dual products must be precomputation outputs below `2p`.
The `3m1s` precomputation accepts its null point below `4p`; `chain.c` retains
the `8p -> 4p` contraction before that call and precomputation retains its
internal H4 contraction before the symmetric `4x4` seed product. These wider
products cannot use the correction-free narrow multiplication entry.

`gluing_step.c` keeps the ordinary gluing result below `2p`. Its final H4
uses raw addition and subtraction biased by `2p` then `4p`, followed by
one shared, outlined `8p -> 2p` contraction. This removes four vector
conditional subtractions per ordinary two-point gluing evaluation. The
outlined helper avoids duplicating the long unrolled correction in callers.

`spiliting_step.c` uses the `<4p` square for pair sums and the `<2p` square
for already squared coordinates. Zero tests and scalar/EC output boundaries
retain their required contractions.
