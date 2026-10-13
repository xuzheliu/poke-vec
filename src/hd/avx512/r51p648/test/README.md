# hdx opt tests

Reserved for scalar-vs-vector differential tests for optimized HD theta
kernels. Keep kernel-local tests here before adding protocol-shaped checks.

## Debug chain invariants

With assertions enabled, inline blocks in `hdx/chain.c` check exact order 8 and
independent 2-torsion images before gluing, the gluing frame and nonzero factors,
generic isotropy, absence of splitting before the terminal step, strategy
exhaustion, a unique final splitting candidate, the product relation `ad=bc`,
and nonsingular output Montgomery curves. Temporary copies are reduced before
zero/equality tests; `NDEBUG` removes the blocks.

The Unix correctness runner injects three faults: an invalid kernel, a broken
inverse frame, and an early product codomain. Each must abort at its matching
stage. The linker wrapper is confined to this test executable.

Run with `ctest --test-dir <debug-build> --output-on-failure -R '^hd-correctness.test_poke_lvl3$'`.

The product-curve regression checks zero and random inputs, every equivalent
representative lifted by 0 through `7p`, and exact in-place output. It checks
carried limbs and the strict `<2p` output bound before scalar normalization,
then compares the original signed A/C coordinates with scalar formulas. This
covers the exact `8p` intermediate from negating a zero fourth-power sum.

Gluing regressions check carried raw images below `8p`, then pass them directly
to in-place generic evaluation and compare with evaluation of contracted copies.
Scalar gluing oracles still check both ordinary and special images. Splitting
index checks include equivalent representatives lifted by `p`.
