# hdx opt tests

Reserved for scalar-vs-vector differential tests for optimized HD theta
kernels. Keep kernel-local tests here before adding protocol-shaped checks.

The product-curve regression checks zero and random inputs, every equivalent
representative lifted by 0 through `7p`, and exact in-place output. It checks
carried limbs and the strict `<2p` output bound before scalar normalization,
then compares the original signed A/C coordinates with scalar formulas. This
covers the exact `8p` intermediate from negating a zero fourth-power sum.

Gluing regressions check carried raw images below `8p`, then pass them directly
to in-place generic evaluation and compare with evaluation of contracted copies.
Scalar gluing oracles still check both ordinary and special images. Splitting
index checks include equivalent representatives lifted by `p`.
