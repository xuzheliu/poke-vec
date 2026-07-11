# Representative-Round Profile Design

## Goal

Change the Level-1 scalar baseline and `r51p431` profilers so every reported
protocol total, phase total, category, nested component, subtotal, residual,
and share comes from one real protocol round selected by its combined
`keygen + encrypt + decrypt` runtime.

## Selection Rule

For `N` complete protocol rounds, compute the combined runtime of each round
and order the rounds by `(combined runtime, original sample index)`. Select
ordered position `(N - 1) / 2`. Thus a 100-round profile selects the 50th
ordered real round (zero-based ordered position 49), while an odd sample count
selects its usual middle round. The original sample index breaks equal-runtime
ties deterministically.

The profiler must not average the two central rounds for an even sample count,
because such an average has no corresponding real round.

## Implementation

Keep the two existing statistics implementations independent. Add a small
lower-median index selector to the scalar reference statistics implementation
and the corresponding `r51p431` statistics module. Do not introduce a shared
library or change profiler build dependencies.

Each reporter selects the representative round once. It then reads the
`keygen`, `encrypt`, and `decrypt` samples at that same original index. Phase
totals and all main and nested rows are emitted directly from those samples.
Covered totals are sums of the selected sample's disjoint main categories;
uninstrumented totals are the selected operation total minus its covered total,
saturated at zero. Every share is computed from the selected numerator and its
selected operation or protocol-round denominator.

Existing `r51p431` Theta-chain profiling changes in the working tree remain in
scope and must be preserved. Its complete-chain, compute-core, and residual
rows use the selected round exactly like the DLog nested rows.

## Output and Documentation

Both executables identify the selected original sample and state that the
report uses the lower-median protocol round. Output labels and
`performance.md` must say `representative` or `selected round`, not imply that
cycle columns contain independent per-field medians. The profiling tables in
`performance.md` are refreshed from new pinned 100-round runs on core 7.

## Tests and Validation

Use test-driven development for both selectors. Tests cover odd sample counts,
even sample counts, the 100-sample lower-middle rule, and deterministic ties.
The tests must fail before the selector is implemented and pass afterward.

Build and run both selector tests, both profiling executables, and the relevant
profile CTest subset. Run each profiler for 100 rounds with `taskset -c 7`,
update `performance.md` from the resulting selected-round output, and finish
with `git diff --check`. Changes must be additive to the user's existing dirty
working tree and must not discard or rewrite unrelated edits.
