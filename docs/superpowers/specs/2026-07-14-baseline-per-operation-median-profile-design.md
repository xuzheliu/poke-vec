# Baseline Per-Operation Median Profile Design

## Goal

Change only the scalar/REF baseline profiler so that KeyGen, Encrypt, and
Decrypt each select their own lower-median sample and report all categories
from that operation's selected sample. Refresh the baseline profile tables in
`performance.md` from a new pinned-core run.

## Selection and Reporting

The profiler collects the existing sequence of complete protocol rounds. For
each operation independently, it sorts that operation's total cycle counts by
`(cycles, original index)` and selects ordered position `(count - 1) / 2`.
With 100 samples, this is the 50th ordered real sample.

The profiler reports the three selected original sample indices explicitly.
Each operation total and every category for that operation come from its own
selected sample. The three operations are therefore allowed to use different
original rounds.

For every operation, the existing exact accounting rule remains:

```text
covered subtotal + other/uninstrumented = operation total
```

## Aggregate Table Semantics

The baseline operation-total table in `performance.md` appears before the
category breakdown. Its KeyGen, Encrypt, and Decrypt values are the three
independently selected operation totals. The aggregate row is their arithmetic
sum, not the runtime of one real protocol round. Each full-protocol share is
computed against that sum.

The text surrounding the table must state these semantics and must not call the
three values one selected protocol round.

## Scope

The change applies only to the scalar/REF baseline profiler and its baseline
sections in `performance.md`. The `r51p431` profiler retains its current
combined-round selection rule. Existing protocol timing boundaries and category
classification remain unchanged.

## Verification

Add a test that uses operation-total arrays whose lower medians occur at
different original indices. The test must fail under combined-round selection
and pass when each operation is selected independently. Retain the existing
lower-median tie-breaking and exact-accounting tests.

After the test passes, rebuild the REF profiling target, run the relevant CTest,
then run 100 baseline profile samples pinned to core 7. Update the baseline
operation totals, selected sample metadata, per-operation categories, shares,
covered subtotals, and residuals in `performance.md`. Finish with whitespace
validation.

## Success Criteria

- KeyGen, Encrypt, and Decrypt each report their own lower-median sample index.
- Every category is taken from the same selected sample as its operation total.
- Each operation satisfies exact covered-plus-residual accounting.
- The aggregate baseline total is the sum of the three independent totals and
  shares use that sum.
- The R51 profile behavior and documentation are unchanged.
