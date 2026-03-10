- 2026-03-08: Switched the five target routine comparisons to pristine-input setup with separate scalar/vector copies so each oracle path executes exactly once from untouched fixtures.
- 2026-03-08: Removed in-test vec_3isog debug probes and retained strict pass/fail comparisons only.

- 2026-03-08: In scalar oracle replay for tail coverage, computed `PaQ1/PaQ2` from post-`vec_3isog` pristine copies (not post-`xMUL` points) to match production `vxadd_2x4x1x1w` semantics in `poke.c`.