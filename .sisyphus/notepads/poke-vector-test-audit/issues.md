- 2026-03-08: lsp_diagnostics could not run because clangd is not installed in this environment (`LSP server 'clangd' configured but NOT INSTALLED`).
- 2026-03-08: `vec-ec.test_poke_lvl1` output still includes verbose `[xMUL_4x TRACE]` logs emitted from lower-layer code paths, even though the test harness no longer injects debug-only checks.

- 2026-03-08: lsp_diagnostics could not run cleanly for C changes because clangd is not installed in this environment; relied on successful target build and ctest pass for verification.

- 2026-03-08: `cmake --build build --target poke-encrypt-vec-tail.test_poke_lvl1` fails because this target is not registered in `src/poke/ref/poke_lvl1/test/CMakeLists.txt`; `ctest -R "poke-encrypt-vec-tail.test_poke_lvl1"` finds no tests.