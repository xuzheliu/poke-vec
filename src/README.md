# Source layout

Source code is organized by mathematical module, then implementation. Tests
belong to the implementation they exercise. CMake selects implementations through
the public `ref`, `asm`, and `opt` build families.

```text
src/
  gf/
    ref/                     scalar field sources and reference tests
    asm/                     generated scalar BMI2/ADX kernels and C tests
    avx512/
      include/               shared vector intrinsics
      test/                  shared vector field tests and benchmarks
      r51p431/               level 1, radix 51
        test/CMakeLists.txt  backend test registration
      r52p431/               level 1, radix 52
        test/CMakeLists.txt  backend test registration
      r51p648/               level 3, radix 51
        test/CMakeLists.txt  backend test registration
      r51p863/               level 5, radix 51
        test/CMakeLists.txt  backend test registration
  ec/
    ref/                     scalar curve sources and tests
    avx512/
      vec_ecx/               curve kernels shared by vector backends
      test/                  shared vector curve tests
      <backend>/
        vec_ecx/             backend curve kernels
        include/             backend interfaces
        test/                backend tests and registration
  hd/
    ref/                     scalar theta sources and tests
    avx512/
      hdx/                   theta kernels shared by vector backends
      test/                  shared vector HD harnesses and benchmarks
      <backend>/
        hdx/                 backend theta kernels
        include/             backend interfaces
        test/                backend tests and registration
  poke/
    ref/                     scalar protocol sources and tests
    avx512/
      test/                  shared vector protocol tests and benchmarks
      <backend>/
        pokex/               backend protocol implementation
        test/                backend tests and registration
```

The `opt` family selects an `avx512` backend in each of `gf`, `ec`, `hd`, and
`poke`. `POKE_OPT_LVL1_BACKEND` chooses `r51p431` or `r52p431`; levels 3 and 5
select `r51p648` and `r51p863`. The `asm` family uses `gf/asm` with scalar
reference code in the higher modules.

Register backend tests in `<backend>/test/CMakeLists.txt`, included from that
backend's `CMakeLists.txt`. Reusable vector test sources and harnesses belong to
`avx512/test/` and are compiled by the backend registrations that need them.
Put backend-specific fixtures and contracts in that backend's `test/` directory.
Place curve tests under `ec`, field tests under `gf`, theta tests under `hd`, and
protocol integration tests under `poke`.

The remaining mathematical modules use their existing `ref/` implementations.
`common/generic` provides shared runtime support. `precomp/ref` contains generated
constants; their Sage scripts and dependencies live in the repository's
`scripts/` directory. `kat` owns protocol known-answer tests and their vectors.
Build configuration and clangd tools live in `.cmake/`.
Local scalar field generators and their Python tests live in the ignored
`asm-generators/` directory at the repository root. Its README describes the
generation workflow; the directory is excluded from commits.
