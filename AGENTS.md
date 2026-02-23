# AGENTS.md - Coding Agent Guidelines for poke-vec

This document provides guidelines for AI coding agents working on the poke-vec codebase,
an implementation of isogeny-based post-quantum cryptographic protocols (POKE and INKE).

## Project Overview

- **Language**: C99
- **Build System**: CMake with Ninja
- **Compiler**: Clang (required)
- **Dependencies**: GMP (GNU Multiple Precision Arithmetic Library)
- **Variants**: `poke_lvl1`, `poke_lvl3`, `poke_lvl5`, `inke_lvl1`, `inke_lvl3`, `inke_lvl5`

## Build Commands

### Initial Setup (Linux/macOS)
```bash
mkdir -p build && cd build
cmake -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release ..
make precomp   # Generate precomputed constants
make           # Build all targets
```

### Initial Setup (Windows with Ninja)
```bash
mkdir build && cd build
cmake -G Ninja -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release ..
ninja precomp
ninja
```

### CMake Options
- `-DENABLE_STRICT=ON` - Enable strict compiler warnings and -Werror
- `-DENABLE_TESTS=ON` - Enable test compilation (default: ON)
- `-DENABLE_CT_TESTING=ON` - Enable constant-time testing
- `-DENABLE_GMP_BUILD=ON` - Download and build GMP externally

## Test Commands

### Run All Tests
```bash
cd build
ctest -V
```

### Run Specific Test Categories
```bash
# Run all POKE tests
ctest -V -R "poke-test*"

# Run all INKE tests  
ctest -V -R "inke*"

# Run single test by name
ctest -V -R "poke-test_poke_lvl5"

# Run KEM tests only
ctest -V -R "kem-test"
```

### Run Single Test Directly
```bash
# Execute test binary with loop count argument
./build/src/poke/ref/poke_lvl5/test/poke-test_poke_lvl5 100
./build/src/gf/ref/poke_lvl5/test/fp-test_poke_lvl5
```

### Available Test Binaries
- `poke-test_<variant>` - Main protocol tests
- `poke-kem-test_<variant>` - KEM functionality tests
- `fp-test_<variant>` - Finite field tests
- `fp2-test_<variant>` - Extension field tests
- `biextension-test_<variant>` - Biextension tests
- `hd-test_<variant>` - Higher-dimensional isogeny tests

## Code Style Guidelines

### File Organization
- Headers use `#ifndef HEADER_H` / `#define HEADER_H` / `#endif` guards
- System includes use angle brackets: `#include <stdint.h>`
- Local includes use quotes: `#include "internal.h"`
- Public API includes use angle brackets: `#include <quaternion.h>`

### Naming Conventions
- **Functions**: `snake_case` with module prefix: `fp_add`, `fp2_mul`, `quat_alg_norm`
- **Types**: `snake_case` with `_t` suffix: `fp_t`, `fp2_t`, `quat_alg_elem_t`
- **Macros/Constants**: `UPPER_SNAKE_CASE`: `NWORDS_FIELD`, `FP_ENCODED_BYTES`
- **Struct members**: `snake_case`: `elem->denom`, `elem->coord[i]`

### Function Definitions
- Return type on separate line from function name
- Opening brace on same line as parameters
- Use `const` for input parameters that are not modified

```c
void
fp2_mul(fp2_t *out, const fp2_t *a, const fp2_t *b)
{
    // implementation
}
```

### Memory Management Pattern
- Types requiring initialization use `*_init()` / `*_finalize()` pairs
- Always finalize in reverse order of initialization
- Local big integers must be initialized before use

```c
ibz_t gcd, remainder;
ibz_init(&gcd);
ibz_init(&remainder);
// ... use gcd and remainder ...
ibz_finalize(&remainder);
ibz_finalize(&gcd);
```

### Error Handling
- Return `int` for functions that can fail: `1` for success, `0` for failure
- Use `assert()` for programming errors and invariant violations
- Boolean-returning functions use `uint32_t` with `0xFFFFFFFF` for true, `0` for false

### Constant-Time Code
- Use conditional select functions instead of branches: `fp_select()`, `fp_cswap()`
- Control values must be either `0x00000000` or `0xFFFFFFFF`
- Avoid data-dependent branches in cryptographic operations

### Comments
- Use `//` for single-line comments
- Use `/* */` for multi-line block comments
- Doxygen-style `/** @brief */` for public API documentation

### Indentation and Formatting
- 4 spaces for indentation (no tabs)
- Opening braces on same line for control structures
- Space after keywords: `if (`, `for (`, `while (`
- No space after function names: `func(`

```c
for (int i = 0; i < 4; i++) {
    if (condition) {
        // code
    }
}
```

## Project Structure

```
src/
  common/         # Shared utilities (AES, FIPS202, RNG)
  gf/             # Finite field arithmetic (fp, fp2)
  ec/             # Elliptic curve operations
  quaternion/     # Quaternion algebra (LLL, ideals)
  intbig/         # Big integer wrapper (GMP)
  klpt/           # KLPT algorithm
  id2iso/         # Ideal-to-isogeny translation
  hd/             # Higher-dimensional isogenies
  poke/           # Main protocol implementation
  precomp/        # Precomputed constants per variant
scripts/          # SageMath scripts for constant generation
include/          # Public headers
.cmake/           # CMake configuration modules
```

## Adding New Code

### Adding a New Test
1. Create test file in `src/<module>/ref/<variant>/test/`
2. Register in corresponding `CMakeLists.txt`:
```cmake
add_executable(my-test_${SVARIANT_LOWER} test/my-test.c)
target_include_directories(my-test_${SVARIANT_LOWER} PRIVATE ${INCLUDES})
target_link_libraries(my-test_${SVARIANT_LOWER} ${LIBRARIES})
add_test(my-test_${SVARIANT_LOWER} my-test_${SVARIANT_LOWER} 100)
```

### Precomputed Constants
- Constants are generated by SageMath scripts in `scripts/`
- Output goes to `src/precomp/ref/<variant>/`
- Regenerate with `make precomp` after modifying scripts

## Common Pitfalls

1. **Forgetting `*_init()`/`*_finalize()`** - Big integers and quaternion types must be initialized
2. **Pointer dereference in macros** - Use `&((*x)[i])` not `&(*x[i])`
3. **Montgomery form** - Field elements are stored in Montgomery representation; use `fp_tomont()`/`fp_frommont()` for conversion
4. **Variant-specific code** - Constants differ per security level; include correct `<fp_constants.h>`
5. **GMP linking** - Link `${GMP}` library when using big integer operations

## References

- [POKE Paper](https://eprint.iacr.org/2024/624)
- [INKE Paper](https://eprint.iacr.org/2025/1458)
- [SQISign Reference](https://github.com/SQISign/sqisign2d-west-ac24)
