# NovaMatrix v0.1.0

A small educational C++17 dense numerical computing library, with a cache-friendly matrix multiplication kernel and partial-pivot Gaussian elimination. [中文文档](README.zh-CN.md)

## Build and run
Requires CMake >= 3.16 and a C++17 compiler. No third-party dependencies.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
```

Linux/macOS (single-config generators): `./build/nova_example` and `./build/nova_benchmark`. Windows Visual Studio generator: `build\Release\nova_example.exe` and `build\Release\nova_benchmark.exe` in PowerShell. For other generators locate the generated executable in the build directory.

## Example
```cpp
#include <novamatrix/novamatrix.hpp>
#include <iostream>
int main() {
    nova::Matrix A{{2,1},{1,-1}}, b{{5},{1}};
    auto x = nova::solve(A,b);
    std::cout << x(0,0) << ' ' << x(1,0) << '\n';
}
```
For integration in another CMake project, use `add_subdirectory(path/to/NovaMatrix)` and `target_link_libraries(your_target PRIVATE NovaMatrix::novamatrix)`. Set NOVA_BUILD_TESTS, NOVA_BUILD_EXAMPLES and NOVA_BUILD_BENCHMARKS OFF if only the library is needed. Alternatively add `include/` to the compiler include path.

## API and scope
- `Matrix(rows, cols, value=0)` or rectangular initializer lists; zero-based checked access `A(i,j)`; contiguous row-major double storage.
- `rows`, `cols`, `identity`, `transpose`, `swap_rows`, `max_abs`, `frobenius_norm`, addition, subtraction, scalar and matrix multiplication.
- `multiply_naive` provides an i-j-k baseline; `operator*` uses i-k-j. Both allocate outputs and use O(mkn) time for m×k and k×n inputs.
- `solve(A,B,rtol=1e-12)` solves square numerically nonsingular systems with multiple RHS columns; `inverse`, `determinant`, `rank` use partial pivoting. Inputs are copied. Rank also accepts rectangular matrices.
- Dimension and index errors throw exceptions. The elimination routines reject nonfinite inputs. Basic arithmetic follows IEEE floating point behavior and may overflow. Determinants may underflow; numerical rank and singularity are tolerance-dependent. The global threshold rtol × max(abs(A)) is a heuristic, not a robust rank-revealing decomposition. No condition estimator, general rectangular solver, sparse matrices, explicit SIMD, or parallel kernels yet. Prefer solve over forming an inverse for Ax=b.

## Verification
See [test report](docs/VALIDATION.md) and [raw benchmark](docs/benchmark.csv). CI configuration is supplied but hosted CI has not been run. Benchmark results compare only our two implementations and are hardware-dependent.

## Roadmap and learning
See [roadmap](docs/ROADMAP.md) and [student guide](docs/LEARNING.zh-CN.md). This initial implementation was AI-assisted; validate and document your own contributions before presenting it as a portfolio project.

MIT license; see LICENSE.
