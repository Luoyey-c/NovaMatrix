# Validation report / 实测报告

Release build: Linux x86_64 container, Intel Xeon Platinum 8573C (reported CPU), GCC 14.2.0, CMake 3.31.6, flags -O3 -DNDEBUG -Wall -Wextra -Wpedantic. No explicit architecture tuning. Shared virtualized execution environment; timing noise possible.

- Release build: successful (tests, example, benchmark).
- CTest: 1/1 executable passed; 47/47 internal checks passed.
- Example: x = 2, y = 1; residual norm 0.
- Debug build with AddressSanitizer and UndefinedBehaviorSanitizer: CTest 1/1 passed, no sanitizer diagnostics reported.
- Hosted GitHub CI and Windows/macOS execution: not performed.

## Matrix multiplication benchmark
Fixed random seed 2026; square matrices with entries uniformly sampled from [-1,1]. Both kernels include output allocation; input generation and output norm observation are outside timed interval. One warmup per kernel, seven samples per kernel, alternating execution order, median wall-clock duration. Output comparison threshold 1e-9 absolute max error. See benchmark.csv for actual captured output.

| N | i-j-k ms | i-k-j ms | Speedup |
|---:|---:|---:|---:|
|64|0.120773|0.047993|2.516471|
|128|3.714144|0.452594|8.206348|
|256|29.911164|5.758926|5.193879|
|512|496.159965|53.642172|9.249438|

All four comparisons passed. CSV errors are printed to six decimal places. These data compare only our own baseline and improved loop order, not Eigen or BLAS. Both kernels have cubic time complexity for square matrices. Results are not a portability or performance guarantee. Tests do not establish universal numerical stability; ill-conditioned systems and extreme floating-point scales remain future work.
