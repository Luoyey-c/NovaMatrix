# Roadmap / 开发路线

Each release requires tests, reproducible experiments and a changelog. Dates are intentionally unspecified; coursework comes first.

| Version | Scope | Acceptance criteria |
|---|---|---|
| 0.1.0 | Dense double matrices, i-k-j multiplication, Gaussian elimination | Build, tests, example, baseline benchmark |
| 0.2.0 | Blocked multiplication, transpose locality, rectangular benchmarks | Compare block sizes and dimensions; preserve reference agreement |
| 0.3.0 | LU with pivoting, triangular solve, residual reporting | Verify PA=LU and AX=B; test ill-conditioned systems |
| 0.4.0 | QR and least squares, null-space basis and general system classification | Verify Q^TQ=I, QR=A, normal residual; classify consistent/inconsistent systems |
| 0.5.0 | Optional Eigen reference, condition diagnostics, profiling | Report error, flags, CPU, sampling and limitations |
| 0.6.0 | Optional SIMD and threading after profiling | Scalar fallback, portability, correctness and speed across sizes |
| 1.0.0 | Stable API, documentation, cross-platform CI, release packaging | Repeatable validation, versioned API and known limitations |

NovaML: begin after reliable solve and least squares; implement linear regression, gradient descent, logistic regression, KNN and K-means. Compare against established references using reproducible data splits. PCA follows reliable eigensolvers/SVD. RAG is optional: exact cosine similarity and top-k retrieval benchmark; use external embedding models if appropriate. Do not force a dependency where it adds no value.
