---
title: Matrices
---

A matrix is a rank-2 array of expressions. Sums, scalar multiples and
quotients act elementwise, the intrinsic `transpose` applies, and `matmul`
multiplies.

```fortran
{!example/doc_matrices.f90!}
```

```text
{!build/doc-media/doc_matrices.txt!}
```

| Function | Result |
| --- | --- |
| `det(a)`, `minor(a, i, j)` | determinant and minor |
| `inv(a)` | inverse |
| `rank(a)` | rank as an integer |
| `nullspace(a)` | a basis of the null space as columns |
| `rref(a, pivots)` | reduced row echelon form and pivot columns |
| `charpoly(a, x)` | det(x I - a) |
| `eigenvals(a, multiplicities)` | the distinct eigenvalues and their multiplicities |
| `eigenvects(a, values)` | the eigenvectors as columns and the eigenvalue of each |
| `call diagonalize(a, p, d)`, `call jordan_form(a, p, j)` | a = p d p⁻¹ with d diagonal, a = p j p⁻¹ in Jordan form |
| `call lu(a, l, u, permutation)`, `call qr(a, q, r)`, `cholesky(a)` | the LU, QR and Cholesky decompositions |
| `matmul(a, b)` | matrix product |
