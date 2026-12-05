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
| `matmul(a, b)` | matrix product |
