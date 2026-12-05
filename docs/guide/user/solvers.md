---
title: Solvers
---

```fortran
{!example/doc_solvers.f90!}
```

```text
{!build/doc-media/doc_solvers.txt!}
```

`solve(equation, x)` returns the distinct roots as an array. The equation is a
residual `f`, meaning f = 0, or `equal(lhs, rhs)`. Every root is substituted
back and verified. `linsolve(a, b)` solves the linear system a u = b with an
exact rational matrix `a`. Both stop with the reason when they cannot solve,
unless `ok` and `message` are passed.
