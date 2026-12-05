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
residual `f`, meaning f = 0, or `equal(lhs, rhs)`. Besides polynomial and
rational equations it solves products, polynomials in exp(g x), and equations
in which x appears in one term of exp, log, sqrt, a constant power, sin, cos
or tan, with the principal solutions SymPy returns. A*x + B*exp(C*x) + D = 0
and x*exp(C*x) = r are solved by the Lambert W function, `lambertw(x)`. Every root is substituted
back and verified. `linsolve(a, b)` solves the linear system a u = b with an
exact rational matrix `a`. `solve_system(equations, variables)` returns all
solutions of a polynomial system with rational coefficients as an array
`s(solution, variable)`, from a lexicographic Groebner basis; a system with
infinitely many solutions is refused. `rsolve(equation, "a", n, initial)`
solves a linear recurrence with constant coefficients in `a(n + s)`, written
with `func("a", [n + s])`, whose inhomogeneous part is a sum of polynomials
times `q**n`; `initial` holds a(0), a(1), ..., and without it the constants are
C0, C1, .... `solve_inequality(less(f, g), x)` returns the real x with f < g
(likewise `less_equal`, `greater`, `greater_equal`) for rational functions with
rational coefficients, as relations joined by `And` and `Or`, or `True` or
`False`. All of them stop with the reason when they cannot solve, unless `ok`
and `message` are passed.
