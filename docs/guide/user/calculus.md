---
title: Calculus
---

```fortran
{!example/doc_calculus.f90!}
```

```text
{!build/doc-media/doc_calculus.txt!}
```

| Function | Result |
| --- | --- |
| `diff(f, x)`, `diff(f, x, n)` | the derivative and the `n`-th derivative |
| `integrate(f, x)` | an antiderivative, verified by differentiation; rational functions with linear and quadratic factors, Gaussians through `erf` and `erfi`, `sin(x)/x`, `exp(x)/x`, `1/log(x)` and `log(1 + x)/x` through `Si`, `Ci`, `Ei`, `li` and `polylog`, square roots of quadratics, powers of `sec` and `csc`, products of polynomials with exponentials, sines and cosines, polynomials times powers of logarithms or inverse trigonometric functions by parts, and substitutions u = g(x) |
| `integrate(f, x, a, b)` | the definite integral, bounds may be `oo_expr()` or `-oo_expr()` |
| `limit(f, x, a)`, `limit(f, x, a, dir="+")` | the two-sided or one-sided limit, including poles, `0*oo`, `0/0`, `oo/oo`, `oo - oo` and powers such as `(1 + 1/x)**x`; every limit of an exp-log function by Gruntz's algorithm |
| `series(f, x, a, n)` | the terms of degree up to `n` about `a`: the Taylor polynomial, or with poles, fractional powers and logarithms the Laurent or Puiseux expansion; `a = oo_expr()` gives the asymptotic expansion in 1/x |
| `summation(f, k, a, b)` | the sum over k = a, ..., b in closed form, by Gosper's algorithm for hypergeometric terms such as `k*2**k` or `k*factorial(k)`; with `b = oo_expr()` the infinite series, through `zeta`, `polylog` and `exp` where they apply, and `oo_expr()` when it diverges |
| `product(f, k, a, b)` | the product over k = a, ..., b |
| `dsolve(eq, f, x)`, `dsolve(eq, f, x, x0, values)` | the solutions of an ordinary differential equation in `f = func("f", [x])`, with constants `C1`, `C2`, ... or fixed by f(x0), f'(x0), ... |
| `factorial(n)` | n! as `gamma(n + 1)`, evaluated for an integer n |

`dsolve` solves linear equations with constant coefficients of any order,
Euler-Cauchy equations sum c_k x^k f^(k) = g, linear first-order equations,
separable equations f' = g(x) h(f), Bernoulli equations f' = A f + B f^n and
exact equations M + N f' = 0. A forcing term is handled by variation of
parameters. Every solution is substituted into the equation and checked.

An integral, limit or sum without a proved closed form is refused, never
returned unevaluated. [Derivatives](derivatives.html) covers gradients,
Hessians and Jacobian-vector products.
