---
title: Simplification
---

```fortran
{!example/doc_simplify.f90!}
```

```text
{!build/doc-media/doc_simplify.txt!}
```

| Function | Result |
| --- | --- |
| `simplify(f)` | like terms collected, rational functions cancelled, sin(u)² + cos(u)² reduced, and the smallest of the forms with cos(u)² = 1 - sin(u)², sin(u)² = 1 - cos(u)² or tan(u) = sin(u)/cos(u); ratios of gamma functions and factorials whose arguments differ by an integer become polynomials, `factorial(n + 1)/factorial(n)` = n + 1 |
| `trigsimp(f)` | the smallest of `simplify(f)`, its reduction to multiple angles and its form with tan(u) = sin(u)/cos(u): `sin(x)*cos(x)` = sin(2x)/2, `cos(x)**4 - sin(x)**4` = cos(2x), `sin(x)*cos(y) + cos(x)*sin(y)` = sin(x + y) |
| `expand_log(f, assumptions=a)`, `logcombine(f, assumptions=a)` | log(a b) = log(a) + log(b), log(a**p) = p log(a) in either direction, where `a` proves the factors positive and the exponents real; `force=.true.` applies them everywhere |
| `expand(f)` | products and integer powers multiplied out |
| `factor(f)` | a product of irreducible polynomials over the rationals, in any number of variables |
| `collect(f, x)` | terms grouped by powers of `x` |
| `cancel(f)` | one quotient of polynomials without common factors |
| `apart(f, x)` | partial fractions in `x` |
| `together(f)` | one fraction over a common denominator |
| `refine(f, assumptions=a)` | `f` under the facts in `a` |

`with_assumption(make_assumption_context(default_arena()), positive(x))`
builds a context with the fact x > 0. `positive`, `nonnegative`, `negative`,
`nonzero`, `real_valued`, `integer_valued` and `rational_valued` state facts
about an expression. `simplify`, `refine`, `expand`, `factor` and `diff`
accept `assumptions=`. Facts about sums, products, powers, `exp`, `sqrt` and
`abs` follow from those about their parts: with x, y > 0 and z real,
`refine(abs(x*y))` is x y, `refine(sqrt((x*y)**2))` is x y and
`refine(abs(z**2 + 1))` is z**2 + 1.
