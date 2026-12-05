---
title: Gotchas
---

Most surprises come from Fortran itself or from the difference between the
form of an expression and its value.

```fortran
{!example/doc_gotchas.f90!}
```

```text
{!build/doc-media/doc_gotchas.txt!}
```

| Write | Not | Because |
| --- | --- | --- |
| `x**rat(1, 2)` or `sqrt(x)` | `x**(1/2)` | `1/2` is Fortran integer division and gives 0 |
| `rat(1, 10)*x` | `0.1d0*x` | `0.1d0` is the binary64 number nearest to 1/10 and stays a floating-point literal |
| `zero_test(a - b)` | `a == b` | `==` compares the structure of two expressions, `zero_test` decides their values |
| `limit(f, x, a, dir="+")` | `limit(f, x, a)` for a one-sided limit | the default is the two-sided limit, unlike SymPy's `"+"` |

The operators fold exact numbers: `2*3*x` is `6*x` and `x*1` is `x`. They do
not merge like terms, so `x - x` stays a sum until `simplify` or `zero_test`
reduces it.

All expressions of a program live in one arena, created by the first
`symbols` call. Code that needs independent or concurrent state creates an
`arena_t` and passes it to `sym(arena, "x")`.
