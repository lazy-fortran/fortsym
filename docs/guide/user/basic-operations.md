---
title: Basic operations
---

`call symbols("x y", x, y)` makes symbols. `num(2)`, `rat(1, 2)` and
`exact("123456789012345678901234567890")` make exact numbers, and the
operators and the functions `sin`, `exp`, `sqrt`, ... build expressions. They
act elementwise on arrays.

```fortran
{!example/doc_basics.f90!}
```

```text
{!build/doc-media/doc_basics.txt!}
```

| Operation | Result |
| --- | --- |
| `subs(f, x, a)`, `subs(f, [x, y], [a, b])` | `f` with `x` replaced by `a`, several at once |
| `evalf(f)` | the `real64` value of a closed expression |
| `print *, f`, `write (unit, '(dt)') f` | the expression as text |
| `latex(f)` | the expression as LaTeX math |
| `pretty(f)`, `pprint(f)` | the expression drawn in Unicode over several lines, fractions stacked and exponents raised, as SymPy's `pprint`; `pprint` writes it to standard output |
| `kernel(name, values, args, outputs)` | a Fortran subroutine, see [code generation](code-generation.html) |
