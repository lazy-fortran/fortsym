---
title: Derivatives
---

## Gradient, Hessian and Hessian-vector product

For a scalar \(f(v)\) with variables \(v = (x, y)\) and a direction \(w\):

$$
(\nabla f)_i = \frac{\partial f}{\partial v_i}, \qquad
H_{ij} = \frac{\partial^2 f}{\partial v_i \partial v_j}, \qquad
(H w)_i = \frac{\partial}{\partial v_i} \left( \nabla f \cdot w \right).
$$

`gradient` and `hvp` from `fortsym_products` build these without forming \(H\).
`diff` differentiates once and simplifies.

```fortran
{!example/doc_derivatives.f90!}
```

```text
{!build/doc-media/doc_derivatives.txt!}
```

`fortsym_products` also provides `jvp` and `vjp` (Jacobian-vector and
vector-Jacobian products) and implicit-function derivatives.

## Plotting an expression and its derivative

`sample_curve` from `fortsym_plot` evaluates an expression on a range and drops
points where it is undefined. The samples go to
[fortplot](https://github.com/lazy-fortran/fortplot).

```fortran
{!example/doc_plot.f90!}
```

```text
{!build/doc-media/doc_plot.txt!}
```

![f and df/dx on -4 <= x <= 4](|media|/derivative.svg)
