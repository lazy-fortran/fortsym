---
title: Code generation
---

`emit_kernel(roots, spec)` turns expressions into a Fortran subroutine. The
roots share one common-subexpression elimination, so a value and its
derivatives reuse intermediate results.

| `kernel_spec_t` component | Meaning |
| --- | --- |
| `name` | subroutine name |
| `args` | input argument names, in order |
| `outputs` | one output name per root |
| `temp_prefix` | optional prefix of the temporaries, which are named after their expressions (`x_y`, `sin_x_y`) |
| `generator` | program named in the header, to regenerate the file |
| `exact` | `.false.` (default): the fastest kernel of the same value up to rounding, with numbers folded into one literal (`0.1_dp`), half-integer powers as `sqrt`, one division per shared denominator and constants such as `inv_sqrt_pi` named; `.true.`: the expression as written, rationals as quotients |
| `check_rewrites` | `.true.` (default): every output is evaluated before and after the rewrites at three points in real128, and emission fails with the output's name if the value changed beyond rounding. For scalar real64 kernels the printed statements are also read back and evaluated, which checks common subexpressions, temporary names and their order. Costs generation time only |

```fortran
{!example/doc_codegen.f90!}
```

Generated source:

```fortran
{!build/doc-media/doc_codegen.txt!}
```

## Example: Coulomb force and its derivative

The pair force $\mathbf{F} = g\,\mathbf{d}/|\mathbf{d}|^3$, the potential
$g/|\mathbf{d}|$ and their Jacobian-vector product along
$(\dot{\mathbf{d}}, \dot g)$:

```fortran
{!example/doc_codegen_coulomb.f90!}
```

Each temporary is named after the value it holds: `norm_dx_dy_dz` is the
square root of the sum of squares, `inv_norm_dx_dy_dz` its reciprocal and
`inv_norm_dx_dy_dz_cube` the shared reciprocal power. The derivative kernel
takes the square root once, divides once and merges the powers of the sum
of squares and of its square root into powers of `inv_norm_dx_dy_dz`:

```fortran
{!build/doc-media/doc_codegen_coulomb.txt!}
```

The generated file needs neither fortsym nor a computer algebra system to
compile. Commit it in the consuming project together with its generator, so
that CI can regenerate it and compare.

Other targets go through `kernel_emit_spec_t` in `fortsym_kernel_emit`: CUDA,
OpenMP target and OpenACC offload, batch drivers, and
[precision variants](precision.html).
