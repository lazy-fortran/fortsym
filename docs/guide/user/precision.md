---
title: Precision variants
---

```fortran
source = emit_cpu_precision_kernels(roots, spec, ok, message, compute)
```

`emit_cpu_precision_kernels` from `fortsym_kernel_emit` takes a vector of
expressions and a scalar `kernel_emit_spec_t`. Values and derivatives go into
the same `roots` vector. The expressions are lowered once, and
[fortgen](https://github.com/lazy-fortran/fortgen) emits four CPU variants:

| Procedure | Storage | Arithmetic |
| --- | --- | --- |
| `NAME_fp64` | `real64` | `real64` |
| `NAME_fp32` | `real32` | `real32` |
| `NAME_fp16` | IEEE half in `integer(int16)` | `real32`, or `real64` with `compute=PRECISION_REAL64` |
| `NAME_bf16` | bfloat16 in `integer(int16)` | `real32`, or `real64` with `compute=PRECISION_REAL64` |

The generated files need only fortgen's storage runtime. They carry no rounding
enclosure, and the caller chooses the precision from its roundoff budget and
scales values before the half-precision boundaries.

The test `test_precision_family` compiles all four variants of a value and its
derivative and checks them at 257 points against independent polynomial
identities, with tolerances from the unit roundoff and the condition number.
