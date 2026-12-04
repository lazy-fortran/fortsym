---
title: Getting started
---

## Installation

fortsym links SymEngine 0.14 (with MPFR and MPC), FLINT 3.6, MPFR 4.2 and GMP
from the system. With these installed, add fortsym to an fpm project:

```toml
[dependencies]
fortsym = { git = "https://github.com/lazy-fortran/fortsym" }
```

or install it with CMake and link the package:

```cmake
find_package(fortsym CONFIG REQUIRED)
target_link_libraries(my_program PRIVATE fortsym::fortsym)
```

[Building](../developer/building.html) lists the CMake options and the Nix
shells with the pinned dependency set.

## First program

`use fortsym` gives the short interface. Assigning a string to an `expr_t`
makes a named symbol. Arithmetic operators and the elemental functions (`sin`,
`exp`, `sqrt`, ...) build expressions. `diff` returns an `engine_result_t`
whose `value` is the simplified derivative.

```fortran
{!example/doc_quickstart.f90!}
```

```text
{!build/doc-media/doc_quickstart.txt!}
```

`call symbols("x y z", x, y, z)` declares up to eight symbols at once.

## Results and failures

Operations that can fail return `engine_result_t`:

| Component | Meaning |
| --- | --- |
| `ok` | the operation succeeded |
| `value` | the resulting expression |
| `verdict` | `VERDICT_TRUE`, `VERDICT_FALSE` or `VERDICT_UNKNOWN` for decisions |
| `message` | reason for a failure |

All expressions live in an arena. The short interface uses one default arena.
Code that needs independent or concurrent state creates an `arena_t` and passes
it to `sym(arena, "x")`.
