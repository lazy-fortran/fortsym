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

`use fortsym` gives the short interface. `call symbols("x y", x, y)` makes
named symbols. Arithmetic operators and the functions `sin`, `exp`, `sqrt`, ...
build expressions and act elementwise on arrays. `diff`, `integrate`,
`simplify` and the other operations return expressions, and `print *` or the
`dt` edit descriptor prints them.

```fortran
{!example/doc_quickstart.f90!}
```

```text
{!build/doc-media/doc_quickstart.txt!}
```

`call symbols("x y z", x, y, z)` declares up to eight symbols at once.

## Failures

An operation that cannot produce a result, such as `integrate` without a
verified antiderivative, stops with the reason. A caller that handles the
failure itself passes `ok`, which is then false, and `message`, which holds
the reason:

```fortran
f = integrate(exp(x**2), x, ok=found, message=why)
if (.not. found) print '(2a)', "no antiderivative: ", why
```

Decisions such as `zero_test` return an `engine_result_t` with `verdict` set
to `VERDICT_TRUE`, `VERDICT_FALSE` or `VERDICT_UNKNOWN`.

All expressions live in an arena. The short interface uses one default arena.
Code that needs independent or concurrent state creates an `arena_t` and passes
it to `sym(arena, "x")`.
