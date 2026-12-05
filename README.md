# fortsym

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24223529.svg)](https://doi.org/10.5281/zenodo.24223529)

Computer algebra for Fortran: build symbolic expressions, differentiate them,
decide identities and emit Fortran and CUDA kernels from them, inside the
normal build and test run.

**Documentation: <https://lazy-fortran.github.io/fortsym/>**

```fortran
use fortsym
type(expr_t) :: x, y, f

call symbols("x y", x, y)
f = sin(x*y)**2 + cos(x*y)
print *, "df/dx = ", diff(f, x)
write (*, '(a)') kernel("f_and_gradient", [f, diff(f, x), diff(f, y)], &
    args=[x, y], outputs="f fx fy")
```

The full program is [`example/doc_quickstart.f90`](example/doc_quickstart.f90).

## Installation

fortsym needs SymEngine, FLINT, MPFR and GMP on the system. As an fpm
dependency:

```toml
[dependencies]
fortsym = { git = "https://github.com/lazy-fortran/fortsym" }
```

[Getting started](https://lazy-fortran.github.io/fortsym/page/user/getting-started.html)
covers CMake, and
[Building](https://lazy-fortran.github.io/fortsym/page/developer/building.html)
the versions, options and Nix shells.

## License

MIT (see [LICENSE](LICENSE)). SymEngine (MIT), Yacas, FLINT, GMP, MPFR and MPC
(LGPL) are linked, the LGPL components dynamically. SymPy, Maxima and other GPL
engines run only as optional separate processes. [LEGAL.md](LEGAL.md) records
every dependency and its obligations.

## Citation

Cite fortsym through its Zenodo record,
[doi:10.5281/zenodo.24223529](https://doi.org/10.5281/zenodo.24223529), which
resolves to the latest release. Release 0.1.0 is
[doi:10.5281/zenodo.24223530](https://doi.org/10.5281/zenodo.24223530).
[CITATION.cff](CITATION.cff) holds the citation metadata and
[ACKNOWLEDGMENTS.md](ACKNOWLEDGMENTS.md) credits contributions.
