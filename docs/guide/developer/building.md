---
title: Building
---

## Dependencies

Linked into the library:

- SymEngine (MIT) with MPFR and MPC support, from the system by default
- FLINT 3.6.0, MPFR 4.2.2, MPC and GMP (LGPL), linked dynamically
- Yacas (LGPL), fetched and built at a pinned tag by CMake

Python 3.11 or newer runs the metadata checks among the tests.

SymPy and Maxima are optional engines, run as separate processes and skipped
when absent. `scripts/bootstrap.sh` reports which are available and prints the
command that installs the missing ones.
[LEGAL.md](https://github.com/lazy-fortran/fortsym/blob/main/LEGAL.md) explains
the split.

## CMake

```bash
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
cmake --install build --prefix /path/to/fortsym
```

| Option | Default | Effect |
| --- | --- | --- |
| `FORTSYM_USE_SYSTEM_DEPS` | `ON` | `OFF` fetches and builds SymEngine against the installed arithmetic libraries |
| `FORTSYM_BUILD_TESTING` | on for a top-level build | build the tests |

A consumer sets `CMAKE_PREFIX_PATH` to the install prefix:

```cmake
find_package(fortsym CONFIG REQUIRED)
target_link_libraries(my_generator PRIVATE fortsym::fortsym)
```

The installation carries the SymEngine, MPFR and FLINT shared libraries, so
consumers need no development packages for them. System arithmetic and
compiler runtime libraries must be present. `test_fortsym_installed_package`
relocates an installation and builds an external consumer against it.

The Yacas scripts are found relative to the shared library.
`FORTSYM_YACAS_SCRIPTS` overrides the directory. Licence texts go to
`share/licenses/fortsym` and the Python package to
`share/fortsym/python/fortsym`.

Some generated-kernel tests also run Flang when it is on `PATH`. On macOS, the
Homebrew OpenMP runtime needs

```bash
LIBRARY_PATH="$(brew --prefix libomp)/lib${LIBRARY_PATH:+:$LIBRARY_PATH}" ctest --test-dir build --output-on-failure
```

## Nix

`flake.nix` pins the dependency set that CI builds against. A distribution with
other FLINT or MPFR versions may fail to configure. The Nix shells provide the
pinned ones:

```bash
nix develop          # required dependencies
nix develop .#tier2  # plus SymPy and Maxima
```

Without Nix or root, `.github/ci/check` provisions the same versions under
`$TMPDIR/fortsym-check` and runs the CMake build and tests.

## fpm and fo

`fpm.toml` links the system SymEngine, FLINT, MPFR and GMP. The fpm build has
no Yacas, so that engine reports itself unavailable.
[fo](https://github.com/lazy-fortran/fo) wraps fpm:

```bash
fo                    # static checks, build, tests, lint, format
fo test               # test suites
fo build --asan       # arena and handle lifetime checks
fo doc                # this site, in build/doc
```

On macOS, Apple Clang compiles the C++ shim and Homebrew's SymEngine uses
libc++, so the fpm build needs
`FPM_CXXFLAGS="-std=c++17 -O2" FPM_LDFLAGS=-lc++`.

## Documentation

`fo doc` runs the programs listed under `[extra.fo.doc]` in `fpm.toml` in
`build/doc-media`, then runs [fdoc](https://github.com/lazy-fortran/fdoc). Each
program's output goes to `build/doc-media/<name>.txt`, and the pages in
`docs/guide` include it together with the program source. Figures are written
by the programs themselves. `.github/ci/doc-deps` provisions the libraries for
the Pages workflow.
