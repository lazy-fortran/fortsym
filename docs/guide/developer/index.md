---
title: Developer guide
ordered_subpage: building.md
---

```bash
git clone https://github.com/lazy-fortran/fortsym
cd fortsym
cmake -S . -B build -G Ninja && cmake --build build -j
ctest --test-dir build --output-on-failure
```

| Topic | Source |
| --- | --- |
| Dependencies, CMake, Nix, fpm, this site | [Building](building.html) |
| Rules for changes and tests | [CONTRIBUTING.md](https://github.com/lazy-fortran/fortsym/blob/main/CONTRIBUTING.md) |
| Engine layer and module structure | [architecture](https://github.com/lazy-fortran/fortsym/blob/main/doc/architecture.md) |
| Supported operations | [feature matrix](https://github.com/lazy-fortran/fortsym/blob/main/doc/feature-matrix.md) |
| Correctness and performance measurements | [benchmarks](https://github.com/lazy-fortran/fortsym/blob/main/doc/benchmarks.md) |
| Enclosure kernels | [runtime contract](https://github.com/lazy-fortran/fortsym/blob/main/doc/rigorous-runtime.md) |
| Sources of methods and adapted code | [PROVENANCE.md](https://github.com/lazy-fortran/fortsym/blob/main/PROVENANCE.md) |

Tests run in the merge queue and nightly, not on every push to a pull request.
