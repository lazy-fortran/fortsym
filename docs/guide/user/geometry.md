---
title: Coordinates and geometry
---

A chart maps curvilinear coordinates to Cartesian positions. Metric, Jacobian
and the differential operators follow from it.

```fortran
{!example/doc_geometry.f90!}
```

```text
{!build/doc-media/doc_geometry.txt!}
```

| Function | Result |
| --- | --- |
| `make_chart(coords(u, v, w), position)` | chart from coordinates to the position vector |
| `metric_covariant(c)`, `metric_contravariant(c)` | metric tensor and its inverse |
| `sqrtg(c)`, `jacobian(c)` | volume element and Jacobian |
| `grad(c, f)`, `divergence(c, v)`, `curl(c, v)`, `laplacian(c, f)` | differential operators |
| `christoffel(c)` | Christoffel symbols |

Tensors, differential forms, Lie derivatives, spacetime metrics and flux
coordinates are shown in the programs `example/example_*.f90`.
