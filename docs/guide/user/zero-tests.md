---
title: Zero tests
---

`zero_test(e)` decides whether \(e = 0\) identically and returns one of three
verdicts:

| Verdict | `r%verdict` | Meaning |
| --- | --- | --- |
| `ZERO` | `VERDICT_TRUE` | proved \(e = 0\) |
| `NONZERO` | `VERDICT_FALSE` | proved \(e \ne 0\) |
| `UNKNOWN` | `VERDICT_UNKNOWN` | outside the decidable fragment, no claim |

`UNKNOWN` is never reported as zero. An assumption context adds domain facts
such as `positive(x)`.

```fortran
{!example/doc_zero_test.f90!}
```

```text
{!build/doc-media/doc_zero_test.txt!}
```

\(\sqrt{x^2} - x\) vanishes only for \(x \ge 0\), so it is `UNKNOWN` without the
assumption and `ZERO` with \(x > 0\).

An identity check in a test suite uses `check_zero` from `fortsym_check`, which
prints `PASS` or `FAIL` and sets the exit status.
[`example/example_workflow.f90`](https://github.com/lazy-fortran/fortsym/blob/main/example/example_workflow.f90)
shows it together with several engines voting on one identity.
