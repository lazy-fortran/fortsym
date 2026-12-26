# Method and source provenance

Every algorithm fortsym implements, and where it came from. `COMPATIBILITY.md`
requires an entry here before compatibility or algorithm work merges; this file
is the record that requirement produces.

Two distinct things are tracked, and conflating them is the mistake this file
exists to prevent:

- **Methods** — published mathematics, reimplemented from the paper. Citing a
  paper creates no licence obligation. This is the normal case.
- **Reused source** — code adapted from another project. Carries that project's
  licence, and needs the original file and revision recorded.

## Reused source

| What | From | Licence | Where | Notes |
|---|---|---|---|---|
| `struct CRCPBasic` layout | SymEngine `cwrapper.cpp` | MIT | `src/capi/fsym_shim.cpp` | Restated, not copied wholesale; `static_assert` guards the layout. See `LEGAL.md` §3. |

Nothing else. If this table grows, the licence review in `COMPATIBILITY.md` §6
applies.

The corpus parity repairs in `fortsym_print`, `fortsym_wl`, and
`src/algebra/fortsym_series_guard.f90` are original corrections to expression precedence,
exact iterator typing, and the existing Taylor validity boundary. Rational
`Table` iteration reuses `fortsym_wl_num`'s arithmetic progression, with its
own expansion budget; no external implementation or tests were adapted.
The independent regression oracles are parse/print tree reconstruction,
hand-enumerated rational grids, and the absence of a Taylor series for `1/x`
at zero. Singular or branch-dependent Taylor requests are refused when the
native derivative-at-center method cannot produce finite coefficients.
User-function arguments use the existing simultaneous substitution owner; a
per-session depth bound refuses nonterminating definitions before stack overflow.
Refused bindings remain refusals when consumed by later operations, including
differentiation; reassignment can replace a failed binding with a valid value.
GNU 12 checks also exercise invalid descriptor returns and assumption diagnostics.

`src/algebra/fortsym_series_compose.f90` is an original implementation of
truncated power-series arithmetic (sum, Cauchy product, binomial series for
constant powers, and Taylor composition `f(s0 + w)` with engine derivatives),
the classical method of Knuth, *The Art of Computer Programming* Vol. 2, §4.7;
no external implementation or tests were adapted. Its independent oracles are
hand-derived expansions of `sin(x)/x`, `(x - asinh(x))/x**3` and
`1/x - 1/sin(x)` checked numerically, and the continued refusal of
uncancelled poles. The improper-integral and integration-by-parts rules in
`fortsym_defint` and `fortsym_integrate` are original, checked against exact
Gamma-function values and quadrature.

`src/algebra/fortsym_limit_rules.f90` is an original implementation of the
textbook limit rules: the substitutions x = a ± 1/t and x = -t, continuity of
elementary functions, l'Hôpital's rule for 0/0 and oo/oo, the conjugate for
oo - oo with a square root, and factoring out the dominant power of a
polynomial under a root (Apostol, *Calculus* Vol. 1, §7.12-7.16). No external
implementation or tests were adapted. Its oracles are the values SymPy 1.14
returns for the same limits, such as `(1 + 1/x)**x` → `e` and
`sqrt(x**2 + x) - x` → `1/2`, checked by hand.

`src/algebra/fortsym_infinite_sums.f90` is an original implementation of
classical series rules: the geometric series, the exponential series, the
telescoping of partial fractions c/(k + b) whose shifts differ by integers,
and Euler's zeta(2n) = (-1)**(n + 1) B(2n) (2 pi)**(2n)/(2 (2n)!) with the
Bernoulli numbers from their recurrence (Knopp, *Theory and Application of
Infinite Series*, §§ 6, 14, 32). Divergence follows the term test. No external
implementation or tests were adapted. Its oracles are the values SymPy 1.14
returns for the same series, such as pi**2/6, 1/2 for 1/(4 k**2 - 1) and exp(x).
`src/algebra/fortsym_solve_transcendental.f90` is an original implementation of
equation solving by factor splitting, the substitution y = exp(g x) for
exponentials of linear arguments, and isolation of one term c h(u) with the
principal inverse of exp, log, sqrt, constant powers and the trigonometric
functions, returning both principal solutions of sin and cos as SymPy's solve()
does. No external implementation or tests were adapted. Its oracles are the
roots SymPy 1.14 returns for the same equations and substitution of every root.

`src/calculus/fortsym_dsolve.f90` is an original implementation of the
classical solution methods for ordinary differential equations: the
characteristic polynomial for linear equations with constant coefficients,
the integrating factor, variation of parameters with the Wronskian, and
separation of variables (Boyce & DiPrima, *Elementary Differential Equations*,
§§ 2.1-2.2, 3.1-3.6, 4.2-4.4). No external implementation or tests were
adapted. Every solution is substituted back into the equation; the oracles are
the solutions SymPy 1.14's dsolve returns for the same equations.

`src/algebra/fortsym_gruntz.f90` is an original implementation of Gruntz's
algorithm for limits of exp-log functions at infinity (Gruntz, *On computing
limits in a symbolic manipulation system*, PhD thesis, ETH Zürich, 1996,
chapter 3): most rapidly varying sets, the move one level up, the rewrite in
w = exp(g) and the leading term of a truncated generalised power series with
its order bound. No external implementation or tests were adapted. Its oracles
are the values SymPy 1.14's gruntz() returns for the expressions of its
test_gruntz.py.
`src/capi/fsym_factor.cpp` passes a polynomial over Q, with its denominators
cleared, to FLINT's `fmpz_mpoly_factor` (FLINT 3.6.0, LGPL-3.0-or-later,
shared linking as `LEGAL.md` requires) and returns the content and the
irreducible factors. FLINT implements Zassenhaus/van Hoeij for one variable and
Wang's multivariate Hensel lifting (see the methods table). No FLINT source is
copied. The oracles are the factorisations SymPy 1.14's factor() returns.

`src/algebra/fortsym_gosper.f90` is an original implementation of Gosper's
algorithm as described in Petkovsek, Wilf and Zeilberger, *A = B* (A K Peters,
1996), chapter 5: the normal form of the term ratio, the degree bound of the
polynomial equation and the antidifference. No external implementation or
tests were adapted. Its oracles are loops over the terms and the values SymPy
1.14's summation returns.

`src/capi/fsym_groebner.cpp` passes polynomials over Q, with their
denominators cleared, to FLINT's `fmpz_mpoly_buchberger_naive_with_limits` and
`fmpz_mpoly_vec_autoreduction_groebner` (FLINT 3.6.0, LGPL-3.0-or-later,
shared linking as `LEGAL.md` requires) and returns the reduced Groebner basis
in lexicographic order. No FLINT source is copied.
`src/algebra/fortsym_polysystem.f90` is an original implementation of the
triangular back-substitution through a lexicographic Groebner basis (Cox,
Little and O'Shea, *Ideals, Varieties, and Algorithms*, 4th ed., 2015,
chapter 3). No external implementation or tests were adapted. The oracles are
the solution sets SymPy 1.14's solve returns for the same systems.

`src/algebra/fortsym_rsolve.f90` is an original implementation of the
characteristic-root and undetermined-coefficient method for linear recurrences
with constant coefficients (Elaydi, *An Introduction to Difference Equations*,
3rd ed., 2005, sections 2.3 and 2.4). No external implementation or tests were
adapted. The oracles are the sequences obtained by iterating each recurrence
and the closed forms SymPy 1.14's rsolve returns.

`src/algebra/fortsym_trigsimp.f90` is original: it chooses the smallest of
the simplified expression, its multiple-angle reduction by the existing
`trig_reduce` and its tangent form. No external implementation or tests were
adapted. The oracles are SymPy 1.14's trigsimp results for the same
expressions.

`src/core/fortsym_sign.f90` is original: sign sets propagated through sums,
products, powers and monotone elementary functions. No external
implementation or tests were adapted.

`src/algebra/fortsym_logsimp.f90` is original: expand_log and logcombine
with the branch conditions of the principal logarithm checked through the
sign inference. No external implementation or tests were adapted. The oracles
are SymPy 1.14's expand_log and logcombine results for the same expressions.

`src/io/fortsym_pretty.f90` is an original box-layout renderer. No external
implementation or tests were adapted; the layouts follow the output of SymPy
1.14's pretty() for the same expressions.

`src/algebra/fortsym_eigen.f90` is an original implementation of textbook
exact linear algebra: Gauss-Jordan elimination whose pivots are proved nonzero,
the characteristic polynomial by Faddeev-LeVerrier, eigenvectors as null spaces,
Jordan chains from the null spaces of powers of A - rI, and the Doolittle LU,
Gram-Schmidt QR and Cholesky decompositions (Golub & Van Loan, *Matrix
Computations*, 4th ed., §§ 3.2, 4.2, 5.2, 7.6). No external implementation or
tests were adapted. The oracles are SymPy 1.14's results for the same matrices.

The Gaussian-rational Wolfram serialization is an original composition of the
existing FLINT component bridge and exact rational arithmetic: a linear minimal
polynomial `c0 + c1*x` proves `x = -c0/c1`. No approximate root or foreign root
ordering is used. The runner protocol tests use independently authored state
transitions and verify that the latest assignment, including a refusal, wins.
Unsupported conjugate-transpose evaluation refuses before Dot can treat the
matrix-valued application as a scalar factor.

## Reproducible research snapshots

`scripts/collect_provenance.py` downloads pinned upstream documentation into
the ignored `.provenance/literature/` directory and writes a SHA-256 manifest.
The default snapshot records the pinned SymPy `solveset` and set semantics
pages used for the native `Complement` transport; it contains no copied source
and is never part of a release. Re-run it after changing the pinned upstream
revision or when reviewing a new algorithm:

```text
python3 scripts/collect_provenance.py
```

## Third-party repository inventory

This is the repository-level record for compatibility and algorithm work. The
`doc/upstream-baselines.toml` records the full inspected-path and revision
details for the pinned entries. “Learned” means a public behaviour, API, or
published design was studied; “reused” means source was adapted. A repository
with no reuse remains an oracle or reference, not an implementation source.

| Repository | Licence | Revision or standing | Learned / reused |
|---|---|---|---|
| [symengine/symengine](https://github.com/symengine/symengine) | MIT | 0.14.0, `fac9314c78f2809570494017efc6603befeb4eda` | C API and expression capabilities learned; `cwrapper.cpp`’s `CRCPBasic` layout restated in `src/capi/fsym_shim.cpp`, as recorded above. |
| [sympy/sympy](https://github.com/sympy/sympy) | BSD-3-Clause | 1.14.0, `fe935ceb303891d1f8bea4c03b19fd9ec9464b02` | Public compatibility behaviour, domains, algorithm documentation, and LaTeX printer conventions learned; no source reused. |
| [grzegorzmazur/yacas](https://github.com/grzegorzmazur/yacas) | LGPL-2.1-or-later | 1.9.1, `afade5b432c9d602daefe58abfd88bd985d73e51` | Linked backend and black-box behaviour learned; no source adapted. |
| [flintlib/flint](https://github.com/flintlib/flint) | LGPL-3.0-or-later | 3.6.0, `8d5454b96761fafe4d5a9da76a369a602f500f49` | C API and arithmetic capabilities learned; fortsym has thin original wrappers only. |
| [gmp/gmp](https://gmplib.org) | LGPL-3.0-or-later / GPL-2.0-or-later | 6.3.0 dependency | Linked integer dependency; no source reused. |
| [mpfr/mpfr](https://gitlab.inria.fr/mpfr/mpfr) | LGPL-3.0-or-later | 4.2.2, `eaa57b856d814af32f97d5e5eb129fb986235323` | C API and rounding semantics learned; fortsym has thin original wrappers only. |
| [codeberg.org/ginac/ginac](https://codeberg.org/ginac/ginac) | GPL-2.0-or-later | 1.8.10, `e41da5219650da501b0a4ccda9842e6964777c9a` | Documentation and architecture comparison only; no source or transcribed algorithm reused. |
| [sympy/sympy_benchmarks](https://github.com/sympy/sympy_benchmarks) | NOASSERTION | `84973d029ecc6cc1df3e0369cb1e7c0492048ef8` | Repository metadata inspected only; no workload or source imported. |
| [Mathics3/Mathics](https://github.com/Mathics3/mathics-core) | GPL-3.0-or-later | Behavioural oracle | Wolfram-language behaviour learned through subprocess use; no source or tests reused. |
| [Mathics3/mathics-scanner](https://github.com/Mathics3/mathics-scanner) | GPL-3.0-or-later | Behavioural oracle support | Tokenisation behaviour learned through the Mathics oracle; no source reused. |
| [WolframResearch/WolframClientForPython](https://github.com/WolframResearch/WolframClientForPython) | MIT | Public serialization reference | Serialization conventions for compatibility boundaries learned; no source reused. |
| Maxima | GPL-2.0-or-later | Optional subprocess oracle | Algebraic behaviour learned from black-box comparisons; no source reused. |
| Giac/Xcas | GPL-3.0-or-later | Optional subprocess oracle | Algebraic behaviour learned from black-box comparisons; no source reused. |
| FriCAS | Modified BSD | Optional subprocess oracle | Algebraic behaviour learned from black-box comparisons; no source reused. |
| PARI/GP | GPL-2.0-or-later | Optional subprocess oracle | Number-theory behaviour learned from black-box comparisons; no source reused. |
| Singular | GPL-2.0 / GPL-3.0 | Optional subprocess oracle | Polynomial behaviour learned from black-box comparisons; no source reused. |

The optional-engine licences and upstream links are also recorded in `LEGAL.md`
§4. Wolfram products are explicitly excluded by `LEGAL.md` §5; the Wolfram
client entry above is a public Python repository, not Mathematica or a Wolfram
service.

## Methods

Reimplemented from published descriptions. No source was taken from any
implementation listed as a reference.

### Polynomial and rational algebra

| Method | Citation |
|---|---|
| Sparse modular GCD | Zippel, *Probabilistic algorithms for sparse polynomials*, EUROSAM 1979 |
| Dense modular GCD | Brown, *On Euclid's algorithm and the computation of polynomial GCDs*, JACM 18(4), 1971 |
| Heuristic GCD (GCDHEU) | Char, Geddes & Gonnet, *GCDHEU*, J. Symbolic Computation 7, 1989 |
| Sparse-modular refinements | Monagan & Wittkopf, *On the design and implementation of Brown's algorithm*, ISSAC 2000 |
| Univariate factorisation | Zassenhaus, *On Hensel factorization I*, J. Number Theory 1, 1969 |
| Factor recombination | van Hoeij, *Factoring polynomials and the knapsack problem*, J. Number Theory 95, 2002 |
| Multivariate Hensel lifting | Wang, *An improved multivariate polynomial factoring algorithm*, Math. Comp. 32, 1978 |
| Heap-based sparse arithmetic | Monagan & Pearce, ISSAC 2007 and *Sparse polynomial division using a heap*, JSC 46, 2011 |
| Gröbner bases | Faugère, *A new efficient algorithm for computing Gröbner bases (F4)*, JPAA 139, 1999 |

### Calculus

| Method | Citation |
|---|---|
| Rational integration | Bronstein, *Symbolic Integration I: Transcendental Functions*, 2nd ed., Springer 2005 |
| Logarithmic part | Lazard & Rioboo 1990; Trager 1976 |
| Elementary integration | Risch, *The problem of integration in finite terms*, Trans. AMS 139, 1969 |
| Limits | Gruntz, *On computing limits in a symbolic manipulation system*, PhD thesis, ETH Zürich, 1996 |
| Power series composition | Brent & Kung, *Fast algorithms for manipulating formal power series*, JACM 25(4), 1978 |
| Hypergeometric summation | Gosper, PNAS 75, 1978; Zeilberger, *A fast algorithm for proving terminating hypergeometric identities*, Discrete Math 80, 1990 |

### Linear algebra

| Method | Citation |
|---|---|
| Fraction-free elimination | Bareiss, *Sylvester's identity and multistep integer-preserving Gaussian elimination*, Math. Comp. 22, 1968 |
| Rational system solving | Dixon, *Exact solution of linear equations using p-adic expansions*, Numer. Math. 40, 1982 |

### Domains, numerics, simplification

| Method | Citation |
|---|---|
| Exact algebraic numbers | Johansson, *Calcium / qqbar* — FLINT documentation and ISSAC 2020 |
| Ball arithmetic | Johansson, *Arb: efficient arbitrary-precision midpoint-radius interval arithmetic*, IEEE Trans. Computers 66, 2017 |
| Special function relations | Olver et al., *NIST Digital Library of Mathematical Functions*, dlmf.nist.gov — cited per rule in source |
| Log-split pieces of `K` and `E` near `m = 1` (`src/core/fortsym_elliptic_log.f90`) | DLMF 19.12.1-2 (series in the complementary parameter) and 19.4.1; derivative recursion from the Legendre equation of `K`, derived here; no source reused |
| Fact propagation | Nelson & Oppen, *Fast decision procedures based on congruence closure*, JACM 27(2), 1980 |
| Equality saturation | Willsey et al., *egg: Fast and extensible equality saturation*, POPL 2021 |
| Probabilistic zero testing | Schwartz, JACM 27, 1980; Zippel 1979 |

The bounded rational `solveset` path follows the pinned SymPy set contract:
solve verified numerator roots, solve verified denominator zeros, and retain
the latter as a domain exclusion rather than silently cancelling them. The
behavioural reference is the [SymPy solveset documentation](https://docs.sympy.org/latest/modules/solvers/solveset.html)
and the set semantics are defined by its [`Complement`](https://docs.sympy.org/latest/modules/sets.html#sympy.sets.sets.Complement)
contract. The native polynomial and rational owners remain original code and
retain the polynomial-method citations above.

### Geometry, tensor calculus, and plasma forms

| Method | Citation |
|---|---|
| Reciprocal bases, curvilinear components, metric coefficients, Jacobians, tensor transformations, flux coordinates, and divergence | D'haeseleer, Hitchon, Callen & Shohet, *Flux Coordinates and Magnetic Field Structure*, Springer, 1991, especially §§2.2--2.6 and Chs. 13--14. [KU Leuven-hosted copy](https://www.mech.kuleuven.be/en/tme/research/energy-systems-integration-modeling/pdf-publications/Dhaeseleer_et_al_Flux_Coordinates_and_Magnetic_Field_Structure_DEF/view); local reference copy, no source reused |
| Vector/covector musical maps, magnetic flux forms, volume forms, contraction, and Cartan identities | R. S. MacKay, [*Differential forms for plasma physics*](https://doi.org/10.1017/S0022377819000928), *Journal of Plasma Physics* 86, 925860101 (2020); open preprint [arXiv:1912.11150](https://arxiv.org/abs/1912.11150) |
| Fourier reduction in a curvilinear coordinate with a symmetry direction, tensorial permeability, density components, and two-dimensional weak forms | Albert, Bíró & Lainer, [*2D Fourier finite element formulation for magnetostatics in curvilinear coordinates with a symmetry direction*](https://arxiv.org/abs/2008.13681), *Computer Physics Communications* 277, 108401 (2022), §§II.A--II.E, Eqs. (5)--(27), (32)--(42), and (45)--(51) |
| Relativity-first manifolds, tensor densities, volume forms, connections, curvature, and Lie derivatives | S. M. Carroll, [*Lecture Notes on General Relativity*](https://arxiv.org/abs/gr-qc/9712019), especially chapters 2, 3, and 5; no source reused |

These references are methods and notation sources. No implementation source,
translated code, or figures are copied from them. The corresponding native
derivations must carry an independent identity or numerical check in addition
to the SymPy comparison.

### Enclosure arithmetic and certified bounds

Implemented in `src/codegen/fortsym_rigorous_emit.f90` (emission only; the
reference runtimes are test fixtures under `test/codegen/runtime/`).

| Method | Citation |
|---|---|
| Midpoint-radius (ball) arithmetic with rounding folded into the radius | S. M. Rump, *Fast and parallel interval arithmetic*, BIT 39 (1999) 534--554 |
| Branch-free directed rounding by successor/predecessor in round-to-nearest | Rump, Zimmermann, Boldo & Melquiond, *Computing predecessor and successor in rounding to nearest*, BIT 49 (2009) 419--431, Algorithm 2 |
| Error bound sqrt(5) u for floating-point complex multiplication | Brent, Percival & Zimmermann, *Error bounds on complex floating-point multiplication*, Math. Comp. 76 (2007) 1469--1481 |
| Horner evaluation for enclosures | R. E. Moore, R. B. Kearfott & M. J. Cloud, *Introduction to Interval Analysis*, SIAM, 2009, Ch. 5 |

No implementation source was taken from any interval library.

### Certified outputs

Implemented in `src/verify/fortsym_certificate.f90` and
`src/verify/fortsym_obligation.f90`; see `doc/certificate.md` for the
derivations.

| Method | Citation |
|---|---|
| Complementary variational principles for non-self-adjoint problems | Cherkaev & Gibiansky, J. Math. Phys. 35 (1994) 127--145 |
| Dual-weighted-residual estimate | Becker & Rannacher, Acta Numerica 10 (2001) 1--102 |
| Goal-oriented error estimation and adaptivity | Oden & Prudhomme, Comput. Math. Appl. 41 (2001) 735--756 |

The residual-pairing radius and the per-level gap decomposition are derived
in `doc/certificate.md`; no implementation source was used.

## Behavioural oracles

Systems fortsym runs and compares against. Running an oracle is ordinary use of
published software and creates no obligation; **reading its source into fortsym
does**, and none of these is a permitted implementation source.

| Oracle | Licence | Reached via | Used for |
|---|---|---|---|
| SymPy | BSD-3-Clause | subprocess | Python-path corpus oracle; the only CAS fortsym may adapt source from, with notice |
| Mathics | GPL-3.0 | subprocess | Wolfram-path corpus oracle |
| Maxima, Giac, PARI, Singular | GPL | subprocess | optional cross-checks |
| SymEngine | MIT | linked | in-process cross-check |
| Yacas | LGPL-2.1 | linked | integration and factoring where native is absent |

## Upstream dependencies

Versions, licences and linking rules are in `LEGAL.md` §3 and
`doc/upstream-baselines.toml`, which is authoritative.

## Shared code-generation dependency

- The scalar Fortran/CUDA backend uses `lazy-fortran/fortgen` (MIT), pinned in
  `fpm.toml` and `CMakeLists.txt`.
- `src/codegen/fortsym_fortgen_adapter.f90` is original field-mapping code;
  it contains no adapted third-party algorithm.
- `app/gen_tensor_apply.f90` is an original command-line driver for the
  tensor-product emitter, which schedules FortGen (lazy-fortran/fortgen #27).
  The method is standard sum factorisation, as in Orszag, *Spectral methods
  for problems in complex geometries*, J. Comput. Phys. 37, 1980, and Deville,
  Fischer & Mund, *High-Order Methods for Incompressible Fluid Flow*, CUP 2002.
  No source was reused.
- FortGen receives lowered numerical computation and emission policy. It is
  not a symbolic algebra oracle or a participant in CAS decisions.
- FortGen's ordinary-SymPy frontend enters the same backend independently of
  FortSym, while mathematical derivation history stays with FortSym.

### Scalar derivation transcripts and exact export

`src/io/fortsym_derivation.f90`, `src/io/fortsym_exact_export.f90`,
`src/io/fortsym_assumption_export.f90` and `python/fortsym/derivation.py` are
original local implementations of bounded operation recording, exact scalar
construction and explicit assumption transport. The native arena, algebra and
assumption owners are reused. No third-party implementation or fixture was
copied. The independently authored scalar replay fixture uses ordinary SymPy
1.14.0 as an external oracle plus exact polynomial coefficients, rational
arithmetic and a pole witness. CRC64-ECMA uses polynomial 0x42F0E1EBA9EA3693;
its independent check value for ASCII `123456789` is 0x6C40DF5F0B497347.

### Derivative propagation through named intermediates

`src/codegen/fortsym_chain.f90` and `app/bench_chain_kernel.f90` are original
local implementations. The chain rule over named intermediates is standard
forward-mode differentiation (Griewank & Walther, *Evaluating Derivatives*,
SIAM 2008, chapter 3), and the quotient form (D n - v D b)/b is the usual
forward rule for division. The exact folding rewrites (number folding, power
merging, common factors) are elementary algebra. Native `diff`, `subs` and
the native simplifier are reused. No third-party implementation or fixture
was copied.

### Numerical check of kernel rewrites

`src/codegen/fortsym_rewrite_check.f90` is an original local implementation.
It evaluates an expression before and after the emitter's rewrites in real128
at fixed probe points and propagates a first-order rounding bound through
sums, products, powers and functions of one argument, which is elementary
error analysis. The printed statements are read back with the native Fortran
parser and evaluated in order. The native arena and parser are reused. No
third-party implementation or fixture was copied.

`src/codegen/fortsym_optimize.f90` is original. It applies two-term divisors
greedily, as described by Hosangadi, Fallah and Kastner, "Optimizing
polynomial expressions by algebraic factorization and common subexpression
elimination", IEEE Trans. CAD 25 (2006) 2012-2022. No code was adapted.
