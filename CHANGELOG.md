# Changes

## Unreleased
- `emit_polynomial` writes a polynomial as an elemental function with a bound of its rounding error.
- `kernel_ir_t`, `str_t`, targets and precisions are FortGen's own types and constants. `lower_kernel_ir` returns what FortGen's emitters read, and `to_fortgen_kernel_ir` is gone.
- `TARGET_METAL` is 5 and `TARGET_FORTRAN_OPENMP_SIMD` 6, as in FortGen.

## 0.1.0 (2026-11-14)
- Added software citation metadata and contributor documentation.
- Consolidated development directions and documented verification limits.
