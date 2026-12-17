#ifndef FORTSYM_H
#define FORTSYM_H

/* Stable, ownership-safe C surface for the native fortsym expression graph.
 *
 * Handles are opaque. An expression keeps its arena alive, so callers may
 * release the arena before releasing its expressions. Every operation returns
 * its status and writes an optional diagnostic into the caller's buffer; there
 * is no process-global error slot.
 */

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct fortsym_arena fortsym_arena;
typedef struct fortsym_expr fortsym_expr;

enum fortsym_status {
    FORTSYM_OK = 0,
    FORTSYM_INVALID_ARGUMENT = 1,
    FORTSYM_INVALID_HANDLE = 2,
    FORTSYM_FOREIGN_ARENA = 3,
    FORTSYM_PARSE_ERROR = 4,
    FORTSYM_UNSUPPORTED = 5,
    FORTSYM_RESOURCE_LIMIT = 6,
    FORTSYM_CONFLICT = 7
};

enum fortsym_node_kind {
    FORTSYM_INT = 1,
    FORTSYM_RAT = 2,
    FORTSYM_REAL = 3,
    FORTSYM_SYMBOL = 4,
    FORTSYM_CONSTANT = 5,
    FORTSYM_ADD = 6,
    FORTSYM_MUL = 7,
    FORTSYM_POW = 8,
    FORTSYM_FUNCTION = 9,
    FORTSYM_BIG_INT = 10,
    FORTSYM_BIG_RAT = 11,
    FORTSYM_BIG_REAL = 12,
    FORTSYM_ALGEBRAIC = 13
};

enum fortsym_assumption_fact {
    FORTSYM_FACT_REAL = 1,
    FORTSYM_FACT_POSITIVE = 2,
    FORTSYM_FACT_NONNEGATIVE = 4,
    FORTSYM_FACT_NONZERO = 8,
    FORTSYM_FACT_INTEGER = 16,
    FORTSYM_FACT_RATIONAL = 512,
    FORTSYM_FACT_ALGEBRAIC = 1024,
    FORTSYM_FACT_ZERO = 64,
    FORTSYM_FACT_NEGATIVE = 128,
    FORTSYM_FACT_NONPOSITIVE = 256
};

enum fortsym_relation_kind {
    FORTSYM_RELATION_EQUAL = 1,
    FORTSYM_RELATION_UNEQUAL = 2,
    FORTSYM_RELATION_LESS = 3,
    FORTSYM_RELATION_LESS_EQUAL = 4,
    FORTSYM_RELATION_GREATER = 5,
    FORTSYM_RELATION_GREATER_EQUAL = 6
};

enum fortsym_verdict {
    FORTSYM_ZERO_UNKNOWN = 0,
    FORTSYM_ZERO_TRUE = 1,
    FORTSYM_ZERO_FALSE = 2
};

enum fortsym_tensor_variance {
    FORTSYM_LOWER_VARIANCE = -1,
    FORTSYM_UPPER_VARIANCE = 1
};

enum fortsym_tensor_symmetry {
    FORTSYM_SYMMETRY_NONE = 0,
    FORTSYM_SYMMETRIC = 1,
    FORTSYM_ANTISYMMETRIC = -1
};

enum {
    FORTSYM_GEOMETRY_DIMENSION = 3,
    FORTSYM_TENSOR_MAX_RANK = 5,
    FORTSYM_FORM_COMPONENTS = 8,
    FORTSYM_FORM_MAX_DEGREE = 4
};

/* Bounded scalar transcripts; all strings are UTF-8, names in v1 are ASCII. */
int fortsym_derivation_begin(void *arena, const char *source_sha256, int budget,
                            char *message, size_t capacity);
int fortsym_derivation_end(void *arena, char *message, size_t capacity);
int fortsym_derivation_observe(void *arena, const char *operation,
    void *const *inputs, const int *input_steps, size_t count, void *observed,
    const char *literal, int *output_step, char *message, size_t capacity);
int fortsym_derivation_assume(void *arena, void *expression, int step, int facts,
                             char *message, size_t capacity);
int fortsym_derivation_directive(void *arena, const char *operation,
    void *expression, int step, const char *label, char *message, size_t capacity);
int fortsym_derivation_export(void *arena, char *buffer, size_t capacity,
    size_t *required, char *message, size_t message_capacity);

int fortsym_abi_version(void);

int fortsym_arena_new(fortsym_arena **out, char *message, size_t capacity);
void fortsym_arena_free(fortsym_arena *arena);

int fortsym_int(fortsym_arena *arena, int64_t value, fortsym_expr **out,
                char *message, size_t capacity);
int fortsym_rational(fortsym_arena *arena, int64_t numerator,
                     int64_t denominator, fortsym_expr **out, char *message,
                     size_t capacity);
int fortsym_real(fortsym_arena *arena, double value, fortsym_expr **out,
                 char *message, size_t capacity);
int fortsym_exact(fortsym_arena *arena, const char *value, fortsym_expr **out,
                  char *message, size_t capacity);
int fortsym_symbol(fortsym_arena *arena, const char *name, fortsym_expr **out,
                   char *message, size_t capacity);
int fortsym_assume(fortsym_arena *arena, const fortsym_expr *expression,
                   int fact, char *message, size_t capacity);
int fortsym_assume_relation(fortsym_arena *arena,
                            const fortsym_expr *relation, char *message,
                            size_t capacity);
int fortsym_assumption_push(fortsym_arena *arena, char *message,
                            size_t capacity);
int fortsym_assumption_pop(fortsym_arena *arena, char *message,
                           size_t capacity);
/* `known` is one when the arena proves the fact and zero when it is unknown. */
int fortsym_assumption_has(fortsym_arena *arena,
                           const fortsym_expr *expression, int fact,
                           int *known, char *message, size_t capacity);
int fortsym_constant(fortsym_arena *arena, const char *name,
                     fortsym_expr **out, char *message, size_t capacity);
int fortsym_add(fortsym_arena *arena, const fortsym_expr *left,
                const fortsym_expr *right, fortsym_expr **out, char *message,
                size_t capacity);
int fortsym_subtract(fortsym_arena *arena, const fortsym_expr *left,
                     const fortsym_expr *right, fortsym_expr **out,
                     char *message, size_t capacity);
int fortsym_multiply(fortsym_arena *arena, const fortsym_expr *left,
                     const fortsym_expr *right, fortsym_expr **out,
                     char *message, size_t capacity);
int fortsym_divide(fortsym_arena *arena, const fortsym_expr *left,
                   const fortsym_expr *right, fortsym_expr **out, char *message,
                   size_t capacity);
int fortsym_power(fortsym_arena *arena, const fortsym_expr *base,
                  const fortsym_expr *exponent, fortsym_expr **out,
                  char *message, size_t capacity);
int fortsym_add_many(fortsym_arena *arena, const fortsym_expr *const args[],
                     size_t count, fortsym_expr **out, char *message,
                     size_t capacity);
int fortsym_function(fortsym_arena *arena, const char *name,
                     const fortsym_expr *const args[], size_t count,
                     fortsym_expr **out, char *message, size_t capacity);
int fortsym_relation(fortsym_arena *arena, const fortsym_expr *left,
                     const fortsym_expr *right, int relation_kind,
                     fortsym_expr **out, char *message, size_t capacity);

int fortsym_substitute(fortsym_arena *arena, const fortsym_expr *expression,
                       const fortsym_expr *old_expression,
                       const fortsym_expr *new_expression, fortsym_expr **out,
                       char *message, size_t capacity);
/* Replacement expressions are not revisited, so the substitutions are
 * simultaneous and do not cascade. `count` may be zero. */
int fortsym_substitute_many(
    fortsym_arena *arena, const fortsym_expr *expression,
    const fortsym_expr *const old_expressions[],
    const fortsym_expr *const new_expressions[], size_t count,
    fortsym_expr **out, char *message, size_t capacity);
int fortsym_differentiate(fortsym_arena *arena, const fortsym_expr *expression,
                          const fortsym_expr *variable, fortsym_expr **out,
                          char *message, size_t capacity);
int fortsym_expand(fortsym_arena *arena, const fortsym_expr *expression,
                   fortsym_expr **out, char *message, size_t capacity);
int fortsym_simplify(fortsym_arena *arena, const fortsym_expr *expression,
                     fortsym_expr **out, char *message, size_t capacity);
int fortsym_factor(fortsym_arena *arena, const fortsym_expr *expression,
                   fortsym_expr **out, char *message, size_t capacity);
int fortsym_together(fortsym_arena *arena, const fortsym_expr *expression,
                     fortsym_expr **out, char *message, size_t capacity);
int fortsym_cancel(fortsym_arena *arena, const fortsym_expr *expression,
                   fortsym_expr **out, char *message, size_t capacity);
/* `has_variable` is zero to let Apart infer the sole generator, or one to use
 * `variable`. */
int fortsym_apart(fortsym_arena *arena, const fortsym_expr *expression,
                  const fortsym_expr *variable, int has_variable,
                  fortsym_expr **out, char *message, size_t capacity);
int fortsym_collect(fortsym_arena *arena, const fortsym_expr *expression,
                    const fortsym_expr *variable, fortsym_expr **out,
                    char *message, size_t capacity);
/* Exact bounded polynomial views over the native sparse rational owner. */
int fortsym_poly_coefficient(fortsym_arena *arena,
                             const fortsym_expr *expression,
                             const fortsym_expr *variable, int64_t degree,
                             fortsym_expr **out, char *message, size_t capacity);
int fortsym_poly_exponent(fortsym_arena *arena,
                          const fortsym_expr *expression,
                          const fortsym_expr *variable, fortsym_expr **out,
                          char *message, size_t capacity);
int fortsym_poly_gcd(fortsym_arena *arena, const fortsym_expr *left,
                     const fortsym_expr *right, fortsym_expr **out,
                     char *message, size_t capacity);
int fortsym_poly_quotient(fortsym_arena *arena,
                          const fortsym_expr *dividend,
                          const fortsym_expr *divisor,
                          const fortsym_expr *variable, fortsym_expr **out,
                          char *message, size_t capacity);
int fortsym_poly_remainder(fortsym_arena *arena,
                           const fortsym_expr *dividend,
                           const fortsym_expr *divisor,
                           const fortsym_expr *variable, fortsym_expr **out,
                           char *message, size_t capacity);
/* Verified one-variable indefinite integration. The constant of integration
 * is omitted; unsupported antiderivatives return FORTSYM_UNSUPPORTED. */
int fortsym_integrate(fortsym_arena *arena, const fortsym_expr *expression,
                      const fortsym_expr *variable, fortsym_expr **out,
                      char *message, size_t capacity);
/* Verified finite one-variable definite integration over a proved-continuous
 * interval. Infinite, opaque, and unsupported conditional intervals return
 * FORTSYM_UNSUPPORTED. */
int fortsym_definite_integral(
    fortsym_arena *arena, const fortsym_expr *expression,
    const fortsym_expr *variable, const fortsym_expr *lower,
    const fortsym_expr *upper, fortsym_expr **out,
    char *message, size_t capacity);
/* Verified bounded finite sums and products. Concrete integer ranges may be
 * expanded up to the native resource cap; supported symbolic bodies use the
 * native closed-form/telescoping owner. */
int fortsym_sum_closed_form(
    fortsym_arena *arena, const fortsym_expr *body,
    const fortsym_expr *variable, const fortsym_expr *lower,
    const fortsym_expr *upper, fortsym_expr **out,
    char *message, size_t capacity);
int fortsym_product_closed_form(
    fortsym_arena *arena, const fortsym_expr *body,
    const fortsym_expr *variable, const fortsym_expr *lower,
    const fortsym_expr *upper, fortsym_expr **out,
    char *message, size_t capacity);
enum fortsym_limit_point_kind {
    FORTSYM_LIMIT_AT_FINITE = 0,
    FORTSYM_LIMIT_AT_PLUS_INFINITY = 1,
    FORTSYM_LIMIT_AT_MINUS_INFINITY = 2
};
enum fortsym_limit_direction {
    FORTSYM_LIMIT_FROM_BELOW = -1,
    FORTSYM_LIMIT_TWO_SIDED = 0,
    FORTSYM_LIMIT_FROM_ABOVE = 1
};
/* `point` is required for a finite point and ignored for either infinity.
 * The result is a normal expression handle: finite values are returned as-is,
 * while infinite limits are returned as `oo` or `-oo`. */
int fortsym_limit(fortsym_arena *arena, const fortsym_expr *expression,
                  const fortsym_expr *variable, const fortsym_expr *point,
                  int point_kind, int direction, fortsym_expr **out,
                  char *message, size_t capacity);
/* Solve one equation in one symbol. A bare expression is treated as a
 * residual; Equal(lhs, rhs) is converted to lhs-rhs. `out` has caller-owned
 * capacity `output_capacity`; `count` receives the distinct verified roots.
 * A too-small output array returns FORTSYM_RESOURCE_LIMIT and leaves no
 * output handles owned by the caller. Unsupported domains and options are
 * explicit FORTSYM_UNSUPPORTED refusals. */
int fortsym_solve(fortsym_arena *arena, const fortsym_expr *expression,
                  const fortsym_expr *variable, fortsym_expr *out[],
                  size_t output_capacity, size_t *count, char *message,
                  size_t capacity);
/* Default-complex solveset fragment. `out` receives verified roots and
 * `excluded_out` receives verified denominator poles for rational equations.
 * The Python facade turns a nonempty pair into SymPy's Complement result. */
int fortsym_solveset(fortsym_arena *arena, const fortsym_expr *expression,
                     const fortsym_expr *variable, fortsym_expr *out[],
                     size_t output_capacity, size_t *count,
                     fortsym_expr *excluded_out[], size_t excluded_capacity,
                     size_t *excluded_count, char *message, size_t capacity);
/* Verified bounded first-order linear ODE solver. The result is the native
 * Wolfram-shaped List(List(Rule(...))) expression; unsupported equations and
 * initial data return FORTSYM_UNSUPPORTED. */
int fortsym_solve_ode(fortsym_arena *arena, const fortsym_expr *problem,
                      const fortsym_expr *unknown,
                      const fortsym_expr *variable, fortsym_expr **out,
                      char *message, size_t capacity);
/* Verified affine one-variable inequality reduction.  The result is a native
 * And of two relational bounds (or True/False for a constant relation).
 * Quadratic and symbolic-coefficient inequalities return FORTSYM_UNSUPPORTED.
 */
int fortsym_solve_univariate_inequality(
    fortsym_arena *arena, const fortsym_expr *expression,
    const fortsym_expr *variable, fortsym_expr **out,
    char *message, size_t capacity);
/* Solve one square exact-rational system with one right-hand side. `matrix`
 * is a flattened column-major n-by-n handle array and `right_hand_side` has
 * n entries. The result contains n verified values in variable order. This
 * low-level ABI fragment rejects symbolic coefficients, singular systems,
 * non-square systems, and free-parameter systems explicitly. */
int fortsym_linsolve(fortsym_arena *arena, const fortsym_expr *matrix[],
                     const fortsym_expr *right_hand_side[], size_t dimension,
                     fortsym_expr *out[], size_t output_capacity,
                     size_t *count, char *message, size_t capacity);
/* Solve a bounded exact-rational system with explicit variables.  The
 * flattened coefficient matrix is column-major with equation_count rows and
 * variable_count columns.  `out` receives one expression per variable for a
 * consistent system; a consistent system with free parameters retains the
 * supplied variable expressions in the result.  An inconsistent system is a
 * successful call with count zero.  Exact rational coefficients are required;
 * symbolic coefficients and unsupported domains return FORTSYM_UNSUPPORTED. */
int fortsym_linsolve_parametric(
    fortsym_arena *arena, const fortsym_expr *matrix[],
    const fortsym_expr *right_hand_side[], const fortsym_expr *variables[],
    size_t equation_count, size_t variable_count, fortsym_expr *out[],
    size_t output_capacity, size_t *count, char *message, size_t capacity);
/* Determinant of a nonempty square dense matrix represented by nested List
 * expressions. Ragged, non-square, and unsupported matrix forms return
 * FORTSYM_UNSUPPORTED. */
int fortsym_matrix_det(fortsym_arena *arena, const fortsym_expr *matrix,
                       fortsym_expr **out, char *message, size_t capacity);
/* Signed-free determinant of the submatrix obtained by deleting one
 * zero-based row and column. The matrix must be nonempty, square, and dense;
 * malformed or unsupported forms return FORTSYM_UNSUPPORTED. */
int fortsym_matrix_minor(fortsym_arena *arena, const fortsym_expr *matrix,
                         int row, int column, fortsym_expr **out,
                         char *message, size_t capacity);
/* Trace of a nonempty square dense matrix represented by nested List
 * expressions. Non-square and unsupported forms return FORTSYM_UNSUPPORTED. */
int fortsym_matrix_trace(fortsym_arena *arena, const fortsym_expr *matrix,
                         fortsym_expr **out, char *message, size_t capacity);
/* Three-valued diagonal predicate. `verdict` uses enum fortsym_verdict. */
int fortsym_matrix_is_diagonal(fortsym_arena *arena,
                               const fortsym_expr *matrix, int *verdict,
                               char *message, size_t capacity);
/* Three-valued zero-matrix predicate. `verdict` uses enum fortsym_verdict. */
int fortsym_matrix_is_zero_matrix(fortsym_arena *arena,
                                   const fortsym_expr *matrix, int *verdict,
                                   char *message, size_t capacity);
/* Boolean upper-triangular predicate. `verdict` uses enum fortsym_verdict;
 * undecidable entries in the forbidden triangle are treated as nonzero. */
int fortsym_matrix_is_upper(fortsym_arena *arena,
                            const fortsym_expr *matrix, int *verdict,
                            char *message, size_t capacity);
/* Boolean lower-triangular predicate. `verdict` uses enum fortsym_verdict;
 * undecidable entries in the forbidden triangle are treated as nonzero. */
int fortsym_matrix_is_lower(fortsym_arena *arena,
                            const fortsym_expr *matrix, int *verdict,
                            char *message, size_t capacity);
/* Boolean upper/lower-Hessenberg predicates. `verdict` uses enum
 * fortsym_verdict; undecidable forbidden entries are treated as nonzero. */
int fortsym_matrix_is_upper_hessenberg(fortsym_arena *arena,
                                       const fortsym_expr *matrix,
                                       int *verdict, char *message,
                                       size_t capacity);
int fortsym_matrix_is_lower_hessenberg(fortsym_arena *arena,
                                       const fortsym_expr *matrix,
                                       int *verdict, char *message,
                                       size_t capacity);
/* Structural identity predicate matching Matrix.is_Identity. */
int fortsym_matrix_is_identity(fortsym_arena *arena,
                               const fortsym_expr *matrix, int *verdict,
                               char *message, size_t capacity);
/* Boolean row-echelon predicate. `verdict` uses enum fortsym_verdict;
 * undecidable entries are treated as nonzero. */
int fortsym_matrix_is_echelon(fortsym_arena *arena,
                              const fortsym_expr *matrix, int *verdict,
                              char *message, size_t capacity);
/* Three-valued Hermitian predicate using structural complex conjugation. */
int fortsym_matrix_is_hermitian(fortsym_arena *arena,
                                const fortsym_expr *matrix, int *verdict,
                                char *message, size_t capacity);
/* Three-valued antisymmetry predicate. `simplify` is 1 for SymPy's default
 * simplified comparison and 0 for the structural comparison. `verdict` uses
 * enum fortsym_verdict. */
int fortsym_matrix_is_anti_symmetric(fortsym_arena *arena,
                                     const fortsym_expr *matrix, int simplify,
                                     int *verdict, char *message,
                                     size_t capacity);
/* Boolean symbolic-entry predicate. `verdict` uses enum fortsym_verdict. */
int fortsym_matrix_is_symbolic(fortsym_arena *arena,
                               const fortsym_expr *matrix, int *verdict,
                               char *message, size_t capacity);
/* Symmetry predicate for a dense matrix. `simplify` is 1 for SymPy's default
 * simplified comparison and 0 for structural comparison. `verdict` uses
 * FORTSYM_ZERO_TRUE or FORTSYM_ZERO_FALSE. */
int fortsym_matrix_is_symmetric(fortsym_arena *arena,
                                const fortsym_expr *matrix, int simplify,
                                int *verdict, char *message, size_t capacity);
/* Exact rank of a nonempty dense matrix represented by nested List
 * expressions. Ragged, over-bounded, and unsupported forms return
 * FORTSYM_UNSUPPORTED. */
int fortsym_matrix_rank(fortsym_arena *arena, const fortsym_expr *matrix,
                        fortsym_expr **out, char *message, size_t capacity);
/* Exact inverse of a nonempty square dense matrix represented by nested List
 * expressions. Singular, ragged, and unsupported forms return
 * FORTSYM_UNSUPPORTED. */
int fortsym_matrix_inverse(fortsym_arena *arena, const fortsym_expr *matrix,
                           fortsym_expr **out, char *message, size_t capacity);
/* Transpose a nonempty dense matrix represented by nested List expressions.
 * Ragged and unsupported forms return FORTSYM_UNSUPPORTED. */
int fortsym_matrix_transpose(fortsym_arena *arena, const fortsym_expr *matrix,
                             fortsym_expr **out, char *message, size_t capacity);
/* Elementwise structural conjugation of a dense matrix. Unknown-reality
 * entries are refused by the bounded native complex-domain rules. */
int fortsym_matrix_conjugate(fortsym_arena *arena, const fortsym_expr *matrix,
                             fortsym_expr **out, char *message, size_t capacity);
/* Conjugate transpose (Hermitian adjoint) of a dense matrix. */
int fortsym_matrix_adjoint(fortsym_arena *arena, const fortsym_expr *matrix,
                           fortsym_expr **out, char *message, size_t capacity);
/* Multiply corresponding entries of two equal-shaped dense matrices. */
int fortsym_matrix_multiply_elementwise(
    fortsym_arena *arena, const fortsym_expr *left, const fortsym_expr *right,
    fortsym_expr **out, char *message, size_t capacity);
/* Add, subtract, or negate bounded exact dense matrices represented by nested
 * Lists. Unequal dimensions, malformed forms, and unsupported operands return
 * FORTSYM_UNSUPPORTED. */
int fortsym_matrix_add(fortsym_arena *arena, const fortsym_expr *left,
                       const fortsym_expr *right, fortsym_expr **out,
                       char *message, size_t capacity);
int fortsym_matrix_subtract(fortsym_arena *arena, const fortsym_expr *left,
                            const fortsym_expr *right, fortsym_expr **out,
                            char *message, size_t capacity);
int fortsym_matrix_negate(fortsym_arena *arena, const fortsym_expr *matrix,
                          fortsym_expr **out, char *message, size_t capacity);
/* Divide a bounded exact dense matrix by a scalar expression. Division by
 * zero follows the native exact-domain result; foreign arenas and malformed
 * matrices return FORTSYM_UNSUPPORTED or FORTSYM_FOREIGN_ARENA. */
int fortsym_matrix_divide(fortsym_arena *arena, const fortsym_expr *matrix,
                          const fortsym_expr *scalar, fortsym_expr **out,
                          char *message, size_t capacity);
/* Return the bounded exact right-nullspace basis as a List of flat List
 * vectors. Ragged, over-bounded, and unsupported forms return
 * FORTSYM_UNSUPPORTED. */
int fortsym_matrix_nullspace(fortsym_arena *arena, const fortsym_expr *matrix,
                             fortsym_expr **out, char *message, size_t capacity);
/* Return `List(reduced_matrix, List(zero_based_pivot_columns))` for bounded
 * exact RREF. Ragged, over-bounded, and unsupported forms return
 * FORTSYM_UNSUPPORTED. */
int fortsym_matrix_rref(fortsym_arena *arena, const fortsym_expr *matrix,
                        fortsym_expr **out, char *message, size_t capacity);
/* Multiply dense matrices or scale a dense matrix by a scalar. Dimension
 * mismatches, malformed forms, and unsupported operands return
 * FORTSYM_UNSUPPORTED. */
int fortsym_matrix_multiply(fortsym_arena *arena, const fortsym_expr *left,
                            const fortsym_expr *right, fortsym_expr **out,
                            char *message, size_t capacity);
/* Taylor polynomial through `order`, expanded around the finite `point`.
 * The result is the normal polynomial without SymPy's O-term. */
int fortsym_series(fortsym_arena *arena, const fortsym_expr *expression,
                   const fortsym_expr *variable, const fortsym_expr *point,
                   int order, fortsym_expr **out, char *message,
                   size_t capacity);
/* Exact coefficient of `(variable - point)**order` in the bounded Taylor
 * expansion. */
int fortsym_series_coeff(fortsym_arena *arena,
                         const fortsym_expr *expression,
                         const fortsym_expr *variable,
                         const fortsym_expr *point, int order,
                         fortsym_expr **out, char *message, size_t capacity);
/* Coordinate and magnetic operations use three expressions for both the
 * coordinate symbols and their Cartesian position map. The dimension
 * argument is retained in the ABI so callers can validate the fixed native
 * chart dimension explicitly. Each result array has owned expression handles
 * and must be released element by element. */
int fortsym_chart_sqrtg(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], size_t dimension, fortsym_expr **out,
    char *message, size_t capacity);
int fortsym_chart_surface_measure(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], int normal_index, fortsym_expr **out,
    char *message, size_t capacity);
/* Average a scalar over the two angular coordinates of the surface
 * u[ label_index ] = constant, using [0,2*pi] for both angles. The call
 * returns FORTSYM_UNSUPPORTED when either exact integral is outside the
 * verified native definite-integral subset. */
int fortsym_chart_flux_surface_average(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], int label_index, const fortsym_expr *scalar,
    fortsym_expr **out, char *message, size_t capacity);
int fortsym_chart_jacobian(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], size_t dimension, fortsym_expr **out,
    char *message, size_t capacity);
/* Basis matrices use component-first, basis-second ordering. The nine output
 * handles represent e(component, index), with the component index varying
 * fastest. */
int fortsym_chart_covariant_basis(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_chart_reciprocal_basis(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_chart_grad(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *scalar,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_divergence(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *vector[],
    fortsym_expr **out, char *message, size_t capacity);
int fortsym_chart_div_density(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *vector[],
    fortsym_expr **out, char *message, size_t capacity);
int fortsym_chart_field_line_derivative(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *vector[],
    const fortsym_expr *scalar, fortsym_expr **out, char *message,
    size_t capacity);
int fortsym_chart_curl(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *covector[],
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_curl_density(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *covector[],
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_laplacian(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *scalar,
    fortsym_expr **out, char *message, size_t capacity);
int fortsym_chart_map_jacobian(
    fortsym_arena *arena, const fortsym_expr *source_coordinates[],
    const fortsym_expr *source_position[], const fortsym_expr *target_coordinates[],
    const fortsym_expr *target_position[], const fortsym_expr *forward[],
    const fortsym_expr *inverse[], fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_chart_map_inverse_jacobian(
    fortsym_arena *arena, const fortsym_expr *source_coordinates[],
    const fortsym_expr *source_position[], const fortsym_expr *target_coordinates[],
    const fortsym_expr *target_position[], const fortsym_expr *forward[],
    const fortsym_expr *inverse[], fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_chart_map_tensor(
    fortsym_arena *arena, const fortsym_expr *source_coordinates[],
    const fortsym_expr *source_position[], const fortsym_expr *target_coordinates[],
    const fortsym_expr *target_position[], const fortsym_expr *forward[],
    const fortsym_expr *inverse[], const fortsym_expr *components[], size_t rank,
    const int variance[], int density_weight, fortsym_expr *out[],
    char *message, size_t capacity);
int fortsym_chart_map_form(
    fortsym_arena *arena, const fortsym_expr *source_coordinates[],
    const fortsym_expr *source_position[], const fortsym_expr *target_coordinates[],
    const fortsym_expr *target_position[], const fortsym_expr *forward[],
    const fortsym_expr *inverse[], const fortsym_expr *components[], size_t degree,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_map_compose(
    fortsym_arena *arena, const fortsym_expr *source_coordinates[],
    const fortsym_expr *source_position[], const fortsym_expr *middle_coordinates[],
    const fortsym_expr *middle_position[], const fortsym_expr *target_coordinates[],
    const fortsym_expr *target_position[], const fortsym_expr *first_forward[],
    const fortsym_expr *first_inverse[], const fortsym_expr *following_forward[],
    const fortsym_expr *following_inverse[], fortsym_expr *forward_out[],
    fortsym_expr *inverse_out[], char *message, size_t capacity);
int fortsym_chart_b_cov(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *vector[],
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_b_density(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *vector[],
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_b_flux_form(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *vector[],
    int orientation, fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_b_con_form(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *input[], size_t degree,
    int orientation, fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_b_density_form(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *input[], size_t degree,
    int orientation, fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_flux_normal_residual(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *vector[],
    int label_index, fortsym_expr **out, char *message, size_t capacity);
int fortsym_chart_straight_field_line_residual(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *vector[],
    int label_index, const fortsym_expr *rotational_transform,
    fortsym_expr **out, char *message, size_t capacity);
int fortsym_chart_clebsch_residuals(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *vector[],
    const fortsym_expr *alpha, const fortsym_expr *beta, int label_index,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_boozer_residuals(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *covariant[],
    int label_index, fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_hamada_residuals(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *vector[],
    int label_index, fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_h_cov(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *reluctivity[],
    const fortsym_expr *vector[], fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_chart_h_con(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *covariant[],
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_b_fourier(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *potential[],
    const fortsym_expr *mode, fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_chart_b_fourier_density(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *potential[],
    const fortsym_expr *mode, fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_chart_j_fourier(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *reluctivity[],
    const fortsym_expr *potential[], const fortsym_expr *mode,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_reluctivity_density_scalar(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *physical,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_reluctivity_density_matrix(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *physical[],
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_fourier_weak_form(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *reluctivity[], int mode,
    int *branch, int *trial_space, int *test_space, int *trial_components,
    int *test_components, int *boundary_trace, fortsym_expr *longitudinal_diffusion[],
    fortsym_expr **transverse_curl_coefficient,
    fortsym_expr *transverse_mass[], char *message, size_t capacity);
int fortsym_chart_fourier_source(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *current[], int mode,
    int *branch, int *components, fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_chart_fourier_load(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *input[], int trace,
    int mode, int *branch, int *components, fortsym_expr *out[],
    char *message, size_t capacity);
int fortsym_chart_fourier_longitudinal_flux(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *reluctivity[],
    const fortsym_expr *potential, int component, fortsym_expr **out,
    char *message, size_t capacity);
int fortsym_chart_fourier_transverse_flux(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *reluctivity[],
    const fortsym_expr *potential[], fortsym_expr **out, char *message,
    size_t capacity);
int fortsym_chart_fourier_longitudinal_boundary_flux(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *reluctivity[],
    const fortsym_expr *potential, const fortsym_expr *normal[],
    fortsym_expr **out, char *message, size_t capacity);
int fortsym_chart_fourier_transverse_boundary_flux(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *reluctivity[],
    const fortsym_expr *potential[], const fortsym_expr *normal[],
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_fourier_transverse_boundary_contraction(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *reluctivity[],
    const fortsym_expr *potential[], const fortsym_expr *normal[],
    const fortsym_expr *test[], fortsym_expr **out, char *message,
    size_t capacity);
int fortsym_chart_fourier_longitudinal_residual(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *reluctivity[],
    const fortsym_expr *potential, const fortsym_expr *current,
    fortsym_expr **out, char *message, size_t capacity);
int fortsym_chart_fourier_transverse_residual(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *reluctivity[],
    const fortsym_expr *potential[], const fortsym_expr *current[],
    const fortsym_expr *mode, fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_chart_current_compatibility(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *current[], int mode,
    fortsym_expr **out, char *message, size_t capacity);
int fortsym_metric_sqrtg(
    fortsym_arena *arena, const fortsym_expr *components[],
    const int signature[], int orientation, fortsym_expr **out,
    char *message, size_t capacity);
int fortsym_metric_volume_density(
    fortsym_arena *arena, const fortsym_expr *components[],
    const int signature[], int orientation, fortsym_expr **out,
    char *message, size_t capacity);
int fortsym_metric_surface_measure(
    fortsym_arena *arena, const fortsym_expr *components[],
    const int signature[], int orientation, int normal_index,
    fortsym_expr **out, char *message, size_t capacity);
/* `variance` is -1 for the covariant and +1 for the contravariant
 * Levi-Civita tensor. Output uses first-slot-fastest order and has 27 slots. */
int fortsym_metric_levi_civita(
    fortsym_arena *arena, const fortsym_expr *components[],
    const int signature[], int orientation, int variance, fortsym_expr *out[],
    char *message, size_t capacity);
int fortsym_metric_contravariant(
    fortsym_arena *arena, const fortsym_expr *components[],
    const int signature[], int orientation, fortsym_expr *out[],
    char *message, size_t capacity);
int fortsym_metric_inner(
    fortsym_arena *arena, const fortsym_expr *components[],
    const int signature[], int orientation, const fortsym_expr *left[],
    const fortsym_expr *right[], fortsym_expr **out, char *message,
    size_t capacity);
int fortsym_metric_grad(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *components[],
    const int signature[], int orientation, const fortsym_expr *scalar,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_metric_divergence(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *components[],
    const int signature[], int orientation, const fortsym_expr *vector[],
    fortsym_expr **out, char *message, size_t capacity);
int fortsym_metric_laplacian(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *components[],
    const int signature[], int orientation, const fortsym_expr *scalar,
    fortsym_expr **out, char *message, size_t capacity);
int fortsym_chart_form_star_metric(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *components[],
    const int signature[], int orientation, const fortsym_expr *input[],
    size_t degree, fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_form_codifferential_metric(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *components[],
    const int signature[], int orientation, const fortsym_expr *input[],
    size_t degree, fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_form_laplace_de_rham_metric(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *components[],
    const int signature[], int orientation, const fortsym_expr *input[],
    size_t degree, fortsym_expr *out[], char *message, size_t capacity);
int fortsym_spacetime_metric_sqrtg(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    fortsym_expr **out, char *message, size_t capacity);
int fortsym_spacetime_metric_contravariant(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_spacetime_metric_flat(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *vector[], fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_spacetime_metric_sharp(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *covector[], fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_spacetime_metric_grad(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *scalar, fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_spacetime_metric_divergence(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *vector[], fortsym_expr **out, char *message,
    size_t capacity);
int fortsym_spacetime_metric_laplacian(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *scalar, fortsym_expr **out, char *message,
    size_t capacity);
/* Typed spacetime tensors use the fixed four-coordinate ABI for transport,
 * with inactive lower-dimensional slots returned as zero handles. Input and
 * output component arrays therefore have `4**rank` entries, in
 * first-slot-fastest order. */
int fortsym_spacetime_tensor_raise(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *input[], size_t rank, const int variance[],
    int density_weight, size_t slot, fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_spacetime_tensor_lower(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *input[], size_t rank, const int variance[],
    int density_weight, size_t slot, fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_spacetime_tensor_density_factor(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *input[], size_t rank, const int variance[],
    int density_weight, const fortsym_expr *factor, fortsym_expr *out[],
    char *message, size_t capacity);
int fortsym_spacetime_tensor_permute(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *input[], size_t rank, const int variance[],
    int density_weight, const int order[], fortsym_expr *out[], char *message,
    size_t capacity);
/* Slots are one-based, matching the native Fortran API. */
int fortsym_spacetime_tensor_contract(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *input[], size_t rank, const int variance[],
    int density_weight, size_t first_slot, size_t second_slot,
    fortsym_expr *out[], char *message, size_t capacity);
/* Validate and declare one same-variance slot pair. The output components are
 * unchanged. Slots are one-based and symmetry is FORTSYM_SYMMETRIC or
 * FORTSYM_ANTISYMMETRIC. A false declaration is refused. */
int fortsym_spacetime_tensor_declare_symmetry(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *input[], size_t rank, const int variance[],
    int density_weight, size_t first_slot, size_t second_slot, int symmetry,
    fortsym_expr *out[], char *message, size_t capacity);
/* `antisymmetric` is zero for symmetrization and nonzero for
 * antisymmetrization. Slots are one-based. */
int fortsym_spacetime_tensor_symmetrize(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *input[], size_t rank, const int variance[],
    int density_weight, size_t first_slot, size_t second_slot,
    int antisymmetric, fortsym_expr *out[], char *message, size_t capacity);
int fortsym_spacetime_tensor_product(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *left[], size_t left_rank, const int left_variance[],
    int left_density_weight, const fortsym_expr *right[], size_t right_rank,
    const int right_variance[], int right_density_weight, fortsym_expr *out[],
    char *message, size_t capacity);
int fortsym_spacetime_tensor_covariant_diff(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *input[], size_t rank, const int variance[],
    int density_weight, fortsym_expr *out[], char *message, size_t capacity);
/* Contract the first upper slot with the covariant derivative slot. */
int fortsym_spacetime_tensor_covariant_divergence(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *input[], size_t rank, const int variance[],
    int density_weight, fortsym_expr *out[], char *message, size_t capacity);
/* Coordinate Lie derivative along an ordinary contravariant spacetime vector.
 * The tensor rank and slot variance are preserved. */
int fortsym_spacetime_tensor_lie(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *vector[], const fortsym_expr *input[], size_t rank,
    const int variance[], int density_weight, fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_spacetime_christoffel(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_spacetime_riemann(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_spacetime_ricci(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_spacetime_scalar_curvature(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    fortsym_expr **out, char *message, size_t capacity);
int fortsym_spacetime_einstein(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_spacetime_geodesic_residual(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *curve[], const fortsym_expr *parameter,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_spacetime_form_d(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *input[], size_t degree, fortsym_expr *out[],
    char *message, size_t capacity);
int fortsym_spacetime_form_volume(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_spacetime_form_from_tensor(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *input[], size_t rank, const int variance[],
    int density_weight, fortsym_expr *out[], char *message, size_t capacity);
int fortsym_spacetime_tensor_from_form(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *input[], size_t degree, fortsym_expr *out[],
    char *message, size_t capacity);
int fortsym_spacetime_form_closed(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *input[], size_t degree, int *verdict, char *message,
    size_t capacity);
int fortsym_spacetime_form_wedge(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *left[], size_t left_degree,
    const fortsym_expr *right[], size_t right_degree, fortsym_expr *out[],
    char *message, size_t capacity);
int fortsym_spacetime_form_star(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *input[], size_t degree, fortsym_expr *out[],
    char *message, size_t capacity);
int fortsym_spacetime_form_codifferential(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *input[], size_t degree, fortsym_expr *out[],
    char *message, size_t capacity);
int fortsym_spacetime_form_interior(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *vector[], const fortsym_expr *input[], size_t degree,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_spacetime_form_lie(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *vector[], const fortsym_expr *input[], size_t degree,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_spacetime_form_laplace_de_rham(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *input[], size_t degree, fortsym_expr *out[],
    char *message, size_t capacity);
int fortsym_spacetime_field_strength(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *potential[], fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_spacetime_gauge_transform(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *potential[], const fortsym_expr *chi,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_spacetime_maxwell_residual(
    fortsym_arena *arena, const fortsym_expr *components[], int dimension,
    const fortsym_expr *coordinates[], const int signature[], int orientation,
    const fortsym_expr *potential[], const fortsym_expr *current[],
    fortsym_expr *out[], char *message, size_t capacity);
/* Geometry tensor arrays use first-slot-fastest order, matching the native
 * `tensor_component` convention. The caller supplies an output array with
 * `3**rank` slots and releases each returned handle with fortsym_expr_free. */
int fortsym_chart_metric_covariant(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_chart_metric_contravariant(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_chart_christoffel(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_chart_covariant_diff(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *components[],
    size_t rank, const int variance[], int density_weight,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_covariant_divergence(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *components[],
    size_t rank, const int variance[], int density_weight,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_tensor_raise(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *components[],
    size_t rank, const int variance[], int density_weight, size_t slot,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_tensor_lower(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *components[],
    size_t rank, const int variance[], int density_weight, size_t slot,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_tensor_density(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *components[],
    size_t rank, const int variance[], int density_weight,
    int new_density_weight, fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_chart_tensor_density_factor(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *components[],
    size_t rank, const int variance[], int density_weight,
    const fortsym_expr *factor, fortsym_expr *out[], char *message,
    size_t capacity);
/* Convert between an exact weight-zero lower antisymmetric tensor and the
 * compact eight-mask three-dimensional differential-form representation. */
int fortsym_chart_form_from_tensor(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *components[],
    size_t rank, const int variance[], int density_weight,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_tensor_from_form(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *components[],
    size_t degree, fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_tensor_permute(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *components[],
    size_t rank, const int variance[], int density_weight, const int order[],
    fortsym_expr *out[], char *message, size_t capacity);
/* Slots are one-based, matching the native Fortran API. */
int fortsym_chart_tensor_contract(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *components[],
    size_t rank, const int variance[], int density_weight, size_t first_slot,
    size_t second_slot, fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_tensor_product(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *left_components[],
    size_t left_rank, const int left_variance[], int left_density_weight,
    const fortsym_expr *right_components[], size_t right_rank,
    const int right_variance[], int right_density_weight, fortsym_expr *out[],
    char *message, size_t capacity);
/* `antisymmetric` is zero for symmetrization and nonzero for
 * antisymmetrization. Slots are one-based, matching the native Fortran API. */
int fortsym_chart_tensor_symmetrize(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *components[],
    size_t rank, const int variance[], int density_weight, size_t first_slot,
    size_t second_slot, int antisymmetric, fortsym_expr *out[],
    char *message, size_t capacity);
/* Validate and declare one same-variance slot pair. The output components are
 * unchanged. Slots are one-based and symmetry is FORTSYM_SYMMETRIC or
 * FORTSYM_ANTISYMMETRIC. A false declaration is refused. */
int fortsym_chart_tensor_declare_symmetry(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *components[],
    size_t rank, const int variance[], int density_weight, size_t first_slot,
    size_t second_slot, int symmetry, fortsym_expr *out[], char *message,
    size_t capacity);
/* Coordinate Lie derivative along an ordinary contravariant vector tensor.
 * Both tensors use first-slot-fastest component order. */
int fortsym_chart_tensor_lie(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *vector_components[],
    size_t vector_rank, const int vector_variance[], int vector_density_weight,
    const fortsym_expr *components[], size_t rank, const int variance[],
    int density_weight, fortsym_expr *out[], char *message, size_t capacity);
/* Supplied affine connection coefficients use Gamma^a_bc and the same
 * first-slot-fastest order as tensor arrays. Torsion and nonmetricity return
 * rank-three arrays with variance (+1,-1,-1) and (-1,-1,-1), respectively. */
int fortsym_chart_connection_torsion(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *connection[],
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_connection_nonmetricity(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *connection[],
    const fortsym_expr *metric[], const int signature[], int orientation,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_connection_covariant_diff(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *connection[],
    const fortsym_expr *components[], size_t rank, const int variance[],
    int density_weight, fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_connection_covariant_divergence(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *connection[],
    const fortsym_expr *components[], size_t rank, const int variance[],
    int density_weight, fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_connection_riemann(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *connection[],
    int convention, fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_connection_geodesic_residual(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *connection[],
    const fortsym_expr *curve[], const fortsym_expr *parameter,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_riemann(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_chart_first_bianchi_residual(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_chart_second_bianchi_residual(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_chart_geodesic_residual(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *curve[],
    const fortsym_expr *parameter, fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_chart_ricci(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_chart_scalar_curvature(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], fortsym_expr **out, char *message,
    size_t capacity);
int fortsym_chart_einstein(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], fortsym_expr *out[], char *message,
    size_t capacity);
/* Differential-form arrays contain all eight basis masks. Mask k is the
 * coefficient of the ordered wedge basis represented by the bit mask k.
 * Unused masks for a form degree are zero. Returned handles are owned by the
 * caller and must be released element by element. */
int fortsym_chart_form_add(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *left[], size_t left_degree,
    const fortsym_expr *right[], size_t right_degree, fortsym_expr *out[],
    char *message, size_t capacity);
int fortsym_chart_form_subtract(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *left[], size_t left_degree,
    const fortsym_expr *right[], size_t right_degree, fortsym_expr *out[],
    char *message, size_t capacity);
int fortsym_chart_form_negate(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *input[], size_t degree,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_form_scale(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *input[], size_t degree,
    const fortsym_expr *factor, fortsym_expr *out[], char *message,
    size_t capacity);
int fortsym_chart_form_d(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *input[], size_t degree,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_form_wedge(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *left[], size_t left_degree,
    const fortsym_expr *right[], size_t right_degree, fortsym_expr *out[],
    char *message, size_t capacity);
int fortsym_chart_form_star(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *input[], size_t degree,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_form_codifferential(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *input[], size_t degree,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_form_laplace_de_rham(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *input[], size_t degree,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_form_interior(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *vector[],
    const fortsym_expr *input[], size_t degree, fortsym_expr *out[],
    char *message, size_t capacity);
int fortsym_chart_form_closed(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *input[], size_t degree,
    int *verdict, char *message, size_t capacity);
int fortsym_chart_form_lie(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *vector[],
    const fortsym_expr *input[], size_t degree, fortsym_expr *out[],
    char *message, size_t capacity);
int fortsym_chart_form_flat(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *vector[],
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_form_sharp(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], const fortsym_expr *input[], size_t degree,
    fortsym_expr *out[], char *message, size_t capacity);
int fortsym_chart_form_volume(
    fortsym_arena *arena, const fortsym_expr *coordinates[],
    const fortsym_expr *position[], int orientation, fortsym_expr *out[],
    char *message, size_t capacity);
int fortsym_zero_test(fortsym_arena *arena, const fortsym_expr *expression,
                      int *verdict, char *message, size_t capacity);
/* operation is one of "re", "im", "conjugate", "arg", "abs", or
 * "expand_complex". */
int fortsym_complex_operation(fortsym_arena *arena,
                              const fortsym_expr *expression,
                              const char *operation, fortsym_expr **out,
                              char *message, size_t capacity);

void fortsym_expr_free(fortsym_expr *expression);
int fortsym_expr_kind(const fortsym_expr *expression, int *kind,
                      char *message, size_t capacity);
/* `number` is one when the expression is numeric in SymPy's sense, including
 * numeric-only compound expressions, and zero for symbolic or Boolean ones. */
int fortsym_expr_is_number(const fortsym_expr *expression, int *number,
                           char *message, size_t capacity);
/* `verdict` uses enum fortsym_verdict: FORTSYM_ZERO_TRUE, FALSE, or UNKNOWN. */
int fortsym_expr_is_algebraic(const fortsym_expr *expression, int *verdict,
                              char *message, size_t capacity);
int fortsym_expr_arity(const fortsym_expr *expression, size_t *arity,
                       char *message, size_t capacity);
int fortsym_expr_argument(const fortsym_expr *expression, size_t index,
                          fortsym_expr **out, char *message, size_t capacity);
int fortsym_expr_equal(const fortsym_expr *left, const fortsym_expr *right,
                       int *equal, char *message, size_t capacity);
int fortsym_expr_node_count(const fortsym_expr *expression, size_t *count,
                            char *message, size_t capacity);
int fortsym_expr_operation_count(const fortsym_expr *expression, size_t *count,
                                 char *message, size_t capacity);
/* The output is name\0name\0...\0; `required` includes the final NUL. */
int fortsym_expr_free_symbols(const fortsym_expr *expression, char *buffer,
                              size_t capacity, size_t *required,
                              char *message, size_t message_capacity);
int fortsym_expr_text(const fortsym_expr *expression, char *buffer,
                      size_t capacity, size_t *required, char *message,
                      size_t message_capacity);
enum fortsym_kernel_target {
    FORTSYM_KERNEL_FORTRAN = 1,
    FORTSYM_KERNEL_CUDA = 2,
    FORTSYM_KERNEL_PYTHON = 3,
    FORTSYM_KERNEL_WARP = 4,
    FORTSYM_KERNEL_WARP_GRAD = 5,
    FORTSYM_KERNEL_JAX = 6,
    FORTSYM_KERNEL_JAX_GRAD = 7,
    FORTSYM_KERNEL_TORCH = 8,
    FORTSYM_KERNEL_TORCH_GRAD = 9,
    FORTSYM_KERNEL_FORTAD_RULE = 10
};

/* Emit one named scalar kernel through the FortGen IR backend: a Fortran
 * subroutine or a CUDA device function with real double inputs, in the given
 * order, and one real double output per expression; or a Python function
 * `def name(inputs):` returning one value or a tuple in output order, with
 * NumPy-broadcasting arithmetic and the imaginary unit as `1j`; or an NVIDIA
 * Warp `@wp.func`, with FORTSYM_KERNEL_WARP_GRAD followed by a
 * `@wp.func_grad` `<name>_vjp` from the exact derivatives; JAX and PyTorch
 * functions, the _GRAD targets with `jax.custom_vjp` or a
 * `torch.autograd.Function` from the exact derivatives; or, with
 * FORTSYM_KERNEL_FORTAD_RULE, Fortran tangent and adjoint routines with the
 * fortad call rule in the header. Every free
 * symbol must be an input; the imaginary unit outside Python, and functions
 * a target cannot spell, return FORTSYM_UNSUPPORTED with a diagnostic. All
 * outputs share one arena.
 * `generator` and `regenerate_command` fill the provenance banner; NULL or
 * empty selects a neutral default. `required` includes the final NUL.
 * Emitted source is not a proof of equivalence. */
int fortsym_emit_kernel(const char *name, int target,
                        const char *const input_names[], size_t input_count,
                        const char *const output_names[],
                        const fortsym_expr *const outputs[],
                        size_t output_count, const char *generator,
                        const char *regenerate_command, char *buffer,
                        size_t capacity,
                        size_t *required, char *message,
                        size_t message_capacity);
int fortsym_expr_name(const fortsym_expr *expression, char *buffer,
                      size_t capacity, size_t *required, char *message,
                      size_t message_capacity);
int fortsym_expr_exact_text(const fortsym_expr *expression, char *buffer,
                            size_t capacity, size_t *required, char *message,
                            size_t message_capacity);
int fortsym_expr_int_value(const fortsym_expr *expression, int64_t *value,
                           char *message, size_t capacity);
int fortsym_expr_real_value(const fortsym_expr *expression, double *value,
                            char *message, size_t capacity);

#ifdef __cplusplus
}
#endif

#endif /* FORTSYM_H */
