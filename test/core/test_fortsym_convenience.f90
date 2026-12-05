program test_fortsym_convenience
    use, intrinsic :: iso_fortran_env, only: int64
    use fortsym
    use fortsym_print, only: print_expr
    use fortsym_string, only: str_t, chars
    implicit none

    type(arena_t), target :: explicit_arena, concurrent_arena
    type(arena_t), pointer :: default_storage
    type(assumption_context_t) :: base_context, positive_context, nonnegative_context
    type(assumption_context_t) :: integer_context
    type(assumption_context_t) :: rational_context
    type(assumption_context_t) :: relation_context
    type(assumption_context_t) :: foreign_context
    type(expr_t) :: x, mu, sigma, best, xi, literal
    type(expr_t) :: bulk_mu, bulk_sigma, bulk_best, bulk_xi
    type(expr_t) :: explicit_mu, explicit_sigma, explicit_best, explicit_xi
    type(expr_t) :: concurrent_mu
    type(expr_t) :: explicit_expression, default_expression, mixed
    type(expr_t) :: sine, substituted, derivative, simplified, expanded, factored
    type(expr_t) :: series_value, series_expected, series_coefficient
    type(expr_t) :: huge_integer, exact_fraction, relation
    type(expr_t) :: substitution_old(2), substitution_new(2)
    type(expr_t) :: free_expression, pair(2), mapped(2)
    character(80) :: printed
    type(expr_t), allocatable :: roots(:)
    type(expr_t) :: linear_matrix(2, 2), linear_right_hand_side(2)
    type(expr_t), allocatable :: linear_values(:)
    type(expr_t) :: determinant_row_one(2), determinant_row_two(2)
    type(expr_t) :: determinant_rows(2), determinant_matrix
    type(expr_t) :: inverse_row, inverse_entry
    type(expr_t) :: transpose_row, transpose_entry
    type(expr_t) :: nullspace_row_one(3), nullspace_row_two(3)
    type(expr_t) :: nullspace_rows(2), nullspace_matrix
    type(expr_t) :: nullspace_vector, nullspace_entry
    type(expr_t) :: reduced_matrix, reduced_row, pivot_columns
    type(expr_t) :: product_row, product_entry
    type(expr_t) :: sum_row, sum_entry
    type(str_t), allocatable :: free_names(:)
    type(expr_t) :: stale
    type(context_t) :: ctx
    type(engine_result_t) :: result, zero_result
    type(expr_t) :: value
    logical :: good, exact_good, context_ok
    character(:), allocatable :: why
    integer :: failures, root_count

    failures = 0
    call explicit_arena%init()
    call concurrent_arena%init()
    explicit_mu = sym(explicit_arena, "mu")
    explicit_sigma = sym(explicit_arena, "sigma")
    explicit_best = sym(explicit_arena, "best")
    explicit_xi = sym(explicit_arena, "xi")
    explicit_expression = (explicit_best - explicit_xi - explicit_mu)/explicit_sigma
    concurrent_mu = sym(concurrent_arena, "mu")
    call check("explicit arenas remain independent", &
        .not. same_arena(explicit_mu, concurrent_mu), failures)

    call ctx%open()
    x = "x"
    mu = "mu"
    sigma = "sigma"
    best = "best"
    xi = "xi"
    default_expression = (best - xi - mu)/sigma

    call check("character assignment creates a symbol", &
        x%kind() == NK_SYM .and. chars(print_expr(x)) == "x", failures)
    literal = "x+y"
    call check("character assignment does not parse", &
        literal%kind() == NK_SYM, failures)
    call check("explicit and default routes have the same structure", &
        chars(print_expr(explicit_expression)) == &
        chars(print_expr(default_expression)), failures)

    call symbols("mu sigma best xi", bulk_mu, bulk_sigma, bulk_best, bulk_xi, &
        ok=good)
    call check("bulk symbol helper accepts four names", good, failures)
    call check("bulk helper preserves names", &
        chars(print_expr(bulk_best)) == "best", failures)

    default_storage => default_arena()
    call check("default and explicit constructors share the default arena", &
        same_arena(mu, sym(default_storage, "mu")), failures)
    huge_integer = exact(default_storage, "9223372036854775808", exact_good)
    call check("facade accepts arbitrary-precision integers", &
        exact_good .and. chars(huge_integer%exact_text()) == &
        "9223372036854775808", failures)
    exact_fraction = exact(default_storage, "6/-8", exact_good)
    call check("facade canonicalizes arbitrary-precision rationals", &
        exact_good .and. exact_fraction == rat(default_storage, -3_int64, 4_int64), &
        failures)
    mixed = mu + sigma
    call check("default expression participates in ordinary operators", &
        is_valid(mixed), failures)
    call check("facade exposes SymPy-style operation counting", &
        operation_count((mu + 1)**2) == 2, failures)
    free_expression = sin(mu) + sigma + pi_expr(default_storage)
    call free_symbols(free_expression, free_names)
    call check("facade exposes distinct free symbols", &
        size(free_names) == 2 .and. &
        contains_name(free_names, "mu") .and. &
        contains_name(free_names, "sigma"), failures)
    sine = sin(mu)
    call check("facade uses the intrinsic spelling for expression functions", &
        chars(print_expr(sine)) == "sin(mu)", failures)
    pair = [mu, sigma]
    mapped = 2*sin(pair)**2 + pair/sigma - 1
    call check("operators and functions act elementwise on arrays", &
        mapped(1) == 2*sin(mu)**2 + mu/sigma - 1 .and. &
        mapped(2) == 2*sin(sigma)**2 + sigma/sigma - 1, failures)
    write (printed, '(dt)') sine + mu
    call check("formatted output prints the expression", &
        trim(printed) == chars(print_expr(sine + mu)), failures)
    value = subs(mu + sigma, mu, sigma, ok=good)
    substituted = value
    call check("facade exposes structural substitution", &
        good .and. substituted == sigma + sigma, failures)
    substitution_old(1) = mu
    substitution_old(2) = sigma
    substitution_new(1) = sigma
    substitution_new(2) = mu
    value = subs(mu + 2*sigma, substitution_old, substitution_new, ok=good)
    call check("facade exposes simultaneous substitution", &
        good .and. value == sigma + 2*mu, failures)
    value = diff(mu*mu, mu, ok=good)
    derivative = value
    call check("facade exposes evaluated differentiation", &
        good .and. derivative == 2*mu, failures)
    value = simplify(mu + 0, ok=good)
    simplified = value
    call check("facade exposes native simplification", &
        good .and. simplified == mu, failures)
    value = expand((mu + 1)*(mu + 2), ok=good)
    expanded = value
    call check("facade exposes native expansion", &
        good .and. expanded == mu**2 + 3*mu + 2, failures)
    value = factor(mu**2 + 2*mu + 1, ok=good)
    factored = value
    call check("facade exposes native factorisation", &
        good .and. factored == (mu + 1)**2, failures)
    roots = solve((mu - 1)**2, mu, ok=good, message=why)
    root_count = size(roots)
    call check("facade exposes distinct verified roots", &
        good .and. root_count == 1 .and. roots(1) == num(default_storage, 1_int64), &
        failures)
    roots = solve((mu - 1)/(mu + 1), mu, ok=good, message=why)
    root_count = size(roots)
    call check("facade exposes verified rational roots", &
        good .and. root_count == 1 .and. roots(1) == num(default_storage, 1_int64), &
        failures)
    linear_matrix(1, 1) = num(default_storage, 1_int64)
    linear_matrix(1, 2) = num(default_storage, 2_int64)
    linear_matrix(2, 1) = num(default_storage, 3_int64)
    linear_matrix(2, 2) = num(default_storage, 4_int64)
    linear_right_hand_side(1) = num(default_storage, 5_int64)
    linear_right_hand_side(2) = num(default_storage, 6_int64)
    linear_values = linsolve(linear_matrix, linear_right_hand_side, ok=good, message=why)
    call check("facade exposes verified exact linsolve", &
        good .and. size(linear_values) == 2 .and. &
        linear_values(1) == num(default_storage, -4_int64) .and. &
        linear_values(2) == rat(default_storage, 9_int64, 2_int64), failures)
    determinant_row_one(1) = num(default_storage, 1_int64)
    determinant_row_one(2) = num(default_storage, 2_int64)
    determinant_row_two(1) = num(default_storage, 3_int64)
    determinant_row_two(2) = num(default_storage, 4_int64)
    determinant_rows(1) = func("List", determinant_row_one)
    determinant_rows(2) = func("List", determinant_row_two)
    determinant_matrix = func("List", determinant_rows)
    result = det(determinant_matrix)
    call check("facade exposes exact matrix determinant", &
        result%ok .and. result%value == num(default_storage, -2_int64), failures)
    result = rank(determinant_matrix)
    call check("facade exposes exact matrix rank", &
        result%ok .and. result%value == num(default_storage, 2_int64), failures)
    result = inv(determinant_matrix)
    inverse_row = result%value%arg(1)
    inverse_entry = inverse_row%arg(1)
    call check("facade exposes exact matrix inverse", &
        result%ok .and. inverse_entry == num(default_storage, -2_int64), failures)
    result = matrix_transpose(determinant_matrix)
    transpose_row = result%value%arg(1)
    transpose_entry = transpose_row%arg(2)
    call check("facade exposes exact matrix transpose", &
        result%ok .and. transpose_entry == num(default_storage, 3_int64), failures)
    nullspace_row_one(1) = num(default_storage, 1_int64)
    nullspace_row_one(2) = num(default_storage, 2_int64)
    nullspace_row_one(3) = num(default_storage, 3_int64)
    nullspace_row_two(1) = num(default_storage, 2_int64)
    nullspace_row_two(2) = num(default_storage, 4_int64)
    nullspace_row_two(3) = num(default_storage, 4_int64)
    nullspace_rows(1) = func("List", nullspace_row_one)
    nullspace_rows(2) = func("List", nullspace_row_two)
    nullspace_matrix = func("List", nullspace_rows)
    result = nullspace(nullspace_matrix)
    if (.not. result%ok) then
        call check("facade exposes exact matrix nullspace", .false., failures)
    else
        nullspace_vector = result%value%arg(1)
        nullspace_entry = nullspace_vector%arg(1)
        call check("facade exposes exact matrix nullspace", &
            result%value%nargs() == 1 .and. &
            nullspace_entry == num(default_storage, -2_int64), failures)
    end if
    result = rref(nullspace_matrix)
    if (.not. result%ok) then
        call check("facade exposes exact matrix RREF", .false., failures)
    else
        reduced_matrix = result%value%arg(1)
        reduced_row = reduced_matrix%arg(1)
        pivot_columns = result%value%arg(2)
        call check("facade exposes exact matrix RREF", &
            reduced_row%arg(3) == num(default_storage, 0_int64) .and. &
            pivot_columns%arg(1) == num(default_storage, 0_int64) .and. &
            pivot_columns%arg(2) == num(default_storage, 2_int64), failures)
    end if
    result = matrix_multiply(determinant_matrix, determinant_matrix)
    if (.not. result%ok) then
        call check("facade exposes exact matrix multiplication", .false., failures)
    else
        product_row = result%value%arg(1)
        product_entry = product_row%arg(1)
        call check("facade exposes exact matrix multiplication", &
            product_entry == num(default_storage, 7_int64), failures)
    end if
    result = matrix_add(determinant_matrix, determinant_matrix)
    if (.not. result%ok) then
        call check("facade exposes exact matrix addition", .false., failures)
    else
        sum_row = result%value%arg(1)
        sum_entry = sum_row%arg(1)
        call check("facade exposes exact matrix addition", &
            sum_entry == num(default_storage, 2_int64), failures)
    end if
    result = matrix_subtract(determinant_matrix, determinant_matrix)
    if (.not. result%ok) then
        call check("facade exposes exact matrix subtraction", .false., failures)
    else
        sum_row = result%value%arg(1)
        sum_entry = sum_row%arg(1)
        call check("facade exposes exact matrix subtraction", &
            sum_entry == num(default_storage, 0_int64), failures)
    end if
    result = matrix_negate(determinant_matrix)
    if (.not. result%ok) then
        call check("facade exposes exact matrix negation", .false., failures)
    else
        sum_row = result%value%arg(1)
        sum_entry = sum_row%arg(1)
        call check("facade exposes exact matrix negation", &
            sum_entry == num(default_storage, -1_int64), failures)
    end if
    result = matrix_divide(determinant_matrix, num(default_storage, 2_int64))
    if (.not. result%ok) then
        call check("facade exposes exact matrix division", .false., failures)
    else
        sum_row = result%value%arg(1)
        sum_entry = sum_row%arg(1)
        call check("facade exposes exact matrix division", &
            sum_entry == rat(default_storage, 1_int64, 2_int64), failures)
    end if
    value = series(exp(mu), mu, num(default_storage, 0_int64), 3, ok=good)
    series_value = value
    series_expected = 1 + mu + mu**2/2 + mu**3/6
    zero_result = zero_test(series_value - series_expected)
    call check("facade exposes bounded Taylor series", &
        good .and. zero_result%ok .and. &
        zero_result%verdict == VERDICT_TRUE, failures)
    value = series_coeff((mu + 2)**4, mu, num(default_storage, 0_int64), 2, ok=good)
    series_coefficient = value
    call check("facade exposes exact Taylor coefficients", &
        good .and. series_coefficient == num(default_storage, 24_int64), &
        failures)
    value = series(1/mu, mu, num(default_storage, 0_int64), 2, ok=good)
    call check("facade refuses singular Taylor coefficients", .not. good, failures)
    value = re_part(i_expr(default_storage), ok=good)
    call check("facade exposes the real-part operation", &
        good .and. value == num(default_storage, 0_int64), failures)
    value = im_part(i_expr(default_storage), ok=good)
    call check("facade exposes the imaginary-part operation", &
        good .and. value == num(default_storage, 1_int64), failures)
    value = conjugate(i_expr(default_storage), ok=good)
    zero_result = zero_test(value + i_expr(default_storage))
    call check("facade conjugation has the independent inverse identity", &
        good .and. zero_result%ok .and. &
        zero_result%verdict == VERDICT_TRUE, &
        failures)
    value = arg_of(num(default_storage, -1_int64), ok=good)
    call check("facade exposes the principal argument", &
        good .and. value == pi_expr(default_storage), failures)
    value = abs_of(i_expr(default_storage), ok=good)
    call check("facade exposes the complex modulus", &
        good .and. value == num(default_storage, 1_int64), failures)
    value = abs_of(num(default_storage, 2_int64) + i_expr(default_storage), ok=good)
    call check("complex modulus keeps exact rectangular values", &
        good .and. value == sqrt(num(default_storage, 5_int64)), failures)
    value = abs_of(mu, ok=good)
    call check("native complex modulus refuses unknown reality", .not. good, failures)
    value = complex_expand(i_expr(default_storage), ok=good)
    call check("facade exposes rectangular complex expansion", &
        good .and. value == i_expr(default_storage), failures)
    value = complex_expand(exp(i_expr(default_storage)), ok=good)
    call check("complex expansion preserves the principal exponential form", &
        good .and. value == cos(num(default_storage, 1_int64)) + &
        i_expr(default_storage)*sin(num(default_storage, 1_int64)), failures)
    value = complex_expand(oo_expr(default_storage), ok=good)
    call check("complex expansion preserves positive infinity", &
        good .and. value == oo_expr(default_storage), failures)
    value = complex_expand(zoo_expr(default_storage), ok=good)
    call check("complex expansion maps complex infinity to undefined", &
        good .and. value == nan_expr(default_storage), failures)
    value = complex_expand(nan_expr(default_storage), ok=good)
    call check("complex expansion preserves undefined", &
        good .and. value == nan_expr(default_storage), failures)
    value = complex_expand(mu, ok=good)
    call check("native complex expansion refuses unknown reality", .not. good, failures)
    value = re_part(mu, ok=good)
    call check("facade refuses unknown complex reality", .not. good, failures)
    value = subs(explicit_mu + explicit_sigma, explicit_mu, explicit_sigma, ok=good)
    substituted = value
    call check("explicit arena uses facade substitution", &
        good .and. substituted == explicit_sigma + explicit_sigma, failures)
    value = diff(concurrent_mu*concurrent_mu, concurrent_mu, ok=good)
    call check("independent arenas can be interleaved", &
        good .and. value == 2*concurrent_mu, failures)
    value = diff(explicit_mu*explicit_mu, explicit_mu, ok=good)
    derivative = value
    call check("explicit arena uses facade differentiation", &
        good .and. derivative == 2*explicit_mu, failures)
    value = simplify(explicit_mu + 0, ok=good)
    simplified = value
    call check("explicit arena uses facade simplification", &
        good .and. simplified == explicit_mu, failures)
    value = expand((explicit_mu + 1)*(explicit_mu + 2), ok=good)
    expanded = value
    call check("explicit arena uses facade expansion", &
        good .and. expanded == explicit_mu**2 + 3*explicit_mu + 2, failures)
    value = factor(explicit_mu**2 + 2*explicit_mu + 1, ok=good)
    factored = value
    call check("explicit arena uses facade factorisation", &
        good .and. factored == (explicit_mu + 1)**2, failures)

    base_context = make_assumption_context(explicit_arena)
    positive_context = with_assumption(base_context, positive(explicit_mu), context_ok)
    call check("value-style context accepts same-arena fact", context_ok, failures)
    value = simplify(sqrt(explicit_mu**2), assumptions=base_context, ok=good)
    call check("base context stays assumption-free", &
        good .and. value == sqrt(explicit_mu**2), failures)
    value = simplify(sqrt(explicit_mu**2), assumptions=positive_context, ok=good)
    call check("derived positive context is isolated and effective", &
        good .and. value == explicit_mu, failures)
    value = refine(sqrt(explicit_mu**2), positive_context, ok=good)
    call check("facade refine uses an explicit context", &
        good .and. value == explicit_mu, failures)
    relation = greater(explicit_mu, num(explicit_arena, 1_int64))
    relation_context = with_assumption(base_context, relation, context_ok)
    call check("value-style context accepts a bounded lower relation", &
        context_ok, failures)
    value = refine(sqrt(explicit_mu**2), relation_context, ok=good)
    call check("bounded lower relation refines through the facade", &
        good .and. value == explicit_mu, failures)
    relation = greater(explicit_mu, num(explicit_arena, -1_int64))
    relation_context = with_assumption(base_context, relation, context_ok)
    call check("unsupported lower relation is refused", .not. context_ok, failures)
    relation = greater(concurrent_mu, num(concurrent_arena, 0_int64))
    relation_context = with_assumption(base_context, relation, context_ok)
    call check("foreign relation is refused", .not. context_ok, failures)
    nonnegative_context = with_assumption(base_context, &
        nonnegative(explicit_sigma), context_ok)
    call check("second derived context accepts same-arena fact", context_ok, failures)
    value = simplify(sqrt(explicit_sigma**2), assumptions=nonnegative_context, ok=good)
    call check("derived nonnegative context is independent", &
        good .and. value == explicit_sigma, failures)
    integer_context = with_assumption(base_context, &
        integer_valued(explicit_mu), context_ok)
    call check("value-style context accepts integer fact", context_ok, failures)
    integer_context = with_assumption(integer_context, &
        positive_integer(explicit_sigma), context_ok)
    call check("value-style context accepts positive integer shorthand", &
        context_ok, failures)
    rational_context = with_assumption(base_context, &
        rational_valued(explicit_mu), context_ok)
    call check("value-style context accepts rational fact", context_ok, failures)
    value = re_part(explicit_mu, assumptions=positive_context, ok=good)
    call check("real-part facade accepts explicit assumptions", &
        good .and. value == explicit_mu, failures)
    value = im_part(explicit_mu, assumptions=positive_context, ok=good)
    call check("imaginary-part facade uses explicit reality", &
        good .and. value == num(explicit_arena, 0_int64), failures)
    value = conjugate(explicit_mu, assumptions=positive_context, ok=good)
    call check("conjugation facade uses explicit reality", &
        good .and. value == explicit_mu, failures)
    result = zero_test(sqrt(explicit_mu**2) - explicit_mu, &
        assumptions=positive_context)
    call check("zero query accepts an explicit context", &
        result%ok .and. result%verdict == VERDICT_TRUE, failures)
    value = diff(explicit_mu**2, explicit_mu, assumptions=positive_context, ok=good)
    call check("differentiation accepts an explicit context", &
        good .and. value == 2*explicit_mu, failures)
    foreign_context = make_assumption_context(concurrent_arena)
    value = simplify(sqrt(explicit_mu**2), assumptions=foreign_context, ok=good, &
        message=why)
    call check("foreign explicit context is refused", &
        .not. good .and. why == &
        "simplify: assumptions belong to a different arena", failures)
    result = zero_test(mu - mu)
    call check("facade zero query proves an identity", &
        result%ok .and. result%verdict == VERDICT_TRUE, failures)
    result = zero_test(num(default_storage, 7))
    call check("facade zero query proves a nonzero literal", &
        result%ok .and. result%verdict == VERDICT_FALSE, failures)
    result = zero_test(sin(mu))
    call check("facade zero query preserves unknown", &
        result%ok .and. result%verdict == VERDICT_UNKNOWN, failures)
    value = subs(mu, mu, explicit_mu, ok=good, message=why)
    call check("facade reports cross-arena substitution refusal", &
        .not. good .and. .not. is_valid(value) .and. &
        why == "subs: expressions belong to different arenas", &
        failures)

    call check("products fold exact numbers and drop a one", &
        mu*1 == mu .and. 2*(3*mu) == 6*mu .and. mu/2*2 == mu, failures)
    call check("sums fold exact numbers and drop a zero", &
        (mu + 1) + 2 == mu + 3 .and. mu + 0 == mu .and. &
        rat(1, 2) + rat(1, 3) == rat(5, 6), failures)
    call check("powers fold exact numbers and the exponents one and zero", &
        num(2)**3 == num(8) .and. mu**1 == mu .and. mu**0 == num(1) .and. &
        num(1)**rat(1, 2) == num(1), failures)
    call check("sums and products with symbols stay structural", &
        .not. (mu - mu == num(0)) .and. .not. (0*mu == num(0)) .and. &
        .not. (num(1)**oo_expr() == num(1)), failures)
    call check("diff takes the order of the derivative", &
        same(diff(mu**4, mu, 2), 12*mu**2), failures)
    call check("subs replaces a list of expressions at once", &
        same(subs(mu + 2*sigma, [mu, sigma], [sigma, mu]), sigma + 2*mu), failures)
    call check("integrate finds a verified antiderivative", &
        same(integrate(mu*exp(mu), mu), (mu - 1)*exp(mu)), failures)
    call check("integrate evaluates a definite integral", &
        same(integrate(mu**2, mu, num(0), num(1)), rat(1, 3)), failures)
    call check("integrate takes an infinite bound", &
        same(integrate(exp(-mu), mu, num(0), oo_expr()), num(1)), failures)
    call check("limit removes a removable singularity", &
        same(limit(sin(mu)/mu, mu, num(0)), num(1)), failures)
    call check("limit at infinity compares degrees", &
        same(limit((2*mu**2 + 1)/(mu**2 - 3), mu, oo_expr()), num(2)), failures)
    value = limit(1/mu, mu, num(0), ok=good)
    call check("limit refuses a pole with different one-sided limits", .not. good, &
        failures)
    call check("product evaluates a finite product", &
        same(product(mu, mu, num(1), num(5)), num(120)), failures)
    call check("cancel removes a common factor", &
        same(cancel((mu**2 - 1)/(mu - 1)), mu + 1), failures)
    call check("apart splits into partial fractions", &
        same(apart(1/(mu**2 - 1), mu), rat(1, 2)/(mu - 1) - rat(1, 2)/(mu + 1)), &
        failures)
    call check("together combines over a common denominator", &
        same(together(1/mu + 1/(mu + 1)), (2*mu + 1)/(mu*(mu + 1))), failures)
    call check("collect groups by powers", &
        same(collect(sigma*mu + mu + sigma*mu**2, mu), &
        sigma*mu**2 + (sigma + 1)*mu), failures)
    roots = solve(mu**2 - 2, mu)
    call check("solve returns the roots as an array", size(roots) == 2 .and. &
        same(roots(1)*roots(2), num(-2)), failures)
    roots = solve(exp(mu) + mu, mu, ok=good, message=why)
    call check("solve reports an unsupported equation through ok and message", &
        .not. good .and. size(roots) == 0 .and. len(why) > 0, failures)

    stale = mu
    call ctx%close()
    call ctx%close()
    call check("closing the context invalidates old handles", &
        .not. is_valid(mixed) .and. .not. is_valid(stale), failures)
    call ctx%open()
    mu = "mu"
    call check("a reopened context starts afresh", &
        is_valid(mu) .and. .not. is_valid(stale), failures)
    call check("the context arena pointer remains usable after reopening", &
        associated(default_storage) .and. &
        same_arena(mu, sym(default_storage, "mu")), failures)

    if (failures /= 0) error stop failures
    write (*, '(a)') "PASS fortsym convenience API"

contains

    subroutine check(label, condition, failures)
        character(*), intent(in) :: label
        logical, intent(in) :: condition
        integer, intent(inout) :: failures
        if (condition) then
            write (*, '(a)') "PASS "//label
        else
            write (*, '(a)') "FAIL "//label
            failures = failures + 1
        end if
    end subroutine check

    !> Whether a and b have the same value, decided by the zero test.
    logical function same(a, b)
        type(expr_t), intent(in) :: a, b
        type(engine_result_t) :: verdict

        verdict = zero_test(a - b)
        same = verdict%ok .and. verdict%verdict == VERDICT_TRUE
    end function same

    logical function contains_name(names, wanted)
        type(str_t), intent(in) :: names(:)
        character(*), intent(in) :: wanted
        integer :: k
        contains_name = .false.
        do k = 1, size(names)
            if (chars(names(k)) == wanted) then
                contains_name = .true.
                return
            end if
        end do
    end function contains_name

end program test_fortsym_convenience
