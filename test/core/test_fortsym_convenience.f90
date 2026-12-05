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
    type(expr_t) :: x, mu, sigma, best, xi, literal, unknown, trig_input
    integer(int64) :: clock_start, clock_end, clock_rate
    type(expr_t) :: bulk_mu, bulk_sigma, bulk_best, bulk_xi
    type(expr_t) :: explicit_mu, explicit_sigma, explicit_best, explicit_xi
    type(expr_t) :: concurrent_mu
    type(expr_t) :: explicit_expression, default_expression, mixed
    type(expr_t) :: sine, substituted, derivative, simplified, expanded, factored
    type(expr_t) :: series_value, series_expected, series_coefficient
    type(expr_t) :: huge_integer, exact_fraction, relation
    type(expr_t) :: substitution_old(2), substitution_new(2)
    type(expr_t) :: free_expression, pair(2), mapped(2)
    type(expr_t) :: a2(2, 2), a23(2, 3)
    type(expr_t), allocatable :: inverse(:, :), basis(:, :), reduced(:, :), squared(:, :)
    integer, allocatable :: pivots(:)
    character(80) :: printed
    type(expr_t), allocatable :: roots(:)
    type(expr_t) :: linear_matrix(2, 2), linear_right_hand_side(2)
    type(expr_t), allocatable :: linear_values(:)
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
    value = simplify(2*sin(mu)**2 + cos(mu)**2, ok=good)
    call check("simplify writes a sin/cos square sum in the smaller form", &
        good .and. value == sin(mu)**2 + 1, failures)
    value = simplify(1 - cos(mu)**2, ok=good)
    call check("simplify turns 1 - cos**2 into sin**2", &
        good .and. value == sin(mu)**2, failures)
    value = simplify(tan(mu)*cos(mu), ok=good)
    call check("simplify cancels cos against tan", good .and. value == sin(mu), failures)
    value = simplify(sigma**(mu + 1)/sigma**mu, ok=good)
    call check("simplify adds symbolic exponents of one base", &
        good .and. value == sigma, failures)
    call check("simplify cancels factorials with an integer shift", &
        simplify(func("factorial", [mu + 3])/func("factorial", [mu + 1])) == &
        simplify((mu + 2)*(mu + 3)), failures)
    call check("simplify cancels gamma functions with an integer shift", &
        simplify(simplify(gamma(mu)/gamma(mu + 2))*mu*(mu + 1)) == num(1), failures)
    call check("simplify identifies factorial(mu) with gamma(mu + 1)", &
        simplify(gamma(mu + 1)/func("factorial", [mu])) == num(1), failures)
    value = simplify((1/num(2)**(mu + 1))/(1/num(2)**mu), ok=good)
    call check("simplify folds a numeric base with symbolic exponents", &
        good .and. value == rat(1, 2), failures)
    ! The trigonometric forms are tried without expanding powers of sums,
    ! whose expansion has thousands of terms: 7 s before, well below 1 s now.
    call system_clock(clock_start, clock_rate)
    value = simplify((sin(mu) + cos(sigma) + sin(xi) + 1)**6* &
        (cos(mu) + sin(sigma) + cos(xi))**6, ok=good)
    call system_clock(clock_end)
    call check("simplify skips the trigonometric forms of a large expansion", &
        good .and. real(clock_end - clock_start)/real(clock_rate) < 1.0, failures)
    value = limit(1/mu, mu, num(0), "-", ok=good)
    call check("limit of a pole from below", good .and. value == -oo_expr(), failures)
    value = limit(1/mu, mu, num(0), ok=good)
    call check("two-sided limit refused where the one-sided limits differ", &
        .not. good, failures)
    value = limit(mu*log(mu), mu, num(0), "+", ok=good)
    call check("limit of x*log(x) from above", good .and. value == num(0), failures)
    value = limit((1 + 1/mu)**mu, mu, oo_expr(), ok=good)
    call check("limit of (1 + 1/x)**x is e", good .and. value == e_expr(default_storage), failures)
    value = limit(sqrt(mu**2 + mu) - mu, mu, oo_expr(), ok=good)
    call check("limit of sqrt(x**2 + x) - x is 1/2", good .and. value == rat(1, 2), &
        failures)
    value = limit(tan(mu), mu, pi_expr(default_storage)/2, "-", ok=good)
    call check("limit of tan at its pole from below", good .and. value == oo_expr(), &
        failures)
    value = summation(1/mu**2, mu, num(1), oo_expr(), ok=good)
    call check("summation of 1/k**2 to infinity is pi**2/6", &
        good .and. value == pi_expr(default_storage)**2/6, failures)
    value = summation(1/(4*mu**2 - 1), mu, num(1), oo_expr(), ok=good)
    call check("summation telescopes with half-integer shifts", &
        good .and. value == rat(1, 2), failures)
    value = summation(sigma**mu/gamma(mu + 1), mu, num(0), oo_expr(), ok=good)
    call check("summation of x**k/k! is exp(x)", good .and. value == exp(sigma), failures)
    value = summation((-1/num(2))**mu, mu, num(0), oo_expr(), ok=good)
    call check("summation of a geometric series", good .and. value == rat(2, 3), failures)
    value = summation(1/mu, mu, num(1), oo_expr(), ok=good)
    call check("summation of the harmonic series diverges", &
        good .and. value == oo_expr(), failures)
    roots = solve(exp(2*mu) - 3*exp(mu) + 2, mu, ok=good)
    call check("solve substitutes y = exp(x)", good .and. size(roots) == 2, failures)
    if (good .and. size(roots) == 2) call check("roots of exp(2x) - 3 exp(x) + 2", &
        roots(1) == num(0) .and. roots(2) == log(num(2)), failures)
    roots = solve(sin(mu) - rat(1, 2), mu, ok=good)
    call check("solve gives both principal solutions of sin(x) = 1/2", &
        good .and. size(roots) == 2, failures)
    if (good .and. size(roots) == 2) call check("solutions of sin(x) = 1/2", &
        roots(1) == pi_expr(default_storage)/6 .and. &
        roots(2) == 5*pi_expr(default_storage)/6, failures)
    roots = solve(log(mu) - 1, mu, ok=good)
    call check("solve inverts log", good .and. size(roots) == 1, failures)
    value = limit(1/mu, mu, num(0), ok=good)
    call check("a refused value prints as <invalid>", &
        .not. good .and. chars(print_expr(value)) == "<invalid>", failures)
    value = simplify(exp(-mu)*exp(2*mu), ok=good)
    call check("simplify merges products of exponentials", &
        good .and. value == exp(mu), failures)
    value = simplify(exp(mu)*exp(-mu), ok=good)
    call check("exp(x)*exp(-x) simplifies to 1", good .and. value == num(1), failures)
    unknown = func("f", [mu])
    roots = dsolve(diff(unknown, mu, 2) + unknown, unknown, mu, ok=good)
    call check("dsolve gives the cos/sin basis of f'' + f = 0", good .and. &
        size(roots) == 1, failures)
    if (good) call check("solution of f'' + f = 0", roots(1) == &
        sym("C1")*cos(mu) + sym("C2")*sin(mu), failures)
    roots = dsolve(diff(unknown, mu, 2) + unknown, unknown, mu, num(0), &
        [num(0), num(1)], ok=good)
    call check("dsolve fixes the constants by initial values", good .and. &
        size(roots) == 1, failures)
    if (good) call check("f'' + f = 0, f(0) = 0, f'(0) = 1 gives sin", &
        roots(1) == sin(mu), failures)
    roots = dsolve(equal(diff(unknown, mu), unknown**2), unknown, mu, ok=good)
    call check("dsolve separates f' = f**2", good .and. size(roots) == 1, failures)
    if (good) call check("solution of f' = f**2", &
        roots(1) == -1/(sym("C1") + mu), failures)
    roots = dsolve(diff(unknown, mu, 2) - 2*diff(unknown, mu) + unknown, unknown, mu, &
        ok=good)
    call check("dsolve handles a repeated characteristic root", good .and. &
        size(roots) == 1, failures)
    roots = dsolve(diff(unknown, mu, 2) + unknown - mu, unknown, mu, ok=good)
    call check("dsolve adds a particular solution by variation of parameters", &
        good .and. size(roots) == 1, failures)
    if (good) call check("solution of f'' + f = x", roots(1) == &
        mu + sym("C1")*cos(mu) + sym("C2")*sin(mu), failures)
    roots = dsolve(mu**2*diff(unknown, mu, 2) + mu*diff(unknown, mu) - unknown, unknown, &
        mu, ok=good)
    call check("dsolve solves an Euler-Cauchy equation", good .and. size(roots) == 1, &
        failures)
    if (good) call check("solution of x**2 f'' + x f' - f = 0", &
        roots(1) == sym("C1")*mu + sym("C2")/mu, failures)
    roots = dsolve(diff(unknown, mu) - unknown/mu + unknown**2, unknown, mu, ok=good)
    call check("dsolve solves a Bernoulli equation", good .and. size(roots) == 1, &
        failures)
    roots = dsolve(2*mu + unknown + (mu + 2*unknown)*diff(unknown, mu), unknown, mu, &
        ok=good)
    call check("dsolve solves an exact equation", good .and. size(roots) == 2, failures)
    value = factorial(num(5))
    call check("factorial evaluates integers", value == num(120), failures)
    call check("use fortsym leaves the intrinsic dim", dim(5, 3) == 2, failures)
    value = simplify(exp(mu)**2, ok=good)
    call check("simplify writes exp(x)**2 as exp(2*x)", good .and. value == exp(2*mu), &
        failures)
    ! FortFEM's tanh-sinh node: rewriting sin**2 as 1 - cos**2 gives fewer
    ! shared nodes but more operations, and must not be chosen.
    trig_input = sigma + sin(mu)**2*(xi - sigma)
    value = simplify(trig_input, ok=good)
    call check("the trigonometric forms never add operations", good .and. &
        value%operation_count() <= trig_input%operation_count(), failures)
    value = factor(mu**2 - sigma**2, ok=good)
    call check("factor splits a polynomial in two variables", &
        good .and. value == (mu - sigma)*(mu + sigma), failures)
    value = factor(mu**4 - 5*mu**2 + 6, ok=good)
    call check("factor splits a quartic into two irreducible quadratics", &
        good .and. value == (mu**2 - 2)*(mu**2 - 3), failures)
    value = factor(mu**4 + 1, ok=good)
    call check("factor proves x**4 + 1 irreducible", good .and. value == mu**4 + 1, &
        failures)
    value = series(1/sin(mu), mu, num(0), 3, ok=good)
    call check("series gives the Laurent expansion of 1/sin(x)", good .and. &
        expand(value - (1/mu + mu/6 + 7*mu**3/360)) == num(0), failures)
    value = series(sqrt(mu**2 + 1), mu, oo_expr(), 3, ok=good)
    call check("series gives the asymptotic expansion at infinity", good .and. &
        expand(value - (mu + 1/(2*mu) - 1/(8*mu**3))) == num(0), failures)
    value = series(mu*log(mu)/(1 - mu), mu, num(0), 2, ok=good)
    call check("series keeps logarithms in the coefficients", good .and. &
        expand(value - (mu*log(mu) + mu**2*log(mu))) == num(0), failures)
    value = simplify(mu - (mu + 1/mu), ok=good)
    call check("simplify opens a negated sum that cancels", good .and. value == -1/mu, &
        failures)
    roots = solve(mu**2 - 2*sigma*mu + sigma**2, mu, ok=good)
    call check("solve a quadratic with a symbolic double root", good .and. &
        size(roots) == 1, failures)
    if (good) call check("double root of (x - s)**2", roots(1) == sigma, failures)
    roots = solve(sigma*mu**2 - 1, mu, ok=good)
    call check("solve a quadratic with symbolic coefficients", good .and. &
        size(roots) == 2, failures)
    block
        type(expr_t) :: sym2(2, 2), jordan_input(3, 3), spd(2, 2), singular(2, 2)
        type(expr_t), allocatable :: values(:), vectors(:, :), p(:, :), d(:, :), l(:, :)
        integer, allocatable :: multiplicities(:)
        sym2 = reshape([num(2), num(1), num(1), num(2)], [2, 2])
        values = eigenvals(sym2, multiplicities, ok=good)
        call check("eigenvals of [[2, 1], [1, 2]] are 1 and 3", good .and. &
            size(values) == 2, failures)
        if (good .and. size(values) == 2) call check("eigenvalues 1 and 3", &
            values(1) == num(1) .and. values(2) == num(3), failures)
        vectors = eigenvects(sym2, ok=good)
        call check("eigenvects give one vector per eigenvalue", good .and. &
            size(vectors, 2) == 2, failures)
        call check("charpoly of [[2, 1], [1, 2]]", &
            charpoly(sym2, mu) == mu**2 - 4*mu + 3, failures)
        jordan_input = reshape([num(2), num(0), num(0), num(1), num(2), num(0), num(0), &
            num(0), num(3)], [3, 3])
        call jordan_form(jordan_input, p, d, ok=good)
        call check("jordan_form keeps a 2x2 block", good .and. d(1, 2) == num(1) .and. &
            d(2, 2) == num(2) .and. d(3, 3) == num(3), failures)
        call diagonalize(jordan_input, p, d, ok=good)
        call check("diagonalize refuses a defective matrix", .not. good, failures)
        spd = reshape([num(4), num(2), num(2), num(3)], [2, 2])
        l = cholesky(spd, ok=good)
        call check("cholesky of [[4, 2], [2, 3]]", good .and. l(1, 1) == num(2) .and. &
            l(2, 1) == num(1) .and. l(2, 2) == sqrt(num(2)), failures)
        ! A singular matrix with irrational entries: the rational elimination
        ! reported an empty null space.
        singular = reshape([num(1) - sqrt(num(2)), num(1), num(1), &
            num(-1) - sqrt(num(2))], [2, 2])
        vectors = nullspace(singular, ok=good)
        call check("nullspace with sqrt(2) entries has one vector", good .and. &
            size(vectors, 2) == 1, failures)
    end block
    value = simplify(sqrt(num(8)), ok=good)
    call check("simplify takes square factors out of a root", &
        good .and. value == 2*sqrt(num(2)), failures)
    value = simplify(1/sqrt(num(2)), ok=good)
    call check("simplify rationalises 1/sqrt(2)", good .and. value == sqrt(num(2))/2, &
        failures)
    value = simplify(1/(sqrt(num(2)) - 1), ok=good)
    call check("simplify rationalises 1/(sqrt(2) - 1)", &
        good .and. value == sqrt(num(2)) + 1, failures)
    value = expand((mu + 1)*(mu + 2), ok=good)
    expanded = value
    call check("facade exposes native expansion", &
        good .and. expanded == mu**2 + 3*mu + 2, failures)
    value = factor(mu**2 + 2*mu + 1, ok=good)
    factored = value
    call check("facade exposes native factorisation", &
        good .and. factored == (mu + 1)**2, failures)
    value = factor(mu**3/3 + mu**2/2 + mu/6, ok=good)
    call check("factor gives integer primitive factors", &
        good .and. chars(print_expr(value)) == "mu*(mu + 1)*(2*mu + 1)/6", failures)
    value = simplify(9*mu**2 - 3*mu, ok=good)
    call check("simplify keeps monic factors, one multiplication less each", &
        good .and. chars(print_expr(value)) == "9*mu*(mu - 1/3)", failures)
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
    a2 = reshape([num(1), num(3), num(2), num(4)], [2, 2])
    call check("facade exposes exact matrix determinant", det(a2) == num(-2), failures)
    call check("facade exposes exact matrix rank", rank(a2) == 2, failures)
    inverse = inv(a2)
    call check("facade exposes exact matrix inverse", &
        inverse(1, 1) == num(-2) .and. inverse(1, 2) == num(1) .and. &
        inverse(2, 1) == rat(3, 2) .and. inverse(2, 2) == rat(-1, 2), failures)
    call check("the intrinsic transpose applies to expression matrices", &
        all(transpose(a2) == reshape([num(1), num(2), num(3), num(4)], [2, 2])), &
        failures)
    a23 = reshape([num(1), num(2), num(2), num(4), num(3), num(4)], [2, 3])
    basis = nullspace(a23)
    call check("facade exposes exact matrix nullspace", &
        size(basis, 1) == 3 .and. size(basis, 2) == 1 .and. &
        basis(1, 1) == num(-2) .and. basis(2, 1) == num(1) .and. &
        basis(3, 1) == num(0), failures)
    reduced = rref(a23, pivots)
    call check("facade exposes exact matrix RREF", &
        reduced(1, 3) == num(0) .and. all(pivots == [1, 3]), failures)
    squared = matmul(a2, a2)
    call check("facade exposes exact matrix multiplication", &
        squared(1, 1) == num(7) .and. squared(2, 2) == num(22), failures)
    call check("matrix sums and scalar multiples are elementwise", &
        all(a2 + a2 == 2*a2) .and. (a2(1, 1)/2) == rat(1, 2), failures)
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
    call check("series of a pole is its Laurent term", good .and. value == 1/mu, failures)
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
    call check("evalf gives the real value of a closed expression", &
        abs(evalf(sqrt(num(2)) + pi_expr()) - (sqrt(2.0d0) + 4*atan(1.0d0))) < 1.0d-14, &
        failures)
    call check("latex puts the coefficient first and divides by its denominator", &
        latex(3*mu*sigma/4) == "\frac{3\,\mu\,\sigma}{4}" .and. &
        latex(-mu/(2*sigma**2)) == "-\frac{\mu}{2\,\sigma^{2}}", failures)
    call check("diff takes the order of the derivative", &
        same(diff(mu**4, mu, 2), 12*mu**2), failures)
    call check("simplify applies sin**2 + cos**2 = 1", &
        simplify(sin(mu)**2 + cos(mu)**2) == num(1) .and. &
        simplify(sigma**2*cos(mu)**2 + sigma**2*sin(mu)**2) == sigma**2 .and. &
        simplify(1/(cos(mu)**2 + sin(mu)**2)) == num(1) .and. &
        simplify(sigma**2/(sigma**2*cos(mu)**2 + sigma**2*sin(mu)**2)) == num(1), failures)
    call check("expand leaves sin**2 + cos**2 as it is", &
        .not. (expand(sin(mu)**2 + cos(mu)**2) == num(1)), failures)
    call check("subs folds the substituted numbers", &
        subs(mu**2 + 3*mu*sigma + rat(1, 2), mu, num(2)) == 6*sigma + rat(9, 2), failures)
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
    roots = solve(cos(mu) - mu, mu, ok=good, message=why)
    call check("solve reports an unsupported equation through ok and message", &
        .not. good .and. size(roots) == 0 .and. len(why) > 0, failures)
    roots = solve(exp(mu) + mu, mu, ok=good)
    call check("solve exp(x) + x = 0 by the Lambert W function", good .and. &
        size(roots) == 1, failures)
    if (good .and. size(roots) == 1) call check("root of exp(x) + x is -W(1)", &
        roots(1) == -lambertw(num(1)), failures)
    call check("an integer base takes an expression exponent", &
        2**mu == num(2)**mu .and. (-1)**mu == num(-1)**mu, failures)
    call check("a real base takes an expression exponent", &
        2.5d0**mu == real_expr(2.5d0)**mu, failures)
    call check("zoo_expr needs no arena", zoo_expr() == zoo_expr(mu%a), failures)
    call check("the derivative of W", simplify(diff(lambertw(mu), mu) - &
        lambertw(mu)/(mu*(1 + lambertw(mu)))) == num(0), failures)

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
