module fortsym_dsolve
    !! Ordinary differential equations F(x, f, f', ..., f^(n)) = 0 for one
    !! unknown function f(x), solved as SymPy's dsolve() solves them:
    !!
    !! - linear with constant coefficients, any order: the roots r of the
    !!   characteristic polynomial with multiplicity m give x**j*exp(r*x),
    !!   j < m, and a complex pair a +- i*b gives exp(a*x)*x**j*cos(b*x) and
    !!   exp(a*x)*x**j*sin(b*x);
    !! - linear of first order: f = C1*exp(-integral(p));
    !! - a forcing term: variation of parameters with the Wronskian;
    !! - separable of first order, f' = g(x)*h(f): integral(1/h) =
    !!   integral(g) + C1, solved for f.
    !!
    !! The constants are C1, C2, ...; initial values f^(j)(x0) fix them. Every
    !! solution is substituted into the equation and checked before it is
    !! returned.
    use, intrinsic :: iso_fortran_env, only: int64, dp => real64
    use fortsym_arena, only: arena_t, NK_FUNC, NK_SYM, NK_ADD, NK_MUL, NK_POW, NK_INT, &
        NK_RAT
    use fortsym_string, only: chars, itoa
    use fortsym_expr, only: expr_t, sym, num, exp, log, cos, sin, &
        operator(+), operator(-), operator(*), operator(/), operator(**), &
        operator(==)
    use fortsym_subs, only: subs
    use fortsym_print, only: print_expr
    use fortsym_diff, only: diff
    use fortsym_integrate, only: integrate
    use fortsym_numeric, only: numeric_value
    use fortsym_assume, only: assumption_context_t, make_assumption_context
    use fortsym_complexdom, only: complex_split
    use fortsym_polysolve, only: solve_polynomial
    use fortsym_solve_adapter, only: calculate_solve, equation_residual
    use fortsym_engine, only: engine_result_t
    use fortsym_engine_native, only: native_engine_t, make_native_engine
    implicit none
    private

    public :: dsolve_equation

    integer, parameter :: max_order = 6

contains

    !> The solutions f(x) of the equation, a residual or Equal(lhs, rhs), with
    !> ok = .false. and the reason
    !> when the equation is outside the classes above or a check fails.
    subroutine dsolve_equation(a, equation, f, x, solutions, ok, why, x0, values)
        type(arena_t), target, intent(inout) :: a
        type(expr_t), intent(in) :: equation, f, x
        type(expr_t), allocatable, intent(out) :: solutions(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), intent(in), optional :: x0, values(:)
        type(native_engine_t) :: engine
        type(expr_t) :: derivative(0:max_order), y(0:max_order), r, constants(max_order)
        type(expr_t), allocatable :: found(:)
        type(expr_t) :: residual
        integer :: n, k
        logical :: linear
        character(:), allocatable :: reason

        allocate (solutions(0))
        ok = .false.
        call equation_residual(equation, residual, ok, why)
        if (.not. ok) return
        ok = .false.
        engine = make_native_engine(a)
        if (f%kind() /= NK_FUNC .or. f%nargs() /= 1) then
            why = "the unknown must be a function of the variable, such as f(x)"
            return
        end if
        if (.not. (f%arg(1) == x) .or. x%kind() /= NK_SYM) then
            why = "the unknown must be f(x) for the symbol x"
            return
        end if
        derivative(0) = f
        n = 0
        do k = 1, max_order
            derivative(k) = diff(derivative(k - 1), x)
            if (depends(residual, derivative(k))) n = k
        end do
        if (n == 0) then
            why = "the equation contains no derivative of the unknown"
            return
        end if
        ! Highest derivatives first, so that f(x) is replaced inside none.
        r = residual
        do k = n, 0, -1
            y(k) = sym(a, "dsolve_y"//itoa(k))
            r = subs(r, derivative(k), y(k))
        end do
        if (depends(r, f)) then
            why = "the unknown appears outside f(x) and its derivatives"
            return
        end if
        do k = 1, n
            constants(k) = sym(a, "C"//itoa(k))
        end do
        call linear_solution(a, engine, r, y(0:n), x, n, constants(:n), found, ok, why, &
            linear)
        if (.not. ok .and. .not. linear .and. n == 1) then
            call separable_solutions(a, engine, r, y(0:1), x, constants(1), found, ok, why)
            if (.not. ok) then
                call bernoulli_solution(a, engine, r, y(0:1), x, constants(1), found, ok, &
                    reason)
                if (.not. ok) why = why//"; Bernoulli: "//reason
            end if
            if (.not. ok) then
                call exact_solutions(a, engine, r, y(0:1), x, constants(1), found, ok, &
                    reason)
                if (.not. ok) why = why//"; exact: "//reason
            end if
        end if
        if (.not. ok) return
        if (present(x0) .and. present(values)) then
            if (size(values) /= n) then
                ok = .false.
                why = "the equation of order "//itoa(n)//" needs "//itoa(n)// &
                    " initial values"
                return
            end if
            call apply_initial_values(a, engine, found, x, constants(:n), x0, values, &
                ok, why)
            if (.not. ok) return
        end if
        do k = 1, size(found)
            if (.not. satisfies(engine, r, y(0:n), x, n, found(k), constants(:n))) then
                ok = .false.
                why = "a candidate solution does not satisfy the equation"
                return
            end if
        end do
        solutions = found
        ok = .true.
        why = ""
    end subroutine dsolve_equation

    !> Linear equations: constant coefficients of any order, or first order.
    subroutine linear_solution(a, engine, r, y, x, n, constants, found, ok, why, linear)
        type(arena_t), target, intent(inout) :: a
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: r, y(0:), x, constants(:)
        integer, intent(in) :: n
        type(expr_t), allocatable, intent(out) :: found(:)
        logical, intent(out) :: ok, linear
        character(:), allocatable, intent(out) :: why
        type(expr_t) :: coefficient(0:n), forcing, zero_y, homogeneous, particular
        type(expr_t) :: scaled_coefficient(0:n)
        type(expr_t), allocatable :: basis(:)
        integer :: k, j
        logical :: constant

        allocate (found(0))
        ok = .false.
        linear = .false.
        zero_y = r
        do k = 0, n
            coefficient(k) = simplified(engine, diff(r, y(k)))
            do j = 0, n
                if (depends(coefficient(k), y(j))) then
                    why = "not linear in the unknown and its derivatives"
                    return
                end if
            end do
            zero_y = subs(zero_y, y(k), num(a, 0))
        end do
        linear = .true.
        forcing = simplified(engine, zero_y)
        constant = .true.
        do k = 0, n
            if (depends(coefficient(k), x)) constant = .false.
        end do
        if (constant) then
            call characteristic_basis(a, engine, coefficient, x, n, basis, ok, why)
            if (.not. ok) return
        else if (euler_cauchy(engine, coefficient, x, n, scaled_coefficient)) then
            ! sum_k c_k x**k f^(k) = g: the indicial roots give x**r.
            call characteristic_basis(a, engine, scaled_coefficient, x, n, basis, ok, &
                why, euler=.true.)
            if (.not. ok) return
        else if (n == 1) then
            ! a1*f' + a0*f = 0: f = exp(-integral(a0/a1))
            allocate (basis(1))
            basis(1) = integrate(a, simplified(engine, -coefficient(0)/coefficient(1)), &
                x, ok, why, real_domain=.false.)
            if (.not. ok) return
            basis(1) = simplified(engine, power_of_log(exp(basis(1))))
        else
            why = "a linear equation of order "//itoa(n)// &
                " with variable coefficients"
            return
        end if
        homogeneous = num(a, 0)
        do k = 1, n
            homogeneous = homogeneous + constants(k)*basis(k)
        end do
        particular = num(a, 0)
        if (.not. (forcing == num(a, 0))) then
            call variation_of_parameters(a, engine, basis, x, n, &
                simplified(engine, -forcing/coefficient(n)), particular, ok, why)
            if (.not. ok) return
        end if
        found = [simplified(engine, homogeneous + particular)]
        ok = .true.
        why = ""
    end subroutine linear_solution

    !> The basis from the roots of sum_k coefficient(k)*r**k, or for euler
    !> of sum_k coefficient(k)*r*(r - 1)*...*(r - k + 1), the indicial
    !> polynomial of an Euler-Cauchy equation, whose solutions are those of
    !> the constant-coefficient equation in t = log(x).
    subroutine characteristic_basis(a, engine, coefficient, x, n, basis, ok, why, euler)
        type(arena_t), target, intent(inout) :: a
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: coefficient(0:), x
        integer, intent(in) :: n
        type(expr_t), allocatable, intent(out) :: basis(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        logical, intent(in), optional :: euler
        type(expr_t), allocatable :: roots(:)
        type(expr_t) :: s, p, re, im, falling, t, growth
        logical :: indicial
        type(assumption_context_t) :: none
        logical, allocatable :: used(:)
        integer :: k, j, m
        real(dp) :: v
        logical :: known

        allocate (basis(0))
        indicial = .false.
        if (present(euler)) indicial = euler
        s = sym(a, "dsolve_r")
        p = num(a, 0)
        falling = num(a, 1)
        do k = 0, n
            if (indicial) then
                p = p + coefficient(k)*falling
                falling = falling*(s - k)
            else
                p = p + coefficient(k)*s**k
            end if
        end do
        ! In t = log(x) for Euler-Cauchy, where exp(r*t) is x**r.
        t = x
        if (indicial) t = log(x)
        call solve_polynomial(a, simplified(engine, expand_all(engine, p)), s, roots, ok, &
            why)
        if (.not. ok) then
            why = "the characteristic polynomial has no closed-form roots ("//why//")"
            return
        end if
        none = make_assumption_context(a)
        allocate (used(size(roots)))
        used = .false.
        do k = 1, size(roots)
            if (used(k)) cycle
            m = 0
            do j = k, size(roots)
                if (roots(j) == roots(k)) then
                    used(j) = .true.
                    m = m + 1
                end if
            end do
            call complex_split(roots(k), none, re, im, ok, why)
            if (.not. ok) return
            re = simplified(engine, re)
            im = simplified(engine, im)
            if (im == num(a, 0)) then
                growth = exp(roots(k)*t)
                if (indicial) growth = x**roots(k)
                do j = 0, m - 1
                    basis = [basis, simplified(engine, t**j*growth)]
                end do
                cycle
            end if
            call numeric_value(im, v, known, why)
            if (.not. known) then
                ok = .false.
                why = "a characteristic root has an imaginary part of unknown sign"
                return
            end if
            if (v < 0) cycle
            growth = exp(re*t)
            if (indicial) growth = x**re
            do j = 0, m - 1
                basis = [basis, simplified(engine, t**j*growth*cos(im*t)), &
                    simplified(engine, t**j*growth*sin(im*t))]
            end do
        end do
        ok = size(basis) == n
        why = ""
        if (.not. ok) why = "the characteristic roots do not give a full basis"
    end subroutine characteristic_basis

    !> coefficient(k) = c_k*x**k with constant c_k for every k.
    logical function euler_cauchy(engine, coefficient, x, n, scaled) result(yes)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: coefficient(0:), x
        integer, intent(in) :: n
        type(expr_t), intent(out) :: scaled(0:n)
        integer :: k
        yes = .false.
        do k = 0, n
            scaled(k) = simplified(engine, coefficient(k)/x**k)
            if (depends(scaled(k), x)) return
        end do
        yes = .not. (scaled(n) == num(x%a, 0))
    end function euler_cauchy

    function expand_all(engine, e) result(out)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: e
        type(expr_t) :: out
        type(engine_result_t) :: r
        r = engine%expand(e)
        out = e
        if (r%ok) out = r%value
    end function expand_all

    !> f' = A(x)*f + B(x)*f**n with n /= 0, 1: v = f**(1 - n) solves the
    !> linear v' = (1 - n)*(A*v + B), so v = (integral((1 - n)*B*mu) + C1)/mu
    !> with mu = exp(-integral((1 - n)*A)).
    subroutine bernoulli_solution(a, engine, r, y, x, c1, found, ok, why)
        type(arena_t), target, intent(inout) :: a
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: r, y(0:), x, c1
        type(expr_t), allocatable, intent(out) :: found(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t) :: slope, rhs, term, piece, linear_part, power_part, exponent, mu, v
        type(expr_t) :: inner, root
        integer :: k, j, n_terms
        logical :: have_exponent

        allocate (found(0))
        ok = .false.
        why = "not a Bernoulli equation f' = A*f + B*f**n"
        slope = simplified(engine, diff(r, y(1)))
        if (depends(slope, y(1)) .or. depends(slope, y(0))) return
        rhs = expand_all(engine, simplified(engine, -subs(r, y(1), num(a, 0))/slope))
        linear_part = num(a, 0)
        power_part = num(a, 0)
        have_exponent = .false.
        n_terms = 1
        if (rhs%kind() == NK_ADD) n_terms = rhs%nargs()
        do k = 1, n_terms
            term = rhs
            if (rhs%kind() == NK_ADD) term = rhs%arg(k)
            call split_power(term, y(0), piece, inner)
            if (inner == num(a, 1)) then
                linear_part = linear_part + piece
            else if (inner == num(a, 0) .or. depends(piece, y(0))) then
                return
            else
                if (have_exponent .and. .not. (inner == exponent)) return
                if (inner%kind() /= NK_INT .and. inner%kind() /= NK_RAT) return
                exponent = inner
                have_exponent = .true.
                power_part = power_part + piece
            end if
        end do
        if (.not. have_exponent) return
        mu = integrate(a, simplified(engine, -(1 - exponent)*linear_part), x, ok, why, &
            real_domain=.false.)
        if (.not. ok) return
        mu = simplified(engine, power_of_log(exp(mu)))
        v = integrate(a, simplified(engine, (1 - exponent)*power_part*mu), x, ok, why, &
            real_domain=.false.)
        if (.not. ok) return
        v = simplified(engine, (v + c1)/mu)
        root = simplified(engine, 1/(1 - exponent))
        found = [simplified(engine, v**root)]
        ! v**(1/(1 - n)) with an even denominator has both signs.
        if (root%kind() == NK_RAT) then
            if (mod(root%den_value(), 2_int64) == 0) found = [found, &
                simplified(engine, -v**root)]
        end if
        ok = .true.
        why = ""
        j = 0
    end subroutine bernoulli_solution

    !> e with exp(c*log(u)) written u**c. An integrating factor exp(integral(p))
    !> is meant as a function, and the solution is checked by substitution;
    !> simplify itself keeps exp(log(u)) unless u is known to be nonzero.
    recursive function power_of_log(e) result(out)
        type(expr_t), intent(in) :: e
        type(expr_t) :: out, argument, c, l, child, first, second
        integer, allocatable :: children(:)
        integer :: k
        out = e
        if (e%nargs() == 0) return
        if (e%kind() == NK_FUNC .and. e%nargs() == 1) then
            if (chars(e%name()) == "exp") then
                argument = e%arg(1)
                c = num(e%a, 1)
                l = argument
                if (argument%kind() == NK_MUL .and. argument%nargs() == 2) then
                    first = argument%arg(1)
                    second = argument%arg(2)
                    if (is_log(second) .and. is_number(first)) then
                        c = first
                        l = second
                    else if (is_log(first) .and. is_number(second)) then
                        c = second
                        l = first
                    end if
                end if
                if (is_log(l)) then
                    out = power_of_log(l%arg(1))**c
                    return
                end if
            end if
        end if
        allocate (children(e%nargs()))
        do k = 1, e%nargs()
            child = power_of_log(e%arg(k))
            children(k) = child%id
        end do
        select case (e%kind())
        case (NK_ADD)
            out%id = e%a%add(children)
        case (NK_MUL)
            out%id = e%a%mul(children)
        case (NK_POW)
            out%id = e%a%pow(children(1), children(2))
        case (NK_FUNC)
            out%id = e%a%func(chars(e%name()), children)
        end select
    end function power_of_log

    logical function is_number(e) result(yes)
        type(expr_t), intent(in) :: e
        yes = e%kind() == NK_INT .or. e%kind() == NK_RAT
    end function is_number

    logical function is_log(e) result(yes)
        type(expr_t), intent(in) :: e
        yes = .false.
        if (e%kind() /= NK_FUNC .or. e%nargs() /= 1) return
        yes = chars(e%name()) == "log"
    end function is_log

    !> term = piece*f**inner with piece free of f (inner = 0 when f is absent).
    subroutine split_power(term, f, piece, inner)
        type(expr_t), intent(in) :: term, f
        type(expr_t), intent(out) :: piece, inner
        type(expr_t) :: factor
        integer :: k, n
        piece = num(term%a, 1)
        inner = num(term%a, 0)
        n = 1
        if (term%kind() == NK_MUL) n = term%nargs()
        do k = 1, n
            factor = term
            if (term%kind() == NK_MUL) factor = term%arg(k)
            if (factor == f) then
                inner = inner + 1
            else if (factor%kind() == NK_POW) then
                if (factor%arg(1) == f) then
                    inner = inner + factor%arg(2)
                else
                    piece = piece*factor
                end if
            else
                piece = piece*factor
            end if
        end do
    end subroutine split_power

    !> M(x, f) + N(x, f)*f' = 0 with dM/df = dN/dx: the potential F with
    !> F_x = M and F_f = N gives F(x, f) = C1, solved for f.
    subroutine exact_solutions(a, engine, r, y, x, c1, found, ok, why)
        type(arena_t), target, intent(inout) :: a
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: r, y(0:), x, c1
        type(expr_t), allocatable, intent(out) :: found(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t) :: m, nn, potential, rest
        type(expr_t), allocatable :: roots(:)
        integer :: count

        allocate (found(0))
        ok = .false.
        why = "not an exact equation M + N*f' = 0 with dM/df = dN/dx"
        nn = simplified(engine, diff(r, y(1)))
        if (depends(nn, y(1))) return
        m = simplified(engine, subs(r, y(1), num(a, 0)))
        if (.not. (simplified(engine, diff(m, y(0)) - diff(nn, x)) == num(a, 0))) return
        potential = integrate(a, m, x, ok, why, real_domain=.false.)
        if (.not. ok) return
        rest = simplified(engine, nn - diff(potential, y(0)))
        if (depends(rest, x)) then
            ok = .false.
            return
        end if
        if (.not. (rest == num(a, 0))) then
            rest = integrate(a, rest, y(0), ok, why, real_domain=.false.)
            if (.not. ok) return
            potential = potential + rest
        end if
        call calculate_solve(a, engine, simplified(engine, potential - c1), y(0), roots, &
            count, ok, why)
        if (.not. ok) then
            why = "the potential F(x, f) = C1 cannot be solved for f ("//why//")"
            return
        end if
        found = roots(:count)
        ok = .true.
        why = ""
    end subroutine exact_solutions

    !> f_p = sum_i y_i*integral(W_i/W*q) for the leading-coefficient-one
    !> forcing q, W the Wronskian of the basis and W_i with column i replaced
    !> by (0, ..., 0, 1).
    subroutine variation_of_parameters(a, engine, basis, x, n, q, particular, ok, why)
        type(arena_t), target, intent(inout) :: a
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: basis(:), x, q
        integer, intent(in) :: n
        type(expr_t), intent(out) :: particular
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t) :: w(n, n), wi(n, n), det_w, u
        integer :: i, k

        particular = num(a, 0)
        do i = 1, n
            w(1, i) = basis(i)
            do k = 2, n
                w(k, i) = simplified(engine, diff(w(k - 1, i), x))
            end do
        end do
        det_w = simplified(engine, determinant(engine, w, n))
        if (det_w == num(a, 0)) then
            ok = .false.
            why = "the Wronskian vanishes"
            return
        end if
        do i = 1, n
            wi = w
            do k = 1, n
                wi(k, i) = num(a, 0)
            end do
            wi(n, i) = num(a, 1)
            u = integrate(a, simplified(engine, determinant(engine, wi, n)*q/det_w), &
                x, ok, why, real_domain=.false.)
            if (.not. ok) then
                why = "the variation-of-parameters integral of "// &
                    chars(print_expr(simplified(engine, determinant(engine, wi, n)*q/det_w)))// &
                    " is refused ("//why//")"
                return
            end if
            particular = particular + basis(i)*u
        end do
        particular = simplified(engine, particular)
        ok = .true.
        why = ""
    end subroutine variation_of_parameters

    recursive function determinant(engine, m, n) result(d)
        type(native_engine_t), intent(inout) :: engine
        integer, intent(in) :: n
        type(expr_t), intent(in) :: m(n, n)
        type(expr_t) :: d
        type(expr_t) :: minor(max(n - 1, 1), max(n - 1, 1))
        integer :: j, sign

        if (n == 1) then
            d = m(1, 1)
            return
        end if
        d = m(1, 1) - m(1, 1)
        sign = 1
        do j = 1, n
            minor(:, :j - 1) = m(2:, :j - 1)
            minor(:, j:) = m(2:, j + 1:)
            d = d + sign*m(1, j)*determinant(engine, minor, n - 1)
            sign = -sign
        end do
        d = simplified(engine, d)
    end function determinant

    !> f' = F(x, f) with F = g(x)*h(f): integral(1/h df) = integral(g dx) + C1.
    subroutine separable_solutions(a, engine, r, y, x, c1, found, ok, why)
        type(arena_t), target, intent(inout) :: a
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: r, y(0:), x, c1
        type(expr_t), allocatable, intent(out) :: found(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t) :: slope, rhs, gx, hy, left, right
        type(expr_t), allocatable :: roots(:)
        integer, parameter :: reference(3) = [1, 2, 3]
        integer :: count, k
        logical :: separated

        allocate (found(0))
        ok = .false.
        slope = simplified(engine, diff(r, y(1)))
        if (depends(slope, y(1)) .or. slope == num(a, 0)) then
            why = "the first-order equation is not linear in f'"
            return
        end if
        rhs = simplified(engine, -subs(r, y(1), num(a, 0))/slope)
        ! h(f) = F(x0, f) at a point x0 where it is defined and nonzero, and
        ! g(x) = F/h(f) must then be free of f.
        separated = .false.
        do k = 1, size(reference)
            hy = simplified(engine, subs(rhs, x, num(a, reference(k))))
            if (hy == num(a, 0) .or. depends(hy, x)) cycle
            gx = simplified(engine, rhs/hy)
            if (depends(gx, y(0))) cycle
            separated = .true.
            exit
        end do
        if (.not. separated) then
            why = "f' = F(x, f) does not separate into g(x)*h(f)"
            return
        end if
        left = integrate(a, simplified(engine, 1/hy), y(0), ok, why, &
            real_domain=.false.)
        if (.not. ok) return
        right = integrate(a, gx, x, ok, why, real_domain=.false.)
        if (.not. ok) return
        call calculate_solve(a, engine, simplified(engine, left - right - c1), y(0), &
            roots, count, ok, why)
        if (.not. ok) then
            why = "integral(1/h) = integral(g) + C1 cannot be solved for f ("//why//")"
            return
        end if
        found = roots(:count)
        ok = .true.
        why = ""
    end subroutine separable_solutions

    !> f^(j)(x0) = values(j + 1): one equation for C1, or a linear system in
    !> C1, ..., Cn solved by Cramer's rule.
    subroutine apply_initial_values(a, engine, found, x, constants, x0, values, ok, why)
        type(arena_t), target, intent(inout) :: a
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(inout) :: found(:)
        type(expr_t), intent(in) :: x, constants(:), x0, values(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), allocatable :: roots(:)
        type(expr_t) :: equation(size(constants)), m(size(constants), size(constants))
        type(expr_t) :: rhs(size(constants)), mi(size(constants), size(constants))
        type(expr_t) :: derivative, det_m, value
        integer :: s, j, k, n, count

        n = size(constants)
        do s = 1, size(found)
            derivative = found(s)
            do j = 1, n
                equation(j) = simplified(engine, subs(derivative, x, x0) - values(j))
                derivative = diff(derivative, x)
            end do
            if (n == 1) then
                call calculate_solve(a, engine, equation(1), constants(1), roots, &
                    count, ok, why)
                if (.not. ok .or. count /= 1) then
                    ok = .false.
                    why = "the initial value does not fix C1 uniquely"
                    return
                end if
                found(s) = simplified(engine, subs(found(s), constants(1), roots(1)))
                cycle
            end if
            do j = 1, n
                value = equation(j)
                do k = 1, n
                    m(j, k) = simplified(engine, diff(equation(j), constants(k)))
                    value = subs(value, constants(k), num(a, 0))
                end do
                rhs(j) = simplified(engine, -value)
            end do
            det_m = simplified(engine, determinant(engine, m, n))
            if (det_m == num(a, 0)) then
                ok = .false.
                why = "the initial values do not fix the constants"
                return
            end if
            value = found(s)
            do k = 1, n
                mi = m
                mi(:, k) = rhs
                value = subs(value, constants(k), &
                    simplified(engine, determinant(engine, mi, n)/det_m))
            end do
            found(s) = simplified(engine, value)
        end do
        ok = .true.
        why = ""
    end subroutine apply_initial_values

    !> Substitution into the equation simplifies to zero, or vanishes at
    !> sample values of x and the constants.
    logical function satisfies(engine, r, y, x, n, solution, constants) result(yes)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: r, y(0:), x, solution, constants(:)
        integer, intent(in) :: n
        type(expr_t) :: check, derivative, sample
        real(dp), parameter :: points(3) = [0.3_dp, 0.7_dp, 1.3_dp]
        real(dp), parameter :: choices(3) = [0.75_dp, 2.5_dp, -1.5_dp]
        real(dp) :: v
        logical :: known
        character(:), allocatable :: why
        integer :: k, p, c, evaluated

        check = r
        derivative = solution
        do k = 0, n
            check = subs(check, y(k), derivative)
            derivative = diff(derivative, x)
        end do
        check = simplified(engine, check)
        yes = check == num(x%a, 0)
        if (yes) return
        ! Samples where the solution is real must vanish; constants for which
        ! a root is complex at every point are skipped.
        evaluated = 0
        do c = 1, size(choices)
            do p = 1, size(points)
                sample = subs(check, x, num(x%a, 0) + points(p))
                do k = 1, size(constants)
                    sample = subs(sample, constants(k), num(x%a, 0) + choices(c)*k)
                end do
                call numeric_value(sample, v, known, why)
                if (.not. known) cycle
                if (abs(v) > 1.0e-9_dp) return
                evaluated = evaluated + 1
            end do
        end do
        yes = evaluated >= 2
    end function satisfies

    function simplified(engine, e) result(s)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: e
        type(expr_t) :: s
        type(engine_result_t) :: r
        r = engine%simplify(e)
        s = e
        if (r%ok) s = r%value
    end function simplified

    recursive logical function depends(e, var) result(yes)
        type(expr_t), intent(in) :: e, var
        integer :: k
        yes = e == var
        if (yes) return
        do k = 1, e%nargs()
            if (depends(e%arg(k), var)) then
                yes = .true.
                return
            end if
        end do
    end function depends

end module fortsym_dsolve
