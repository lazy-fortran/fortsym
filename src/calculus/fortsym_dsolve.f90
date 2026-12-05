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
    use fortsym_arena, only: arena_t, NK_FUNC, NK_SYM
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
        if (.not. ok .and. .not. linear .and. n == 1) &
            call separable_solutions(a, engine, r, y(0:1), x, constants(1), found, ok, why)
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
        else if (n == 1) then
            ! a1*f' + a0*f = 0: f = exp(-integral(a0/a1))
            allocate (basis(1))
            basis(1) = integrate(a, simplified(engine, -coefficient(0)/coefficient(1)), &
                x, ok, why)
            if (.not. ok) return
            basis(1) = simplified(engine, exp(basis(1)))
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

    subroutine characteristic_basis(a, engine, coefficient, x, n, basis, ok, why)
        type(arena_t), target, intent(inout) :: a
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: coefficient(0:), x
        integer, intent(in) :: n
        type(expr_t), allocatable, intent(out) :: basis(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), allocatable :: roots(:)
        type(expr_t) :: s, p, re, im
        type(assumption_context_t) :: none
        logical, allocatable :: used(:)
        integer :: k, j, m
        real(dp) :: v
        logical :: known

        allocate (basis(0))
        s = sym(a, "dsolve_r")
        p = num(a, 0)
        do k = 0, n
            p = p + coefficient(k)*s**k
        end do
        call solve_polynomial(a, simplified(engine, p), s, roots, ok, why)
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
                do j = 0, m - 1
                    basis = [basis, simplified(engine, x**j*exp(roots(k)*x))]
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
            do j = 0, m - 1
                basis = [basis, simplified(engine, x**j*exp(re*x)*cos(im*x)), &
                    simplified(engine, x**j*exp(re*x)*sin(im*x))]
            end do
        end do
        ok = size(basis) == n
        why = ""
        if (.not. ok) why = "the characteristic roots do not give a full basis"
    end subroutine characteristic_basis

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
                x, ok, why)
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
        left = integrate(a, simplified(engine, 1/hy), y(0), ok, why)
        if (.not. ok) return
        right = integrate(a, gx, x, ok, why)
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
        real(dp) :: v, scale
        logical :: known
        character(:), allocatable :: why
        integer :: k, p

        check = r
        derivative = solution
        do k = 0, n
            check = subs(check, y(k), derivative)
            derivative = diff(derivative, x)
        end do
        check = simplified(engine, check)
        yes = check == num(x%a, 0)
        if (yes) return
        do p = 1, size(points)
            sample = subs(check, x, num(x%a, 0) + points(p))
            do k = 1, size(constants)
                sample = subs(sample, constants(k), num(x%a, 0) + (0.5_dp + 0.25_dp*k))
            end do
            call numeric_value(sample, v, known, why)
            if (.not. known) return
            scale = 1
            if (abs(v) > 1.0e-9_dp*scale) return
        end do
        yes = .true.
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
