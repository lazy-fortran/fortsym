module fortsym_rsolve
    ! Linear recurrences with constant coefficients,
    !   sum_j c_j a(n + j) = h(n),   j = 0 .. d,
    ! with h a sum of terms P(n) q**n for polynomials P and constants q.
    !
    ! The homogeneous solutions are n**i r**n for each root r of the
    ! characteristic polynomial sum_j c_j t**j and i below its multiplicity.
    ! A term P(n) q**n of h has a particular solution n**mu Q(n) q**n with
    ! deg Q = deg P and mu the multiplicity of q as a characteristic root
    ! (Elaydi, An Introduction to Difference Equations, 3rd ed., 2005,
    ! sections 2.3 and 2.4). Its coefficients and the constants fixed by
    ! initial values solve exact linear systems. The solution is substituted
    ! back into the recurrence before it is returned.
    use, intrinsic :: iso_fortran_env, only: int64
    use fortsym_arena, only: NK_INT, NK_ADD, NK_FUNC
    use fortsym_string, only: chars
    use fortsym_expr, only: expr_t, num, sym, operator(+), operator(-), operator(*), &
        operator(/), operator(**), operator(==)
    use fortsym_subs, only: subs
    use fortsym_diff, only: diff
    use fortsym_engine, only: engine_result_t, VERDICT_TRUE
    use fortsym_engine_native, only: native_engine_t, make_native_engine
    use fortsym_poly, only: poly_coefficient_list
    use fortsym_eigen, only: matrix_rref
    use fortsym_solve_adapter, only: calculate_solve
    implicit none
    private
    public :: rsolve_linear

    integer, parameter :: MAX_ORDER = 12, MAX_SHIFT = 64

contains

    !> a(n) solving equation = 0, where equation is linear in applications
    !> name(n + s) with integer shifts s. With initial values a(0), a(1), ...
    !> (one per order) the constants are fixed; otherwise they are C0, C1, ...
    subroutine rsolve_linear(equation, name, n, initial, solution, ok, why)
        type(expr_t), intent(in) :: equation, n
        character(*), intent(in) :: name
        type(expr_t), intent(in) :: initial(:)
        type(expr_t), intent(out) :: solution
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(native_engine_t) :: eng
        type(expr_t), allocatable :: shifted(:), basis(:), constants(:), roots(:)
        type(expr_t) :: e, rest, h, lambda, characteristic, particular, coefficient(0:MAX_ORDER)
        integer, allocatable :: multiplicity(:)
        integer :: low, high, order, s, j, k, i, root_count, total

        ok = .false.
        why = ""
        solution = num(n%a, 0)
        eng = make_native_engine(n%a)
        call shift_range(equation, name, n, low, high, ok, why)
        if (.not. ok) return
        order = high - low
        if (order < 1 .or. order > MAX_ORDER) then
            ok = .false.
            why = "the recurrence order must be between 1 and 12"
            return
        end if
        ok = .false.
        ! a(n + s) -> placeholder symbols, so that linearity and the coefficients
        ! are read off by differentiation.
        allocate (shifted(0:order))
        e = equation
        do j = 0, order
            shifted(j) = sym(n%a, "rsolve_shift_"//itoa(j))
            e = replace_application(e, name, n, low + j, shifted(j))
        end do
        if (contains_head(e, name)) then
            why = "the unknown appears other than as "//name//"(n + integer)"
            return
        end if
        rest = e
        do j = 0, order
            coefficient(j) = simplified(eng, diff(e, shifted(j)))
            if (depends_any(coefficient(j), shifted) .or. contains(coefficient(j), n)) then
                why = "the recurrence is not linear with constant coefficients"
                return
            end if
            rest = subs(rest, shifted(j), num(n%a, 0))
        end do
        rest = simplified(eng, rest)
        ! sum_j c_j a(n + low + j) + rest(n) = 0 for all n: shift n -> n - low.
        h = simplified(eng, -subs(rest, n, n - low))

        lambda = sym(n%a, "rsolve_lambda")
        characteristic = num(n%a, 0)
        do j = 0, order
            characteristic = characteristic + coefficient(j)*lambda**j
        end do
        characteristic = simplified(eng, characteristic)
        call calculate_solve(n%a, eng, characteristic, lambda, roots, root_count, ok, why)
        if (.not. ok) then
            why = "cannot solve the characteristic equation: "//why
            return
        end if
        allocate (multiplicity(root_count))
        total = 0
        do k = 1, root_count
            multiplicity(k) = root_multiplicity(eng, characteristic, lambda, roots(k))
            total = total + multiplicity(k)
        end do
        if (total /= order) then
            ok = .false.
            why = "the characteristic roots do not account for the order"
            return
        end if
        allocate (basis(0))
        do k = 1, root_count
            do i = 0, multiplicity(k) - 1
                basis = [basis, simplified(eng, n**i*roots(k)**n)]
            end do
        end do

        call particular_solution(eng, h, n, coefficient(0:order), roots(1:root_count), &
            multiplicity, particular, ok, why)
        if (.not. ok) return

        allocate (constants(order))
        if (size(initial) == 0) then
            do k = 1, order
                constants(k) = sym(n%a, "C"//itoa(k - 1))
            end do
        else if (size(initial) /= order) then
            ok = .false.
            why = "one initial value per order is needed"
            return
        else
            call fit_initial(eng, basis, particular, n, initial, constants, ok, why)
            if (.not. ok) return
        end if
        solution = particular
        do k = 1, order
            solution = solution + constants(k)*basis(k)
        end do
        solution = simplified(eng, solution)
        call verify(eng, solution, coefficient(0:order), h, n, ok, why)
    end subroutine rsolve_linear

    !> Smallest and largest shift s in applications name(n + s).
    subroutine shift_range(e, name, n, low, high, ok, why)
        type(expr_t), intent(in) :: e, n
        character(*), intent(in) :: name
        integer, intent(out) :: low, high
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        low = huge(1)
        high = -huge(1)
        ok = .true.
        why = ""
        call visit(e)
        if (ok .and. low > high) then
            ok = .false.
            why = "the equation does not contain "//name//"(n + integer)"
        end if
    contains
        recursive subroutine visit(x)
            type(expr_t), intent(in) :: x
            type(expr_t) :: offset
            integer :: i
            if (.not. ok) return
            if (x%kind() == NK_FUNC) then
                if (chars(x%name()) == name .and. x%nargs() == 1) then
                    offset = x%arg(1) - n
                    offset = simplified_plain(offset)
                    if (offset%kind() /= NK_INT .or. abs(offset%int_value()) > MAX_SHIFT) then
                        ok = .false.
                        why = name//" is applied to an argument other than n + integer"
                        return
                    end if
                    low = min(low, int(offset%int_value()))
                    high = max(high, int(offset%int_value()))
                    return
                end if
            end if
            do i = 1, x%nargs()
                call visit(x%arg(i))
            end do
        end subroutine visit
    end subroutine shift_range

    recursive function replace_application(e, name, n, shift, symbol) result(out)
        type(expr_t), intent(in) :: e, n, symbol
        character(*), intent(in) :: name
        integer, intent(in) :: shift
        type(expr_t) :: out, offset
        type(expr_t), allocatable :: args(:)
        integer :: i
        out = e
        if (e%kind() == NK_FUNC) then
            if (chars(e%name()) == name .and. e%nargs() == 1) then
                offset = simplified_plain(e%arg(1) - n)
                if (offset == num(n%a, shift)) out = symbol
                return
            end if
        end if
        if (e%nargs() == 0) return
        allocate (args(e%nargs()))
        do i = 1, e%nargs()
            args(i) = replace_application(e%arg(i), name, n, shift, symbol)
        end do
        out = rebuild(e, args)
    end function replace_application

    function rebuild(e, args) result(out)
        use fortsym_expr, only: func
        use fortsym_arena, only: NK_MUL, NK_POW
        type(expr_t), intent(in) :: e, args(:)
        type(expr_t) :: out
        integer :: i
        select case (e%kind())
        case (NK_ADD)
            out = args(1)
            do i = 2, size(args)
                out = out + args(i)
            end do
        case (NK_MUL)
            out = args(1)
            do i = 2, size(args)
                out = out*args(i)
            end do
        case (NK_POW)
            out = args(1)**args(2)
        case (NK_FUNC)
            out = func(chars(e%name()), args)
        case default
            out = e
        end select
    end function rebuild

    !> Number m with p(r) = p'(r) = ... = p^(m-1)(r) = 0.
    integer function root_multiplicity(eng, p, t, r) result(m)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: p, t, r
        type(expr_t) :: derivative
        type(engine_result_t) :: verdict
        m = 0
        derivative = p
        do while (m < MAX_ORDER)
            verdict = eng%zero_test(subs(derivative, t, r))
            if (.not. (verdict%ok .and. verdict%verdict == VERDICT_TRUE)) exit
            m = m + 1
            derivative = simplified(eng, diff(derivative, t))
        end do
    end function root_multiplicity

    !> A particular solution for h = sum of P(n) q**n terms.
    subroutine particular_solution(eng, h, n, c, roots, multiplicity, y, ok, why)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: h, n, c(0:), roots(:)
        integer, intent(in) :: multiplicity(:)
        type(expr_t), intent(out) :: y
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), allocatable :: q(:), poly(:), terms(:)
        type(expr_t) :: term, ratio, base, polynomial_part
        integer :: i, k, p
        logical :: found

        y = num(n%a, 0)
        ok = .true.
        why = ""
        if (h == num(n%a, 0)) return
        terms = additive_terms(expanded(eng, h))
        allocate (q(0), poly(0))
        do i = 1, size(terms)
            term = terms(i)
            ratio = simplified(eng, subs(term, n, n + 1)/term)
            found = .false.
            do p = 0, 10
                base = simplified(eng, ratio*(n/(n + 1))**p)
                if (.not. contains(base, n)) then
                    found = .true.
                    exit
                end if
            end do
            if (.not. found) then
                ok = .false.
                why = "the inhomogeneous part is not a sum of P(n) q**n terms"
                return
            end if
            polynomial_part = simplified(eng, term/base**n)
            if (contains_power_of(polynomial_part, n)) then
                ok = .false.
                why = "the inhomogeneous part is not a sum of P(n) q**n terms"
                return
            end if
            found = .false.
            do k = 1, size(q)
                if (simplified(eng, q(k) - base) == num(n%a, 0)) then
                    poly(k) = poly(k) + polynomial_part
                    found = .true.
                    exit
                end if
            end do
            if (.not. found) then
                q = [q, base]
                poly = [poly, polynomial_part]
            end if
        end do
        do k = 1, size(q)
            call one_particular(eng, simplified(eng, poly(k)), q(k), n, c, roots, &
                multiplicity, term, ok, why)
            if (.not. ok) return
            y = y + term
        end do
        y = simplified(eng, y)
    end subroutine particular_solution

    !> n**mu Q(n) q**n with sum_j c_j y(n + j) = P(n) q**n.
    subroutine one_particular(eng, p, q, n, c, roots, multiplicity, y, ok, why)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: p, q, n, c(0:), roots(:)
        integer, intent(in) :: multiplicity(:)
        type(expr_t), intent(out) :: y
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), allocatable :: target(:), column(:), system(:, :), reduced(:, :)
        type(expr_t) :: combination
        integer, allocatable :: pivots(:)
        integer :: mu, degree, rows, i, j, k

        y = num(n%a, 0)
        call poly_coefficient_list(n%a, p, n, target, ok, why)
        if (.not. ok) then
            why = "the inhomogeneous part is not polynomial times q**n: "//why
            return
        end if
        degree = size(target) - 1
        mu = 0
        do k = 1, size(roots)
            if (simplified(eng, roots(k) - q) == num(n%a, 0)) mu = multiplicity(k)
        end do
        rows = degree + mu + 1
        allocate (system(rows, degree + 2))
        system = num(n%a, 0)
        do i = 0, degree
            combination = num(n%a, 0)
            do j = 0, size(c) - 1
                combination = combination + c(j)*q**j*(n + j)**(mu + i)
            end do
            call poly_coefficient_list(n%a, expanded(eng, combination), n, column, ok, why)
            if (.not. ok) return
            if (size(column) > rows) then
                ok = .false.
                why = "unexpected degree in the particular solution"
                return
            end if
            system(1:size(column), i + 1) = column
        end do
        system(1:degree + 1, degree + 2) = target
        call matrix_rref(eng, system, reduced, pivots, ok, why)
        if (.not. ok) return
        if (any(pivots == degree + 2)) then
            ok = .false.
            why = "no particular solution of the expected form"
            return
        end if
        do k = 1, size(pivots)
            y = y + reduced(k, degree + 2)*n**(mu + pivots(k) - 1)
        end do
        y = simplified(eng, y*q**n)
        ok = .true.
    end subroutine one_particular

    subroutine fit_initial(eng, basis, particular, n, initial, constants, ok, why)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: basis(:), particular, n, initial(:)
        type(expr_t), intent(inout) :: constants(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), allocatable :: system(:, :), reduced(:, :)
        integer, allocatable :: pivots(:)
        integer :: d, i, k
        d = size(basis)
        allocate (system(d, d + 1))
        do i = 1, d
            do k = 1, d
                system(i, k) = simplified(eng, subs(basis(k), n, num(n%a, i - 1)))
            end do
            system(i, d + 1) = simplified(eng, initial(i) - subs(particular, n, num(n%a, i - 1)))
        end do
        call matrix_rref(eng, system, reduced, pivots, ok, why)
        if (.not. ok) return
        if (size(pivots) /= d .or. any(pivots == d + 1)) then
            ok = .false.
            why = "the initial values do not determine the constants"
            return
        end if
        do k = 1, d
            constants(pivots(k)) = reduced(k, d + 1)
        end do
    end subroutine fit_initial

    !> sum_j c_j y(n + j) = h(n), by the zero test, or else exactly at
    !> n = 0 .. 2 order + 2.
    subroutine verify(eng, y, c, h, n, ok, why)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: y, c(0:), h, n
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t) :: residual
        type(engine_result_t) :: verdict
        integer :: j, m
        residual = -h
        do j = 0, size(c) - 1
            residual = residual + c(j)*subs(y, n, n + j)
        end do
        verdict = eng%zero_test(simplified(eng, residual))
        ok = verdict%ok .and. verdict%verdict == VERDICT_TRUE
        if (.not. ok) then
            ok = .true.
            do m = 0, 2*size(c) + 2
                verdict = eng%zero_test(simplified(eng, subs(residual, n, num(n%a, m))))
                if (.not. (verdict%ok .and. verdict%verdict == VERDICT_TRUE)) then
                    ok = .false.
                    exit
                end if
            end do
        end if
        why = ""
        if (.not. ok) why = "the solution does not satisfy the recurrence"
    end subroutine verify

    function additive_terms(e) result(terms)
        type(expr_t), intent(in) :: e
        type(expr_t), allocatable :: terms(:)
        integer :: i
        if (e%kind() == NK_ADD) then
            allocate (terms(e%nargs()))
            do i = 1, e%nargs()
                terms(i) = e%arg(i)
            end do
        else
            terms = [e]
        end if
    end function additive_terms

    !> n inside an exponent or a function: not a polynomial in n.
    recursive logical function contains_power_of(e, n) result(yes)
        use fortsym_arena, only: NK_POW
        type(expr_t), intent(in) :: e, n
        integer :: i
        yes = .false.
        if (e%kind() == NK_POW) then
            if (contains(e%arg(2), n)) then
                yes = .true.
                return
            end if
        end if
        if (e%kind() == NK_FUNC .and. contains(e, n)) then
            yes = .true.
            return
        end if
        do i = 1, e%nargs()
            if (contains_power_of(e%arg(i), n)) then
                yes = .true.
                return
            end if
        end do
    end function contains_power_of

    recursive logical function contains_head(e, name) result(yes)
        type(expr_t), intent(in) :: e
        character(*), intent(in) :: name
        integer :: i
        yes = .false.
        if (e%kind() == NK_FUNC) yes = chars(e%name()) == name
        if (yes) return
        do i = 1, e%nargs()
            if (contains_head(e%arg(i), name)) then
                yes = .true.
                return
            end if
        end do
    end function contains_head

    logical function depends_any(e, symbols) result(yes)
        type(expr_t), intent(in) :: e, symbols(0:)
        integer :: j
        yes = .false.
        do j = 0, size(symbols) - 1
            if (contains(e, symbols(j))) then
                yes = .true.
                return
            end if
        end do
    end function depends_any

    recursive logical function contains(e, v) result(yes)
        type(expr_t), intent(in) :: e, v
        integer :: i
        yes = e == v
        if (yes) return
        do i = 1, e%nargs()
            if (contains(e%arg(i), v)) then
                yes = .true.
                return
            end if
        end do
    end function contains

    function simplified(eng, e) result(s)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: e
        type(expr_t) :: s
        type(engine_result_t) :: r
        r = eng%simplify(e)
        s = e
        if (r%ok) s = r%value
    end function simplified

    function simplified_plain(e) result(s)
        type(expr_t), intent(in) :: e
        type(expr_t) :: s
        type(native_engine_t) :: eng
        eng = make_native_engine(e%a)
        s = simplified(eng, e)
    end function simplified_plain

    function expanded(eng, e) result(s)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: e
        type(expr_t) :: s
        type(engine_result_t) :: r
        r = eng%expand(e)
        s = simplified(eng, e)
        if (r%ok) s = simplified(eng, r%value)
    end function expanded

    function itoa(i) result(text)
        integer, intent(in) :: i
        character(:), allocatable :: text
        character(len=12) :: buffer
        write (buffer, '(i0)') i
        text = trim(buffer)
    end function itoa
end module fortsym_rsolve
