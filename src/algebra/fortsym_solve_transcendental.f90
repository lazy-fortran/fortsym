module fortsym_solve_transcendental
    !! Roots of equations in exp, log, sin, cos, tan and constant powers, in
    !! the principal ranges SymPy's solve() returns. Three rules, tried in
    !! this order:
    !!
    !! - a product vanishes where one of its factors does; exp never does;
    !! - when x appears only in exp(c*x + d) with rational c, y = exp(g*x),
    !!   g the gcd of the c, turns the equation into one in y, and every
    !!   nonzero root y gives x = log(y)/g;
    !! - when x appears in one term c*h(u) only, h(u) = r is inverted:
    !!   u = log(r), exp(r), r**(1/p), atan(r), asin(r) and pi - asin(r), or
    !!   acos(r) and 2*pi - acos(r).
    !!
    !! The equations in y and in u go back to the full solver, and every root
    !! is checked by substitution.
    use, intrinsic :: iso_fortran_env, only: int64, dp => real64
    use fortsym_arena, only: arena_t, NK_INT, NK_RAT, NK_ADD, NK_MUL, NK_POW, &
        NK_FUNC, NK_SYM
    use fortsym_string, only: chars
    use fortsym_expr, only: expr_t, sym, num, rat, exp, log, asin, acos, atan, lambertw, &
        pi_expr, operator(+), operator(-), operator(*), operator(/), &
        operator(**), operator(==)
    use fortsym_subs, only: subs
    use fortsym_diff, only: diff
    use fortsym_numeric, only: numeric_value
    use fortsym_engine, only: engine_t, engine_result_t
    implicit none
    private

    public :: solve_transcendental, inner_solver

    abstract interface
        subroutine inner_solver(a, engine, equation, variable, roots, root_count, &
                ok, why)
            import :: arena_t, engine_t, expr_t
            type(arena_t), target, intent(inout) :: a
            class(engine_t), intent(inout) :: engine
            type(expr_t), intent(in) :: equation, variable
            type(expr_t), allocatable, intent(out) :: roots(:)
            integer, intent(out) :: root_count
            logical, intent(out) :: ok
            character(:), allocatable, intent(out) :: why
        end subroutine inner_solver
    end interface

contains

    recursive subroutine solve_transcendental(a, engine, f, x, solver, roots, &
            root_count, ok, why)
        type(arena_t), target, intent(inout) :: a
        class(engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: f, x
        procedure(inner_solver) :: solver
        type(expr_t), allocatable, intent(out) :: roots(:)
        integer, intent(out) :: root_count
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), allocatable :: found(:)

        allocate (roots(0))
        root_count = 0
        call product_roots(a, engine, f, x, solver, found, ok, why)
        if (.not. ok) call exp_polynomial_roots(a, engine, f, x, solver, found, ok, why)
        if (.not. ok) call isolated_roots(a, engine, f, x, solver, found, ok, why)
        if (.not. ok) call lambert_roots(a, engine, f, x, found, ok, why)
        if (.not. ok) return
        call keep_verified(engine, f, x, found, roots)
        root_count = size(roots)
    end subroutine solve_transcendental

    recursive subroutine product_roots(a, engine, f, x, solver, found, ok, why)
        type(arena_t), target, intent(inout) :: a
        class(engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: f, x
        procedure(inner_solver) :: solver
        type(expr_t), allocatable, intent(out) :: found(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), allocatable :: part(:)
        type(expr_t) :: factor
        integer :: k, n

        allocate (found(0))
        ok = .false.
        why = "not a product"
        if (f%kind() /= NK_MUL) return
        do k = 1, f%nargs()
            factor = f%arg(k)
            if (.not. depends(factor, x)) cycle
            if (factor%kind() == NK_FUNC) then
                if (chars(factor%name()) == "exp") cycle
            end if
            if (factor%kind() == NK_POW) then
                if (positive_number(factor%arg(2))) factor = factor%arg(1)
            end if
            call solver(a, engine, factor, x, part, n, ok, why)
            if (.not. ok) return
            found = [found, part(:n)]
        end do
        ok = .true.
        why = ""
    end subroutine product_roots

    !> x only in exp(c*x + d) with rational c: a polynomial in y = exp(g*x).
    recursive subroutine exp_polynomial_roots(a, engine, f, x, solver, found, ok, why)
        type(arena_t), target, intent(inout) :: a
        class(engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: f, x
        procedure(inner_solver) :: solver
        type(expr_t), allocatable, intent(out) :: found(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), allocatable :: slopes(:), part(:)
        type(expr_t) :: g, next_g, y, in_y
        integer :: k, n
        logical :: linear

        allocate (found(0), slopes(0))
        ok = .false.
        why = "x is not only in exponentials of linear arguments"
        linear = .true.
        call exp_slopes(engine, f, x, slopes, linear)
        if (.not. linear .or. size(slopes) == 0) return
        g = slopes(1)
        do k = 2, size(slopes)
            ! A separate result: g as both argument and result aliases.
            if (.not. rational_gcd(g, slopes(k), next_g)) return
            g = next_g
        end do
        y = sym(a, "y_solve_exp")
        in_y = simplified(engine, replace_exp(engine, f, x, g, y))
        if (depends(in_y, x)) return
        call solver(a, engine, in_y, y, part, n, ok, why)
        if (.not. ok) return
        do k = 1, n
            if (part(k) == num(a, 0)) cycle
            found = [found, simplified(engine, log(part(k))/g)]
        end do
        ok = .true.
        why = ""
    end subroutine exp_polynomial_roots

    !> x in one term c*h(u) only: h(u) = -(rest)/c inverted.
    recursive subroutine isolated_roots(a, engine, f, x, solver, found, ok, why)
        type(arena_t), target, intent(inout) :: a
        class(engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: f, x
        procedure(inner_solver) :: solver
        type(expr_t), allocatable, intent(out) :: found(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), allocatable :: inner(:), part(:)
        type(expr_t) :: term, rest, coefficient, h, u, r
        integer :: k, n, j
        character(:), allocatable :: name

        allocate (found(0))
        ok = .false.
        why = "x appears in more than one term"
        rest = num(a, 0)
        term = num(a, 0)
        n = 0
        do k = 1, summand_count(f)
            if (depends(summand(f, k), x)) then
                n = n + 1
                term = summand(f, k)
            else
                rest = rest + summand(f, k)
            end if
        end do
        if (n /= 1) return
        call split_coefficient(term, x, coefficient, h)
        r = simplified(engine, -rest/coefficient)
        why = "the term in x is not exp, log, sin, cos, tan or a constant power"
        allocate (inner(0))
        if (h%kind() == NK_POW) then
            if (depends(h%arg(2), x)) return
            u = h%arg(1)
            inner = [simplified(engine, r**(1/h%arg(2)))]
        else if (h%kind() == NK_FUNC .and. h%nargs() == 1) then
            u = h%arg(1)
            name = chars(h%name())
            select case (name)
            case ("exp")
                inner = [simplified(engine, log(r))]
            case ("log")
                inner = [simplified(engine, exp(r))]
            case ("tan")
                inner = [simplified(engine, atan(r))]
            case ("sqrt")
                inner = [simplified(engine, r**2)]
            case ("sin")
                inner = [simplified(engine, asin(r)), &
                    simplified(engine, pi_expr(a) - asin(r))]
            case ("cos")
                inner = [simplified(engine, acos(r)), &
                    simplified(engine, 2*pi_expr(a) - acos(r))]
            case default
                return
            end select
        else
            return
        end if
        do j = 1, size(inner)
            if (j > 1) then
                if (inner(j) == inner(1)) cycle
            end if
            if (u == x) then
                found = [found, inner(j)]
                cycle
            end if
            call solver(a, engine, u - inner(j), x, part, n, ok, why)
            if (.not. ok) return
            found = [found, part(:n)]
        end do
        ok = .true.
        why = ""
    end subroutine isolated_roots

    !> A*x + B*exp(C*x + E) + D = 0, and x*exp(C*x + E) = r, by the Lambert W
    !> function: x = -D/A - W(B*C/A*exp(E - C*D/A))/C, x = W(C*r*exp(-E))/C.
    !> Only the principal branch W0 is returned, as SymPy's solve() does.
    subroutine lambert_roots(a, engine, f, x, found, ok, why)
        type(arena_t), target, intent(inout) :: a
        class(engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: f, x
        type(expr_t), allocatable, intent(out) :: found(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t) :: term, linear, scale, slope, offset, constant, exponent, factor
        type(expr_t) :: coefficient, h
        integer :: k, n_exp
        logical :: product_form

        allocate (found(0))
        ok = .false.
        why = "not of the form A*x + B*exp(C*x + E) + D or x*exp(C*x + E) = r"
        linear = num(a, 0)
        scale = num(a, 0)
        constant = num(a, 0)
        n_exp = 0
        product_form = .false.
        do k = 1, summand_count(f)
            term = summand(f, k)
            if (.not. depends(term, x)) then
                constant = constant + term
                cycle
            end if
            call split_coefficient(term, x, coefficient, h)
            if (h == x) then
                linear = linear + coefficient
            else if (is_exp(h)) then
                n_exp = n_exp + 1
                scale = coefficient
                exponent = h%arg(1)
            else if (h%kind() == NK_MUL .and. h%nargs() == 2) then
                ! x*exp(C*x + E)
                if (h%arg(1) == x .and. is_exp(h%arg(2))) then
                    factor = h%arg(2)
                else if (h%arg(2) == x .and. is_exp(h%arg(1))) then
                    factor = h%arg(1)
                else
                    return
                end if
                n_exp = n_exp + 1
                scale = coefficient
                exponent = factor%arg(1)
                product_form = .true.
            else
                return
            end if
        end do
        if (n_exp /= 1) return
        slope = simplified(engine, diff(exponent, x))
        if (depends(slope, x) .or. slope == num(a, 0)) return
        offset = simplified(engine, exponent - slope*x)
        if (product_form) then
            if (.not. (linear == num(a, 0))) return
            ! scale*x*exp(C*x + E) + D = 0
            found = [simplified(engine, lambertw(-slope*constant/scale*exp(-offset))/slope)]
        else
            linear = simplified(engine, linear)
            if (linear == num(a, 0)) return
            found = [simplified(engine, -constant/linear - lambertw(scale*slope/linear* &
                exp(offset - slope*constant/linear))/slope)]
        end if
        ok = .true.
        why = ""
    end subroutine lambert_roots

    logical function is_exp(e) result(yes)
        type(expr_t), intent(in) :: e
        yes = .false.
        if (e%kind() /= NK_FUNC .or. e%nargs() /= 1) return
        yes = chars(e%name()) == "exp"
    end function is_exp

    !> Distinct roots r with f(r) = 0, proved by simplification or, for
    !> closed numbers, to 1e-12.
    subroutine keep_verified(engine, f, x, found, roots)
        class(engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: f, x
        type(expr_t), intent(in) :: found(:)
        type(expr_t), allocatable, intent(out) :: roots(:)
        type(expr_t) :: value
        real(dp) :: v
        logical :: known, duplicate
        character(:), allocatable :: why
        integer :: k, j

        allocate (roots(0))
        do k = 1, size(found)
            duplicate = .false.
            do j = 1, size(roots)
                if (roots(j) == found(k)) duplicate = .true.
            end do
            if (duplicate) cycle
            value = simplified(engine, subs(f, x, found(k)))
            if (.not. (value == num(f%a, 0))) then
                ! A residual with parameters, such as exp(log(a)) - a, stays:
                ! the inverse holds wherever it is defined. A closed residual
                ! must vanish numerically.
                call numeric_value(value, v, known, why)
                if (known .and. abs(v) > 1.0e-12_dp) cycle
                if (.not. known .and. .not. has_free_symbol(value)) cycle
            end if
            roots = [roots, found(k)]
        end do
    end subroutine keep_verified

    recursive subroutine exp_slopes(engine, e, x, slopes, linear)
        class(engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: e, x
        type(expr_t), allocatable, intent(inout) :: slopes(:)
        logical, intent(inout) :: linear
        type(expr_t) :: c
        integer :: k

        if (.not. linear) return
        if (e == x) then
            linear = .false.
            return
        end if
        if (e%kind() == NK_FUNC .and. e%nargs() == 1) then
            if (chars(e%name()) == "exp" .and. depends(e%arg(1), x)) then
                c = simplified(engine, diff(e%arg(1), x))
                if (depends(c, x) .or. (c%kind() /= NK_INT .and. c%kind() /= NK_RAT)) then
                    linear = .false.
                    return
                end if
                slopes = [slopes, c]
                return
            end if
        end if
        do k = 1, e%nargs()
            call exp_slopes(engine, e%arg(k), x, slopes, linear)
        end do
    end subroutine exp_slopes

    !> e with exp(c*x + d) replaced by exp(d)*y**(c/g).
    recursive function replace_exp(engine, e, x, g, y) result(out)
        class(engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: e, x, g, y
        type(expr_t) :: out, c, d, child
        integer, allocatable :: children(:)
        integer :: k

        out = e
        if (e%nargs() == 0) return
        if (e%kind() == NK_FUNC .and. e%nargs() == 1) then
            if (chars(e%name()) == "exp" .and. depends(e%arg(1), x)) then
                c = simplified(engine, diff(e%arg(1), x))
                d = simplified(engine, e%arg(1) - c*x)
                out = exp(d)*y**simplified(engine, c/g)
                return
            end if
        end if
        allocate (children(e%nargs()))
        do k = 1, e%nargs()
            child = replace_exp(engine, e%arg(k), x, g, y)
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
    end function replace_exp

    !> gcd(p/q, r/s) = gcd(p*s, r*q)/(q*s) of two rationals.
    logical function rational_gcd(x, y, g) result(ok)
        type(expr_t), intent(in) :: x, y
        type(expr_t), intent(out) :: g
        integer(int64) :: p, q, r, s, m, n, t
        ok = .false.
        g = x
        call parts(x, p, q)
        call parts(y, r, s)
        if (q == 0 .or. s == 0) return
        m = abs(p*s)
        n = abs(r*q)
        do while (n /= 0)
            t = mod(m, n)
            m = n
            n = t
        end do
        if (m == 0) return
        g = rat(x%a, m, q*s)
        ok = .true.
    contains
        subroutine parts(e, numer, denom)
            type(expr_t), intent(in) :: e
            integer(int64), intent(out) :: numer, denom
            numer = 0
            denom = 0
            if (e%kind() == NK_INT) then
                numer = e%int_value()
                denom = 1
            else if (e%kind() == NK_RAT) then
                numer = e%int_value()
                denom = e%den_value()
            end if
        end subroutine parts
    end function rational_gcd

    subroutine split_coefficient(term, x, coefficient, h)
        type(expr_t), intent(in) :: term, x
        type(expr_t), intent(out) :: coefficient, h
        integer :: k
        coefficient = num(term%a, 1)
        h = term
        if (term%kind() /= NK_MUL) return
        h = num(term%a, 1)
        do k = 1, term%nargs()
            if (depends(term%arg(k), x)) then
                h = h*term%arg(k)
            else
                coefficient = coefficient*term%arg(k)
            end if
        end do
    end subroutine split_coefficient

    integer function summand_count(e) result(n)
        type(expr_t), intent(in) :: e
        n = 1
        if (e%kind() == NK_ADD) n = e%nargs()
    end function summand_count

    function summand(e, k) result(t)
        type(expr_t), intent(in) :: e
        integer, intent(in) :: k
        type(expr_t) :: t
        t = e
        if (e%kind() == NK_ADD) t = e%arg(k)
    end function summand

    function simplified(engine, e) result(s)
        class(engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: e
        type(expr_t) :: s
        type(engine_result_t) :: r
        r = engine%simplify(e)
        s = e
        if (r%ok) s = r%value
    end function simplified

    logical function positive_number(e) result(yes)
        type(expr_t), intent(in) :: e
        real(dp) :: v
        logical :: known
        character(:), allocatable :: why
        yes = .false.
        if (e%kind() /= NK_INT .and. e%kind() /= NK_RAT) return
        call numeric_value(e, v, known, why)
        yes = known .and. v > 0
    end function positive_number

    recursive logical function has_free_symbol(e) result(yes)
        type(expr_t), intent(in) :: e
        integer :: k
        yes = e%kind() == NK_SYM
        if (yes) return
        do k = 1, e%nargs()
            if (has_free_symbol(e%arg(k))) then
                yes = .true.
                return
            end if
        end do
    end function has_free_symbol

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

end module fortsym_solve_transcendental
