module fortsym_solve_adapter
    ! Binding-safe public adapter for the verified one-equation solver.
    !
    ! The polynomial solver preserves multiplicity internally because that is
    ! useful to algebraic callers. SymPy's solve() returns distinct roots, so
    ! this compatibility boundary compacts distinct handles into the prefix
    ! reported by root_count after full polynomial verification succeeds.
    use fortsym_arena, only: arena_t, NK_FUNC, NK_SYM
    use fortsym_engine, only: engine_t, engine_result_t
    use fortsym_expr, only: expr_t, num, sqrt, operator(+), operator(-), operator(*), &
        operator(/), operator(**), operator(==)
    use fortsym_diff, only: diff
    use fortsym_subs, only: subs
    use fortsym_polysolve, only: solve_polynomial
    use fortsym_solve_rational, only: solve_rational_polynomial
    use fortsym_solve_transcendental, only: solve_transcendental
    use fortsym_string, only: chars
    implicit none
    private

    public :: calculate_solve
    public :: calculate_solveset
    public :: equation_residual

contains

    recursive subroutine calculate_solve(a, engine, equation, variable, roots, &
            root_count, ok, why)
        type(arena_t), target, intent(inout) :: a
        class(engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: equation, variable
        type(expr_t), allocatable, intent(out) :: roots(:)
        integer, intent(out) :: root_count
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t) :: residual
        character(:), allocatable :: transcendental_why
        type(engine_result_t) :: scalar
        character(:), allocatable :: polynomial_why
        character(:), allocatable :: rational_why
        logical :: good
        integer :: k, count

        allocate (roots(0))
        root_count = 0
        ok = .false.
        why = ""

        if (.not. same_arena_for_solve(equation, variable, a)) then
            why = "equation, variable, and arena must agree"
            return
        end if
        if (variable%kind() /= NK_SYM) then
            why = "solve variable must be a symbol"
            return
        end if
        call equation_residual(equation, residual, good, why)
        if (.not. good) return

        call solve_polynomial(a, residual, variable, roots, ok, &
            polynomial_why)
        if (ok) then
            ! solve_polynomial verifies every entry against the untouched
            ! original coefficient vector. Only the output convention differs
            ! here: SymPy's solve() suppresses repeated roots. Keep the
            ! solver-owned allocation and report the compact prefix instead of
            ! allocating a second array.
            count = 0
            do k = 1, size(roots)
                if (.not. contains_root(roots, count, roots(k))) then
                    count = count + 1
                    roots(count) = roots(k)
                end if
            end do
            root_count = count
            ok = .true.
            why = ""
            return
        end if

        call solve_rational_polynomial( &
            a, engine, residual, variable, roots, root_count, ok, rational_why)
        if (ok) return

        ! Polynomial extraction deliberately rejects symbolic coefficients and
        ! non-polynomial forms. The native scalar engine still covers the
        ! verified linear case, including expressions such as x + a.
        scalar = engine%solve(residual, variable)
        if (.not. scalar%ok) then
            call symbolic_quadratic(engine, residual, variable, roots, root_count, ok)
            if (ok) return
            call solve_transcendental(a, engine, residual, variable, &
                calculate_solve, roots, root_count, ok, transcendental_why)
            if (ok) return
            why = polynomial_why//"; rational solver: "//rational_why// &
                "; scalar solver: "//chars(scalar%message)// &
                "; transcendental solver: "//transcendental_why
            return
        end if
        deallocate (roots)
        allocate (roots(1))
        roots(1) = scalar%value
        root_count = 1
        ok = .true.
        why = ""
    end subroutine calculate_solve

    !> a*x**2 + b*x + c = 0 with a, b, c free of x and a /= 0:
    !> x = (-b +- sqrt(b**2 - 4*a*c))/(2*a), one root when the
    !> discriminant vanishes.
    subroutine symbolic_quadratic(engine, residual, x, roots, root_count, ok)
        class(engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: residual, x
        type(expr_t), allocatable, intent(inout) :: roots(:)
        integer, intent(out) :: root_count
        logical, intent(out) :: ok
        type(expr_t) :: expanded, c2, c1, c0, discriminant, check
        type(engine_result_t) :: r
        integer :: k

        ok = .false.
        root_count = 0
        r = engine%expand(residual)
        if (.not. r%ok) return
        expanded = r%value
        c2 = simplified(engine, diff(diff(expanded, x), x)/2)
        if (depends(c2, x) .or. c2 == num(x%a, 0)) return
        c1 = simplified(engine, subs(diff(expanded, x), x, num(x%a, 0)))
        c0 = simplified(engine, subs(expanded, x, num(x%a, 0)))
        if (depends(c1, x) .or. depends(c0, x)) return
        ! Degree 2 exactly: the expansion equals c2*x**2 + c1*x + c0.
        check = simplified(engine, expanded - (c2*x**2 + c1*x + c0))
        if (.not. (check == num(x%a, 0))) return
        discriminant = simplified(engine, c1**2 - 4*c2*c0)
        if (allocated(roots)) deallocate (roots)
        if (discriminant == num(x%a, 0)) then
            roots = [simplified(engine, -c1/(2*c2))]
        else
            roots = [simplified(engine, (-c1 - sqrt(discriminant))/(2*c2)), &
                simplified(engine, (-c1 + sqrt(discriminant))/(2*c2))]
        end if
        root_count = size(roots)
        do k = 1, root_count
            if (depends(roots(k), x)) return
        end do
        ok = .true.
    end subroutine symbolic_quadratic

    function simplified(engine, e) result(s)
        class(engine_t), intent(inout) :: engine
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

    subroutine calculate_solveset(a, engine, equation, variable, roots, &
            root_count, excluded_roots, excluded_count, ok, why)
        type(arena_t), target, intent(inout) :: a
        class(engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: equation, variable
        type(expr_t), allocatable, intent(out) :: roots(:), excluded_roots(:)
        integer, intent(out) :: root_count, excluded_count
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t) :: residual
        type(engine_result_t) :: scalar
        character(:), allocatable :: polynomial_why, rational_why
        logical :: good
        integer :: k, count

        allocate (roots(0), excluded_roots(0))
        root_count = 0
        excluded_count = 0
        ok = .false.
        why = ""

        if (.not. same_arena_for_solve(equation, variable, a)) then
            why = "equation, variable, and arena must agree"
            return
        end if
        if (variable%kind() /= NK_SYM) then
            why = "solve variable must be a symbol"
            return
        end if
        call equation_residual(equation, residual, good, why)
        if (.not. good) return

        call solve_polynomial(a, residual, variable, roots, ok, polynomial_why)
        if (ok) then
            count = 0
            do k = 1, size(roots)
                if (.not. contains_root(roots, count, roots(k))) then
                    count = count + 1
                    roots(count) = roots(k)
                end if
            end do
            root_count = count
            ok = .true.
            why = ""
            return
        end if

        call solve_rational_polynomial( &
            a, engine, residual, variable, roots, root_count, ok, rational_why, &
            excluded_roots, excluded_count)
        if (ok) return

        scalar = engine%solve(residual, variable)
        if (.not. scalar%ok) then
            why = polynomial_why//"; rational solver: "//rational_why// &
                "; scalar solver: "//chars(scalar%message)
            return
        end if
        deallocate (roots)
        allocate (roots(1))
        roots(1) = scalar%value
        root_count = 1
        ok = .true.
        why = ""
    end subroutine calculate_solveset

    subroutine equation_residual(equation, residual, ok, why)
        type(expr_t), intent(in) :: equation
        type(expr_t), intent(out) :: residual
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why

        residual = equation
        ok = .true.
        why = ""
        if (equation%kind() /= NK_FUNC) return
        if (chars(equation%name()) /= "Equal") return
        if (equation%nargs() /= 2) then
            ok = .false.
            why = "solve requires an equality with two sides"
            return
        end if
        residual = equation%arg(1) - equation%arg(2)
    end subroutine equation_residual

    logical function same_arena_for_solve(equation, variable, a) result(same)
        type(expr_t), intent(in) :: equation, variable
        type(arena_t), target, intent(in) :: a

        same = associated(equation%a, a) .and. associated(variable%a, a)
    end function same_arena_for_solve

    logical function contains_root(values, count, candidate) result(found)
        type(expr_t), intent(in) :: values(:), candidate
        integer, intent(in) :: count
        integer :: k

        found = .false.
        do k = 1, count
            if (values(k)%id == candidate%id) then
                found = .true.
                return
            end if
        end do
    end function contains_root

end module fortsym_solve_adapter
