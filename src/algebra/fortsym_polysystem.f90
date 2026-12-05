module fortsym_polysystem
    ! Systems of polynomial equations with finitely many solutions.
    !
    ! The reduced Groebner basis G in lexicographic order x_1 > ... > x_n has
    ! the same solutions as the system, and when there are finitely many of
    ! them it is triangular: for every j some element depends only on
    ! x_j, ..., x_n and has positive degree in x_j (Cox, Little and O'Shea,
    ! Ideals, Varieties, and Algorithms, 4th ed., 2015, chapter 3, theorems
    ! 3.1.1 and 3.5.6). The solutions are built from x_n upwards: with
    ! x_(j+1), ..., x_n fixed, the elements of G in x_j, ..., x_n become
    ! univariate in x_j, the one of least degree is solved, and a root is kept
    ! when the others vanish there. Every solution is finally substituted back
    ! into the original equations.
    use fortsym_arena, only: NK_INT, NK_RAT
    use fortsym_expr, only: expr_t, num, operator(+), operator(-), operator(*), &
        operator(==)
    use fortsym_subs, only: subs
    use fortsym_numeric, only: numeric_value
    use fortsym_engine, only: engine_result_t, VERDICT_TRUE, VERDICT_FALSE
    use fortsym_engine_native, only: native_engine_t, make_native_engine
    use fortsym_poly, only: poly_groebner, poly_coefficient_list
    use fortsym_solve_adapter, only: calculate_solve
    implicit none
    private
    public :: solve_polynomial_system

    integer, parameter :: MAX_SOLUTIONS = 256

contains

    !> solutions(s, j) is the value of vars(j) in solution s.
    subroutine solve_polynomial_system(equations, vars, solutions, ok, why)
        type(expr_t), intent(in) :: equations(:), vars(:)
        type(expr_t), allocatable, intent(out) :: solutions(:, :)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(native_engine_t) :: eng
        type(expr_t), allocatable :: basis(:), values(:), found(:, :)
        integer :: n, count, s, i
        logical :: good

        n = size(vars)
        allocate (solutions(0, n), found(MAX_SOLUTIONS, n), values(n))
        ok = .false.
        why = ""
        if (size(equations) < 1 .or. n < 1) then
            why = "a system needs equations and variables"
            return
        end if
        eng = make_native_engine(equations(1)%a)
        call poly_groebner(equations(1)%a, equations, vars, basis, ok, why)
        if (.not. ok) return
        do i = 1, size(basis)
            if (basis(i)%kind() == NK_INT .or. basis(i)%kind() == NK_RAT) then
                ! A nonzero constant in the ideal: no solution.
                ok = .true.
                return
            end if
        end do
        count = 0
        values = vars
        call extend(n, values, ok, why)
        if (.not. ok) return
        do s = 1, count
            good = .true.
            do i = 1, size(equations)
                if (.not. vanishes(eng, substituted(equations(i), vars, found(s, :)))) then
                    good = .false.
                    exit
                end if
            end do
            if (.not. good) then
                ok = .false.
                why = "a solution from the Groebner basis does not satisfy the equations"
                return
            end if
        end do
        deallocate (solutions)
        allocate (solutions(count, n))
        solutions = found(1:count, :)
        ok = .true.
    contains
        recursive subroutine extend(j, assigned, ok, why)
            integer, intent(in) :: j
            type(expr_t), intent(inout) :: assigned(:)
            logical, intent(out) :: ok
            character(:), allocatable, intent(out) :: why
            type(expr_t), allocatable :: candidates(:), roots(:)
            type(expr_t) :: p
            integer :: i, k, best, best_degree, degree, root_count
            logical :: keep

            ok = .true.
            why = ""
            if (j == 0) then
                if (count == MAX_SOLUTIONS) then
                    ok = .false.
                    why = "more solutions than the limit"
                    return
                end if
                count = count + 1
                found(count, :) = assigned
                return
            end if
            allocate (candidates(0))
            best = 0
            best_degree = huge(1)
            do i = 1, size(basis)
                if (.not. depends_only_on(basis(i), vars, j)) cycle
                p = simplified(eng, substituted(basis(i), vars(j + 1:), assigned(j + 1:)))
                if (p == num(p%a, 0)) cycle
                degree = degree_in(p, vars(j))
                if (degree < 1) then
                    ! A nonzero constant: this branch has no solution.
                    return
                end if
                candidates = [candidates, p]
                if (degree < best_degree) then
                    best_degree = degree
                    best = size(candidates)
                end if
            end do
            if (best == 0) then
                ok = .false.
                why = "the system has infinitely many solutions in "//chars_of(vars(j))
                return
            end if
            call calculate_solve(equations(1)%a, eng, candidates(best), vars(j), roots, &
                root_count, ok, why)
            if (.not. ok) then
                why = "cannot solve "//why
                return
            end if
            do k = 1, root_count
                keep = .true.
                do i = 1, size(candidates)
                    if (i == best) cycle
                    if (.not. vanishes(eng, subs(candidates(i), vars(j), roots(k)))) then
                        keep = .false.
                        exit
                    end if
                end do
                if (.not. keep) cycle
                assigned(j) = roots(k)
                call extend(j - 1, assigned, ok, why)
                if (.not. ok) return
            end do
            assigned(j) = vars(j)
        end subroutine extend
    end subroutine solve_polynomial_system

    !> True when every generator of e among vars has index j or more.
    recursive logical function depends_only_on(e, vars, j) result(yes)
        type(expr_t), intent(in) :: e, vars(:)
        integer, intent(in) :: j
        integer :: i
        yes = .true.
        do i = 1, j - 1
            if (contains(e, vars(i))) then
                yes = .false.
                return
            end if
        end do
        yes = contains(e, vars(j))
    end function depends_only_on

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

    integer function degree_in(p, v) result(degree)
        type(expr_t), intent(in) :: p, v
        type(expr_t), allocatable :: coefficients(:)
        character(:), allocatable :: why
        logical :: ok
        degree = 0
        call poly_coefficient_list(p%a, p, v, coefficients, ok, why)
        if (ok) degree = size(coefficients) - 1
    end function degree_in

    function substituted(e, vars, values) result(out)
        type(expr_t), intent(in) :: e, vars(:), values(:)
        type(expr_t) :: out
        integer :: i
        out = e
        do i = 1, size(vars)
            if (.not. (values(i) == vars(i))) out = subs(out, vars(i), values(i))
        end do
    end function substituted

    !> Zero by the symbolic zero test, or, when that is undecided, by a
    !> numerical value below 1e-9 in modulus.
    logical function vanishes(eng, e) result(yes)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: e
        type(engine_result_t) :: r
        real(8) :: v
        logical :: known
        character(:), allocatable :: why
        r = eng%zero_test(e)
        if (r%ok .and. r%verdict == VERDICT_TRUE) then
            yes = .true.
            return
        end if
        yes = .false.
        if (r%ok .and. r%verdict == VERDICT_FALSE) return
        call numeric_value(e, v, known, why)
        yes = known .and. abs(v) < 1.0d-9
    end function vanishes

    function simplified(eng, e) result(s)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: e
        type(expr_t) :: s
        type(engine_result_t) :: r
        r = eng%simplify(e)
        s = e
        if (r%ok) s = r%value
    end function simplified

    function chars_of(v) result(text)
        use fortsym_string, only: chars
        type(expr_t), intent(in) :: v
        character(:), allocatable :: text
        text = chars(v%name())
    end function chars_of
end module fortsym_polysystem
