program test_fortsym_inequality
    ! Univariate rational inequalities. The returned set is checked on a grid
    ! of 401 points in [-5, 5] against the inequality evaluated numerically,
    ! which shares no code with the sign chart. The sets are those SymPy
    ! 1.14's solve_univariate_inequality returns.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortsym
    implicit none
    type(expr_t) :: x
    integer :: failures

    failures = 0
    call symbols("x", x)

    call check_set("x**2 - 1 < 0", less(x**2 - 1, num(0)), -1, x**2 - 1)
    call check_set("x**2 - 1 >= 0", greater_equal(x**2 - 1, num(0)), 2, x**2 - 1)
    call check_set("(x - 1)/(x + 2) > 0", greater((x - 1)/(x + 2), num(0)), 1, (x - 1)/(x + 2))
    call check_set("x**3 - x <= 0", less_equal(x**3 - x, num(0)), -2, x**3 - x)
    call check_set("x**2 + 1 > 0", greater(x**2 + 1, num(0)), 1, x**2 + 1)
    call check_set("x**2 + 1 < 0", less(x**2 + 1, num(0)), -1, x**2 + 1)
    call check_set("(x - 1)**2 <= 0", less_equal((x - 1)**2, num(0)), -2, (x - 1)**2)
    call check_set("1/(x - 3) >= 0", greater_equal(1/(x - 3), num(0)), 2, 1/(x - 3))
    call check_set("x**2 - 2 > 0", greater(x**2 - 2, num(0)), 1, x**2 - 2)
    call check_set("2x - 1 > 0", greater(2*x - 1, num(0)), 1, 2*x - 1)

    if (failures > 0) then
        print '(i0, a)', failures, " check(s) failed"
        error stop 1
    end if
    print '(a)', "PASS: inequalities"
contains
    !> wanted: 1 for f > 0, 2 for f >= 0, -1 for f < 0, -2 for f <= 0.
    subroutine check_set(label, relation, wanted, f)
        character(*), intent(in) :: label
        type(expr_t), intent(in) :: relation, f
        integer, intent(in) :: wanted
        type(expr_t) :: set
        logical :: good, inside, expected, defined
        character(:), allocatable :: why
        real(dp) :: t, v
        integer :: i

        set = solve_inequality(relation, x, ok=good, message=why)
        if (.not. good) then
            call check(label//": "//why, .false.)
            return
        end if
        do i = 0, 400
            t = -5.0_dp + 0.025_dp*i + 1.0e-7_dp
            call numeric_value(subs(f, x, real_expr(t)), v, defined, why)
            if (defined) then
                select case (wanted)
                case (1);  expected = v > 0
                case (2);  expected = v >= 0
                case (-1); expected = v < 0
                case default; expected = v <= 0
                end select
            else
                expected = .false.
            end if
            inside = holds(set, t)
            if (inside .neqv. expected) then
                call check(label//": membership on the grid", .false.)
                return
            end if
        end do
    end subroutine check_set

    !> The set, a nesting of Or, And and relations with numeric bounds, at x = t.
    recursive logical function holds(set, t) result(yes)
        type(expr_t), intent(in) :: set
        real(dp), intent(in) :: t
        real(dp) :: left, right
        character(:), allocatable :: head
        integer :: i
        yes = .false.
        head = chars(set%name())
        select case (head)
        case ("True")
            yes = .true.
        case ("False")
            yes = .false.
        case ("Or")
            do i = 1, set%nargs()
                if (holds(set%arg(i), t)) yes = .true.
            end do
        case ("And")
            yes = .true.
            do i = 1, set%nargs()
                if (.not. holds(set%arg(i), t)) yes = .false.
            end do
        case default
            left = value_at(set%arg(1), t)
            right = value_at(set%arg(2), t)
            select case (head)
            case ("Less");      yes = left < right
            case ("LessEqual"); yes = left <= right
            case ("Equal");     yes = abs(left - right) < 1.0e-12_dp
            end select
        end select
    end function holds

    !> e at x = t, with oo and -oo as the largest and smallest doubles.
    real(dp) function value_at(e, t) result(v)
        type(expr_t), intent(in) :: e
        real(dp), intent(in) :: t
        logical :: known
        character(:), allocatable :: why
        if (e == oo_expr()) then
            v = huge(1.0_dp)
        else if (e == -oo_expr()) then
            v = -huge(1.0_dp)
        else
            call numeric_value(subs(e, x, real_expr(t)), v, known, why)
        end if
    end function value_at

    subroutine check(label, condition)
        character(*), intent(in) :: label
        logical, intent(in) :: condition
        if (.not. condition) then
            print '(2a)', "FAIL ", label
            failures = failures + 1
        end if
    end subroutine check
end program test_fortsym_inequality
