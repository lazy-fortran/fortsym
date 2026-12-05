program test_fortsym_trigsimp
    ! trigsimp against SymPy 1.14's trigsimp for the same expressions. Each
    ! result must equal SymPy's form and agree numerically with the input at
    ! several points, which checks that it is an identity.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortsym
    implicit none
    type(expr_t) :: x, y
    integer :: failures

    failures = 0
    call symbols("x y", x, y)

    call expect("sin(x) cos(x)", sin(x)*cos(x), sin(2*x)/2)
    call expect("2 sin(x)**2 - 1", 2*sin(x)**2 - 1, -cos(2*x))
    call expect("cos(x)**4 - sin(x)**4", cos(x)**4 - sin(x)**4, cos(2*x))
    call expect("cos(x)**2 - sin(x)**2", cos(x)**2 - sin(x)**2, cos(2*x))
    call expect("angle sum", sin(x)*cos(y) + cos(x)*sin(y), sin(x + y))
    call expect("sin/cos", sin(x)/cos(x), tan(x))
    call expect("Pythagoras", sin(x)**2 + cos(x)**2, num(1))
    call expect("1 - 2 sin**2 cos**2", 1 - 2*sin(x)**2*cos(x)**2, (cos(4*x) + 3)/4)
    call expect("sin(x)**2 stays", sin(x)**2, sin(x)**2)

    if (failures > 0) then
        print '(i0, a)', failures, " check(s) failed"
        error stop 1
    end if
    print '(a)', "PASS: trigsimp"
contains
    subroutine expect(label, e, expected)
        character(*), intent(in) :: label
        type(expr_t), intent(in) :: e, expected
        type(expr_t) :: got
        real(dp) :: points(3) = [0.3_dp, 1.1_dp, -2.4_dp], u, v
        logical :: known
        character(:), allocatable :: why
        integer :: i
        got = trigsimp(e)
        call check(label//": form", simplify(got - expected) == num(0))
        do i = 1, 3
            call numeric_value(subs(subs(e, x, real_expr(points(i))), y, real_expr(0.7_dp)), &
                u, known, why)
            call numeric_value(subs(subs(got, x, real_expr(points(i))), y, real_expr(0.7_dp)), &
                v, known, why)
            call check(label//": identity", known .and. abs(u - v) < 1.0e-13_dp)
        end do
    end subroutine expect

    subroutine check(label, condition)
        character(*), intent(in) :: label
        logical, intent(in) :: condition
        if (.not. condition) then
            print '(2a)', "FAIL ", label
            failures = failures + 1
        end if
    end subroutine check
end program test_fortsym_trigsimp
