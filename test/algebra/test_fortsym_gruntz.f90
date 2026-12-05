program test_fortsym_gruntz
    ! Limits at infinity that need Gruntz's algorithm: cancellations between
    ! terms of different growth, nested exponentials and logarithms, and
    ! growth ratios such as log(3)/log(5). The expected values are those of
    ! SymPy 1.14's gruntz() for the same expressions (sympy/series/tests/
    ! test_gruntz.py); their growth makes sampling at large x useless as an
    ! oracle. A finite value is compared numerically, an infinite one by kind.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortsym
    implicit none
    type(expr_t) :: x
    integer :: failures

    failures = 0
    call symbols("x", x)
    call finite("exp(x)*(exp(1/x + exp(-x)) - exp(1/x))", &
        exp(x)*(exp(1/x + exp(-x)) - exp(1/x)), 1.0_dp)
    call finite("(exp(1/x - exp(-x)) - exp(1/x))*exp(x)", &
        (exp(1/x - exp(-x)) - exp(1/x))*exp(x), -1.0_dp)
    call finite("exp(x)*(sin(1/x + exp(-x)) - sin(1/x))", &
        exp(x)*(sin(1/x + exp(-x)) - sin(1/x)), 1.0_dp)
    call finite("x*exp(x)*(log(x + exp(-x)) - log(x))", &
        x*exp(x)*(log(x + exp(-x)) - log(x)), 1.0_dp)
    call finite("(3**x + 5**x)**(1/x)", (num(3)**x + num(5)**x)**(1/x), 5.0_dp)
    call finite("x**(1/log(x))", x**(1/log(x)), exp(1.0_dp))
    call finite("(x*log(1 + 1/x) - 1)*x", (x*log(1 + 1/x) - 1)*x, -0.5_dp)
    call finite("x - log(exp(x) + 1)", x - log(exp(x) + 1), 0.0_dp)
    call finite("log(x + exp(x))/x", log(x + exp(x))/x, 1.0_dp)
    call finite("log(log(x*exp(x*exp(x)) + 1)) - exp(exp(log(log(x)) + 1/x))", &
        log(log(x*exp(x*exp(x)) + 1)) - exp(exp(log(log(x)) + 1/x)), 0.0_dp)
    call finite("(exp(x*exp(-x)/(exp(-x) + exp(-2*x**2/(x + 1)))) - exp(x))/x", &
        (exp(x*exp(-x)/(exp(-x) + exp(-2*x**2/(x + 1)))) - exp(x))/x, -exp(2.0_dp))
    call finite("exp(log(log(x + exp(log(x)*log(log(x)))))/log(log(log(exp(x) + x + log(x)))))", &
        exp(log(log(x + exp(log(x)*log(log(x)))))/log(log(log(exp(x) + x + log(x))))), &
        exp(1.0_dp))
    call infinite("exp(exp(x - exp(-x))/(1 - 1/x)) - exp(exp(x))", &
        exp(exp(x - exp(-x))/(1 - 1/x)) - exp(exp(x)), oo_expr())
    call infinite("exp(exp(exp(x + exp(-x))))/exp(exp(exp(x)))", &
        exp(exp(exp(x + exp(-x))))/exp(exp(exp(x))), oo_expr())
    call infinite("exp(x)*(exp(1/x) - 1)", exp(x)*(exp(1/x) - 1), oo_expr())
    if (failures > 0) then
        print '(i0, a)', failures, " Gruntz limit(s) wrong"
        error stop 1
    end if
    print '(a)', "PASS: Gruntz limits agree with SymPy"
contains
    subroutine finite(label, f, expected)
        character(*), intent(in) :: label
        type(expr_t), intent(in) :: f
        real(dp), intent(in) :: expected
        type(expr_t) :: value
        real(dp) :: v
        logical :: good, known
        character(:), allocatable :: why
        value = limit(f, x, oo_expr(), ok=good, message=why)
        if (.not. good) then
            print '(3a)', "FAIL ", label, ": "//why
            failures = failures + 1
            return
        end if
        call numeric_value(value, v, known, why)
        if (.not. known .or. abs(v - expected) > 1.0e-12_dp*max(1.0_dp, abs(expected))) then
            print '(3a, dt)', "FAIL ", label, " = ", value
            failures = failures + 1
        end if
    end subroutine finite

    subroutine infinite(label, f, expected)
        character(*), intent(in) :: label
        type(expr_t), intent(in) :: f, expected
        type(expr_t) :: value
        logical :: good
        character(:), allocatable :: why
        value = limit(f, x, oo_expr(), ok=good, message=why)
        if (.not. good) then
            print '(3a)', "FAIL ", label, ": "//why
            failures = failures + 1
        else if (.not. (value == expected)) then
            print '(3a, dt)', "FAIL ", label, " = ", value
            failures = failures + 1
        end if
    end subroutine infinite
end program test_fortsym_gruntz
