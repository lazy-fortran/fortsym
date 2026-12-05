program test_fortsym_integral_functions
    ! Sine, cosine, exponential and logarithmic integrals and erfi. Numerical
    ! values are mpmath 1.4.1 si(), ci(), ei(), li() and erfi() at 20 digits;
    ! derivatives are the defining integrands (DLMF 6.2.1, 6.2.9, 6.2.11 and
    ! 7.2.1 with x -> i x).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortsym
    implicit none
    type(expr_t) :: x
    integer :: failures

    failures = 0
    call symbols("x", x)

    call numeric("Si(0.5)", sine_integral(real_expr(0.5_dp)), 0.49310741804306668916_dp)
    call numeric("Si(7)", sine_integral(real_expr(7.0_dp)), 1.4545966142480935906_dp)
    call numeric("Si(-3)", sine_integral(real_expr(-3.0_dp)), -1.8486525279994682564_dp)
    call numeric("Ci(0.5)", cosine_integral(real_expr(0.5_dp)), -0.17778407880661290134_dp)
    call numeric("Ci(30)", cosine_integral(real_expr(30.0_dp)), -0.033032417282071143779_dp)
    call numeric("Ei(-5)", exponential_integral(real_expr(-5.0_dp)), -0.0011482955912753257973_dp)
    call numeric("Ei(-0.5)", exponential_integral(real_expr(-0.5_dp)), -0.55977359477616081175_dp)
    call numeric("Ei(3)", exponential_integral(real_expr(3.0_dp)), 9.933832570625416558_dp)
    call numeric("Ei(100)", exponential_integral(real_expr(100.0_dp)), 2.7155527448538798219e41_dp)
    call numeric("li(0.5)", logarithmic_integral(real_expr(0.5_dp)), -0.37867104306108797673_dp)
    call numeric("li(1000)", logarithmic_integral(real_expr(1000.0_dp)), 177.60965799015222669_dp)
    call numeric("erfi(2)", erfi(real_expr(2.0_dp)), 18.564802414575552599_dp)
    call numeric("erfi(-0.5)", erfi(real_expr(-0.5_dp)), -0.61495209469651098084_dp)
    call check("Ci(-1) has no real value", .not. defined(cosine_integral(real_expr(-1.0_dp))))

    call check("d Si(2x)/dx", simplify(diff(sine_integral(2*x), x) - sin(2*x)/x) == num(0))
    call check("d Ci(x)/dx", simplify(diff(cosine_integral(x), x) - cos(x)/x) == num(0))
    call check("d Ei(x)/dx", simplify(diff(exponential_integral(x), x) - exp(x)/x) == num(0))
    call check("d li(x)/dx", simplify(diff(logarithmic_integral(x), x) - 1/log(x)) == num(0))
    call check("Si(0) = erfi(0) = li(0) = 0", simplify(sine_integral(num(0)) + &
        erfi(num(0)) + logarithmic_integral(num(0))) == num(0))
    call check("LaTeX of Ei", latex(exponential_integral(x)) == "\operatorname{Ei}{\left(x\right)}")

    if (failures > 0) then
        print '(i0, a)', failures, " check(s) failed"
        error stop 1
    end if
    print '(a)', "PASS: integral functions"
contains
    subroutine check(label, condition)
        character(*), intent(in) :: label
        logical, intent(in) :: condition
        if (.not. condition) then
            print '(2a)', "FAIL ", label
            failures = failures + 1
        end if
    end subroutine check

    logical function defined(f)
        type(expr_t), intent(in) :: f
        real(dp) :: v
        character(:), allocatable :: why
        call numeric_value(f, v, defined, why)
    end function defined

    subroutine numeric(label, f, expected)
        character(*), intent(in) :: label
        type(expr_t), intent(in) :: f
        real(dp), intent(in) :: expected
        real(dp) :: v
        logical :: known
        character(:), allocatable :: why
        call numeric_value(f, v, known, why)
        call check(label, known .and. abs(v - expected) <= 1.0e-14_dp*abs(expected))
    end subroutine numeric
end program test_fortsym_integral_functions
