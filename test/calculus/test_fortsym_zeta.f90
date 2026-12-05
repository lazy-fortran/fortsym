program test_fortsym_zeta
    ! Riemann zeta(s) and the polylogarithm Li_s(z). Exact values are those
    ! SymPy 1.14 returns for zeta(n), polylog(n, z) and its expand_func
    ! (Li_1(z) = -log(1 - z)). Numerical values are mpmath 1.4.1 zeta() and
    ! polylog() at 25 digits.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortsym
    implicit none
    type(expr_t) :: x
    integer :: failures

    failures = 0
    call symbols("x", x)

    call closed("zeta(2) = pi**2/6", riemann_zeta(2), pi_expr()**2/6)
    call closed("zeta(-1) = -1/12", riemann_zeta(-1), rat(-1, 12))
    call closed("zeta(0) = -1/2", riemann_zeta(0), rat(-1, 2))
    call closed("zeta(-2) = 0", riemann_zeta(-2), num(0))
    call closed("zeta(-3) = 1/120", riemann_zeta(-3), rat(1, 120))
    call closed("zeta(20)", riemann_zeta(20), &
        174611*pi_expr()**20/num(1531329465290625_int64))
    call check("zeta(1) = zoo", simplify(riemann_zeta(1)) == zoo_expr(x%a))
    call check("zeta(3) stays unevaluated", simplify(riemann_zeta(3)) == riemann_zeta(3))

    call closed("Li_s(0) = 0", polylog(x, num(0)), num(0))
    call closed("Li_3(1) = zeta(3)", polylog(3, num(1)), riemann_zeta(3))
    call closed("Li_3(-1) = -3 zeta(3)/4", polylog(3, num(-1)), -3*riemann_zeta(3)/4)
    call closed("Li_1(-1) = -log(2)", polylog(1, num(-1)), -log(num(2)))
    call closed("Li_2(1/2) = pi**2/12 - log(2)**2/2", polylog(2, rat(1, 2)), &
        pi_expr()**2/12 - log(num(2))**2/2)
    call closed("Li_1(x) = -log(1 - x)", polylog(1, x), -log(1 - x))
    call closed("Li_0(x) = x/(1 - x)", polylog(0, x), x/(1 - x))
    call closed("Li_-2(x) = x (1 + x)/(1 - x)**3", polylog(-2, x), x*(1 + x)/(1 - x)**3)
    call closed("Li_-3(x) = x (1 + 4 x + x**2)/(1 - x)**4", polylog(-3, x), &
        x*(1 + 4*x + x**2)/(1 - x)**4)
    call closed("d Li_3(x)/dx = Li_2(x)/x", diff(polylog(3, x), x), polylog(2, x)/x)

    call check("LaTeX of zeta", latex(riemann_zeta(x)) == "\zeta{\left(x\right)}")
    call check("LaTeX of Li", latex(polylog(2, x)) == "\operatorname{Li}_{2}{\left(x\right)}")

    call numeric("zeta(3)", riemann_zeta(real_expr(3.0_dp)), 1.202056903159594285399738_dp)
    call numeric("zeta(1/2)", riemann_zeta(real_expr(0.5_dp)), -1.460354508809586812889499_dp)
    call numeric("zeta(-5/2)", riemann_zeta(real_expr(-2.5_dp)), 0.008516928777850330542358567_dp)
    call numeric("zeta(0.999)", riemann_zeta(real_expr(0.999_dp)), -999.4228571557879018315657_dp)
    call numeric("Li_2(0.9)", polylog(real_expr(2.0_dp), real_expr(0.9_dp)), &
        1.299714723004958781979571_dp)
    call numeric("Li_3(-0.7)", polylog(real_expr(3.0_dp), real_expr(-0.7_dp)), &
        -0.6486663212852354551146492_dp)
    call numeric("Li_5/2(0.3)", polylog(real_expr(2.5_dp), real_expr(0.3_dp)), &
        0.3179489694783296214321155_dp)
    call numeric("Li_-2(0.6)", polylog(real_expr(-2.0_dp), real_expr(0.6_dp)), &
        14.99999999999999673871987_dp)
    call numeric("Li_3/2(-1)", polylog(real_expr(1.5_dp), real_expr(-1.0_dp)), &
        -0.7651470246254079453672688_dp)
    call numeric("Li_1/2(0.8)", polylog(real_expr(0.5_dp), real_expr(0.8_dp)), &
        2.337556409557823299943038_dp)

    if (failures > 0) then
        print '(i0, a)', failures, " zeta/polylog check(s) failed"
        error stop 1
    end if
    print '(a)', "PASS: zeta and polylog"
contains
    subroutine check(label, condition)
        character(*), intent(in) :: label
        logical, intent(in) :: condition
        if (.not. condition) then
            print '(2a)', "FAIL ", label
            failures = failures + 1
        end if
    end subroutine check

    subroutine closed(label, f, expected)
        character(*), intent(in) :: label
        type(expr_t), intent(in) :: f, expected
        call check(label, simplify(together(simplify(f) - expected)) == num(0))
    end subroutine closed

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
end program test_fortsym_zeta
