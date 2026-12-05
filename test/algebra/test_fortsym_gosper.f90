program test_fortsym_gosper
    ! Sums of hypergeometric terms through Gosper's algorithm and infinite
    ! series through polylog, exp and the limit of a Gosper antidifference.
    ! Finite sums are compared with a Fortran loop over their terms at several
    ! upper bounds, including the empty range; infinite sums with their known
    ! values (SymPy 1.14 summation gives the same).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortsym
    implicit none
    type(expr_t) :: k, n, x
    integer :: failures

    failures = 0
    call symbols("k n x", k, n, x)

    call finite("k*2**k", k*num(2)**k, 0, term_k2k)
    call finite("1/(k*(k+1))", 1/(k*(k + 1)), 1, term_telescoping)
    call finite("k*k!", k*fact(k), 1, term_kfact)
    call finite("k**2*3**k", k**2*num(3)**k, 0, term_k2_3k)
    call finite("(4k+1) k!/(2k+1)!", (4*k + 1)*fact(k)/fact(2*k + 1), 0, term_ratio_fact)
    call refused("k!", fact(k))
    call refused("1/k", 1/k)

    call infinite("k/2**k", k/num(2)**k, 1, 2.0_dp)
    call infinite("k**2/2**k", k**2/num(2)**k, 1, 6.0_dp)
    call infinite("(-1)**k/k", num(-1)**k/k, 1, -log(2.0_dp))
    call infinite("1/(k 2**k)", 1/(k*num(2)**k), 1, log(2.0_dp))
    call infinite("(-1)**(k+1)/k**2", num(-1)**(k + 1)/k**2, 1, acos(-1.0_dp)**2/12)
    call infinite("1/(k (k+1))", 1/(k*(k + 1)), 2, 0.5_dp)
    call check("sum x**k/k! = exp(x)", &
        summation(x**k/fact(k), k, num(0), oo_expr()) == exp(x))
    call check("sum x**k/k with symbolic x is refused", .not. summed(x**k/k))

    if (failures > 0) then
        print '(i0, a)', failures, " check(s) failed"
        error stop 1
    end if
    print '(a)', "PASS: Gosper sums"
contains
    function fact(e) result(f)
        type(expr_t), intent(in) :: e
        type(expr_t) :: f
        f = func("factorial", [e])
    end function fact

    real(dp) function factorial_value(m)
        integer, intent(in) :: m
        integer :: i
        factorial_value = 1.0_dp
        do i = 2, m
            factorial_value = factorial_value*i
        end do
    end function factorial_value

    real(dp) function term_k2k(j)
        integer, intent(in) :: j
        term_k2k = j*2.0_dp**j
    end function term_k2k

    real(dp) function term_telescoping(j)
        integer, intent(in) :: j
        term_telescoping = 1.0_dp/(j*(j + 1.0_dp))
    end function term_telescoping

    real(dp) function term_kfact(j)
        integer, intent(in) :: j
        term_kfact = j*factorial_value(j)
    end function term_kfact

    real(dp) function term_k2_3k(j)
        integer, intent(in) :: j
        term_k2_3k = j**2*3.0_dp**j
    end function term_k2_3k

    real(dp) function term_ratio_fact(j)
        integer, intent(in) :: j
        term_ratio_fact = (4*j + 1)*factorial_value(j)/factorial_value(2*j + 1)
    end function term_ratio_fact

    subroutine finite(label, term, lower, loop_term)
        character(*), intent(in) :: label
        type(expr_t), intent(in) :: term
        integer, intent(in) :: lower
        interface
            real(dp) function loop_term(j)
                import :: dp
                integer, intent(in) :: j
            end function loop_term
        end interface
        type(expr_t) :: closed
        real(dp) :: v, total
        logical :: good
        character(:), allocatable :: why
        integer :: upper, j

        closed = summation(term, k, num(lower), n, ok=good, message=why)
        if (.not. good) then
            call check(label//" sums: "//why, .false.)
            return
        end if
        do upper = lower - 1, lower + 6
            total = 0.0_dp
            do j = lower, upper
                total = total + loop_term(j)
            end do
            call numeric_value(simplify(subs(closed, n, num(upper))), v, good, why)
            call check(label//" at n = "//achar(48 + mod(upper + 10, 10)), &
                good .and. abs(v - total) <= 1.0e-12_dp*max(1.0_dp, abs(total)))
        end do
    end subroutine finite

    subroutine refused(label, term)
        character(*), intent(in) :: label
        type(expr_t), intent(in) :: term
        type(expr_t) :: closed
        logical :: good
        closed = summation(term, k, num(1), n, ok=good)
        call check(label//" is refused", .not. good)
    end subroutine refused

    subroutine infinite(label, term, lower, expected)
        character(*), intent(in) :: label
        type(expr_t), intent(in) :: term
        integer, intent(in) :: lower
        real(dp), intent(in) :: expected
        type(expr_t) :: value
        real(dp) :: v
        logical :: good
        character(:), allocatable :: why
        value = summation(term, k, num(lower), oo_expr(), ok=good, message=why)
        if (.not. good) then
            call check(label//": "//why, .false.)
            return
        end if
        call numeric_value(value, v, good, why)
        call check(label, good .and. abs(v - expected) <= 1.0e-13_dp*max(1.0_dp, abs(expected)))
    end subroutine infinite

    logical function summed(term)
        type(expr_t), intent(in) :: term
        type(expr_t) :: value
        value = summation(term, k, num(1), oo_expr(), ok=summed)
    end function summed

    subroutine check(label, condition)
        character(*), intent(in) :: label
        logical, intent(in) :: condition
        if (.not. condition) then
            print '(2a)', "FAIL ", label
            failures = failures + 1
        end if
    end subroutine check
end program test_fortsym_gosper
