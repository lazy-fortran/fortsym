program test_fortsym_rsolve
    ! Linear recurrences with constant coefficients. Each closed form is
    ! compared at n = 0 .. 10 with the sequence computed by iterating the
    ! recurrence from its initial values; SymPy 1.14's rsolve returns the same
    ! closed forms.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortsym
    use fortsym_string, only: str_t
    implicit none
    type(expr_t) :: n
    integer :: failures

    failures = 0
    call symbols("n", n)

    call check_sequence("Fibonacci", a(n + 2) - a(n + 1) - a(n), [num(0), num(1)], fibonacci)
    call check_sequence("a(n+1) = 2 a(n) + 1", a(n + 1) - 2*a(n) - 1, [num(0)], doubling)
    call check_sequence("double root 2", a(n + 2) - 4*a(n + 1) + 4*a(n), &
        [num(1), num(4)], double_root)
    call check_sequence("a(n+1) = a(n) + n", a(n + 1) - a(n) - n, [num(0)], triangular)
    call check_sequence("a(n+2) = -a(n)", a(n + 2) + a(n), [num(1), num(0)], rotation)
    call check_sequence("resonance-free 3 a(n) + 2**n", a(n + 1) - 3*a(n) - num(2)**n, &
        [num(1)], forced)
    call check_sequence("backward shift", a(n) - a(n - 1) - 2, [num(5)], arithmetic)
    call check("constants C0, C1 without initial values", &
        has_symbol(rsolve(a(n + 2) - a(n + 1) - a(n), "a", n), "C1"))
    call refused("variable coefficient", a(n + 1) - n*a(n))
    call refused("nonlinear", a(n + 1) - a(n)**2)

    if (failures > 0) then
        print '(i0, a)', failures, " check(s) failed"
        error stop 1
    end if
    print '(a)', "PASS: rsolve"
contains
    function a(arg) result(e)
        type(expr_t), intent(in) :: arg
        type(expr_t) :: e
        e = func("a", [arg])
    end function a

    real(dp) function fibonacci(m, s)
        integer, intent(in) :: m
        real(dp), intent(in) :: s(0:)
        fibonacci = s(m - 1) + s(m - 2)
    end function fibonacci

    real(dp) function doubling(m, s)
        integer, intent(in) :: m
        real(dp), intent(in) :: s(0:)
        doubling = 2*s(m - 1) + 1
    end function doubling

    real(dp) function double_root(m, s)
        integer, intent(in) :: m
        real(dp), intent(in) :: s(0:)
        double_root = 4*s(m - 1) - 4*s(m - 2)
    end function double_root

    real(dp) function triangular(m, s)
        integer, intent(in) :: m
        real(dp), intent(in) :: s(0:)
        triangular = s(m - 1) + (m - 1)
    end function triangular

    real(dp) function rotation(m, s)
        integer, intent(in) :: m
        real(dp), intent(in) :: s(0:)
        rotation = -s(m - 2)
    end function rotation

    real(dp) function forced(m, s)
        integer, intent(in) :: m
        real(dp), intent(in) :: s(0:)
        forced = 3*s(m - 1) + 2.0_dp**(m - 1)
    end function forced

    real(dp) function arithmetic(m, s)
        integer, intent(in) :: m
        real(dp), intent(in) :: s(0:)
        arithmetic = s(m - 1) + 2
    end function arithmetic

    subroutine check_sequence(label, equation, initial, next)
        character(*), intent(in) :: label
        type(expr_t), intent(in) :: equation, initial(:)
        interface
            real(dp) function next(m, s)
                import :: dp
                integer, intent(in) :: m
                real(dp), intent(in) :: s(0:)
            end function next
        end interface
        type(expr_t) :: closed
        real(dp) :: sequence(0:10), v
        logical :: good
        character(:), allocatable :: why
        integer :: m

        closed = rsolve(equation, "a", n, initial, ok=good, message=why)
        if (.not. good) then
            call check(label//": "//why, .false.)
            return
        end if
        do m = 0, size(initial) - 1
            call numeric_value(initial(m + 1), sequence(m), good, why)
        end do
        do m = size(initial), 10
            sequence(m) = next(m, sequence)
        end do
        do m = 0, 10
            call numeric_value(simplify(subs(closed, n, num(m))), v, good, why)
            call check(label//" at n = "//achar(48 + mod(m, 10)), &
                good .and. abs(v - sequence(m)) <= 1.0e-9_dp*max(1.0_dp, abs(sequence(m))))
        end do
    end subroutine check_sequence

    subroutine refused(label, equation)
        character(*), intent(in) :: label
        type(expr_t), intent(in) :: equation
        type(expr_t) :: closed
        logical :: good
        closed = rsolve(equation, "a", n, ok=good)
        call check(label//" is refused", .not. good)
    end subroutine refused

    logical function has_symbol(e, name) result(found)
        type(expr_t), intent(in) :: e
        character(*), intent(in) :: name
        integer :: i
        type(str_t), allocatable :: names(:)
        call free_symbols(e, names)
        found = .false.
        do i = 1, size(names)
            if (chars(names(i)) == name) found = .true.
        end do
    end function has_symbol

    subroutine check(label, condition)
        character(*), intent(in) :: label
        logical, intent(in) :: condition
        if (.not. condition) then
            print '(2a)', "FAIL ", label
            failures = failures + 1
        end if
    end subroutine check
end program test_fortsym_rsolve
