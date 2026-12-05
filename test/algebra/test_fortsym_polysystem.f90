program test_fortsym_polysystem
    ! Polynomial systems solved through a lexicographic Groebner basis. The
    ! expected solution sets are those of SymPy 1.14's solve for the same
    ! systems; each set is compared numerically, independent of order.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortsym
    implicit none
    type(expr_t) :: x, y, z
    integer :: failures
    real(dp), parameter :: r2 = sqrt(2.0_dp)/2, r3 = sqrt(3.0_dp)

    failures = 0
    call symbols("x y z", x, y, z)

    call expect("circle and diagonal", [x**2 + y**2 - 1, x - y], [x, y], &
        reshape([r2, -r2, r2, -r2], [2, 2]))
    call expect("product and sum", [x*y - 2, x + y - 3], [x, y], &
        reshape([1.0_dp, 2.0_dp, 2.0_dp, 1.0_dp], [2, 2]))
    call expect("circle and parabola", [x**2 + y**2 - 4, x**2 - y - 2], [x, y], &
        reshape([0.0_dp, -r3, r3, -2.0_dp, 1.0_dp, 1.0_dp], [3, 2]))
    call expect("elementary symmetric", &
        [x + y + z - 6, x*y*z - 6, x*y + y*z + z*x - 11], [x, y, z], &
        reshape([1.0_dp, 1.0_dp, 2.0_dp, 2.0_dp, 3.0_dp, 3.0_dp, &
                 2.0_dp, 3.0_dp, 1.0_dp, 3.0_dp, 1.0_dp, 2.0_dp, &
                 3.0_dp, 2.0_dp, 3.0_dp, 1.0_dp, 2.0_dp, 1.0_dp], [6, 3]))
    call expect("inconsistent", [x + y - 1, x + y - 2], [x, y], &
        reshape([real(dp) ::], [0, 2]))
    call count_only("complex roots of x**2 + 1", [x**2 + 1, y - x], [x, y], 2)
    call count_only("x**2 = y, y**2 = x", [x**2 - y, x - y**2], [x, y], 4)
    call refused("x*y = 1 has infinitely many solutions", [x*y - 1], [x, y])
    call refused("sin(x) is not polynomial", [sin(x) - y, x - y], [x, y])

    if (failures > 0) then
        print '(i0, a)', failures, " check(s) failed"
        error stop 1
    end if
    print '(a)', "PASS: polynomial systems"
contains
    subroutine expect(label, equations, variables, expected)
        character(*), intent(in) :: label
        type(expr_t), intent(in) :: equations(:), variables(:)
        real(dp), intent(in) :: expected(:, :)
        type(expr_t), allocatable :: s(:, :)
        real(dp), allocatable :: got(:, :)
        logical, allocatable :: used(:)
        logical :: good, matched
        character(:), allocatable :: why
        integer :: i, j, e

        s = solve_system(equations, variables, ok=good, message=why)
        if (.not. good) then
            call check(label//": "//why, .false.)
            return
        end if
        if (size(s, 1) /= size(expected, 1)) then
            call check(label//": number of solutions", .false.)
            return
        end if
        allocate (got(size(s, 1), size(s, 2)), used(size(expected, 1)))
        do i = 1, size(s, 1)
            do j = 1, size(s, 2)
                call numeric_value(s(i, j), got(i, j), good, why)
                if (.not. good) then
                    call check(label//": numeric value", .false.)
                    return
                end if
            end do
        end do
        used = .false.
        do i = 1, size(got, 1)
            matched = .false.
            do e = 1, size(expected, 1)
                if (used(e)) cycle
                if (all(abs(got(i, :) - expected(e, :)) < 1.0e-12_dp)) then
                    used(e) = .true.
                    matched = .true.
                    exit
                end if
            end do
            call check(label//": solution matches", matched)
        end do
    end subroutine expect

    subroutine count_only(label, equations, variables, n)
        character(*), intent(in) :: label
        type(expr_t), intent(in) :: equations(:), variables(:)
        integer, intent(in) :: n
        type(expr_t), allocatable :: s(:, :)
        logical :: good
        s = solve_system(equations, variables, ok=good)
        call check(label, good .and. size(s, 1) == n)
    end subroutine count_only

    subroutine refused(label, equations, variables)
        character(*), intent(in) :: label
        type(expr_t), intent(in) :: equations(:), variables(:)
        type(expr_t), allocatable :: s(:, :)
        logical :: good
        s = solve_system(equations, variables, ok=good)
        call check(label, .not. good)
    end subroutine refused

    subroutine check(label, condition)
        character(*), intent(in) :: label
        logical, intent(in) :: condition
        if (.not. condition) then
            print '(2a)', "FAIL ", label
            failures = failures + 1
        end if
    end subroutine check
end program test_fortsym_polysystem
