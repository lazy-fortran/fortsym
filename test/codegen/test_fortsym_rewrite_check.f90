program test_fortsym_rewrite_check
    ! check_rewrite must refuse a rewrite that changes the value of a kernel
    ! output and accept one that changes it only by rounding to binary64.
    use fortsym_arena, only: arena_t
    use fortsym_expr, only: expr_t, sym, num, real_expr, pi_expr, sqrt, &
        operator(+), operator(-), operator(*), operator(/), operator(**)
    use fortsym_rewrite_check, only: check_rewrite
    implicit none
    type(arena_t), target :: arena
    type(expr_t) :: y, p, a, b, before
    integer :: nfail = 0

    call arena%init()
    y = sym(arena, "y")
    p = sym(arena, "p")
    a = sym(arena, "a")
    b = sym(arena, "b")
    before = y*p*(a/(y*p) + b*p/(y*p)**2)
    call expect("an exact rewrite passes", before, a + b/y, .true.)
    ! The fold of fortsym d3d8a96 for this product.
    call expect("a wrong fold is refused", before, b + a*y + 1, .false.)
    call expect("pi rounded to binary64 passes", a/(4*pi_expr(arena)), &
        a*real_expr(arena, 1.0_8/(4*3.141592653589793_8)), .true.)
    call expect("(2**64 + 1)/2**64 rounded to 1 passes", &
        a*(num(arena, 2)**64 + 1)/num(arena, 2)**64, a, .true.)
    ! c = -b**2 - 1 is negative, so sqrt(c)**4/c, equal to c for c > 0,
    ! has no value anywhere.
    call expect("a rewrite without a value where the original has one is refused", &
        -b**2 - 1, sqrt(-b**2 - 1)**4/(-b**2 - 1), .false.)
    if (nfail /= 0) then
        print *, "test_fortsym_rewrite_check:", nfail, "checks FAILED"
        error stop 1
    end if
contains
    subroutine expect(label, original, rewritten, same)
        character(*), intent(in) :: label
        type(expr_t), intent(in) :: original, rewritten
        logical, intent(in) :: same
        logical :: ok
        character(:), allocatable :: message

        call check_rewrite(original, rewritten, "r", ok, message)
        if (ok .neqv. same) then
            nfail = nfail + 1
            print *, "FAIL ", label, " ", message
        end if
        if (.not. ok .and. index(message, "output r") == 0) then
            nfail = nfail + 1
            print *, "FAIL ", label, ": message does not name the output"
        end if
    end subroutine expect
end program test_fortsym_rewrite_check
