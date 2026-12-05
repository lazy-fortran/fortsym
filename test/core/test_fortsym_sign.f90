program test_fortsym_sign
    ! Sign facts inferred through sums, products, powers and elementary
    ! functions from facts on symbols, and refine using them. Each expected
    ! fact follows from the stated assumptions by the elementary rules; the
    ! cases that must stay unknown have values of both signs, or zero, under
    ! those assumptions.
    use fortsym
    use fortsym_assume, only: FACT_POSITIVE, FACT_NEGATIVE, FACT_NONNEGATIVE, FACT_REAL
    use fortsym_sign, only: implied_fact
    implicit none
    type(expr_t) :: x, y, z, w
    type(assumption_context_t), target :: ctx
    integer :: failures

    failures = 0
    call symbols("x y z w", x, y, z, w)
    ctx = make_assumption_context(x%a)
    ctx = with_assumption(ctx, positive(x))
    ctx = with_assumption(ctx, positive(y))
    ctx = with_assumption(ctx, real_valued(z))
    ctx = with_assumption(ctx, negative(w))

    call fact("x*y > 0", x*y, FACT_POSITIVE, .true.)
    call fact("x + y > 0", x + y, FACT_POSITIVE, .true.)
    call fact("x/y > 0", x/y, FACT_POSITIVE, .true.)
    call fact("z**2 + 1 > 0", z**2 + 1, FACT_POSITIVE, .true.)
    call fact("exp(z) > 0", exp(z), FACT_POSITIVE, .true.)
    call fact("sqrt(x) > 0", sqrt(x), FACT_POSITIVE, .true.)
    call fact("w**2 > 0", w**2, FACT_POSITIVE, .true.)
    call fact("pi*x > 0", pi_expr()*x, FACT_POSITIVE, .true.)
    call fact("w*x < 0", w*x, FACT_NEGATIVE, .true.)
    call fact("w - x < 0", w - x, FACT_NEGATIVE, .true.)
    call fact("z**2 >= 0", z**2, FACT_NONNEGATIVE, .true.)
    call fact("x - y real", x - y, FACT_REAL, .true.)
    call fact("z**2 > 0 unknown", z**2, FACT_POSITIVE, .false.)
    call fact("x - y > 0 unknown", x - y, FACT_POSITIVE, .false.)
    call fact("z > 0 unknown", z, FACT_POSITIVE, .false.)
    call fact("exp(y*i) unknown", exp(y*i_expr()), FACT_POSITIVE, .false.)

    call check("refine abs(x*y)", refine(abs(x*y), ctx) == x*y)
    call check("refine sqrt((x*y)**2)", refine(sqrt((x*y)**2), ctx) == x*y)
    call check("refine sqrt(z**2*x**2)", refine(sqrt(z**2*x**2), ctx) == abs(z)*x)
    call check("refine abs(w*x)", simplify(refine(abs(w*x), ctx) + w*x) == num(0))

    if (failures > 0) then
        print '(i0, a)', failures, " check(s) failed"
        error stop 1
    end if
    print '(a)', "PASS: sign inference"
contains
    subroutine fact(label, e, which, expected)
        character(*), intent(in) :: label
        type(expr_t), intent(in) :: e
        integer, intent(in) :: which
        logical, intent(in) :: expected
        call check(label, implied_fact(ctx, simplify(e), which) .eqv. expected)
    end subroutine fact

    subroutine check(label, condition)
        character(*), intent(in) :: label
        logical, intent(in) :: condition
        if (.not. condition) then
            print '(2a)', "FAIL ", label
            failures = failures + 1
        end if
    end subroutine check
end program test_fortsym_sign
