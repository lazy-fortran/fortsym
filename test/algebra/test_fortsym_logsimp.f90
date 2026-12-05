program test_fortsym_logsimp
    ! expand_log and logcombine against SymPy 1.14 with x, y > 0, n real and
    ! z, w without assumptions. The rewrites that would be wrong for some
    ! values of z and w must leave the expression unchanged.
    use fortsym
    implicit none
    type(expr_t) :: x, y, z, w, n
    type(assumption_context_t), target :: ctx
    integer :: failures

    failures = 0
    call symbols("x y z w n", x, y, z, w, n)
    ctx = make_assumption_context(x%a)
    ctx = with_assumption(ctx, positive(x))
    ctx = with_assumption(ctx, positive(y))
    ctx = with_assumption(ctx, real_valued(n))

    call same("expand log(x*y)", expand_log(log(x*y), ctx), log(x) + log(y))
    call same("expand log(x**n)", expand_log(log(x**n), ctx), n*log(x))
    call same("expand log(x**2*y/3)", expand_log(log(x**2*y/3), ctx), &
        2*log(x) + log(y) - log(num(3)))
    call same("expand log(x*z)", expand_log(log(x*z), ctx), log(x) + log(z))
    call same("expand log(exp(n))", expand_log(log(exp(n)), ctx), n)
    call same("expand log(z*w) unchanged", expand_log(log(z*w), ctx), log(z*w))
    call same("expand log(z**2) unchanged", expand_log(log(z**2), ctx), log(z**2))
    call same("expand log(z*w) forced", expand_log(log(z*w), force=.true.), log(z) + log(w))

    call same("combine log(x) + log(y)", logcombine(log(x) + log(y), ctx), log(x*y))
    call same("combine 2 log(x)", logcombine(2*log(x), ctx), log(x**2))
    call same("combine log(x) - log(y)", logcombine(log(x) - log(y), ctx), log(x/y))
    call same("combine log(x) + log(z)", logcombine(log(x) + log(z), ctx), log(x*z))
    call same("combine n log(x) + log(y) + z", logcombine(n*log(x) + log(y) + z, ctx), &
        z + log(x**n*y))
    call same("combine log(z) + log(w) unchanged", logcombine(log(z) + log(w), ctx), &
        log(z) + log(w))
    call same("combine 2 log(z) unchanged", logcombine(2*log(z), ctx), 2*log(z))

    if (failures > 0) then
        print '(i0, a)', failures, " check(s) failed"
        error stop 1
    end if
    print '(a)', "PASS: expand_log and logcombine"
contains
    subroutine same(label, got, expected)
        character(*), intent(in) :: label
        type(expr_t), intent(in) :: got, expected
        if (.not. (simplify(got) == simplify(expected))) then
            print '(2a)', "FAIL ", label
            failures = failures + 1
        end if
    end subroutine same
end program test_fortsym_logsimp
