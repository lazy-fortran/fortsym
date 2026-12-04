program doc_zero_test
    use fortsym
    use fortsym_print, only: print_expr
    implicit none
    type(expr_t) :: x, y
    type(arena_t), pointer :: arena
    type(assumption_context_t) :: none, x_positive

    call symbols("x y", x, y)
    arena => default_arena()
    none = make_assumption_context(arena)
    x_positive = with_assumption(none, positive(x))

    call report(sin(x)**2 + cos(x)**2 - 1, none, "")
    call report(sin(x + y) - sin(x)*cos(y) - cos(x)*sin(y), none, "")
    call report(exp(x) + 1, none, "")
    call report(sqrt(x**2) - x, none, "")
    call report(sqrt(x**2) - x, x_positive, "   (x > 0)")

contains

    subroutine report(e, context, note)
        type(expr_t), intent(in) :: e
        type(assumption_context_t), intent(in) :: context
        character(*), intent(in) :: note
        type(engine_result_t) :: r
        character(len=9) :: verdict

        r = zero_test(e, context)
        verdict = chars(verdict_name(r%verdict))
        print '(a)', verdict//chars(print_expr(e))//note
    end subroutine report

end program doc_zero_test
