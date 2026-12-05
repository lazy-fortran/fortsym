program test_fortsym_pretty
    ! Two-dimensional Unicode output, compared with the exact text; the layouts
    ! follow SymPy 1.14's pretty() for the same expressions up to term order.
    use fortsym
    implicit none
    type(expr_t) :: x, y, alpha
    character(len=*), parameter :: nl = new_line("a")
    integer :: failures

    failures = 0
    call symbols("x y alpha", x, y, alpha)
    call expect("polynomial", x**2 + 2*x*y - y/3, &
        " 2           y"//nl// &
        "x  + 2⋅x⋅y - ─"//nl// &
        "             3")
    call expect("rational function", (x + 1)/(x**2 - 2), &
        "x + 1"//nl// &
        "──────"//nl// &
        " 2"//nl// &
        "x  - 2")
    call expect("square root", sqrt(x**2 + 1), &
        " ______"//nl// &
        "  2"//nl// &
        "√x  + 1")
    call expect("exponential and Greek letter", exp(alpha*x), &
        " α⋅x"//nl// &
        "ℯ")
    call expect("relation", less_equal(x**2, num(4)), &
        " 2"//nl// &
        "x  ≤ 4")
    call expect("tall parentheses", sin(x/(y + 1)), &
        "   ⎛  x  ⎞"//nl// &
        "sin⎜─────⎟"//nl// &
        "   ⎝y + 1⎠")
    if (failures > 0) then
        print '(i0, a)', failures, " check(s) failed"
        error stop 1
    end if
    print '(a)', "PASS: pretty printing"
contains
    subroutine expect(label, e, text)
        character(*), intent(in) :: label, text
        type(expr_t), intent(in) :: e
        if (pretty(e) /= text) then
            print '(3a)', "FAIL ", label, ":"
            print '(a)', pretty(e)
            failures = failures + 1
        end if
    end subroutine expect
end program test_fortsym_pretty
