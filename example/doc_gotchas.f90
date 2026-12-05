program doc_gotchas
    use fortsym
    implicit none
    type(expr_t) :: x
    type(engine_result_t) :: verdict

    call symbols("x", x)
    ! 1/2 is Fortran integer division and gives 0.
    print '(a, dt)', "x**(1/2)       = ", x**(1/2)
    print '(a, dt)', "x**rat(1, 2)   = ", x**rat(1, 2)
    ! 0.1 is a binary64 number, not the rational 1/10.
    print '(a, dt)', "x*0.1          = ", x*0.1d0
    print '(a, dt)', "x*rat(1, 10)   = ", x*rat(1, 10)
    ! == compares structure. zero_test decides values.
    print '(a, l1)', "x - x == 0     : ", x - x == num(0)
    verdict = zero_test(x - x)
    print '(2a)', "zero_test(x - x): ", verdict_name(verdict%verdict)
end program doc_gotchas
