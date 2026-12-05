program doc_simplify
    use fortsym
    implicit none
    type(expr_t) :: x, y, a, b
    type(assumption_context_t) :: positive_x

    call symbols("x y a b", x, y, a, b)
    print '(a, dt)', "simplify(sin(x)**2 + cos(x)**2)   = ", simplify(sin(x)**2 + cos(x)**2)
    print '(a, dt)', "simplify(2*sin(x)**2 + cos(x)**2) = ", simplify(2*sin(x)**2 + cos(x)**2)
    print '(a, dt)', "simplify(tan(x)*cos(x))           = ", simplify(tan(x)*cos(x))
    print '(a, dt)', "expand((x + 1)**3)              = ", expand((x + 1)**3)
    print '(a, dt)', "factor(x**3 - x)                = ", factor(x**3 - x)
    print '(a, dt)', "collect(a*x + b*x + a*x**2, x)  = ", collect(a*x + b*x + a*x**2, x)
    print '(a, dt)', "cancel((x**2 - 1)/(x - 1))      = ", cancel((x**2 - 1)/(x - 1))
    print '(a, dt)', "apart(1/(x**2 - 1), x)          = ", apart(1/(x**2 - 1), x)
    print '(a, dt)', "together(1/x + 1/y)             = ", together(1/x + 1/y)

    positive_x = with_assumption(make_assumption_context(default_arena()), positive(x))
    print '(a, dt)', "refine(sqrt(x**2)), x > 0       = ", &
        refine(sqrt(x**2), assumptions=positive_x)
end program doc_simplify
