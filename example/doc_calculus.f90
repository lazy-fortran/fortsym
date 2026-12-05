program doc_calculus
    use fortsym
    implicit none
    type(expr_t) :: x, k, n, f

    call symbols("x k n", x, k, n)
    print '(a, dt)', "diff(x**4*sin(x), x)          = ", diff(x**4*sin(x), x)
    print '(a, dt)', "diff(x**4, x, 3)              = ", diff(x**4, x, 3)
    print '(a, dt)', "integrate(x*exp(x), x)        = ", integrate(x*exp(x), x)
    print '(a, dt)', "integrate(x**2, x, 0, 1)      = ", integrate(x**2, x, num(0), num(1))
    print '(a, dt)', "integrate(exp(-x), x, 0, oo)  = ", &
        integrate(exp(-x), x, num(0), oo_expr())
    print '(a, dt)', "limit(sin(x)/x, x, 0)         = ", limit(sin(x)/x, x, num(0))
    print '(a, dt)', "limit((2*x**2 + 1)/x**2, x, oo) = ", &
        limit((2*x**2 + 1)/x**2, x, oo_expr())
    print '(a, dt)', "limit(1/x, x, 0, ""-"")         = ", limit(1/x, x, num(0), "-")
    print '(a, dt)', "limit((1 + 1/x)**x, x, oo)    = ", limit((1 + 1/x)**x, x, oo_expr())
    print '(a, dt)', "series(exp(x), x, 0, 4)       = ", series(exp(x), x, num(0), 4)
    print '(a, dt)', "summation(k**2, k, 1, n)      = ", factor(summation(k**2, k, num(1), n))
    print '(a, dt)', "summation(1/k**2, k, 1, oo)   = ", summation(1/k**2, k, num(1), oo_expr())
    print '(a, dt)', "summation(x**k/k!, k, 0, oo)  = ", &
        summation(x**k/gamma(k + 1), k, num(0), oo_expr())
    print '(a, dt)', "summation(1/k, k, 1, oo)      = ", summation(1/k, k, num(1), oo_expr())
    print '(a, dt)', "product(k, k, 1, 6)           = ", product(k, k, num(1), num(6))
    f = func("f", [x])
    print '(a, *(dt))', "dsolve(f'' + f = 0, f, x)     = ", dsolve(diff(f, x, 2) + f, f, x)
    print '(a, *(dt))', "dsolve(f' = f**2, f, x)       = ", &
        dsolve(equal(diff(f, x), f**2), f, x)
    print '(a, *(dt))', "f'' + f = 0, f(0)=0, f'(0)=1  : f = ", &
        dsolve(diff(f, x, 2) + f, f, x, num(0), [num(0), num(1)])
end program doc_calculus
