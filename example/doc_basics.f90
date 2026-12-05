program doc_basics
    use fortsym
    implicit none
    type(expr_t) :: x, y, f, v(3)

    call symbols("x y", x, y)
    f = x**2 + 3*x*y + rat(1, 2)

    print '(a, dt)', "f            = ", f
    print '(a, dt)', "f at x = 2   = ", subs(f, x, num(2))
    print '(a, dt)', "f at (1, 2)  = ", subs(f, [x, y], [num(1), num(2)])
    print '(a, f0.6)', "sqrt(2) + pi = ", evalf(sqrt(num(2)) + pi_expr())
    print '(2a)', "LaTeX        = ", latex(f/y)

    v = [x, y, x*y]
    print '(a, 3(dt, :, ", "))', "2*v + 1      = ", 2*v + 1
end program doc_basics
