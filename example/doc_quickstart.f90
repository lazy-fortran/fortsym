program doc_quickstart
    use fortsym
    implicit none
    type(expr_t) :: x, y, f

    call symbols("x y", x, y)
    f = sin(x*y)**2 + cos(x*y)

    print '(a, dt)', "f     = ", f
    print '(a, dt)', "df/dx = ", diff(f, x)
end program doc_quickstart
