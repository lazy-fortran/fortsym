program doc_quickstart
    use fortsym
    implicit none
    type(expr_t) :: x, y, f
    type(engine_result_t) :: dfdx

    call symbols("x y", x, y)
    f = sin(x*y)**2 + cos(x*y)

    dfdx = diff(f, x)
    print '(a, dt)', "f     = ", f
    print '(a, dt)', "df/dx = ", dfdx%value
end program doc_quickstart
