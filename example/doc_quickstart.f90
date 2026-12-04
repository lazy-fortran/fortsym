program doc_quickstart
    use fortsym
    use fortsym_print, only: print_expr
    implicit none
    type(expr_t) :: x, y, f
    type(engine_result_t) :: dfdx

    x = "x"
    y = "y"
    f = sin(x*y)**2 + cos(x*y)

    dfdx = diff(f, x)
    print '(a)', "f     = "//chars(print_expr(f))
    print '(a)', "df/dx = "//chars(print_expr(dfdx%value))
end program doc_quickstart
