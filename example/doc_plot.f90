program doc_plot
    use fortsym
    use fortsym_print, only: print_expr
    use fortsym_plot, only: plot_spec_t, curve_t, sample_curve
    use fortsym_string, only: str_t
    use fortplot, only: figure, plot, legend, xlabel, savefig
    implicit none
    type(expr_t) :: x, f
    type(engine_result_t) :: dfdx
    type(plot_spec_t) :: range
    type(curve_t) :: cf, cd
    type(str_t) :: why

    x = "x"
    f = exp(-x**2/2)*sin(3*x)
    dfdx = diff(f, x)
    print '(a)', "f     = "//chars(print_expr(f))
    print '(a)', "df/dx = "//chars(print_expr(dfdx%value))

    range%variable = str("x")
    range%lower = -4
    range%upper = 4
    if (.not. sample_curve(f, range, cf, why)) error stop chars(why)
    if (.not. sample_curve(dfdx%value, range, cd, why)) error stop chars(why)

    call figure()
    call plot(cf%x, cf%y, label="f")
    call plot(cd%x, cd%y, label="df/dx")
    call xlabel("x")
    call legend()
    call savefig("derivative.svg")
end program doc_plot
