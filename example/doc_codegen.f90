program doc_codegen
    use fortsym
    implicit none
    type(expr_t) :: x, y, f

    call symbols("x y", x, y)
    f = sin(x*y)**2 + exp(x*y)

    write (*, '(a)') kernel("f_and_gradient", [f, diff(f, x), diff(f, y)], &
        args=[x, y], outputs="f fx fy")
end program doc_codegen
