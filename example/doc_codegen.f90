program doc_codegen
    use fortsym
    implicit none
    type(expr_t) :: x, y, f
    type(engine_result_t) :: fx, fy

    call symbols("x y", x, y)
    f = sin(x*y)**2 + exp(x*y)
    fx = diff(f, x)
    fy = diff(f, y)

    write (*, '(a)') kernel("f_and_gradient", [f, fx%value, fy%value], &
        args=[x, y], outputs="f fx fy")
end program doc_codegen
