program doc_codegen
    use fortsym
    implicit none
    type(expr_t) :: x, y, f
    type(engine_result_t) :: fx, fy
    type(kernel_spec_t) :: spec

    call symbols("x y", x, y)
    f = sin(x*y)**2 + exp(x*y)
    fx = diff(f, x)
    fy = diff(f, y)

    spec%name = str("f_and_gradient")
    spec%mode = KERNEL_SUBROUTINE
    spec%temp_prefix = str("t")
    spec%generator = str("doc_codegen")
    spec%args = [str("x"), str("y")]
    spec%outputs = [str("f"), str("fx"), str("fy")]

    print '(a)', chars(emit_kernel([f, fx%value, fy%value], spec))
end program doc_codegen
