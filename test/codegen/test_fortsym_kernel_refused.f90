program test_fortsym_kernel_refused
    ! A refused kernel must not come back as an empty string to a caller
    ! that does not ask for ok: generators would write a module without
    ! the procedure and report success. emit_kernel stops with the reason;
    ! CTest passes only on that message.
    use fortsym_string, only: str, chars
    use fortsym_arena, only: arena_t
    use fortsym_expr
    use fortsym_parse, only: parse_expr
    use fortsym_kernel
    implicit none
    type(arena_t), target :: a
    type(expr_t) :: roots(1)
    type(kernel_spec_t) :: spec
    character(:), allocatable :: code, message
    logical :: good

    call a%init()
    ! 1e300 has no real32 representation
    roots(1) = parse_expr(a, "x*10^300", good, message)
    if (.not. good) error stop "parse"
    spec%name = str("refused_leaf")
    spec%mode = KERNEL_SUBROUTINE
    spec%generator = str("gen_test")
    allocate (spec%args(1), spec%outputs(1))
    spec%args(1) = str("x")
    spec%outputs(1) = str("r")
    spec%precision = PRECISION_REAL32
    code = chars(emit_kernel(roots, spec, ok=good))
    if (good .or. len(code) /= 0) error stop "kernel with ok was not refused"
    code = chars(emit_kernel(roots, spec))
    print "(a)", "returned without stopping"
end program test_fortsym_kernel_refused
