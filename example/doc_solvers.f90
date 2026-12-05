program doc_solvers
    use fortsym
    implicit none
    type(expr_t) :: x, a(2, 2), b(2)
    type(expr_t), allocatable :: roots(:)
    logical :: found
    character(:), allocatable :: why

    call symbols("x", x)
    roots = solve(x**2 - 2, x)
    print '(a, *(dt, :, ", "))', "x**2 = 2:        x = ", roots
    roots = solve(equal(x**3, x), x)
    print '(a, *(dt, :, ", "))', "x**3 = x:        x = ", roots
    roots = solve(exp(2*x) - 3*exp(x) + 2, x)
    print '(a, *(dt, :, ", "))', "exp(2x) - 3 exp(x) + 2 = 0: x = ", roots
    roots = solve(sin(x) - rat(1, 2), x)
    print '(a, *(dt, :, ", "))', "sin(x) = 1/2:    x = ", roots

    a = reshape([num(1), num(3), num(2), num(4)], [2, 2])
    b = [num(5), num(6)]
    print '(a, *(dt, :, ", "))', "[1 2; 3 4] u = [5 6]: u = ", linsolve(a, b)

    roots = solve(exp(x) + x, x)
    print '(a, *(dt, :, ", "))', "exp(x) + x = 0:  x = ", roots
    roots = solve(cos(x) - x, x, ok=found, message=why)
    if (.not. found) print '(2a)', "cos(x) = x:      ", why
end program doc_solvers
