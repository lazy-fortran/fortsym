program doc_derivatives
    use fortsym
    use fortsym_products, only: gradient, hvp
    implicit none
    type(expr_t) :: x, y, wx, wy, f, v(2), w(2), g(2), hw(2)
    integer :: i, j

    call symbols("x y wx wy", x, y, wx, wy)
    v = [x, y]
    w = [wx, wy]
    f = x**3*y + exp(x*y)
    print '(a, dt)', "f = ", f

    ! The Hessian-vector product contracts first, so H is never formed.
    g = gradient(f, v)
    hw = hvp(f, v, w)
    do i = 1, 2
        print '(a, i0, a, dt)', "grad f(", i, ") = ", simplify(g(i))
    end do
    do i = 1, 2
        print '(a, i0, a, dt)', "(H w)(", i, ") = ", simplify(hw(i))
    end do

    do i = 1, 2
        do j = i, 2
            print '(a, i0, a, i0, a, dt)', "H(", i, ",", j, ") = ", diff(g(i), v(j))
        end do
    end do

end program doc_derivatives
