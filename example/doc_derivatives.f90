program doc_derivatives
    use fortsym
    use fortsym_print, only: print_expr
    use fortsym_products, only: gradient, hvp
    implicit none
    type(expr_t) :: x, y, wx, wy, f, v(2), w(2), g(2), hw(2)
    type(engine_result_t) :: r
    integer :: i, j

    call symbols("x y wx wy", x, y, wx, wy)
    v = [x, y]
    w = [wx, wy]
    f = x**3*y + exp(x*y)
    print '(a)', "f = "//chars(print_expr(f))

    ! The Hessian-vector product contracts first, so H is never formed.
    g = gradient(f, v)
    hw = hvp(f, v, w)
    do i = 1, 2
        print '(a)', "grad f("//itoa(i)//") = "//shown(g(i))
    end do
    do i = 1, 2
        print '(a)', "(H w)("//itoa(i)//") = "//shown(hw(i))
    end do

    do i = 1, 2
        do j = i, 2
            r = diff(g(i), v(j))
            print '(a)', "H("//itoa(i)//","//itoa(j)//")    = "//chars(print_expr(r%value))
        end do
    end do

contains

    function shown(e) result(text)
        type(expr_t), intent(in) :: e
        character(:), allocatable :: text
        type(engine_result_t) :: s

        s = simplify(e)
        text = chars(print_expr(s%value))
    end function shown

end program doc_derivatives
