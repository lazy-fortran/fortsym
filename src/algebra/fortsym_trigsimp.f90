module fortsym_trigsimp
    ! trigsimp: the smallest of three forms of a trigonometric expression,
    ! by operation count, with the simplified input winning ties:
    !
    !   * the native simplification;
    !   * products and powers of sines and cosines reduced to sines and
    !     cosines of multiple angles (trig_reduce), with the parities
    !     sin(-u) = -sin(u), cos(-u) = cos(u) applied so that sin(y - x) and
    !     sin(x - y) meet;
    !   * sin(u)**p/cos(u)**p written as tan(u)**p.
    !
    ! Each form is an identity of the input, so the choice is only one of size:
    ! sin(x)*cos(x) becomes sin(2*x)/2 and 2*sin(x)**2 - 1 becomes -cos(2*x),
    ! while sin(x)**2 stays.
    use fortsym_arena, only: NK_ADD, NK_MUL, NK_POW, NK_FUNC, NK_INT
    use fortsym_string, only: chars
    use fortsym_expr, only: expr_t, num, func, sin, cos, tan, operator(+), operator(*), &
        operator(**), operator(-), operator(==)
    use fortsym_engine, only: engine_result_t
    use fortsym_engine_native, only: native_engine_t, make_native_engine
    use fortsym_trigrewrite, only: trig_reduce
    use fortsym_print, only: print_expr
    implicit none
    private
    public :: trigsimp_expr

contains

    function trigsimp_expr(e) result(best)
        type(expr_t), intent(in) :: e
        type(expr_t) :: best, candidate, reduced
        type(native_engine_t) :: eng
        character(:), allocatable :: why
        logical :: ok

        eng = make_native_engine(e%a)
        best = simplified(eng, e)
        call trig_reduce(best, reduced, ok, why)
        if (ok) then
            candidate = simplified(eng, parity(eng, simplified(eng, reduced)))
            if (smaller(candidate, best)) best = candidate
        end if
        candidate = simplified(eng, tangents(best))
        if (smaller(candidate, best)) best = candidate
    end function trigsimp_expr

    !> Fewer trigonometric calls, then fewer operations.
    logical function smaller(a, b)
        type(expr_t), intent(in) :: a, b
        integer :: ca, cb
        ca = trig_calls(a)
        cb = trig_calls(b)
        smaller = ca < cb .or. (ca == cb .and. a%operation_count() < b%operation_count())
    end function smaller

    recursive integer function trig_calls(e) result(n)
        type(expr_t), intent(in) :: e
        integer :: i
        n = 0
        if (e%kind() == NK_FUNC) then
            select case (chars(e%name()))
            case ("sin", "cos", "tan", "cot", "sec", "csc")
                n = 1
            end select
        end if
        do i = 1, e%nargs()
            n = n + trig_calls(e%arg(i))
        end do
    end function trig_calls

    !> sin, cos and tan of u written with whichever of u and -u prints first.
    recursive function parity(eng, e) result(out)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: e
        type(expr_t) :: out, u, negated
        type(expr_t), allocatable :: args(:)
        character(:), allocatable :: name
        integer :: i
        out = e
        if (e%nargs() == 0) return
        allocate (args(e%nargs()))
        do i = 1, e%nargs()
            args(i) = parity(eng, e%arg(i))
        end do
        out = rebuild(e, args)
        if (out%kind() /= NK_FUNC .or. out%nargs() /= 1) return
        name = chars(out%name())
        if (name /= "sin" .and. name /= "cos" .and. name /= "tan") return
        u = out%arg(1)
        if (u%kind() /= NK_ADD .and. u%kind() /= NK_MUL) return
        if (u%kind() == NK_ADD) then
            ! Termwise, so that -(y - x) reads x - y.
            negated = simplified(eng, -u%arg(1))
            do i = 2, u%nargs()
                negated = negated + simplified(eng, -u%arg(i))
            end do
            negated = simplified(eng, negated)
        else
            negated = simplified(eng, -u)
        end if
        if (.not. preferred(chars(print_expr(negated)), chars(print_expr(u)))) return
        select case (name)
        case ("sin"); out = -sin(negated)
        case ("cos"); out = cos(negated)
        case ("tan"); out = -tan(negated)
        end select
    end function parity

    !> The text without a leading minus, or else the smaller text.
    logical function preferred(a, b)
        character(*), intent(in) :: a, b
        logical :: a_minus, b_minus
        a_minus = a(1:1) == "-"
        b_minus = b(1:1) == "-"
        if (a_minus .neqv. b_minus) then
            preferred = b_minus
        else
            preferred = a < b
        end if
    end function preferred

    !> sin(u)**p cos(u)**(-p) -> tan(u)**p in each product.
    recursive function tangents(e) result(out)
        type(expr_t), intent(in) :: e
        type(expr_t) :: out, base, exponent
        type(expr_t), allocatable :: args(:)
        integer, allocatable :: power(:)
        integer :: i, j
        out = e
        if (e%nargs() == 0) return
        allocate (args(e%nargs()))
        do i = 1, e%nargs()
            args(i) = tangents(e%arg(i))
        end do
        if (e%kind() /= NK_MUL) then
            out = rebuild(e, args)
            return
        end if
        ! power(i): the integer exponent of a sin or cos factor, 0 otherwise.
        allocate (power(size(args)))
        power = 0
        do i = 1, size(args)
            call trig_power(args(i), base, power(i))
        end do
        do i = 1, size(args)
            if (power(i) == 0) cycle
            call trig_power(args(i), base, power(i))
            if (chars(base%name()) /= "sin") cycle
            do j = 1, size(args)
                if (j == i .or. power(j) /= -power(i)) cycle
                call trig_power(args(j), exponent, power(j))
                if (chars(exponent%name()) /= "cos") cycle
                if (.not. (exponent%arg(1) == base%arg(1))) cycle
                args(i) = tan(base%arg(1))**power(i)
                args(j) = num(e%a, 1)
                power(i) = 0
                power(j) = 0
                exit
            end do
        end do
        out = args(1)
        do i = 2, size(args)
            out = out*args(i)
        end do
    end function tangents

    !> base = sin(u) or cos(u) and p with e = base**p, or p = 0.
    subroutine trig_power(e, base, p)
        type(expr_t), intent(in) :: e
        type(expr_t), intent(out) :: base
        integer, intent(out) :: p
        type(expr_t) :: exponent
        p = 0
        base = e
        if (e%kind() == NK_POW) then
            exponent = e%arg(2)
            if (exponent%kind() /= NK_INT) return
            base = e%arg(1)
            p = int(exponent%int_value())
        else
            p = 1
        end if
        if (base%kind() /= NK_FUNC .or. base%nargs() /= 1) then
            p = 0
            return
        end if
        if (chars(base%name()) /= "sin" .and. chars(base%name()) /= "cos") p = 0
    end subroutine trig_power

    function rebuild(e, args) result(out)
        type(expr_t), intent(in) :: e, args(:)
        type(expr_t) :: out
        integer :: i
        select case (e%kind())
        case (NK_ADD)
            out = args(1)
            do i = 2, size(args)
                out = out + args(i)
            end do
        case (NK_MUL)
            out = args(1)
            do i = 2, size(args)
                out = out*args(i)
            end do
        case (NK_POW)
            out = args(1)**args(2)
        case (NK_FUNC)
            out = func(chars(e%name()), args)
        case default
            out = e
        end select
    end function rebuild

    function simplified(eng, e) result(s)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: e
        type(expr_t) :: s
        type(engine_result_t) :: r
        r = eng%simplify(e)
        s = e
        if (r%ok) s = r%value
    end function simplified
end module fortsym_trigsimp
