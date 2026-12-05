module fortsym_logsimp
    ! expand_log and logcombine as in SymPy. On the principal branch
    !   log(a b) = log(a) + log(b)  and  log(a**p) = p log(a)
    ! hold for a > 0, any b /= 0 and real p, and fail in general
    ! (log((-1)(-1)) = 0, log(-1) + log(-1) = 2 pi i). A product therefore
    ! splits off the factors proved positive, and a sum of logarithms combines
    ! when all arguments but one are proved positive and the coefficients are
    ! proved real (the one other with coefficient 1), unless force is given.
    ! log(exp(u)) = u needs u real, and log(n/d) = log(n) - log(d) holds for
    ! positive integers.
    use fortsym_arena, only: NK_INT, NK_RAT, NK_REAL, NK_ADD, NK_MUL, NK_POW, NK_FUNC
    use fortsym_string, only: chars
    use fortsym_expr, only: expr_t, num, func, log, operator(+), operator(-), operator(*), &
        operator(**), operator(==)
    use fortsym_assume, only: assumption_context_t, FACT_POSITIVE, FACT_REAL
    use fortsym_sign, only: implied_fact
    use fortsym_engine, only: engine_result_t
    use fortsym_engine_native, only: native_engine_t, make_native_engine
    implicit none
    private
    public :: expand_log_expr, logcombine_expr

contains

    function expand_log_expr(e, context, force) result(out)
        type(expr_t), intent(in) :: e
        type(assumption_context_t), intent(in) :: context
        logical, intent(in) :: force
        type(expr_t) :: out
        type(native_engine_t) :: eng
        eng = make_native_engine(e%a)
        out = simplified(eng, expand(e))
    contains
        recursive function expand(x) result(y)
            type(expr_t), intent(in) :: x
            type(expr_t) :: y, argument, factor, rest
            type(expr_t), allocatable :: args(:)
            integer :: i
            logical :: all_positive
            y = x
            if (x%nargs() == 0) return
            allocate (args(x%nargs()))
            do i = 1, x%nargs()
                args(i) = expand(x%arg(i))
            end do
            y = rebuild(x, args)
            if (y%kind() /= NK_FUNC .or. y%nargs() /= 1) return
            if (chars(y%name()) /= "log") return
            argument = y%arg(1)
            select case (argument%kind())
            case (NK_RAT)
                if (argument%int_value() > 0) y = log(num(x%a, argument%int_value())) - &
                    log(num(x%a, argument%den_value()))
            case (NK_MUL)
                ! log(a b) = log(a) + log(b) for a > 0: split off positive factors.
                all_positive = .false.
                rest = num(x%a, 1)
                y = num(x%a, 0)
                do i = 1, argument%nargs()
                    factor = argument%arg(i)
                    if (force .or. implied_fact(context, factor, FACT_POSITIVE)) then
                        y = y + expand(log(factor))
                        all_positive = .true.
                    else
                        rest = rest*factor
                    end if
                end do
                if (.not. all_positive) then
                    y = log(argument)
                    return
                end if
                if (.not. (rest == num(x%a, 1))) y = y + log(rest)
            case (NK_POW)
                if (.not. (force .or. (implied_fact(context, argument%arg(1), FACT_POSITIVE) &
                    .and. implied_fact(context, argument%arg(2), FACT_REAL)))) return
                y = argument%arg(2)*expand(log(argument%arg(1)))
            case (NK_FUNC)
                if (chars(argument%name()) == "exp" .and. argument%nargs() == 1) then
                    if (force .or. implied_fact(context, argument%arg(1), FACT_REAL)) &
                        y = argument%arg(1)
                end if
            end select
        end function expand
    end function expand_log_expr

    function logcombine_expr(e, context, force) result(out)
        type(expr_t), intent(in) :: e
        type(assumption_context_t), intent(in) :: context
        logical, intent(in) :: force
        type(expr_t) :: out
        type(native_engine_t) :: eng
        eng = make_native_engine(e%a)
        out = simplified(eng, combine(e))
    contains
        recursive function combine(x) result(y)
            type(expr_t), intent(in) :: x
            type(expr_t) :: y, coefficient, argument, product, rest
            type(expr_t), allocatable :: args(:)
            integer :: i, combined
            logical :: have_rest, unproved
            y = x
            if (x%nargs() == 0) return
            allocate (args(x%nargs()))
            do i = 1, x%nargs()
                args(i) = combine(x%arg(i))
            end do
            y = rebuild(x, args)
            if (y%kind() == NK_MUL) then
                call split_log_term(y, coefficient, argument, combined)
                if (combined == 1) y = log(argument**coefficient)
                return
            end if
            if (y%kind() /= NK_ADD) return
            product = num(x%a, 1)
            combined = 0
            have_rest = .false.
            unproved = .false.
            do i = 1, y%nargs()
                call split_log_term(y%arg(i), coefficient, argument, args(1)%id)
                if (args(1)%id == 2 .and. .not. unproved) then
                    ! One logarithm of unknown sign may join the positive ones.
                    unproved = .true.
                    args(1)%id = 1
                end if
                if (args(1)%id == 1) then
                    product = product*argument**coefficient
                    combined = combined + 1
                else
                    if (have_rest) then
                        rest = rest + y%arg(i)
                    else
                        rest = y%arg(i)
                        have_rest = .true.
                    end if
                end if
            end do
            if (combined < 2 .or. (unproved .and. combined - 1 < 1)) return
            y = log(simplified(eng, product))
            if (have_rest) y = rest + y
        end function combine

        !> term = c log(f) with f proved positive and c proved real gives
        !> ok = 1, log(f) with f of unknown sign ok = 2, otherwise 0.
        subroutine split_log_term(term, coefficient, argument, ok)
            type(expr_t), intent(in) :: term
            type(expr_t), intent(out) :: coefficient, argument
            integer, intent(out) :: ok
            type(expr_t) :: factor
            integer :: i, logs
            ok = 0
            coefficient = num(term%a, 1)
            argument = term
            if (is_log(term)) then
                argument = term%arg(1)
            else if (term%kind() == NK_MUL) then
                logs = 0
                do i = 1, term%nargs()
                    factor = term%arg(i)
                    if (is_log(factor)) then
                        logs = logs + 1
                        argument = factor%arg(1)
                    else
                        coefficient = coefficient*factor
                    end if
                end do
                if (logs /= 1) return
            else
                return
            end if
            if (.not. (force .or. implied_fact(context, argument, FACT_POSITIVE))) then
                ! log(b) with coefficient 1 and b of unknown sign: code 2.
                if (coefficient%kind() == NK_INT) then
                    if (coefficient%int_value() == 1) ok = 2
                end if
                return
            end if
            if (.not. (force .or. implied_fact(context, coefficient, FACT_REAL) .or. &
                coefficient%kind() == NK_INT .or. coefficient%kind() == NK_RAT .or. &
                coefficient%kind() == NK_REAL)) return
            ok = 1
        end subroutine split_log_term
    end function logcombine_expr

    logical function is_log(e)
        type(expr_t), intent(in) :: e
        is_log = .false.
        if (e%kind() == NK_FUNC .and. e%nargs() == 1) is_log = chars(e%name()) == "log"
    end function is_log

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
end module fortsym_logsimp
